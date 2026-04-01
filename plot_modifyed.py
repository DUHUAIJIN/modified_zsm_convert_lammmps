import argparse
import json
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


def parse_args():
    parser = argparse.ArgumentParser(
        description="Analyze LAMMPS MSD output and estimate diffusion behavior."
    )
    parser.add_argument(
        "--filename",
        default="diffusion_zsm5.txt",
        help="Input MSD data file exported by LAMMPS.",
    )
    parser.add_argument(
        "--timestep-fs",
        type=float,
        default=1.0,
        help="LAMMPS timestep in femtoseconds. Default: 1.0 fs.",
    )
    parser.add_argument(
        "--start-fit-time",
        type=float,
        default=10.0,
        help="Fit window start time in ps.",
    )
    parser.add_argument(
        "--end-fit-time",
        type=float,
        default=40.0,
        help="Fit window end time in ps.",
    )
    parser.add_argument(
        "--save",
        help="Optional output image path. If omitted, show the plot interactively.",
    )
    parser.add_argument(
        "--auto-fit",
        action="store_true",
        help="Automatically search for a linear fit window instead of using manual times.",
    )
    parser.add_argument(
        "--min-fit-points",
        type=int,
        default=8,
        help="Minimum number of points used in automatic fit-window search.",
    )
    parser.add_argument(
        "--export-json",
        help="Optional JSON path for exporting analysis results.",
    )
    parser.add_argument(
        "--export-csv",
        help="Optional CSV path for exporting analysis results.",
    )
    return parser.parse_args()


def fail(message):
    print(f"错误: {message}")
    sys.exit(1)


def load_data(filename, timestep_fs):
    try:
        data = pd.read_csv(
            filename,
            comment="#",
            sep=r"\s+",
            names=["Step", "MSD"],
            engine="python",
        )
    except FileNotFoundError:
        fail(f"找不到文件 {filename}")

    if data.empty:
        fail(f"{filename} 中没有可用数据")

    data = data.apply(pd.to_numeric, errors="coerce").dropna().reset_index(drop=True)
    if data.empty:
        fail(f"{filename} 中没有可解析的数值行")

    if (data["Step"].diff().dropna() <= 0).any():
        fail("Step 列不是严格递增，无法进行可靠拟合")

    if timestep_fs <= 0:
        fail("timestep-fs 必须大于 0")

    data["Time_fs"] = data["Step"] * timestep_fs
    data["Time_ps"] = data["Time_fs"] * 0.001
    return data


def select_fit_region(data, start_fit_time, end_fit_time):
    if start_fit_time < 0:
        fail("start-fit-time 不能小于 0")
    if end_fit_time <= start_fit_time:
        fail("end-fit-time 必须大于 start-fit-time")

    mask = (data["Time_ps"] >= start_fit_time) & (data["Time_ps"] <= end_fit_time)
    df_fit = data.loc[mask].copy()

    if len(df_fit) < 5:
        fail("拟合区间内的数据点太少，请调整拟合时间范围")

    return df_fit


def auto_select_fit_region(data, min_fit_points):
    if min_fit_points < 5:
        fail("min-fit-points 不能小于 5")
    if len(data) < min_fit_points:
        fail("数据点数量不足，无法自动搜索线性拟合区间")

    best_score = None
    best_region = None
    best_metrics = None

    for start in range(0, len(data) - min_fit_points + 1):
        for end in range(start + min_fit_points, len(data) + 1):
            window = data.iloc[start:end].copy()
            slope, intercept, r_value, p_value, std_err = stats.linregress(
                window["Time_fs"], window["MSD"]
            )

            if slope <= 0:
                continue

            span_ps = window["Time_ps"].iloc[-1] - window["Time_ps"].iloc[0]
            if span_ps <= 0:
                continue

            r_squared = r_value ** 2
            score = r_squared + 0.02 * len(window) + 0.01 * span_ps

            if best_score is None or score > best_score:
                best_score = score
                best_region = window
                best_metrics = {
                    "start_time_ps": window["Time_ps"].iloc[0],
                    "end_time_ps": window["Time_ps"].iloc[-1],
                    "r_squared": r_squared,
                    "std_err": std_err,
                    "p_value": p_value,
                    "n_points": len(window),
                    "selection_mode": "auto",
                }

    if best_region is None:
        fail("没有找到合适的自动拟合区间，请尝试手动设置拟合时间范围")

    return best_region, best_metrics


def fit_diffusion(df_fit):
    slope, intercept, r_value, p_value, std_err = stats.linregress(
        df_fit["Time_fs"], df_fit["MSD"]
    )

    d_a2_per_fs = slope / 6.0
    d_m2_per_s = d_a2_per_fs * 1.0e-5

    return {
        "slope": slope,
        "intercept": intercept,
        "r_squared": r_value ** 2,
        "p_value": p_value,
        "std_err": std_err,
        "d_a2_per_fs": d_a2_per_fs,
        "d_m2_per_s": d_m2_per_s,
    }


def fit_alpha(df_fit):
    df_log = df_fit[(df_fit["Time_ps"] > 0) & (df_fit["MSD"] > 0)].copy()
    if len(df_log) < 5:
        fail("用于 log-log 拟合的有效点不足，请确保 Time_ps > 0 且 MSD > 0")

    log_time = np.log10(df_log["Time_ps"])
    log_msd = np.log10(df_log["MSD"])
    alpha, log_intercept, r_value, p_value, std_err = stats.linregress(log_time, log_msd)

    df_log["Fit_MSD"] = 10 ** (alpha * log_time + log_intercept)

    return df_log, {
        "alpha": alpha,
        "log_intercept": log_intercept,
        "r_squared": r_value ** 2,
        "p_value": p_value,
        "std_err": std_err,
    }


def classify_alpha(alpha):
    if alpha > 0.95:
        return "正常扩散 (Fickian Diffusion)"
    if alpha > 0.5:
        return "受限扩散 (Sub-diffusion)"
    return "单列扩散或严重受阻 (Single-file/Blocked)"


def print_results(args, data, df_fit, diffusion_fit, alpha_fit):
    print(f"成功读取文件: {args.filename}, 共 {len(data)} 行数据")
    print("-" * 30)
    print(f"timestep:              {args.timestep_fs:.6f} fs")
    print(
        f"拟合时间段:             {df_fit['Time_ps'].iloc[0]:.3f} ps - "
        f"{df_fit['Time_ps'].iloc[-1]:.3f} ps"
    )
    print(f"拟合区间选择方式:       {'自动搜索' if args.auto_fit else '手动指定'}")
    print(f"线性拟合优度 (R^2):     {diffusion_fit['r_squared']:.5f}")
    print(f"线性拟合标准误:         {diffusion_fit['std_err']:.6e}")
    print(f"线性拟合 p-value:       {diffusion_fit['p_value']:.6e}")
    print("-" * 30)
    print(f"拟合斜率 (Slope):       {diffusion_fit['slope']:.6f} A^2/fs")
    print(f"扩散系数 (D):           {diffusion_fit['d_m2_per_s']:.4e} m^2/s")
    print("-" * 30)
    print(f"扩散指数 (alpha):       {alpha_fit['alpha']:.4f}")
    print(f"log-log 拟合 R^2:       {alpha_fit['r_squared']:.5f}")
    print(f"log-log 拟合标准误:     {alpha_fit['std_err']:.6e}")
    print(f"log-log 拟合 p-value:   {alpha_fit['p_value']:.6e}")
    print(f">> 判定: {classify_alpha(alpha_fit['alpha'])}")


def export_results(args, data, df_fit, diffusion_fit, alpha_fit):
    result = {
        "input_file": args.filename,
        "timestep_fs": args.timestep_fs,
        "fit_selection_mode": "auto" if args.auto_fit else "manual",
        "fit_start_time_ps": float(df_fit["Time_ps"].iloc[0]),
        "fit_end_time_ps": float(df_fit["Time_ps"].iloc[-1]),
        "fit_points": int(len(df_fit)),
        "total_points": int(len(data)),
        "slope_a2_per_fs": float(diffusion_fit["slope"]),
        "intercept_a2": float(diffusion_fit["intercept"]),
        "diffusion_r_squared": float(diffusion_fit["r_squared"]),
        "diffusion_std_err": float(diffusion_fit["std_err"]),
        "diffusion_p_value": float(diffusion_fit["p_value"]),
        "diffusion_coefficient_m2_per_s": float(diffusion_fit["d_m2_per_s"]),
        "alpha": float(alpha_fit["alpha"]),
        "alpha_r_squared": float(alpha_fit["r_squared"]),
        "alpha_std_err": float(alpha_fit["std_err"]),
        "alpha_p_value": float(alpha_fit["p_value"]),
        "classification": classify_alpha(alpha_fit["alpha"]),
    }

    if args.export_json:
        with open(args.export_json, "w", encoding="utf-8") as f:
            json.dump(result, f, indent=2, ensure_ascii=False)
        print(f"分析结果已导出到: {args.export_json}")

    if args.export_csv:
        pd.DataFrame([result]).to_csv(args.export_csv, index=False, encoding="utf-8-sig")
        print(f"分析结果已导出到: {args.export_csv}")


def plot_results(data, df_fit, diffusion_fit, df_log, alpha_fit, save_path=None):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
    fit_start = df_fit["Time_ps"].iloc[0]
    fit_end = df_fit["Time_ps"].iloc[-1]

    ax1.plot(data["Time_ps"], data["MSD"], "o", color="lightgray", markersize=3, label="Raw Data")
    ax1.plot(df_fit["Time_ps"], df_fit["MSD"], "b-", linewidth=2, label="Fit Region")
    fit_y = diffusion_fit["slope"] * df_fit["Time_fs"] + diffusion_fit["intercept"]
    ax1.plot(
        df_fit["Time_ps"],
        fit_y,
        "r--",
        linewidth=1.5,
        label=f"Linear Fit ($R^2$={diffusion_fit['r_squared']:.3f})",
    )
    ax1.axvline(fit_start, color="black", linestyle=":", linewidth=1.2, alpha=0.8)
    ax1.axvline(fit_end, color="black", linestyle=":", linewidth=1.2, alpha=0.8)
    ax1.set_xlabel("Time (ps)", fontsize=12)
    ax1.set_ylabel("MSD ($\\AA^2$)", fontsize=12)
    ax1.set_title(f"MSD vs Time\n$D = {diffusion_fit['d_m2_per_s']:.2e}\\ m^2/s$", fontsize=14)
    ax1.legend()
    ax1.grid(True, linestyle="--", alpha=0.6)

    positive_data = data[(data["Time_ps"] > 0) & (data["MSD"] > 0)]
    ax2.loglog(positive_data["Time_ps"], positive_data["MSD"], "g-", linewidth=2, label="Simulation Data")
    ax2.loglog(
        df_log["Time_ps"],
        df_log["Fit_MSD"],
        "r--",
        linewidth=2,
        label=f"Fit (Slope={alpha_fit['alpha']:.3f})",
    )
    ref_x = np.linspace(positive_data["Time_ps"].min(), positive_data["Time_ps"].max(), 10)
    ref_y = ref_x * (positive_data["MSD"].iloc[-1] / positive_data["Time_ps"].iloc[-1])
    ax2.loglog(ref_x, ref_y, "k:", linewidth=1.5, label="Reference slope=1 (Fickian)")
    ax2.axvline(fit_start, color="black", linestyle=":", linewidth=1.2, alpha=0.8)
    ax2.axvline(fit_end, color="black", linestyle=":", linewidth=1.2, alpha=0.8)
    ax2.set_xlabel("Time (ps)", fontsize=12)
    ax2.set_ylabel("MSD ($\\AA^2$)", fontsize=12)
    ax2.set_title(f"Log-Log Plot\nExponent $\\alpha = {alpha_fit['alpha']:.3f}$", fontsize=14)
    ax2.legend()
    ax2.grid(True, which="both", linestyle="--", alpha=0.4)

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"图像已保存到: {save_path}")
    else:
        plt.show()


def main():
    args = parse_args()
    data = load_data(args.filename, args.timestep_fs)
    if args.auto_fit:
        df_fit, auto_metrics = auto_select_fit_region(data, args.min_fit_points)
        args.start_fit_time = auto_metrics["start_time_ps"]
        args.end_fit_time = auto_metrics["end_time_ps"]
    else:
        df_fit = select_fit_region(data, args.start_fit_time, args.end_fit_time)
    diffusion_fit = fit_diffusion(df_fit)
    df_log, alpha_fit = fit_alpha(df_fit)
    print_results(args, data, df_fit, diffusion_fit, alpha_fit)
    export_results(args, data, df_fit, diffusion_fit, alpha_fit)
    plot_results(data, df_fit, diffusion_fit, df_log, alpha_fit, args.save)


if __name__ == "__main__":
    main()
