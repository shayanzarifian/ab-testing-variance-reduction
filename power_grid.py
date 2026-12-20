"""Monte Carlo power and false-positive rates, plus 80% power sample sizing."""

import csv
from math import sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import PercentFormatter

from simulate import BATCH_SIZE, OUTCOME_SD, REPETITIONS, SEED, TRUE_EFFECT, Z_95, estimate, generate_users

ROOT = Path(__file__).resolve().parent
CORRELATIONS = (0.0, 0.3, 0.5, 0.7, 0.9)
SIZES = (1_000, 2_500, 5_000, 10_000)
METHODS = ("Standard A/B", "CUPED")
TARGET_POWER = 0.80
NORMAL = NormalDist()
COLORS = ("#334e68", "#0d766e")


def simulate_rates(users_per_arm, correlation):
    rng = np.random.default_rng(np.random.SeedSequence([SEED + 2, users_per_arm, round(100 * correlation)]))
    false_positives = np.zeros(2, dtype=int)
    detections = np.zeros(2, dtype=int)
    for offset in range(0, REPETITIONS, BATCH_SIZE):
        samples = generate_users(rng, min(BATCH_SIZE, REPETITIONS - offset), users_per_arm, correlation)
        for method, (effects, errors) in enumerate(estimate(*samples)):
            critical = Z_95 * errors
            false_positives[method] += np.count_nonzero(np.abs(effects) > critical)
            detections[method] += np.count_nonzero(np.abs(effects + TRUE_EFFECT) > critical)
    return detections / REPETITIONS, false_positives / REPETITIONS


def normal_power(users_per_arm, residual_variance):
    """Two-sided z-test power with the planned population variance."""
    se = sqrt(2 * residual_variance / users_per_arm)
    shift = TRUE_EFFECT / se
    return NORMAL.cdf(shift - Z_95) + NORMAL.cdf(-shift - Z_95)


def required_size(residual_variance):
    low, high = 1, 1
    while normal_power(high, residual_variance) < TARGET_POWER:
        high *= 2
    while low < high:
        middle = (low + high) // 2
        if normal_power(middle, residual_variance) >= TARGET_POWER:
            high = middle
        else:
            low = middle + 1
    return low


def write_csv(name, header, rows):
    with (ROOT / "results" / name).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def plot(grid, sizes, *, mobile=False):
    figure = Figure(figsize=(3.65, 7.8) if mobile else (10, 4.5), facecolor="white", layout="constrained")
    power_ax, size_ax = figure.subplots(2, 1) if mobile else figure.subplots(1, 2)
    for method, color in zip(METHODS, COLORS):
        for correlation, style in [(0.0, ":"), (0.7, "--"), (0.9, "-")]:
            points = [row for row in grid if row[0] == correlation and row[2] == method]
            power_ax.plot([row[1] for row in points], [row[3] for row in points],
                          color=color, linestyle=style, marker="o", markersize=4,
                          label=f"{method}, ρ={correlation:g}")
    power_ax.axhline(TARGET_POWER, color="#94a3b8", linewidth=1)
    power_ax.set_ylim(0, 1.05)
    power_ax.yaxis.set_major_formatter(PercentFormatter(1))
    power_ax.set_xlabel("Users per arm")
    power_ax.set_ylabel("Simulated statistical power")
    power_ax.set_title("Power for a 2% relative lift", fontweight="bold")
    if mobile:
        power_ax.legend(fontsize=8, frameon=False, ncol=2, loc="upper center",
                        bbox_to_anchor=(0.5, -0.19), columnspacing=0.8, handlelength=1.5)
    else:
        power_ax.legend(fontsize=7, frameon=False, ncol=2, loc="lower right")

    correlations = [row[0] for row in sizes]
    for i, (method, color) in enumerate(zip(METHODS, COLORS), start=1):
        size_ax.plot(correlations, [row[i] for row in sizes], color=color,
                     marker="o", label=method)
    for correlation, _, cuped_n, saving, _, _ in sizes:
        if correlation > 0:
            size_ax.annotate(f"{saving:.0%} fewer", (correlation, cuped_n),
                             xytext=(-3, -13), textcoords="offset points",
                             ha="right", fontsize=9 if mobile else 8, color=COLORS[1])
    size_ax.set_ylim(0, max(row[1] for row in sizes) * 1.13)
    size_ax.set_xticks(correlations)
    size_ax.set_xlabel("Pre/post population correlation (ρ)")
    size_ax.set_ylabel("Planned users per arm")
    size_ax.set_title("Sample size for 80% power", fontweight="bold")
    size_ax.legend(frameon=False, loc="lower left")
    for axis in (power_ax, size_ax):
        axis.spines[["top", "right"]].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#e2e8f0")
    filename = "cuped-mobile.png" if mobile else "cuped-power-and-sample-size.png"
    path = ROOT / "figures" / filename
    path.parent.mkdir(exist_ok=True)
    figure.savefig(path, dpi=180)


def main():
    (ROOT / "results").mkdir(exist_ok=True)
    grid = []
    for correlation in CORRELATIONS:
        for n in SIZES:
            power, false_positive = simulate_rates(n, correlation)
            for i, method in enumerate(METHODS):
                grid.append((correlation, n, method, power[i], false_positive[i]))

    write_csv("power_grid.csv", ["correlation", "users_per_arm", "method", "power", "false_positive_rate"],
              [(rho, n, method, f"{power:.6f}", f"{fpr:.6f}") for rho, n, method, power, fpr in grid])

    sizes = []
    ab_n = required_size(OUTCOME_SD**2)
    for correlation in CORRELATIONS:
        cuped_n = required_size(OUTCOME_SD**2 * (1 - correlation**2))
        ab_rates = simulate_rates(ab_n, correlation)[0]
        cuped_rates = ab_rates if cuped_n == ab_n else simulate_rates(cuped_n, correlation)[0]
        ab_power, cuped_power = ab_rates[0], cuped_rates[1]
        sizes.append((correlation, ab_n, cuped_n, 1 - cuped_n / ab_n, ab_power, cuped_power))
    write_csv("sample_size.csv", ["correlation", "ab_users_per_arm", "cuped_users_per_arm",
                                 "sample_size_reduction", "ab_simulated_power", "cuped_simulated_power"],
              [(rho, ab_n, cuped_n, f"{saving:.6f}", f"{ab_power:.6f}", f"{cuped_power:.6f}")
               for rho, ab_n, cuped_n, saving, ab_power, cuped_power in sizes])
    plot(grid, sizes)
    plot(grid, sizes, mobile=True)
    for row in sizes:
        print(f"rho={row[0]:.1f}: {row[1]:,} → {row[2]:,} per arm, {row[3]:.1%} fewer; "
              f"simulated power {row[4]:.1%} / {row[5]:.1%}")


if __name__ == "__main__":
    main()
