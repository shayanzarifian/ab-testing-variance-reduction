"""Compare a difference in means with one-covariate CUPED/ANCOVA."""

import csv
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
USERS_PER_ARM = 5_000
REPETITIONS = 3_000
BATCH_SIZE = 100
BASELINE_MEAN = 20.0
OUTCOME_SD = 10.0
CORRELATION = 0.7
TRUE_EFFECT = 0.4
SEED = 2026
Z_95 = 1.959963984540054


def generate_users(rng, repetitions, users_per_arm=USERS_PER_ARM, correlation=CORRELATION):
    """IID users in two equally sized randomized arms, before treatment."""
    shape = (repetitions, 2, users_per_arm)
    pre = rng.standard_normal(shape)
    noise = rng.standard_normal(shape)
    outcome = BASELINE_MEAN + OUTCOME_SD * (
        correlation * pre + np.sqrt(1 - correlation**2) * noise
    )
    return pre, outcome


def estimate(pre, outcome):
    """Return estimates and standard errors for A/B and CUPED for each trial."""
    pre_means = pre.mean(axis=2)
    outcome_means = outcome.mean(axis=2)
    pre_diff = pre_means[:, 1] - pre_means[:, 0]
    ab_effect = outcome_means[:, 1] - outcome_means[:, 0]

    # Center within each arm to estimate the common covariate slope in ANCOVA.
    x = pre - pre_means[:, :, None]
    y = outcome - outcome_means[:, :, None]
    sxx = (x * x).sum(axis=(1, 2))
    sxy = (x * y).sum(axis=(1, 2))
    theta = sxy / sxx
    rss = (y * y).sum(axis=(1, 2))
    users_per_arm = pre.shape[2]
    n = 2 * users_per_arm

    ab_se = np.sqrt((rss / (n - 2)) * (2 / users_per_arm))
    cuped_effect = ab_effect - theta * pre_diff
    cuped_rss = ((y - theta[:, None, None] * x) ** 2).sum(axis=(1, 2))
    # ANCOVA standard error accounts for finite-sample covariate imbalance.
    cuped_se = np.sqrt((cuped_rss / (n - 3)) * (
        2 / users_per_arm + pre_diff**2 / sxx
    ))
    return (ab_effect, ab_se), (cuped_effect, cuped_se)


def summarize(label, effect, estimates, errors):
    rejects = np.abs(estimates) > Z_95 * errors
    coverage = np.abs(estimates - effect) <= Z_95 * errors
    return (
        label, effect, len(estimates), estimates.mean(), estimates.mean() - effect,
        estimates.var(ddof=1), errors.mean(), rejects.mean(), coverage.mean(),
    )


def write_example(rng, pre, outcome):
    directory = ROOT / "data"
    directory.mkdir(exist_ok=True)
    group = np.repeat(("control", "treatment"), USERS_PER_ARM)
    treated = group == "treatment"
    observed = outcome.ravel() + TRUE_EFFECT * treated
    order = rng.permutation(len(group))
    with (directory / "example_experiment.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["user_id", "group", "pre_engagement_z", "experiment_engagement"])
        for user_id, position in enumerate(order, start=1):
            writer.writerow([user_id, group[position], f"{pre.ravel()[position]:.8f}",
                             f"{observed[position]:.8f}"])


def main():
    rng = np.random.default_rng(SEED)
    all_estimates = {"Standard A/B": [], "CUPED": []}
    all_errors = {"Standard A/B": [], "CUPED": []}
    for offset in range(0, REPETITIONS, BATCH_SIZE):
        pre, outcome = generate_users(rng, min(BATCH_SIZE, REPETITIONS - offset))
        for label, (effects, errors) in zip(all_estimates, estimate(pre, outcome)):
            all_estimates[label].append(effects)
            all_errors[label].append(errors)
        if offset == 0:
            write_example(np.random.default_rng(SEED + 1), pre[0], outcome[0])

    rows = []
    for effect in (0.0, TRUE_EFFECT):
        for label in all_estimates:
            # The same randomization and noise serve both effect scenarios.
            estimates = np.concatenate(all_estimates[label]) + effect
            errors = np.concatenate(all_errors[label])
            rows.append(summarize(label, effect, estimates, errors))

    output = ROOT / "results"
    output.mkdir(exist_ok=True)
    with (output / "comparison.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["method", "true_effect", "experiments", "mean_estimate",
                         "bias", "empirical_variance", "mean_standard_error",
                         "rejection_rate", "interval_coverage"])
        for row in rows:
            writer.writerow([*row[:3], *(f"{value:.8f}" for value in row[3:])])

    for row in rows:
        label, effect, _, average, bias, variance, se, rejection, coverage = row
        print(f"{label:12} true={effect:.1f} mean={average:.4f} bias={bias:+.4f} "
              f"variance={variance:.5f} mean SE={se:.4f} "
              f"reject={rejection:.1%} coverage={coverage:.1%}")
    reduction = 1 - rows[1][5] / rows[0][5]
    print(f"Empirical variance reduction: {reduction:.1%}; theoretical: {CORRELATION**2:.1%}")


if __name__ == "__main__":
    main()
