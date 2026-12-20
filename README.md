# A/B testing with CUPED

How many users can a product team save by using pre-experiment behavior to improve the precision of an A/B test?

We compare a standard difference in means with a CUPED covariate adjustment in randomized experiments with a known treatment effect. At 5,000 users per arm and a pre/post correlation of 0.7, CUPED increases simulated power from **51.1% to 80.9%** for a 2% relative lift. At the same correlation, the normal-approximation design requires **49% fewer users** for 80% power.

<picture>
  <source media="(max-width: 767px)" srcset="figures/cuped-mobile.png">
  <img src="figures/cuped-power-and-sample-size.png" alt="CUPED power by sample size and planned users per arm by pre/post correlation.">
</picture>

## Simulation design

For each independent user, generate a standardized pre-experiment score X and an in-experiment engagement outcome Y.

$$
X_i,\epsilon_i \overset{\mathrm{iid}}{\sim} N(0,1).
$$

$$
Y_i = 20 + \tau D_i + 10\left(\rho X_i + \sqrt{1-\rho^2}\epsilon_i\right).
$$

The experiment assigns users equally to control and treatment, with D equal to one in the treatment arm. Within each arm, the population outcome standard deviation is 10. The untreated pre/post correlation is ρ. The true additive effect τ is either zero (A/A) or 0.4 (a 2% lift over the baseline mean of 20).

Each scenario uses 3,000 independent randomized trials. The estimators share the same users within each trial. A constant additive effect shifts the treatment-control estimate by τ and leaves its estimated standard error unchanged, so the null and alternative can share the simulated outcomes.

The normal engagement metric is a stylized continuous outcome. Real engagement counts can be skewed, discrete, and zero-inflated.

## Estimators

**Standard A/B.** The difference in average experimental outcomes between treatment and control, with a pooled-variance standard error.

**CUPED.** Adjust that difference for the pre-experiment imbalance,

$$
\widehat\tau_{CUPED} =
(\overline Y_T - \overline Y_C) - \widehat\theta(\overline X_T - \overline X_C).
$$

We estimate the slope θ from within-arm variation. The adjusted difference equals the treatment coefficient of a common-slope ANCOVA regression with a pre-treatment covariate. Both estimators use homoskedastic standard errors and two-sided normal-approximation 95% confidence intervals. [Original CUPED paper](https://www.exp-platform.com/Documents/2013-02-CUPED-ImprovingSensitivityOfControlledExperiments.pdf)

### First experiment configuration

| Metric (5,000 users per arm, ρ = 0.7) | Standard A/B | CUPED |
| --- | ---: | ---: |
| Mean estimate (true effect 0.4) | 0.3968 | 0.3994 |
| Empirical estimator variance | 0.04067 | 0.01993 |
| Mean standard error | 0.2000 | 0.1429 |
| Power at 2% lift | 51.1% | 80.9% |
| False-positive rate at zero effect | 5.4% | 5.0% |
| 95% CI coverage | 94.6% | 95.0% |

The estimated treatment effects are close to the known truth. CUPED reduces empirical variance by 51.0%, compared with the 49% population variance reduction predicted by the model.

## Sensitivity to correlation and sample size

The power grid varies correlation (0, 0.3, 0.5, 0.7, 0.9) and users per arm (1,000, 2,500, 5,000, 10,000). We simulate 3,000 paired trials for each configuration, using a separate reproducible random stream for each configuration. The first comparison uses a different seed.

Results at 5,000 users per arm are shown below. The full grid appears in [results/power_grid.csv](results/power_grid.csv).

| Correlation | Standard A/B power | CUPED power | Standard A/B false positives | CUPED false positives |
| ---: | ---: | ---: | ---: | ---: |
| 0.0 | 52.1% | 52.1% | 4.8% | 4.8% |
| 0.3 | 52.4% | 55.0% | 5.1% | 4.9% |
| 0.5 | 51.9% | 63.4% | 5.1% | 5.3% |
| 0.7 | 50.3% | 79.9% | 5.1% | 3.9% |
| 0.9 | 52.2% | 99.6% | 6.0% | 5.1% |

The benefit grows as the pre-experiment score explains more of the outcome variance. Across the full grid, false-positive rates range from 4.1–6.0% for standard A/B and 3.9–5.8% for CUPED. Sampling uncertainty at a 5% rejection rate is about 0.4 percentage points (one Monte Carlo standard error with 3,000 trials).

## Sample size for 80% power

Under the simulation model, the population residual variance with an optimal CUPED slope is 100(1 − ρ²). We solve the two-sided normal-test power equation using the residual variance for each method. With equal allocation and a fixed effect, the approximate required sample size scales with residual variance.

| Correlation | Standard A/B users per arm | CUPED users per arm | Planned reduction | Simulated A/B power at target | Simulated CUPED power at target |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 9,812 | 9,812 | 0% | 78.0% | 78.0% |
| 0.3 | 9,812 | 8,929 | 9% | 80.2% | 80.6% |
| 0.5 | 9,812 | 7,359 | 25% | 80.2% | 79.5% |
| 0.7 | 9,812 | 5,004 | 49% | 81.0% | 79.6% |
| 0.9 | 9,812 | 1,865 | 81% | 80.5% | 79.8% |

At ρ = 0.7 the design needs roughly 10,008 total users with CUPED compared with 19,624 using standard A/B. The planning values assume the population correlation and variance are known. The last two columns show simulated power at each method’s own planned sample size. Both methods estimate standard errors, and CUPED also estimates the slope. With 3,000 trials, the Monte Carlo standard error near 80% power is about 0.7 percentage points.

In an actual experiment, the expected benefit depends on the predictive strength and pre-treatment availability of the covariate, the outcome distribution, and the randomization design. The results here isolate correlation under independent users, a constant additive effect, and equal allocation.

## Reproduce

Use Python 3.9–3.12 and run from the repository root.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python simulate.py
python power_grid.py
python -m unittest
```

The project uses synthetic data and fixed seeds. The scripts regenerate:

- `results/comparison.csv` — first scenario estimates, bias, variance, power, coverage, and false-positive rates.
- `results/power_grid.csv` — rejection rates by method, correlation, and sample size.
- `results/sample_size.csv` — planned sample sizes and simulated validation power.
- `figures/cuped-power-and-sample-size.png` and `figures/cuped-mobile.png` — desktop and mobile charts.
- `data/example_experiment.csv` — a generated 10,000-user example, excluded from Git.

## Reference

Deng, A., Xu, Y., Kohavi, R., and Walker, T. (2013). Improving the Sensitivity of Online Controlled Experiments by Utilizing Pre-Experiment Data. [Original CUPED paper](https://www.exp-platform.com/Documents/2013-02-CUPED-ImprovingSensitivityOfControlledExperiments.pdf)
