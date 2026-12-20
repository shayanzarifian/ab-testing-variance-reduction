# A/B testing with CUPED

Can pre-experiment user behavior increase the statistical power of a randomized product experiment? This simulation compares a standard difference in means with a CUPED adjustment based on one pre-experiment covariate.

In the first scenario, CUPED raises empirical power from **51.1% to 80.9%** for a 2% relative lift, with comparable false-positive rates under a zero effect.

## Simulation design

- 10,000 independent users per experiment, divided into two equally sized randomized arms.
- A standardized pre-experiment engagement score X and a continuous experiment outcome with baseline mean 20 and standard deviation 10.
- Pre-experiment versus experiment outcome correlation of 0.7 in the untreated population.
- A true additive effect of either 0 (A/A) or 0.4 (a 2% relative lift over the population baseline).
- 3,000 paired Monte Carlo trials per scenario. The same random user outcomes and assignments are used for both estimators and both effect scenarios. A constant additive treatment effect is equivalent to shifting the treatment-control difference by that effect.

The continuous normal engagement metric is a stylized simulation. Real session counts can be discrete, skewed, and zero-inflated.

## Methods and results

The baseline estimates the difference in treatment and control means. CUPED subtracts the estimated pre-period imbalance times a common covariate slope. We estimate that slope from within-arm variation, equivalent to fitting a common-slope ANCOVA with a treatment indicator. Both methods use conventional homoskedastic standard errors and two-sided normal-approximation 95% intervals.

| Metric | Standard A/B | CUPED |
| --- | ---: | ---: |
| Mean estimated effect (true 0.4) | 0.3968 | 0.3994 |
| Empirical estimator variance | 0.04067 | 0.01993 |
| Mean standard error | 0.2000 | 0.1429 |
| Power at 2% lift | 51.1% | 80.9% |
| False-positive rate at zero effect | 5.4% | 5.0% |
| 95% CI coverage | 94.6% | 95.0% |

The empirical variance reduction is **51.0%**, close to the theoretical reduction of 49% from a correlation of 0.7. The gap reflects finite Monte Carlo sampling variation and finite-sample estimation. The estimates and rejection rates are empirical results for this simulated scenario.

## Reproduce

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python simulate.py
```

The script regenerates `results/comparison.csv` and a 10,000-user example experiment in `data/example_experiment.csv`. The latter is generated locally and excluded from Git. The random seed and simulation settings are declared at the top of the script.

## Reference

Deng, A., Xu, Y., Kohavi, R., and Walker, T. (2013). Improving the sensitivity of online controlled experiments by utilizing pre-experiment data. [Original CUPED paper](https://www.exp-platform.com/Documents/2013-02-CUPED-ImprovingSensitivityOfControlledExperiments.pdf)
