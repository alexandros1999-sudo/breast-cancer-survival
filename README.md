# Do hormone receptors improve breast cancer prognosis models?

A model can rank patients more accurately and still give worse estimates of absolute risk. This project compares two Cox models for recurrence or death in node-positive breast cancer. Both were fitted in Rotterdam and evaluated without recalibration in the German Breast Cancer Study Group (GBSG) cohort.

**Adding oestrogen and progesterone receptor measurements improved concordance by 0.015.** The extended model estimated a mean three-year event risk of 40.3%, against a Kaplan–Meier estimate of 35.7%. Most of the overprediction came from the lower and middle risk groups.

![Kaplan–Meier curves with numbers at risk, plus observed versus predicted event risk in three groups](results/validation.svg)

## External validation

| Model | Harrell’s C (95% interval) | Mean predicted risk at three years | Difference from observed |
|---|---:|---:|---:|
| Age, positive nodes and tumour size | 0.654 (0.620–0.685) | 39.7% | +3.9 percentage points |
| Same predictors plus ER and PgR | 0.669 (0.636–0.699) | 40.3% | +4.5 percentage points |

Differences use unrounded estimates. Among comparable patient pairs, the model with receptors ranked the earlier event as higher risk about 67% of the time. The paired 95% bootstrap interval for the improvement was +0.008 to +0.022. The improvement is small. Its clinical value cannot be established from this comparison.

| Extended model group | Patients | Still at risk at day 1,095 | Predicted risk | Observed risk (95% interval) |
|---|---:|---:|---:|---:|
| Lower | 263 | 158 | 26.0% | 20.0% (15.4–25.8%) |
| Middle | 246 | 124 | 40.5% | 33.6% (27.8–40.3%) |
| Higher | 177 | 51 | 61.3% | 61.5% (54.1–69.1%) |

Risk groups use the thirds of the Rotterdam linear predictor distribution. Their unequal sizes in GBSG reflect the different mix of patients. Groups are descriptive and have no treatment cutoffs.

## Reproduce the analysis

Tested with Python 3.12 and R 4.5.0. In a fresh Python virtual environment, run these commands from the project root.

```bash
python -m pip install -r requirements.txt
python validate.py
python -m unittest -v
```

The first run downloads two CSVs from a pinned [Rdatasets snapshot](https://github.com/vincentarelbundock/Rdatasets/tree/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/survival), verifies their SHA-256 hashes and caches them locally. Only aggregate outputs are tracked. Use `python validate.py --bootstrap 100 --out quick` for a quick trial. Keep the default 1,000 replicates for the reported intervals.

For an independent numerical check, run `Rscript check.R` after the Python analysis. It uses R's survival package (tested with 3.8-3) to rebuild both models, compare every coefficient with Python to within 0.0001, print concordance and check the three-year Kaplan–Meier estimate.

## Study design

- **Development.** Of 2,982 Rotterdam records, 1,546 had positive nodes, matching the eligibility of the validation cohort. There were 1,059 events.
- **Validation.** GBSG supplies 686 complete records from 720 trial participants. There were 299 events and 387 censored observations across all follow-up. No GBSG outcomes were used to fit coefficients or choose group boundaries.
- **Endpoint.** Follow-up ends at recurrence, death or censoring. For 21 eligible Rotterdam patients, death occurred after recurrence surveillance ended without a recorded relapse. The primary analysis censors at the earlier follow-up date. Counting those deaths instead changed the extended C-index from 0.66890 to 0.66916.
- **Predictors.** Age in decades centred at 50 and its square, log₂ positive node count and tumour size categories (≤20, >20 to 50, >50 mm). The extended model adds log₂(ER + 1) and log₂(PgR + 1). Grade distributions and coding differ, so grade was omitted. The models describe prognosis under historical treatment patterns. They do not estimate treatment effects.
- **Estimation.** Cox partial likelihood with Efron ties and a Breslow baseline. The risk at 1,095 days is one minus the fitted baseline survival raised to the predicted relative hazard. Observed risks come from one minus Kaplan–Meier survival with log–log intervals.
- **Uncertainty.** Each bootstrap replicate samples 686 validation patients with replacement and evaluates both fixed models on the same sample (seed 527). Percentile intervals reflect validation sampling uncertainty only. Harrell’s C uses full follow-up and can depend on censoring.

## Where the models fall short

Rank-based Schoenfeld residual tests flagged non-proportional hazards for node count, large tumour size and both receptors in the extended model. A constant hazard ratio can hide changes over time. An exploratory analysis censored both cohorts administratively at three years and refitted both models. Concordance through day 1,095 was 0.668 versus 0.696, while the extended model still overpredicted risk at 40.9%. The shorter follow-up changes which pairs can be compared and does not resolve the proportional hazards assumption.

These historical cohorts differ in treatment, case mix and follow-up. Complete-case selection and informative censoring could bias results. Three groups give a coarse calibration check. A sensible follow-up would evaluate time-varying receptor effects and calibration in a contemporary cohort. This is an educational analysis with no individual clinical use.

## Explore the repository

[Walkthrough](WALKTHROUGH.md) · [Cohort preparation](cohorts.py) · [Modelling](validate.py) · [Figure code](figures.py) · [Tests](test_survival.py) · [R cross-check](check.R)

[Sample counts](results/cohorts.csv) · [Coefficients and diagnostics](results/coefficients.csv) · [Concordance](results/concordance.csv) · [Calibration](results/calibration.csv) · [Endpoint sensitivity](results/sensitivity.csv) · [Three-year refit](results/three_year_refit.csv)

## Sources

The cohort pairing follows [Royston and Altman (2013)](https://doi.org/10.1186/1471-2288-13-33). The predictor comparison and transformations here differ from the published model. See the R survival documentation for [Rotterdam](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/rotterdam.html) and [GBSG](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/gbsg.html), including the discussion of late deaths.
