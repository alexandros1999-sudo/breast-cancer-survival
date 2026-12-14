# Reading the validation study

## Start with the endpoint

Imagine three people. One is last seen without recurrence on day 100, one relapses on day 200 and one is still event-free on day 1,200. Dividing one event by three records gives 33%. But the first person left observation before the event. Kaplan–Meier uses the two people still at risk on day 200, giving an estimated event probability of 50% by that day. The estimate relies on an assumption that censoring is uninformative for survival in the group being analysed.

Run `python -m unittest test_survival.TestEndpoints.test_censoring` to see this example in miniature.

## Trace the data

Read `endpoint` in cohorts.py. Someone last assessed for recurrence at year two who dies in year four could have relapsed in between. Counting the death at year four assumes no earlier recurrence. The primary model stops observation at year two. Compare both choices in results/sensitivity.csv.

Read `prepare` next. A tumour measuring exactly 20 mm belongs to the smallest category. A 50 mm tumour belongs to the middle one. This matters because Rotterdam already uses categories and GBSG reports millimetres.

## Read a model coefficient

In results/coefficients.csv, the receptor model gives log2_nodes a coefficient near 0.313. Doubling the positive node count from two to four adds one to log₂(nodes). Exponentiating 0.313 gives about 1.37. The fitted model associates that doubling with a 37% higher instantaneous event rate at fixed values of the other predictors. This is a model summary, not a 37 percentage point increase in the three-year event probability. The proportional hazards diagnostic also suggests the association varies over time.

## Recreate the main comparison

Run this in Python after the full workflow.

```python
import pandas as pd
c = pd.read_csv("results/concordance.csv").set_index("comparison")
print(c.loc["Receptors", "estimate"] - c.loc["Clinical", "estimate"])
cal = pd.read_csv("results/calibration.csv")
overall = cal[cal.group == 0].copy()
overall["gap_pp"] = 100 * (overall.predicted - overall.observed)
print(overall[["model", "gap_pp"]])
```

The difference in C is about +0.015. The risk gaps are about +3.9 and +4.5 percentage points. Group 0 represents all validation patients. A model can preserve the order of two people even when it overestimates both probabilities. That is why discrimination and calibration deserve separate checks.

## Try one independent exercise

Calculate the same gap for the three individual groups in the receptor model. Which group would you investigate first? Inspect the numbers at risk and the interval widths before answering. The middle group has the largest average gap, about 6.9 percentage points. The highest group has fewer patients under observation at three years and the widest interval.

## Explain the design aloud

Why use a separate cohort? A random split within one hospital may put similar patients and measurement practices on both sides. An external cohort challenges the model with a different patient mix. It also introduces new sources of disagreement, so a performance difference cannot identify its cause on its own.

Why use a paired bootstrap? Both models predict the same people. Resampling them together preserves that relationship and measures uncertainty in the improvement directly. Repeating only validation leaves uncertainty in the original fitted coefficients outside the interval.
