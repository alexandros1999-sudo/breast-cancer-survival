"""Compare two locked Cox models in an independent cohort."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test
from lifelines.utils import concordance_index

from cohorts import BASE, FULL, prepare, read

HORIZON = 1095
SEED = 527
MODELS = {"Clinical": BASE, "Receptors": FULL}


def fit(train, columns):
    frame = train[columns + ["days", "event"]]
    model = CoxPHFitter().fit(frame, duration_col="days", event_col="event")
    diagnostics = proportional_hazard_test(model, frame, time_transform="rank")
    report = model.summary[["coef", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%"]].copy()
    report["ph_p"] = diagnostics.summary.p
    return model, report


def estimate(model, x):
    # Right-continuous baseline survival at the last event time on or before day 1095.
    baseline = model.baseline_survival_.loc[:HORIZON].iloc[-1, 0]
    score = model.predict_log_partial_hazard(x[model.params_.index]).to_numpy()
    return score, 1 - baseline ** np.exp(score)


def concordance(x, score):
    # lifelines expects larger predictions for longer survival.
    return concordance_index(x.days, -score, x.event)


def bootstrap(x, scores, repeats):
    rng = np.random.default_rng(SEED)
    rows = []
    for _ in range(repeats):
        indices = rng.integers(0, len(x), size=len(x))
        sample = x.iloc[indices]
        rows.append([concordance(sample, score[indices]) for score in scores.values()])
    draws = pd.DataFrame(rows, columns=scores.keys())
    draws["Difference"] = draws.Receptors - draws.Clinical
    return draws.quantile([.025, .975]).T.to_numpy()


def calibration(x, risk, groups):
    records = []
    for group, frame in x.assign(risk=risk, group=groups).groupby("group", observed=True):
        km = KaplanMeierFitter().fit(frame.days, frame.event)
        ci = km.confidence_interval_.loc[:HORIZON].iloc[-1]
        records.append(dict(group=group, n=len(frame), at_risk=(frame.days >= HORIZON).sum(),
                            predicted=frame.risk.mean(), observed=1 - km.predict(HORIZON),
                            lower=1 - ci.iloc[1], upper=1 - ci.iloc[0]))
    return pd.DataFrame(records)


def truncate(x):
    return x.assign(days=x.days.clip(upper=HORIZON),
                    event=x.event.where(x.days <= HORIZON, 0))


def run(out, repeats):
    raw = read("rotterdam")
    train = prepare(raw, "rotterdam")
    test = prepare(read("gbsg"), "gbsg")
    late = prepare(raw, "rotterdam", include_late=True)
    out.mkdir(exist_ok=True, parents=True)
    tables, scores, effects, curves = [], {}, [], {}
    for name, columns in MODELS.items():
        model, report = fit(train, columns)
        effects.append(report.reset_index().assign(model=name))
        train_score, _ = estimate(model, train)
        score, risk = estimate(model, test)
        scores[name] = score
        # All risk cut points are derived in Rotterdam.
        cuts = np.quantile(train_score, [1/3, 2/3])
        groups = np.digitize(score, cuts) + 1
        tables.append(calibration(test, risk, groups).assign(model=name))
        tables.append(calibration(test, risk, 0).assign(model=name))
        curves[name] = groups
    c = [concordance(test, score) for score in scores.values()]
    performance = pd.DataFrame({"comparison": [*scores, "Difference"], "estimate": [*c, c[1]-c[0]]})
    performance[["low", "high"]] = bootstrap(test, scores, repeats)
    alternative, _ = fit(late, FULL)
    alt_score, alt_risk = estimate(alternative, test)
    sensitivity = pd.DataFrame([
        ("Primary", train.event.sum(), c[1], risk.mean()),
        ("Include late deaths", late.event.sum(), concordance(test, alt_score), alt_risk.mean())],
        columns=["definition", "development_events", "validation_c", "mean_risk"])
    short_rows = []
    for name, columns in MODELS.items():
        short, _ = fit(truncate(train), columns)
        short_score, short_risk = estimate(short, test)
        short_rows.append(dict(model=name, c_through_day1095=concordance(truncate(test), short_score),
                               predicted=short_risk.mean()))
    summary = pd.DataFrame([dict(cohort=name, patients=len(d), events=d.event.sum(),
                                 censored=(1-d.event).sum(), median_age=d.age_decade.median()*10+50,
                                 median_nodes=np.median(2**d.log2_nodes), at_risk_day1095=(d.days >= HORIZON).sum())
                            for name, d in [("Rotterdam", train), ("GBSG", test)]])
    cal = pd.concat(tables)
    for name, frame in {"three_year_refit": pd.DataFrame(short_rows), "cohorts": summary, "concordance": performance, "calibration": cal,
                        "coefficients": pd.concat(effects), "sensitivity": sensitivity}.items():
        frame.to_csv(out / (name + ".csv"), index=False, float_format="%.8g")
        print(frame.to_string(index=False))
    from figures import draw
    draw(test, curves["Receptors"], cal, performance, out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results"))
    parser.add_argument("--bootstrap", type=int, default=1000)
    args = parser.parse_args()
    if args.bootstrap < 1:
        parser.error("Use a positive number of bootstrap samples")
    run(args.out, args.bootstrap)
