"""Reconcile two historical breast cancer cohorts before modelling."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

REV = "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae"
URL = f"https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/{REV}/csv/survival/"
HASH = {
    "gbsg": "9fa0fef0575d04d3273869be28405307f1b02993751498e8a0c844541cccd5d9",
    "rotterdam": "62703670d3be5d49c5476fb7131b020bdca9f1c25bb4522fd6abe8f9dab61f1b",
}
BASE = ["age_decade", "age_squared", "log2_nodes", "size_mid", "size_large"]
FULL = BASE + ["log2_er", "log2_pgr"]


def read(name, directory=Path("data")):
    directory.mkdir(exist_ok=True, parents=True)
    path = directory / (name + ".csv")
    if path.exists():
        raw = path.read_bytes()
    else:
        with urlopen(URL + path.name, timeout=60) as response:
            raw = response.read()
    if sha256(raw).hexdigest() != HASH[name]:
        raise ValueError(f"Unexpected input checksum for {name}")
    if not path.exists():
        path.write_bytes(raw)
    frame = pd.read_csv(path)
    if frame.pid.duplicated().any() or frame.isna().any().any():
        raise ValueError("Duplicate patient or missing field")
    return frame


def endpoint(x, include_late=False):
    # After relapse follow-up ends, recurrence status at a later death is unknown.
    late = (x.recur == 0) & (x.death == 1) & (x.rtime < x.dtime)
    use_relapse = (x.recur == 1) | (late & (not include_late))
    return x.rtime.where(use_relapse, x.dtime), x.recur.where(use_relapse, x.death)


def prepare(x, source, include_late=False):
    if source == "rotterdam":
        x = x.loc[x.nodes > 0].copy()
        time, event = endpoint(x, include_late)
        size = x["size"]
    elif source == "gbsg":
        time, event = x.rfstime, x.status
        size = pd.cut(x["size"], [0, 20, 50, np.inf], labels=["<=20", "20-50", ">50"])
    else:
        raise ValueError("Unknown cohort")
    if not size.isin(["<=20", "20-50", ">50"]).all() or (x.nodes < 1).any():
        raise ValueError("Invalid size or node count")
    if not event.isin([0, 1]).all() or (time <= 0).any() or (x[["er", "pgr"]] < 0).any().any():
        raise ValueError("Invalid event, follow-up or receptor measurement")
    age = (x.age - 50) / 10
    data = pd.DataFrame(dict(age_decade=age, age_squared=age**2,
                             log2_nodes=np.log2(x.nodes), size_mid=(size == "20-50").astype(int),
                             size_large=(size == ">50").astype(int), log2_er=np.log2(x.er + 1),
                             log2_pgr=np.log2(x.pgr + 1), days=time, event=event))
    if not np.isfinite(data.values).all():
        raise ValueError("Non-finite value after harmonisation")
    return data.reset_index(drop=True)
