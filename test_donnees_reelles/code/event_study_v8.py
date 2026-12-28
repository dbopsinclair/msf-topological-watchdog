#!/usr/bin/env python3
"""Event study without any graph: do speeds fall around reported accidents? usage: event_study_v8.py <data dir> <v8 dir> <out.csv> YYYY-MM ..."""
import sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
from real_test_v8 import WEEK, load_incidents, load_meta, load_month
warnings.simplefilter("ignore")
D, V, O = map(Path, sys.argv[1:4]); nodes = np.load(D / "node_order.npy"); m = load_meta(D / "sensor_meta_feature.csv", None, nodes)
pm = m["Abs PM"].values; road = {k: g.index.values for k, g in m.groupby(["num", "dir"])}
off = np.array([-24, -12, -6, -3, -1, 0, 1, 2, 3, 4, 6, 9, 12, 18, 24, 36]); sign = {"N": 1, "E": 1, "S": -1, "W": -1}; out = []; inc = {}
for ym in sys.argv[4:]:
    y, mo = map(int, ym.split("-")); inc.setdefault(y, load_incidents(D / f"incidents_y{y}.csv", y))
    Z = load_month(V, y, mo, m.station_id); T = len(Z); i = inc[y]; i = i[(i.month == mo) & i.is_acc & (i.duration >= 30)]
    for num, dr, p, s in zip(i.num, i.dir, i["Abs PM"], i.slot):
        k = road.get((num, dr))
        if k is None or s < 24 or s + 37 > T: continue
        k = k[np.abs(pm[k] - p) <= 2]; w = [s + WEEK * q for q in (-3, -2, -1, 1, 2, 3) if 24 <= s + WEEK * q < T - 37]
        if not len(k): continue
        e = Z[s + off][:, k] - np.nanmean([Z[v + off][:, k] for v in w], 0); up = (p - pm[k]) * sign[dr]
        for j in range(len(k)): out.append((y, "upstream 0.5-2 mi" if up[j] > .5 else "downstream 0.5-2 mi" if up[j] < -.5 else "within 0.5 mi", *e[:, j]))
d = pd.DataFrame(out, columns=["year", "where", *(f"{5 * k} min" for k in off)]); t = d.groupby(["year", "where"]).mean().round(3); t.insert(0, "pairs", d.groupby(["year", "where"]).size())
t.to_csv(O); print(t.to_string())
