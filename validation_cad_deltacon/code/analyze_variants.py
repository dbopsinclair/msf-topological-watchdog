#!/usr/bin/env python3
"""Tables of the variants. usage: analyze_variants.py <variants dir> <confirmatory dir> <repair csv> <out dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest, wilcoxon
import two_stage as T, experiments_watchdog_revised as W
from analyze_defs import WU, H, ci
from variants import COL
R, C, Q, O = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4]); O.mkdir(parents=True, exist_ok=True); cfg = T.load_cfg(Path(__file__).with_name("cfg.json"))
OLD = ["CAD", "DeltaCon", "DeltaConFixEps"]; N = ["CAD (stored)", "DeltaCon (stored)", "DeltaCon fixed eps (stored)"] + COL[:4]
F = {tp: [] for tp in T.TOPOS}; win = {}; gap = 0; split = {}
for p in sorted(R.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p); ts = int(z["ts"]); o = np.load(C / p.name); assert int(o["ts"]) == ts and int(o["seed"]) == int(z["seed"])
    a = np.c_[o["S"][:, [T.DET.index(x) for x in OLD]], z["S"][:, :4]]; end = min(ts + H, len(a) - 1) if ts > 0 else len(a) - 1
    ok = ~np.isnan(a[: end + 1]).any(1); gap = max(gap, np.abs(a[: end + 1][ok, 0] / a[: end + 1][ok, 3] - 1).max())
    free = a[WU:ts] if ts > 0 else a[WU:]; F[tp].append(free[~np.isnan(free).any(1)])
    if ts > 0: win[s, tp, int(r)] = np.nanmax(a[ts: ts + H + 1], 0); split[s, tp, int(r)] = int(z["nc"])
F = {k: np.concatenate(v) for k, v in F.items()}; key = list(win); fam = np.array([k[1] for k in key]); sc = np.array([k[0] for k in key]); M = np.array([win[k] for k in key]); nc = np.array([split[k] for k in key])
print("streams", len(key), "max relative gap recomputed/stored CAD", gap, "| events that disconnect the graph:", (nc > 1).sum(), pd.Series(nc > 1).groupby(sc).mean().to_dict())
rows, tst, scn = [], [], []
for far in (.02, .1, .5):
    h = {}
    for j, n in enumerate(N):
        t = {tp: np.quantile(F[tp][:, j], 1 - far / 100, method="higher") for tp in T.TOPOS}; h[n] = M[:, j] > np.array([t[f] for f in fam]); m, lo, hi, k = ci(h[n]); rows.append((far, np.mean([(F[tp][:, j] > t[tp]).mean() * 100 for tp in T.TOPOS]), n, m, lo, hi, k, h[n][nc > 1].mean(), h[n][nc == 1].mean()))
        scn += [(far, n, s, h[n][sc == s].mean()) for s in T.SCEN if s != "virtual_drift"]
    for a, b in (("CAD (stored)", "CADwalk"), ("CAD (stored)", "CADres"), ("DeltaCon (stored)", "DCbound"), ("DeltaCon fixed eps (stored)", "DCbound"), ("CAD (stored)", "DCbound")):
        x, y = int((h[a] & ~h[b]).sum()), int((h[b] & ~h[a]).sum()); tst.append((far, a, b, h[b].mean() - h[a].mean(), x, y, binomtest(x, x + y).pvalue if x + y else 1.))
D = pd.DataFrame(rows, columns="far_target far_realized method TPR lo hi n TPR_disconnected TPR_connected".split()); D.to_csv(O / "detection_variants.csv", index=False)
pd.DataFrame(tst, columns="far a b b_minus_a only_a only_b p".split()).to_csv(O / "detection_variants_mcnemar.csv", index=False)
pd.DataFrame(scn, columns="far method scenario TPR".split()).pivot_table(index=["far", "method"], columns="scenario", values="TPR").to_csv(O / "detection_variants_by_scenario.csv")
print(D.round(4).to_string()); print(pd.read_csv(O / "detection_variants_mcnemar.csv").round(4).to_string())
# thresholds of the localizers: same rule as the article (calibration streams, target 0.5 per 100 steps)
th = {tp: [W.choose_calibration_threshold([np.load(p)["S"][WU:, j] for p in sorted(R.glob(f"cal_virtual_drift_{tp}_*.npz"))], cfg)[0] for j in range(5)] for tp in T.TOPOS}; old = json.load(open(C / "thresholds.json"))["far"]
print("CAD thresholds recomputed/stored", {tp: th[tp][0] / old[tp]["CAD"] for tp in th}); L = []
for p in sorted(R.glob("bench_*.npz")):
    s, tp, r = p.stem[6:].rsplit("_", 2); z = np.load(p)
    if int(z["ts"]) < 0 or s == "progressive_regional_latency": continue
    ch = z["dc"] > old[tp]["EdgeDiff"]; y = z["phys"]; e = z["e"]
    P = {"CAD": T.cad_set(e[0], th[tp][0]), "CADwalk": T.cad_set(e[1], th[tp][1]), "CADres": T.cad_set(e[2], th[tp][2]), "DCbound": ch & (z["w"] > th[tp][4]), "DCbound_refsize": T.topk(np.where(z["dc"] > 0, z["ds"], 0), y.sum())}
    if y.any(): L += [(s, tp, int(r), int(z["nc"]), n, *T.prf(q, y), int(q.sum()), int(y.sum())) for n, q in P.items()]
L = pd.DataFrame(L, columns="scenario topology run components localizer P R F1 size truth".split()); L.to_csv(O / "localization_variants_runs.csv", index=False)
G = L.groupby("localizer").agg(n=("F1", "size"), P=("P", "mean"), R=("R", "mean"), F1=("F1", "mean")); G[["lo", "hi"]] = [ci(L[L.localizer == n].F1)[1:3] for n in G.index]; G.to_csv(O / "localization_variants.csv"); print(G.round(4).to_string())
q = pd.read_csv(Q); g = q.groupby("method").R_eff.agg(["mean", "size"]); g[["lo", "hi"]] = [ci(q[q.method == n].R_eff)[1:3] for n in g.index]; g.to_csv(O / "repair_variants.csv"); print(g.round(4).to_string())
w = q.pivot_table(index=["scenario", "topology", "run"], columns="method", values="R_eff"); print({n: (round((w.CAD - w[n]).mean(), 4), wilcoxon(w.CAD, w[n]).pvalue) for n in w if n != "CAD"}); print("share disconnected in repair streams", (q[q.method == "CAD"].components > 1).mean())
