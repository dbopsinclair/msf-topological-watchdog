#!/usr/bin/env python3
"""Tables of part A of ../PROTOCOLE.md. usage: analyze_chain.py <out dir of chain.py> <tables dir>"""
import common as Q
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
import chain as C

I, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(20261228); KEY = ["scenario", "topology", "run"]
z = np.load(I / "chain_signals.npz"); thr = json.load(open(I / "thresholds_detection.json")); ts, S, Z = z["t_star"], z["S"], z["sizes"]; M = pd.DataFrame({k: z[k] for k in KEY}); n = len(M); idx = {k: i for i, k in enumerate(M.itertuples(index=False, name=None))}
ABRUPT = (M.scenario != "progressive_regional_latency").values; FOUR = M.scenario.isin(C.REPAIR[:4]).values; PROG = ~ABRUPT
SUB = {"all": np.ones(n, bool), "abrupt": ABRUPT, "repair4": FOUR, **{s: (M.scenario == s).values for s in M.scenario.unique()}, **{f: (M.topology == f).values & ABRUPT for f in M.topology.unique()}}
def ci(x): b = x[rng.integers(len(x), size=(2000, len(x)))].mean(1); return x.mean(), *np.quantile(b, (.025, .975))

# alarms: number of false alarms from step 60 to t*-1, first alarm in [t*, t*+10] (99: missed)
FA, DE, PRE = {}, {}, ts - 60
for far, th in thr.items():
    X = np.stack([C.exceed(S[i], th[f]) for i, f in enumerate(M.topology)]); t = np.arange(X.shape[1])[None, :]
    pre = X & ((t >= 60) & (t < ts[:, None]))[:, :, None]; post = np.stack([X[i, ts[i]:ts[i] + 11] for i in range(n)])
    for j, d in enumerate(C.DET): FA[far, d] = pre[:, :, j]; DE[far, d] = np.where(post[:, :, j].any(1), post[:, :, j].argmax(1), 99)
rows = []
for (far, d), de in DE.items():
    fa = FA[far, d].sum(1)
    for sub in ("all", "abrupt", "progressive_regional_latency"):
        w = SUB[sub]; h = de[w] <= 10; rows.append((far, d, sub, w.sum(), 100 * fa[w].sum() / PRE[w].sum(), fa[w].mean(), (fa[w] > 0).mean(), *ci(h.astype(float)), (h & (fa[w] == 0)).mean(), (de[w] == 0).mean(), de[w][h].mean() if h.any() else np.nan, np.where(h, de[w], 11).mean()))
pd.DataFrame(rows, columns="far_target detector streams n far_realized false_alarms_per_stream share_with_false_alarm detected lo hi detected_if_monitoring_stops at_event_step mean_delay_detected mean_delay_miss11".split()).to_csv(O / "chain_detection.csv", index=False)

# values at each examined delay: V[quantity, lag, method] = array (stream, delay)
V = {}
def fill(d, name, val):
    i = np.array([idx[k] for k in zip(d.scenario, d.topology, d.run)])
    for g, r in d.assign(_i=i).groupby(name, sort=False): a = np.full((n, 11), np.nan); a[r._i, r.delay] = r[val]; V[(val, *g)] = a
L = pd.read_csv(I / "chain_localization.csv.gz"); R = pd.read_csv(I / "chain_repair.csv.gz")
for tr, g in L.groupby("truth"): fill(g.rename(columns={"F1": "F1_" + tr}), ["lag", "localizer"], "F1_" + tr)
fill(R.assign(name=R.method), ["lag", "name", "k"], "recovered"); fill(R.assign(name=R.method), ["lag", "name", "k"], "n_useful")
def chain(q, far, det):
    """Value of the chain for each stream: 0 for a missed event, otherwise the value at the step of the alarm."""
    a, de = V[q], DE[far, det]; h = de <= 10; x = np.zeros(n); x[h] = a[h, de[h]]; return x, h
rows = []
for q, a in V.items():
    if q[0] == "n_useful": continue
    kind = "repair" if q[0] == "recovered" else q[0][3:]; k = q[3] if kind == "repair" else 0
    for far in thr:
        for d in C.DET:
            x, h = chain(q, far, d); stop = np.where(FA[far, d].any(1), 0, x)
            for sub, w in SUB.items():
                if kind == "repair": w = w & (FOUR | (PROG if sub == "progressive_regional_latency" else False))
                w = w & ~np.isnan(a[:, 0]) if kind == "impact" else w                                    # impact undefined when the forest does not move
                if not w.any() or np.isnan(x[w]).any() and kind != "impact": continue
                y = np.nan_to_num(x[w]); o = a[w, 0]; hw = h[w]; rows.append((far, kind, q[1], d, q[2], k, sub, w.sum(), *(ci(y) if far == "0.1" and sub in ("abrupt", "repair4", "progressive_regional_latency") else (y.mean(), np.nan, np.nan)), y[hw].mean() if hw.any() else np.nan, stop[w].mean() if kind != "impact" else np.nan, o.mean(), o[~hw].sum() / len(o), (o - y)[hw].sum() / len(o)))
E = pd.DataFrame(rows, columns="far_target task lag detector localizer k streams n end_to_end lo hi if_detected if_monitoring_stops known_time lost_missed lost_late".split()); E.round(5).to_csv(O / "chain_end_to_end.csv.gz", index=False)

# predefined chains
CH = {"cause": {"MSF_original": ("MSFscore", "MSF"), "MSF_strengthened": ("d_W|EdgeCount", "MSF_leaving"), "CAD": ("CAD", "CAD"), "PerEdge": ("EdgeDiff", "EdgeDiff"), "SumAbs+direct": ("SumAbs", "EdgeDiff"), "DeltaCon": ("DeltaConFixEps", "DeltaConAttr")},
      "repair": {"MSF_original": ("MSFscore", "MSF"), "MSF_strengthened": ("d_W|EdgeCount", "MSF"), "CAD": ("CAD", "CAD"), "PerEdge": ("EdgeDiff", "EdgeDiff"), "SumAbs+direct": ("SumAbs", "Changed_cheapest"), "DeltaCon": ("DeltaConFixEps", "DeltaConAttr"), "SumAbs+betweenness": ("SumAbs", "Changed_betweenness"), "SumAbs+random": ("SumAbs", "Changed_random")}}
def value(task, name, far="0.1", lag=1, k=20):
    d, l = CH[task][name]; q = ("F1_cause", lag, l) if task == "cause" else ("recovered", lag, l, k); return chain(q, far, d)[0], V[q][:, 0], q, d
pv = lambda x: wilcoxon(x).pvalue if (np.abs(x) > 1e-15).any() else 1.
T = []
for task, w in (("cause", ABRUPT), ("repair", FOUR)):
    for a in ("MSF_original", "MSF_strengthened"):
        for b in ("CAD", "PerEdge", "SumAbs+direct"): x = (value(task, a)[0] - value(task, b)[0])[w]; T.append((task, a, b, len(x), value(task, a)[0][w].mean(), value(task, b)[0][w].mean(), *ci(x), pv(x)))
T = pd.DataFrame(T, columns="task a b n mean_a mean_b diff lo hi p".split()); T["p_holm"] = Q.holm(T.p); T["favorable"] = (T["diff"] >= .05) & (T.p_holm < .05); T.to_csv(O / "chain_tests.csv", index=False)
G = []
for task, w in (("cause", ABRUPT), ("repair", FOUR)):
    for a in CH[task]: y, o, _, _ = value(task, a); x = (y - o)[w]; G.append((task, a, o[w].mean(), y[w].mean(), *ci(x), pv(x)))
G = pd.DataFrame(G, columns="task chain known_time end_to_end diff lo hi p".split()); G["p_holm"] = Q.holm(G.p); G["material"] = (G["diff"] <= -.05) & (G.p_holm < .05); G.to_csv(O / "chain_known_time_vs_alarm.csv", index=False)

# sensitivity of the predefined chains; interventions spent on false alarms (k = 20)
Y = []
for task, w0 in (("cause", ABRUPT), ("repair", FOUR)):
    for a, (d, l) in CH[task].items():
        for far in thr:
            for lag in (1, 11):
                for sub, w in (("abrupt", w0), ("progressive", PROG)): x = value(task, a, far, lag)[0]; Y.append((task, a, far, lag, sub, x[w].mean(), np.where(FA[far, d].any(1), 0, x)[w].mean()))
pd.DataFrame(Y, columns="task chain far_target lag streams end_to_end if_monitoring_stops".split()).round(5).to_csv(O / "chain_sensitivity.csv", index=False)
size = {"MSF": Z[:, :, 1], "CAD": np.full(Z.shape[:2], 99), "EdgeDiff": np.full(Z.shape[:2], 99), **{m: Z[:, :, 2] for m in ("Changed_cheapest", "Changed_betweenness", "Changed_random", "DeltaConAttr")}}; Y = []
ranked = R[(R.lag == 1) & (R.k == 20)]; nr = {m: np.full((n, 11), 0) for m in size}
for m, g in ranked.groupby("method"): nr[m][[idx[k] for k in zip(g.scenario, g.topology, g.run)], g.delay] = np.minimum(20, g.n_ranked)
for a, (d, l) in CH["repair"].items():
    fa = FA["0.1", d]; wasted = (fa * np.minimum(20, size[l])).sum(1)[FOUR]; de = DE["0.1", d][FOUR]; h = de <= 10; i = np.flatnonzero(FOUR); used = np.where(h, nr[l][i, np.where(h, de, 0)], 0); useful = np.where(h, np.nan_to_num(V["n_useful", 1, l, 20][i, np.where(h, de, 0)]), 0)
    Y.append((a, d, l, fa[FOUR].sum(1).mean(), h.mean(), wasted.mean(), used.mean(), useful.mean(), useful.sum() / (wasted.sum() + used.sum())))
pd.DataFrame(Y, columns="chain detector ranking false_alarms_per_stream detected repairs_on_false_alarms repairs_on_event useful_repairs share_useful".split()).round(5).to_csv(O / "chain_interventions.csv", index=False)
if __name__ == "__main__":
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
    for t in ("chain_detection", "chain_tests", "chain_known_time_vs_alarm", "chain_interventions"): x = pd.read_csv(O / f"{t}.csv"); print(t); print((x[(x.far_target == .1)] if "far_target" in x else x).round(4).to_string())
