#!/usr/bin/env python3
"""Tables of part B of ../PROTOCOLE.md. usage: analyze_selectivity.py <out dir of selectivity.py> <tables dir>"""
import common as Q
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import binomtest, spearmanr, wilcoxon
from selectivity import SIG

I, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); D = pd.read_csv(I / "selectivity_events.csv.gz"); L = pd.read_csv(I / "selectivity_localization.csv.gz")
D["case"] = np.where(D.family.str.startswith("case"), D.family, "families"); L["case"] = np.where(L.family.str.startswith("case"), L.family, "families")
G = ["case", "drift", "kind", "amplitude", "edges"]; MSF = ["MSFscore", "d_H", "d_W"]; OTHER = ["SumAbs", "EdgeDiff", "TotalCost", "CAD", "DeltaCon", "DeltaConFixEps", "Lambda2"]
p_ = lambda x: wilcoxon(x).pvalue if (np.abs(x) > 1e-15).any() else 1.
sel, vs, desc = [], [], []
for g, x in D.groupby(G, sort=False):
    a, b = (x[x.group == k].set_index(["family", "run"]).sort_index() for k in ("critical", "redundant")); assert a.index.equals(b.index)
    la, lb = a.efficiency_loss, b.efficiency_loss
    desc.append((*g, len(a), a.cost_affected.mean(), b.cost_affected.mean(), ((a.cost_affected - b.cost_affected).abs() / b.cost_affected).median(), la.median(), lb.median(), (la > lb).mean(), a.in_forest.sum() / (len(a) * g[4]), b.in_forest.sum() / (len(b) * g[4]), a.bridges.mean(), b.bridges.mean(), (a.impact_size == 0).mean(), (b.impact_size == 0).mean()))
    J = {}
    for s in SIG:
        h, k = a["hit_" + s].astype(int), b["hit_" + s].astype(int); J[s] = h - k; u, v = int((J[s] > 0).sum()), int((J[s] < 0).sum())
        sel.append((*g, s, h.mean(), k.mean(), J[s].mean(), u, v, binomtest(u, u + v).pvalue if u + v else 1., ((a[s] > b[s]) + .5 * (a[s] == b[s])).mean(), spearmanr(np.r_[a[s], b[s]], np.r_[la, lb]).statistic if len(np.unique(np.r_[a[s], b[s]])) > 1 else np.nan))
    for s in MSF:
        for o in OTHER: z = J[s] - J[o]; vs.append((*g, s, o, z.mean(), p_(z)))
pd.DataFrame(desc, columns=G + "pairs cost_critical cost_redundant median_relative_cost_gap loss_critical loss_redundant share_loss_greater in_forest_critical in_forest_redundant bridges_critical bridges_redundant forest_unchanged_critical forest_unchanged_redundant".split()).round(6).to_csv(O / "selectivity_pairs.csv", index=False)
S = pd.DataFrame(sel, columns=G + "signal detected_critical detected_redundant J only_critical only_redundant p win_probability spearman_loss".split()); m = S.signal.isin(MSF); S.loc[m, "p_holm"] = Q.holm(S.p[m]); S.to_csv(O / "selectivity_detection.csv", index=False)
T = pd.DataFrame(vs, columns=G + "signal other diff_J p".split()); T["p_holm"] = T.groupby("other").p.transform(Q.holm); T["ok"] = (T.diff_J >= .05) & (T.p_holm < .05); T.to_csv(O / "selectivity_vs_others.csv", index=False)
V = S[m].set_index(G + ["signal"]); W = T.pivot(index=G + ["signal"], columns="other", values="ok"); V = V[["detected_critical", "detected_redundant", "J", "p_holm"]].join(W.add_prefix("beats_"))
V["selective"] = (V.J >= .05) & (V.p_holm < .05); V["more_selective_than_all"] = V.selective & W.reindex(V.index).all(axis=1); V["favorable"] = V.more_selective_than_all & (V.detected_critical >= .5); V.reset_index().to_csv(O / "selectivity_rule.csv", index=False)
L.groupby(G + ["group", "localizer"], sort=False)[["precision", "recall", "F1", "size"]].mean().round(4).reset_index().to_csv(O / "selectivity_localization.csv", index=False)
if __name__ == "__main__":
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50); print(pd.read_csv(O / "selectivity_pairs.csv").round(3).to_string()); print(V.groupby("signal")[["selective", "more_selective_than_all", "favorable"]].sum()); print(V[V.selective].round(3).to_string())
