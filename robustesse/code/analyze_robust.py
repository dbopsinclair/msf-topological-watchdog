#!/usr/bin/env python3
"""Tables of the robustness campaign. usage: analyze_robust.py <robust.py out dir> <out dir>"""
import sys, warnings; warnings.simplefilter("ignore")
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
R, O = Path(sys.argv[1]), Path(sys.argv[2]); O.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(20261222)
ID = "block family drift run scenario extent multiplier".split(); CO = "block drift scenario extent multiplier".split()
def rd(k): return pd.concat([pd.read_csv(p) for p in sorted(R.glob(f"{k}_*.csv"))], ignore_index=True)
def ci(x): x = np.asarray(x, float); x = x[np.isfinite(x)]; b = x[rng.integers(len(x), size=(2000, len(x)))].mean(1); return x.mean(), *np.quantile(b, [.025, .975])
def holm(p): p = np.asarray(p, float); o = np.argsort(p); a = np.maximum.accumulate(p[o] * np.arange(len(p), 0, -1)).clip(max=1); r = np.empty(len(p)); r[o] = a; return r
def pw(d): d = d[np.isfinite(d)]; return wilcoxon(d).pvalue if (np.abs(d) > 1e-12).any() else 1.
E = rd("events"); E["reference_F1"] = 2 * E.P_in_F / (2 * E.P_in_F + E.P); E["hit_combined"] = E.hit_Lambda2 | E.hit_EdgeCount; E["impact_empty"] = E.leaving + E.entering == 0
g = E.groupby(CO, sort=False); T = g[["n", "m", "P", "P_in_F", "leaving", "entering", "entering_affected", "certificate", "leaving_not_affected", "reference_F1", "impact_empty"]].mean(); T.insert(0, "events", g.size()); T.to_csv(O / "conditions.csv")
g[["hit_MSFscore", "hit_combined", "hit_Lambda2", "hit_EdgeCount", "hit_CAD", "hit_DeltaCon", "hit_DeltaConFixEps", "hit_EdgeDiff"]].mean().to_csv(O / "detection_at_event.csv")
L = rd("loc"); L[["precision", "recall", "F1"]] = L[["precision", "recall", "F1"]]; L.groupby(CO + ["truth", "localizer"], sort=False)[["precision", "recall", "F1", "size"]].mean().to_csv(O / "localization.csv")
P = L[L.truth == "phys"].pivot_table(index=ID, columns="localizer", values="F1", sort=False); rows = []
for a, b in (("MSF", "EdgeDiff_k"), ("MSF", "CAD_k"), ("MSF_leaving", "EdgeDiff_l"), ("MSF_leaving", "CAD_l"), ("MSF", "EdgeDiff"), ("MSF", "CAD")):
    for k, q in P.groupby(CO, sort=False): d = (q[a] - q[b]).values; rows.append((*k, a, b, len(d), q[a].mean(), q[b].mean(), *ci(d), pw(d)))
C = pd.DataFrame(rows, columns=CO + "a b n mean_a mean_b diff lo hi p".split()); C["p_holm"] = C.groupby(["block", "a", "b"]).p.transform(holm); C["favorable"] = (C["diff"] >= .05) & (C.p_holm < .05); C.to_csv(O / "cause_comparisons.csv", index=False)
Q = rd("repair"); V = Q.pivot_table(index=ID, columns="method", values="recovered", sort=False); g = Q.drop_duplicates(ID).copy(); g["loss"] = 1 - g.eff_event / g.eff_restored
M = V.groupby(CO, sort=False).mean(); M["efficiency_loss"] = g.groupby(CO, sort=False).loss.mean(); M["k"] = g.groupby(CO, sort=False).k.mean(); rows = []
for a in ("MSF", "MSF_cheapest"):
    for b in ("CAD", "EdgeDiff", "Changed_cheapest", "Changed_random"):
        for k, q in V.groupby(CO, sort=False): d = (q[a] - q[b]).values; rows.append((*k, a, b, int(np.isfinite(d).sum()), *ci(d), pw(d)))
D = pd.DataFrame(rows, columns=CO + "a b n diff lo hi p".split()); D["p_holm"] = D.groupby(["block", "a", "b"]).p.transform(holm); D.to_csv(O / "repair_comparisons.csv", index=False)
x = D[(D.a == "MSF") & (D.b != "Changed_random")]; M["favorable"] = x.assign(ok=(x["diff"] >= .05) & (x.p_holm < .05)).groupby(CO, sort=False).ok.all(); M.to_csv(O / "repair.csv")
fam = V.reset_index(); fam["MSF-CAD"] = fam.MSF - fam.CAD; fam["MSF-cheapest_first"] = fam.MSF - fam.Changed_cheapest; fam.groupby(["block", "drift", "family", "scenario", "extent", "multiplier"], sort=False)[["MSF", "CAD", "EdgeDiff", "Changed_cheapest", "MSF-CAD", "MSF-cheapest_first"]].mean().to_csv(O / "repair_by_family.csv")
pd.concat([pd.read_csv(p) for p in sorted(R.glob("cal_*.csv"))]).to_csv(O / "calibration.csv", index=False)
if list(R.glob("n1_*.csv")):
    N = rd("n1"); N["combined"] = N.hit_Lambda2 | N.hit_EdgeCount; N["invisible"] = N.impact_size == 0; N["identity_ok"] = np.where(N.in_forest, N.line_leaves & (N.n_leaving == 1), N.impact_size == 0)
    N.groupby(["case", "drift"]).agg(lines=("line", "size"), bridges=("bridge", "sum"), in_forest=("in_forest", "sum"), invisible=("invisible", "mean"), identity_ok=("identity_ok", "mean"), line_in_certificate=("line_in_certificate", "mean"), median_certificate=("certificate_size", "median"), CAD_top1_is_line=("CAD_top1_is_line", "mean"), **{h: (h, "mean") for h in ("hit_MSFscore", "combined", "hit_EdgeCount", "hit_Lambda2", "hit_CAD", "hit_DeltaCon", "hit_EdgeDiff")}).to_csv(O / "n1.csv")
if __name__ == "__main__":
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 500)
    print(T.round(3).to_string()); print(pd.read_csv(O / "detection_at_event.csv").round(2).to_string()); y = C[(C.a.isin(["MSF", "MSF_leaving"])) & C.b.isin(["EdgeDiff_k", "EdgeDiff_l", "CAD_k"])]; print(y.round(3).to_string()); print(M.round(3).to_string()); print("not affected leaving", E.leaving_not_affected.sum(), "of", E.leaving.sum())
