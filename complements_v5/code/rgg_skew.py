#!/usr/bin/env python3
"""Repair task, random geometric graphs, k = 20: certificate minus changed edges sorted by cost. usage: rgg_skew.py <repair_runs.csv> <out.csv>"""
import sys
import pandas as pd
from scipy.stats import binomtest, skew, wilcoxon
d = pd.read_csv(sys.argv[1]); d = d[d.k == 20]
p = d.pivot_table(index=["topology", "scenario", "run"], columns="method", values="R_eff"); x = (p["MSF"] - p["Changed_cheapest"]).loc["rgg"]
row = lambda s, g: (s, len(g), g.mean(), g.median(), (g > 0).sum(), (g < 0).sum(), skew(g), wilcoxon(g).pvalue, binomtest(int((g > 0).sum()), int((g != 0).sum())).pvalue)
rows = [row("all", x)] + [row(s, g) for s, g in x.groupby(level=0)]
pd.DataFrame(rows, columns="regime n mean_diff median_diff better worse skewness p_wilcoxon p_sign".split()).to_csv(sys.argv[2], index=False)
