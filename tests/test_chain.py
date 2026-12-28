"""The programs of chaine_complete/ use the streams, localizers and repair task of the earlier campaigns: check it on stored outputs."""
import json, os, shutil, subprocess, sys, tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = """
import sys, json, pickle, numpy as np, chain as C, two_stage as T
cfg = T.load_cfg("cfg.json"); C.FAR = (.1,); loc = {f: C.localizer_thresholds(x) for f, x in json.load(open(sys.argv[1]))["far"].items()}
never = {"0.1": {f: {d: np.inf for d in C.Q.SIG} for f in T.TOPOS}}          # no alarm: only the event step is examined
scen, topo, seed = sys.argv[2], sys.argv[3], int(sys.argv[4])
pickle.dump(C.run((scen, topo, 0, seed, cfg, never, loc, loc)), open("out.pkl", "wb"))
"""


def simulate(tmp_path, scenario, topology, seed):
    for d in ("test_lambda2_msf", "chaine_complete"):
        for p in (ROOT / d / "code").iterdir():
            if p.suffix in (".py", ".json"): shutil.copy(p, tmp_path)
    (tmp_path / "one.py").write_text(SCRIPT)
    subprocess.run([sys.executable, "one.py", ROOT / "test_lambda2_msf/tables/thresholds.json", scenario, topology, str(seed)], cwd=tmp_path, check=True)
    return pd.read_pickle(tmp_path / "out.pkl")


def test_chain_reproduces_a_confirmatory_stream(tmp_path):
    key, S, _, loc, _ = simulate(tmp_path, "relay_failure", "ws", 50_000_000 + 100_000 * 6 + 10_000 * 2)
    names = ["d_H", "d_W", "MSFscore", "TotalCost", "SumAbs", "Lambda2", "EdgeCount", "CAD", "DeltaCon", "DeltaConFixEps", "EdgeDiff"]
    stored_names = ["MSFscore", "Lambda2", "EdgeCount", "CAD", "DeltaCon", "DeltaConFixEps", "EdgeDiff"]
    with tarfile.open(ROOT / "raw/confirmatory_campaign.tar.gz") as t:
        z = np.load(t.extractfile("./bench_relay_failure_ws_0.npz")); assert int(z["ts"]) == key[3]
        np.testing.assert_allclose(S[:, [names.index(n) for n in stored_names]], z["S"][:, :7], rtol=1e-6, atol=1e-9)
        old = pd.read_pickle(t.extractfile("./loc_relay_failure_ws_0.pkl"))
    old = old[(old.t == old.t_star) & (old["mode"] == "far") & (old.truth == "phys")].set_index("localizer").F1
    new = {x[6]: x[9] for x in loc if x[4] == 1 and x[5] == "cause"}
    for m in ("MSF", "CAD", "EdgeDiff", "DeltaConAttr"): assert new[m] == pytest.approx(old[m])


def test_chain_reproduces_the_repair_task(tmp_path):
    seed = 60_000_000 + 100_000 * 1 + 10_000 * 2
    rep = simulate(tmp_path, "spatial_obstacle", "ws", seed)[4]
    old = pd.read_csv(ROOT / "test_critere_externe/tables/repair_runs.csv"); old = old[old.seed == seed].set_index(["method", "k"]).R_eff
    new = {(x[5], x[6]): x[11] for x in rep if x[4] == 1}
    assert len(new) == 28
    for q, v in new.items(): assert v == pytest.approx(old[q], abs=1e-9)
