"""Simulate streams of the campaigns again and compare them with the stored outputs; read the main numbers of the article in the tables."""
import subprocess, sys, tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "test_lambda2_msf/code"))
import two_stage as T  # noqa: E402

CFG = T.load_cfg(ROOT / "test_lambda2_msf/code/cfg.json")


@pytest.mark.parametrize("scenario, topology", [("random_edge_failure", "er"), ("regional_latency_shift", "rgg")])
def test_confirmatory_stream_is_reproduced(scenario, topology):
    seed = 50_000_000 + 100_000 * T.SCEN.index(scenario) + 10_000 * T.TOPOS.index(topology)
    with tarfile.open(ROOT / "raw/confirmatory_campaign.tar.gz") as t:
        stored = np.load(t.extractfile(f"./bench_{scenario}_{topology}_0.npz")); S, ts, stored_seed, truth = (stored[k] for k in ("S", "ts", "seed", "truth"))
    assert int(stored_seed) == seed
    _, _, _, _, t_star, new, _, sizes, _ = T.run((scenario, topology, seed, CFG, None, 0))
    assert t_star == int(ts) and sizes == tuple(truth)
    np.testing.assert_allclose(new, S, rtol=1e-6, atol=1e-9)


def test_main_numbers_of_the_article():
    d = pd.read_csv(ROOT / "temoin_somme_couts/tables/roc_terms.csv")
    d = d[(d.campaign == "confirmatory") & (d.far == .1)].set_index("method").TPR
    assert [round(d[m], 3) for m in ("d_W", "CAD", "TotalCost", "MSFscore")] == [.794, .965, .998, .595]
    r = pd.read_csv(ROOT / "test_critere_externe/tables/repair_summary.csv")
    r = r[r.k == 20].set_index("method").R_eff
    assert [round(r[m], 3) for m in ("MSF", "CAD", "Changed_cheapest")] == [.298, .260, .354]


def test_example_of_figure_1(tmp_path):
    subprocess.run([sys.executable, ROOT / "figures/make_example.py", tmp_path], check=True)  # the script checks its forests and costs
    assert (tmp_path / "example.pdf").stat().st_size > 0
