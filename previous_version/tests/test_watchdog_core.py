import importlib.util
from pathlib import Path

import numpy as np
import networkx as nx

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("watchdog", ROOT / "experiments_watchdog_q1.py")
watchdog = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(watchdog)


def test_canonical_msf_edge_count_on_connected_graph():
    G = nx.Graph()
    G.add_weighted_edges_from([
        (0, 1, 1.0),
        (1, 2, 1.0),
        (0, 2, 2.0),
        (2, 3, 1.0),
    ])
    F_edges, W = watchdog.compute_canonical_msf(G)
    assert len(F_edges) == G.number_of_nodes() - nx.number_connected_components(G)
    assert W <= 3.1


def test_margin_profile_has_expected_length_and_bounds():
    rng = np.random.default_rng(123)
    G = watchdog.generate_graph(n=25, topology="er", avg_degree=4, rng=rng)
    F_edges, _ = watchdog.compute_canonical_msf(G)
    profile = watchdog.margin_profile(G, F_edges, q=7, rho_max=2.0)
    assert len(profile) == 7
    assert np.all(profile >= 0.0)
    assert np.all(profile <= 2.0)


def test_delta_topo_features_are_bounded():
    cfg = watchdog.ExperimentConfig(T=30, warmup=5, K=5, avg_degree=4)
    rng = np.random.default_rng(321)
    G = watchdog.generate_graph(n=20, topology="ba", avg_degree=4, rng=rng)
    f0 = watchdog.compute_topological_features(G, None, cfg)
    watchdog.apply_ar1_noise(G, rng, cfg, noise_state={})
    f1 = watchdog.compute_topological_features(G, f0, cfg)
    for key in ["d_H", "d_W", "d_rho", "delta_msf", "delta_rho"]:
        assert 0.0 <= f1[key] <= 1.0


def test_evaluate_scores_detects_simple_spike():
    cfg = watchdog.ExperimentConfig(T=60, warmup=10, K=10, horizon=5)
    scores = np.zeros(cfg.T + 1)
    t_star = 30
    scores[t_star] = 1.0
    metrics = watchdog.evaluate_scores(scores, t_star, cfg)
    assert metrics["TPR@5"] == 1.0
    assert metrics["ADD"] == 0.0


def test_simulate_one_run_smoke():
    cfg = watchdog.ExperimentConfig(T=50, warmup=10, K=10, avg_degree=4)
    out = watchdog.simulate_one_run(
        n=25,
        topology="er",
        scenario="msf_critical_deletion",
        cfg=cfg,
        seed=42,
        correlated_noise=True,
        t_star=25,
    )
    assert "scores" in out
    assert "DeltaTopo_MSF" in out["scores"]
    assert len(out["scores"]["DeltaTopo_MSF"]) == cfg.T + 1
    assert isinstance(out["affected_edges"], list)
