import importlib.util
from pathlib import Path

import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "watchdog", ROOT / "test_lambda2_msf/code/experiments_watchdog_revised.py"
)
watchdog = importlib.util.module_from_spec(SPEC)
import sys
sys.modules[SPEC.name] = watchdog
SPEC.loader.exec_module(watchdog)


def small_cfg(**overrides):
    cfg = watchdog.ExperimentConfig(
        T=35,
        warmup=6,
        horizon=4,
        runs=1,
        calibration_runs=2,
        n=20,
        avg_degree=4,
        q_margin=5,
        progress_every=0,
        bootstrap_samples=20,
    )
    for key, value in overrides.items():
        setattr(cfg, key, value)
    cfg.validate()
    return cfg


def test_canonical_msf_edge_count_on_connected_graph():
    G = nx.Graph()
    G.add_weighted_edges_from([
        (0, 1, 1.0),
        (1, 2, 1.0),
        (0, 2, 2.0),
        (2, 3, 1.0),
    ])
    F_edges, total = watchdog.compute_canonical_msf(G)
    assert len(F_edges) == G.number_of_nodes() - nx.number_connected_components(G)
    assert total == 3.0


def test_ar1_noise_is_anchored_to_base_cost_not_previous_observation():
    cfg = small_cfg(phi=0.5, sigma=0.0)
    G = nx.Graph()
    G.add_edge(0, 1, base_cost=1.0, weight=99.0, cost=99.0, capacity=1 / 99.0)
    state = {watchdog.edge_key(0, 1): 0.4}
    rng = np.random.default_rng(1)
    watchdog.apply_ar1_noise(
        G,
        rng,
        cfg,
        state,
        {watchdog.edge_key(0, 1)},
    )
    # xi_t = 0.5 * 0.4 = 0.2 and c_t = base + xi_t = 1.2.
    assert np.isclose(G[0][1]["weight"], 1.2)
    assert not np.isclose(G[0][1]["weight"], 99.2)


def test_event_sampling_api_is_independent_of_msf_features():
    cfg = small_cfg()
    rng = np.random.default_rng(2)
    G = watchdog.generate_graph(20, "er", 4, rng)
    plan = watchdog.sample_event_plan(G, "random_edge_failure", cfg, rng)
    assert plan.affected_edges
    assert all(G.has_edge(*e) for e in plan.affected_edges)


def test_d_rho_is_computed_and_not_overwritten():
    cfg = small_cfg()
    rng = np.random.default_rng(3)
    G = watchdog.generate_graph(20, "ba", 4, rng)
    f0 = watchdog.compute_topological_features(G, None, cfg)
    # Change a non-tree edge cost to alter the margin profile without assigning zero.
    off_tree = [watchdog.edge_key(u, v) for u, v in G.edges()
                if watchdog.edge_key(u, v) not in f0["F_edges"]]
    assert off_tree
    u, v = off_tree[0]
    G[u][v]["base_cost"] *= 3.0
    G[u][v]["weight"] = G[u][v]["base_cost"]
    watchdog.update_capacity_from_cost(G, u, v, cfg.eps)
    f1 = watchdog.compute_topological_features(G, f0, cfg)
    assert 0.0 <= f1["d_rho"] <= 1.0
    assert np.isclose(
        f1["delta_rho"],
        cfg.alpha_H_rho * f1["d_H"]
        + cfg.alpha_W_rho * f1["d_W"]
        + cfg.alpha_R_rho * f1["d_rho"],
    )


def test_no_event_far_uses_complete_post_warmup_horizon():
    cfg = small_cfg(T=20, warmup=5)
    scores = np.zeros(cfg.T + 1)
    scores[10] = 1.0
    scores[20] = 1.0
    out = {
        "scores": {m: scores.copy() for m in watchdog.METHODS},
        "t_star": None,
        "scenario": "virtual_drift",
        "topology": "er",
        "seed": 1,
        "certificates": {},
        "physical_edges": set(),
        "impact_truth_at_event": set(),
        "touches_pre_event_msf": False,
        "event_changes_msf": False,
        "components": {
            "near_tie": np.zeros(cfg.T + 1),
            "gamma_min": np.ones(cfg.T + 1),
        },
    }
    metrics = watchdog.evaluate_method(out, "TotalCost", threshold=0.5, cfg=cfg)
    expected = 100.0 * 2 / (cfg.T - cfg.warmup + 1)
    assert np.isclose(metrics["NoEventFAR/100"], expected)


def test_one_shot_false_alarm_prevents_later_true_positive():
    cfg = small_cfg(T=25, warmup=5, horizon=4)
    scores = np.zeros(cfg.T + 1)
    scores[8] = 1.0   # false alarm
    scores[15] = 1.0  # event-time spike that must not be credited
    out = {
        "scores": {m: scores.copy() for m in watchdog.METHODS},
        "t_star": 15,
        "scenario": "random_edge_failure",
        "topology": "er",
        "seed": 1,
        "certificates": {15: {(0, 1)}},
        "physical_edges": {(0, 1)},
        "impact_truth_at_event": {(0, 1)},
        "touches_pre_event_msf": True,
        "event_changes_msf": True,
        "components": {
            "near_tie": np.zeros(cfg.T + 1),
            "gamma_min": np.ones(cfg.T + 1),
        },
    }
    metrics = watchdog.evaluate_method(out, "DeltaTopo_MSF", threshold=0.5, cfg=cfg)
    assert metrics["outcome"] == "false_alarm_before_event"
    assert metrics[f"TPR@{cfg.horizon}"] == 0.0
    assert np.isnan(metrics["PhysicalLocF1"])


def test_physical_and_topological_localization_are_separate():
    physical = {(0, 1)}
    impact = {(0, 1), (1, 2)}
    pred = {(0, 1), (1, 2)}
    p = watchdog.localization_metrics(pred, physical, 1e-9)
    q = watchdog.localization_metrics(pred, impact, 1e-9)
    assert p["f1"] < q["f1"]
    assert np.isclose(q["f1"], 1.0, atol=1e-8)


def test_method_specific_calibration_thresholds():
    cfg = small_cfg(target_far_per_100=10.0)
    seq_a = [np.array([0.0, 0.0, 0.1, 0.2])]
    seq_b = [np.array([0.0, 0.0, 0.8, 0.9])]
    th_a, _ = watchdog.choose_calibration_threshold(seq_a, cfg)
    th_b, _ = watchdog.choose_calibration_threshold(seq_b, cfg)
    assert th_b > th_a


def test_simulation_returns_independent_truth_and_operational_diagnostics():
    cfg = small_cfg(T=30, warmup=5, horizon=4)
    out = watchdog.simulate_one_run(
        n=20,
        topology="er",
        scenario="regional_latency_shift",
        cfg=cfg,
        seed=42,
        t_star=15,
    )
    assert out["physical_edges"]
    assert isinstance(out["impact_truth_at_event"], set)
    assert "consensus_degradation" in out
    assert len(out["scores"]["DeltaTopo_MSF"]) == cfg.T + 1
