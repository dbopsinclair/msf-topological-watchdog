#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Q1-ready experimental benchmark for the MSF-visible topological watchdog.

This script extends the original prototype with:
  1. Explicit AR(1) virtual drift;
  2. MSF-visible, near-critical, progressive, and MSF-invisible stress scenarios;
  3. Component ablations d_H, d_W, d_rho;
  4. Additional scalar and spectral baselines;
  5. Edge-level certificate localization metrics;
  6. Mean ± 95% confidence intervals;
  7. Reproducibility exports: JSON config, raw CSV results, LaTeX tables.

Important methodological note:
  The strict MSF mode alpha_rho = 0 is the validated core. The redundancy-aware
  score alpha_rho > 0 is exploratory and should be interpreted as a stress-test
  extension unless independently calibrated.
"""

import os
import time
import math
import json
import argparse
import warnings
from dataclasses import dataclass, asdict
from typing import Dict, List, Tuple, Optional, Set, Any

import numpy as np
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt

try:
    from scipy.sparse.linalg import eigsh
except Exception:
    eigsh = None

try:
    from sklearn.metrics import roc_auc_score, average_precision_score
except Exception:
    roc_auc_score = None
    average_precision_score = None


# =========================================================
# Configuration
# =========================================================

@dataclass
class ExperimentConfig:
    # Stream and calibration
    T: int = 600
    warmup: int = 60
    K: int = 50
    kappa: float = 4.0
    horizon: int = 10

    # Noise and graph parameters
    sigma: float = 0.02
    phi: float = 0.6
    avg_degree: int = 8
    affected_noise_fraction: float = 0.10

    # Replacement-margin parameters
    q_margin: int = 20
    rho_max: float = 2.0
    eps: float = 1e-9

    # Score coefficients: strict MSF mode
    alpha_H_msf: float = 0.7
    alpha_W_msf: float = 0.3

    # Score coefficients: redundancy-aware exploratory mode
    alpha_H_rho: float = 0.6
    alpha_W_rho: float = 0.2
    alpha_R_rho: float = 0.2

    # Event parameters
    critical_delete_frac: float = 0.10
    weight_degradation_beta: float = 1.5
    nearcritical_k: int = 5
    centrality_k: int = 5

    # Difficult scenarios
    progressive_duration: int = 20
    progressive_beta_final: float = 1.8
    invisible_edge_frac: float = 0.10

    # Reporting
    ci_level: float = 0.95


# =========================================================
# Basic utilities
# =========================================================

def edge_key(u, v) -> Tuple:
    """Canonical undirected edge key."""
    return (u, v) if str(u) <= str(v) else (v, u)


def ensure_dir(path: str):
    os.makedirs(path, exist_ok=True)


def graph_total_weight(G: nx.Graph) -> float:
    return float(sum(float(data.get("weight", 1.0)) for _, _, data in G.edges(data=True)))


def graph_mean_weight(G: nx.Graph) -> float:
    return graph_total_weight(G) / max(G.number_of_edges(), 1)


def save_experiment_config(cfg: ExperimentConfig, args: argparse.Namespace, outdir: str):
    payload = {
        "config": asdict(cfg),
        "command_line": vars(args),
        "topologies": args.topologies.split(","),
        "methods": [
            "ScalarWeight",
            "MeanWeight",
            "EdgeCount",
            "MSFWeight",
            "SpectralLambda2",
            "LaplacianFrobenius",
            "d_H",
            "d_W",
            "d_rho",
            "DeltaTopo_MSF",
            "DeltaTopo_Rho",
        ],
        "scenarios": [
            "msf_critical_deletion",
            "msf_weight_degradation",
            "progressive_msf_weight_degradation",
            "nearcritical_loss",
            "msf_invisible_redundant_change",
            "virtual_drift",
        ],
    }

    with open(os.path.join(outdir, "experiment_config.json"), "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    rows = [{"Parameter": k, "Value": v} for k, v in asdict(cfg).items()]
    pd.DataFrame(rows).to_csv(
        os.path.join(outdir, "tables", "experimental_configuration.csv"),
        index=False
    )

    # LaTeX configuration table that can be included in the paper.
    with open(os.path.join(outdir, "tables", "experimental_configuration.tex"), "w", encoding="utf-8") as f:
        f.write("\\begin{table*}[!t]\n")
        f.write("\\centering\n")
        f.write("\\caption{Default experimental configuration used in the reproducible benchmark.}\n")
        f.write("\\label{tab:experimental_config_q1}\n")
        f.write("\\small\n")
        f.write("\\renewcommand{\\arraystretch}{1.12}\n")
        f.write("\\begin{tabular}{lll}\n")
        f.write("\\toprule\n")
        f.write("\\textbf{Parameter} & \\textbf{Value} & \\textbf{Role} \\\\\n")
        f.write("\\midrule\n")
        role = {
            "T": "Number of snapshots",
            "warmup": "Initial calibration period",
            "K": "Sliding threshold window",
            "kappa": "Median--MAD threshold sensitivity",
            "horizon": "Detection horizon for TPR@h",
            "sigma": "Innovation standard deviation",
            "phi": "AR(1) temporal correlation",
            "avg_degree": "Target average degree",
            "q_margin": "Number of monitored replacement margins",
            "rho_max": "Margin clipping value",
            "eps": "Numerical stability",
        }
        for k, v in asdict(cfg).items():
            f.write(f"\\texttt{{{k}}} & {v} & {role.get(k, 'Protocol parameter')} \\\\\n")
        f.write("\\bottomrule\n")
        f.write("\\end{tabular}\n")
        f.write("\\end{table*}\n")


# =========================================================
# Graph generation
# =========================================================

def generate_graph(
    n: int,
    topology: str,
    avg_degree: int,
    rng: np.random.Generator
) -> nx.Graph:
    topology = topology.lower().strip()

    if topology == "er":
        p = min(1.0, avg_degree / max(n - 1, 1))
        G = nx.erdos_renyi_graph(n, p, seed=int(rng.integers(1_000_000_000)))

    elif topology == "ba":
        m = max(1, avg_degree // 2)
        G = nx.barabasi_albert_graph(n, m, seed=int(rng.integers(1_000_000_000)))

    elif topology == "ws":
        k = max(2, avg_degree)
        if k % 2 == 1:
            k += 1
        k = min(k, n - 1 if (n - 1) % 2 == 0 else max(2, n - 2))
        G = nx.watts_strogatz_graph(n, k, 0.15, seed=int(rng.integers(1_000_000_000)))

    elif topology == "rgg":
        radius = math.sqrt(avg_degree / (math.pi * max(n, 1))) * 1.7
        G = nx.random_geometric_graph(n, radius, seed=int(rng.integers(1_000_000_000)))

    else:
        raise ValueError(f"Unknown topology: {topology}")

    # If graph is too sparse, add random edges.
    while G.number_of_edges() < max(n, avg_degree * n // 4):
        u = int(rng.integers(n))
        v = int(rng.integers(n))
        if u != v:
            G.add_edge(u, v)

    for u, v in G.edges():
        G[u][v]["weight"] = float(rng.uniform(0.5, 1.5))

    return G


# =========================================================
# Canonical MSF using Kruskal with lexicographic tie-breaking
# =========================================================

class UnionFind:
    def __init__(self, nodes):
        self.parent = {x: x for x in nodes}
        self.rank = {x: 0 for x in nodes}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b) -> bool:
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.rank[ra] < self.rank[rb]:
            self.parent[ra] = rb
        elif self.rank[ra] > self.rank[rb]:
            self.parent[rb] = ra
        else:
            self.parent[rb] = ra
            self.rank[ra] += 1
        return True


def compute_canonical_msf(G: nx.Graph) -> Tuple[Set[Tuple], float]:
    """
    Exact MSF by Kruskal.
    Tie-breaking: (weight, str(min(u,v)), str(max(u,v))).
    """
    uf = UnionFind(G.nodes())
    sorted_edges = sorted(
        G.edges(data=True),
        key=lambda x: (
            float(x[2].get("weight", 1.0)),
            str(edge_key(x[0], x[1])[0]),
            str(edge_key(x[0], x[1])[1])
        )
    )

    F_edges: Set[Tuple] = set()
    W = 0.0

    for u, v, data in sorted_edges:
        if uf.union(u, v):
            e = edge_key(u, v)
            F_edges.add(e)
            W += float(data.get("weight", 1.0))

    return F_edges, float(W)


def build_forest_graph(G: nx.Graph, F_edges: Set[Tuple]) -> nx.Graph:
    F = nx.Graph()
    F.add_nodes_from(G.nodes())
    for u, v in F_edges:
        if G.has_edge(u, v):
            F.add_edge(u, v, weight=float(G[u][v].get("weight", 1.0)))
    return F


# =========================================================
# Replacement margin profile
# =========================================================

def max_edge_weight_on_path(F: nx.Graph, u, v) -> Optional[float]:
    if not nx.has_path(F, u, v):
        return None
    path = nx.shortest_path(F, u, v)
    max_w = -np.inf
    for a, b in zip(path[:-1], path[1:]):
        max_w = max(max_w, float(F[a][b].get("weight", 1.0)))
    return float(max_w)


def compute_cycle_margins(
    G: nx.Graph,
    F_edges: Set[Tuple]
) -> List[Tuple[Tuple, float]]:
    """
    For each off-forest edge e=(u,v), compute
    margin(e) = w(e) - max_{f in path_F(e)} w(f).

    Used for selecting near-critical off-forest backup edges.
    """
    F = build_forest_graph(G, F_edges)
    margins = []

    for u, v, data in G.edges(data=True):
        e = edge_key(u, v)
        if e in F_edges:
            continue

        max_w = max_edge_weight_on_path(F, u, v)
        if max_w is None:
            continue

        margin = float(data.get("weight", 1.0)) - max_w
        margin = max(0.0, margin)
        margins.append((e, margin))

    margins.sort(key=lambda x: x[1])
    return margins


def compute_replacement_margins_for_forest_edges(
    G: nx.Graph,
    F_edges: Set[Tuple]
) -> List[Tuple[Tuple, float]]:
    """
    For each forest edge f, remove f from the MSF and find the cheapest
    off-forest edge reconnecting the two induced components.

    rho(f) = min_{e reconnecting the cut} w(e) - w(f)

    This matches the replacement-margin definition used in the paper.
    """
    F = build_forest_graph(G, F_edges)
    margins = []

    for f in list(F_edges):
        u, v = f
        if not F.has_edge(u, v):
            continue

        w_f = float(G[u][v].get("weight", 1.0)) if G.has_edge(u, v) else 0.0
        F.remove_edge(u, v)

        try:
            comp_u = nx.node_connected_component(F, u)
            comp_v = nx.node_connected_component(F, v)
        except Exception:
            F.add_edge(u, v, weight=w_f)
            continue

        best = None

        for a, b, data in G.edges(data=True):
            e = edge_key(a, b)
            if e in F_edges:
                continue

            crosses_cut = (
                (a in comp_u and b in comp_v)
                or
                (a in comp_v and b in comp_u)
            )
            if crosses_cut:
                w_e = float(data.get("weight", 1.0))
                candidate = max(0.0, w_e - w_f)
                if best is None or candidate < best:
                    best = candidate

        if best is not None:
            margins.append((f, float(best)))

        F.add_edge(u, v, weight=w_f)

    margins.sort(key=lambda x: x[1])
    return margins


def margin_profile(
    G: nx.Graph,
    F_edges: Set[Tuple],
    q: int,
    rho_max: float
) -> np.ndarray:
    margins = compute_replacement_margins_for_forest_edges(G, F_edges)
    values = [min(float(m), rho_max) for _, m in margins[:q]]

    while len(values) < q:
        values.append(rho_max)

    return np.asarray(values, dtype=float)


# =========================================================
# DeltaTopo features
# =========================================================

def compute_topological_features(
    G: nx.Graph,
    prev: Optional[Dict],
    cfg: ExperimentConfig
) -> Dict:
    F_edges, W_F = compute_canonical_msf(G)
    rho_vec = margin_profile(G, F_edges, cfg.q_margin, cfg.rho_max)

    if prev is None:
        d_H = 0.0
        d_W = 0.0
        d_rho = 0.0
        S_minus = set()
        S_plus = set()
    else:
        prev_F = prev["F_edges"]
        prev_W = prev["W_F"]
        prev_rho = prev["rho_vec"]

        S_minus = prev_F - F_edges
        S_plus = F_edges - prev_F

        d_H = (len(S_minus) + len(S_plus)) / (
            2.0 * max(len(F_edges), len(prev_F), 1)
        )

        d_W = min(
            1.0,
            abs(W_F - prev_W) / (abs(prev_W) + cfg.eps)
        )

        d_rho = np.linalg.norm(rho_vec - prev_rho, ord=1) / (
            cfg.q_margin * cfg.rho_max + cfg.eps
        )
        d_rho = float(min(1.0, d_rho))

    delta_msf = cfg.alpha_H_msf * d_H + cfg.alpha_W_msf * d_W
    delta_rho = (
        cfg.alpha_H_rho * d_H
        + cfg.alpha_W_rho * d_W
        + cfg.alpha_R_rho * d_rho
    )

    return {
        "F_edges": F_edges,
        "W_F": float(W_F),
        "rho_vec": rho_vec,
        "d_H": float(d_H),
        "d_W": float(d_W),
        "d_rho": float(d_rho),
        "delta_msf": float(delta_msf),
        "delta_rho": float(delta_rho),
        "S_minus": S_minus,
        "S_plus": S_plus,
    }


# =========================================================
# Noise and event injection
# =========================================================

def apply_ar1_noise(
    G: nx.Graph,
    rng: np.random.Generator,
    cfg: ExperimentConfig,
    noise_state: Dict[Tuple, float],
    spatially_localized: bool = True
):
    """
    Applies AR(1) virtual drift:
      xi_t(e) = phi * xi_{t-1}(e) + eps_t(e)
    """
    edges = list(G.edges())
    if not edges:
        return

    if spatially_localized:
        k = max(1, int(cfg.affected_noise_fraction * len(edges)))
        selected = rng.choice(len(edges), size=min(k, len(edges)), replace=False)
        edge_list = [edge_key(*edges[int(i)]) for i in selected]
    else:
        edge_list = [edge_key(u, v) for u, v in edges]

    for u, v in edge_list:
        e = edge_key(u, v)
        prev_noise = noise_state.get(e, 0.0)
        innovation = float(rng.normal(0.0, cfg.sigma))
        new_noise = cfg.phi * prev_noise + innovation
        noise_state[e] = new_noise

        if G.has_edge(u, v):
            G[u][v]["weight"] = max(
                1e-4,
                float(G[u][v]["weight"]) + new_noise
            )


def inject_event(
    G: nx.Graph,
    scenario: str,
    features: Dict,
    cfg: ExperimentConfig,
    rng: np.random.Generator
) -> List[Tuple]:
    scenario = scenario.lower()
    affected: List[Tuple] = []
    F_edges = list(features["F_edges"])

    if scenario == "virtual_drift":
        return affected

    if scenario == "msf_critical_deletion":
        if not F_edges:
            return affected
        k = max(1, int(cfg.critical_delete_frac * len(F_edges)))
        selected = rng.choice(len(F_edges), size=min(k, len(F_edges)), replace=False)
        for idx in selected:
            u, v = F_edges[int(idx)]
            if G.has_edge(u, v):
                G.remove_edge(u, v)
                affected.append(edge_key(u, v))

    elif scenario == "msf_weight_degradation":
        if not F_edges:
            return affected
        k = max(1, int(0.10 * len(F_edges)))
        selected = rng.choice(len(F_edges), size=min(k, len(F_edges)), replace=False)
        for idx in selected:
            u, v = F_edges[int(idx)]
            if G.has_edge(u, v):
                G[u][v]["weight"] *= cfg.weight_degradation_beta
                affected.append(edge_key(u, v))

    elif scenario == "nearcritical_loss":
        margins = compute_cycle_margins(G, features["F_edges"])
        selected = margins[:cfg.nearcritical_k]
        for e, _ in selected:
            u, v = e
            if G.has_edge(u, v):
                G.remove_edge(u, v)
                affected.append(edge_key(u, v))

    elif scenario == "centrality_collapse":
        if G.number_of_edges() == 0:
            return affected
        bc = nx.edge_betweenness_centrality(G, weight="weight")
        ranked = sorted(bc.items(), key=lambda x: x[1], reverse=True)
        for (u, v), _ in ranked[:cfg.centrality_k]:
            if G.has_edge(u, v):
                G.remove_edge(u, v)
                affected.append(edge_key(u, v))

    elif scenario == "msf_invisible_redundant_change":
        off_forest = []
        for u, v in G.edges():
            e = edge_key(u, v)
            if e not in features["F_edges"]:
                off_forest.append(e)

        if not off_forest:
            return affected

        k = max(1, int(cfg.invisible_edge_frac * len(off_forest)))
        selected = rng.choice(len(off_forest), size=min(k, len(off_forest)), replace=False)

        for idx in selected:
            u, v = off_forest[int(idx)]
            if G.has_edge(u, v):
                G[u][v]["weight"] *= cfg.weight_degradation_beta
                affected.append(edge_key(u, v))

    elif scenario == "progressive_msf_weight_degradation":
        # The actual progressive update is handled in simulate_one_run.
        return affected

    else:
        raise ValueError(f"Unknown scenario: {scenario}")

    return affected


def initialize_progressive_event(
    G: nx.Graph,
    features: Dict,
    cfg: ExperimentConfig,
    rng: np.random.Generator
) -> List[Tuple]:
    F_edges = list(features["F_edges"])
    if not F_edges:
        return []
    k = max(1, int(0.10 * len(F_edges)))
    selected = rng.choice(len(F_edges), size=min(k, len(F_edges)), replace=False)
    return [edge_key(*F_edges[int(i)]) for i in selected]


def apply_progressive_degradation(
    G: nx.Graph,
    affected_edges: List[Tuple],
    cfg: ExperimentConfig
):
    if not affected_edges:
        return
    per_step_factor = cfg.progressive_beta_final ** (1.0 / max(cfg.progressive_duration, 1))
    for u, v in affected_edges:
        if G.has_edge(u, v):
            G[u][v]["weight"] *= per_step_factor


# =========================================================
# Baseline scores
# =========================================================

def lambda2_score(G: nx.Graph) -> float:
    n = G.number_of_nodes()
    if n < 2 or G.number_of_edges() == 0:
        return 0.0

    if not nx.is_connected(G):
        return 0.0

    try:
        L = nx.laplacian_matrix(G, weight="weight").astype(float)
        if eigsh is not None and n > 50:
            vals = eigsh(L, k=2, which="SM", return_eigenvectors=False)
            vals = np.sort(np.real(vals))
            return float(vals[1])
        vals = np.linalg.eigvalsh(L.toarray())
        vals = np.sort(np.real(vals))
        return float(vals[1])
    except Exception:
        return 0.0


def laplacian_matrix_array(G: nx.Graph, nodes: List[Any]):
    try:
        return nx.laplacian_matrix(G, nodelist=nodes, weight="weight").astype(float)
    except Exception:
        return None


def laplacian_frobenius_change(G: nx.Graph, prev_L, nodes: List[Any], eps: float) -> Tuple[float, Any]:
    L = laplacian_matrix_array(G, nodes)
    if L is None or prev_L is None:
        return 0.0, L
    try:
        D = L - prev_L
        num = float(np.sqrt(D.multiply(D).sum()))
        den = float(np.sqrt(prev_L.multiply(prev_L).sum())) + eps
        return min(1.0, num / den), L
    except Exception:
        try:
            A = L.toarray()
            B = prev_L.toarray()
            return min(1.0, float(np.linalg.norm(A - B, ord="fro") / (np.linalg.norm(B, ord="fro") + eps))), L
        except Exception:
            return 0.0, L


def safe_relative_change(x: float, y: float, eps: float) -> float:
    return float(abs(x - y) / (abs(y) + eps))


# =========================================================
# Threshold and metrics
# =========================================================

def rolling_threshold(scores: np.ndarray, t: int, cfg: ExperimentConfig) -> float:
    start = max(0, t - cfg.K)
    hist = scores[start:t]
    hist = hist[np.isfinite(hist)]

    if len(hist) < 5:
        return np.inf

    med = float(np.median(hist))
    mad = float(np.median(np.abs(hist - med)))
    robust_sigma = 1.4826 * mad
    return med + cfg.kappa * (robust_sigma + cfg.eps)


def localization_metrics(pred_edges: Set[Tuple], true_edges: List[Tuple], eps: float = 1e-9) -> Dict:
    pred = {edge_key(u, v) for u, v in pred_edges}
    truth = {edge_key(u, v) for u, v in true_edges}

    if len(truth) == 0:
        return {
            "LocPrecision": np.nan,
            "LocRecall": np.nan,
            "LocF1": np.nan,
            "CertSize": len(pred),
        }

    tp = len(pred & truth)
    precision = tp / (len(pred) + eps)
    recall = tp / (len(truth) + eps)
    f1 = 2.0 * precision * recall / (precision + recall + eps)

    return {
        "LocPrecision": float(precision),
        "LocRecall": float(recall),
        "LocF1": float(f1),
        "CertSize": int(len(pred)),
    }


def evaluate_scores(
    scores: np.ndarray,
    t_star: int,
    cfg: ExperimentConfig,
    certificates: Optional[Dict[int, Set[Tuple]]] = None,
    affected_edges: Optional[List[Tuple]] = None,
    msf_transition_edges: Optional[List[Tuple]] = None,
    use_certificate: bool = False
) -> Dict:
    T = len(scores) - 1
    alarms = []

    for t in range(cfg.warmup, T + 1):
        S_t = rolling_threshold(scores, t, cfg)
        if scores[t] > S_t:
            alarms.append(t)

    false_alarms = [t for t in alarms if t < t_star]
    post_alarms = [t for t in alarms if t >= t_star]
    first_after = post_alarms[0] if post_alarms else None

    pre_event_monitoring_steps = max(t_star - cfg.warmup, 1)
    far = 100.0 * len(false_alarms) / pre_event_monitoring_steps

    if first_after is None:
        tpr_h = 0.0
        add_h = np.nan
        add_penalized = float(T - t_star)
    else:
        delay = first_after - t_star
        tpr_h = 1.0 if delay <= cfg.horizon else 0.0
        add_h = float(delay) if delay <= cfg.horizon else np.nan
        add_penalized = float(delay)

    labels = np.zeros(T + 1, dtype=int)
    labels[t_star:min(T + 1, t_star + cfg.horizon + 1)] = 1

    eval_slice = slice(cfg.warmup, T + 1)
    y = labels[eval_slice]
    s = scores[eval_slice]

    if len(np.unique(y)) < 2:
        auroc = np.nan
        auprc = np.nan
    else:
        auroc = float(roc_auc_score(y, s)) if roc_auc_score is not None else np.nan
        auprc = float(average_precision_score(y, s)) if average_precision_score is not None else np.nan

    if use_certificate and certificates is not None and first_after is not None:
        pred_cert = certificates.get(first_after, set())
    else:
        pred_cert = set()

    loc_physical = localization_metrics(
        pred_cert,
        affected_edges if affected_edges is not None else [],
        cfg.eps
    )

    loc_msf = localization_metrics(
        pred_cert,
        msf_transition_edges if msf_transition_edges is not None else [],
        cfg.eps
    )

    return {
        "AUROC": auroc,
        "AUPRC": auprc,
        f"TPR@{cfg.horizon}": tpr_h,
        "ADD": add_h,
        "ADD_penalized": add_penalized,
        "FAR/100": float(far),
        "first_alarm": first_after,
        "n_false_alarms": len(false_alarms),
        "PhysLocPrecision": loc_physical["LocPrecision"],
        "PhysLocRecall": loc_physical["LocRecall"],
        "PhysLocF1": loc_physical["LocF1"],
        "MSFLocPrecision": loc_msf["LocPrecision"],
        "MSFLocRecall": loc_msf["LocRecall"],
        "MSFLocF1": loc_msf["LocF1"],
        "CertSize": loc_msf["CertSize"],
    }


# =========================================================
# One synthetic run
# =========================================================

def simulate_one_run(
    n: int,
    topology: str,
    scenario: str,
    cfg: ExperimentConfig,
    seed: int,
    correlated_noise: bool = True,
    t_star: Optional[int] = None
) -> Dict:
    rng = np.random.default_rng(seed)

    if t_star is None:
        t_star = int(rng.integers(max(cfg.warmup + 50, 120), max(cfg.warmup + 80, 351)))

    G = generate_graph(n, topology, cfg.avg_degree, rng)
    nodes = sorted(G.nodes(), key=str)

    prev_features = None
    prev_WG = graph_total_weight(G)
    prev_mean_weight = graph_mean_weight(G)
    prev_edge_count = G.number_of_edges()
    prev_lambda2 = lambda2_score(G)
    prev_L = laplacian_matrix_array(G, nodes)

    features = compute_topological_features(G, prev_features, cfg)
    prev_features = features
    prev_msf_weight = features["W_F"]

    scores = {
        "ScalarWeight": np.zeros(cfg.T + 1),
        "MeanWeight": np.zeros(cfg.T + 1),
        "EdgeCount": np.zeros(cfg.T + 1),
        "MSFWeight": np.zeros(cfg.T + 1),
        "SpectralLambda2": np.zeros(cfg.T + 1),
        "LaplacianFrobenius": np.zeros(cfg.T + 1),
        "d_H": np.zeros(cfg.T + 1),
        "d_W": np.zeros(cfg.T + 1),
        "d_rho": np.zeros(cfg.T + 1),
        "DeltaTopo_MSF": np.zeros(cfg.T + 1),
        "DeltaTopo_Rho": np.zeros(cfg.T + 1),
    }

    components = {
        "d_H": np.zeros(cfg.T + 1),
        "d_W": np.zeros(cfg.T + 1),
        "d_rho": np.zeros(cfg.T + 1),
        "delta_msf": np.zeros(cfg.T + 1),
        "delta_rho": np.zeros(cfg.T + 1),
        "threshold_msf": np.full(cfg.T + 1, np.nan),
        "threshold_rho": np.full(cfg.T + 1, np.nan),
    }

    affected_edges: List[Tuple] = []
    progressive_edges: List[Tuple] = []
    certificates: Dict[int, Set[Tuple]] = {}
    msf_transition_edges_at_event: List[Tuple] = []
    noise_state: Dict[Tuple, float] = {}

    for t in range(1, cfg.T + 1):
        apply_ar1_noise(
            G,
            rng,
            cfg,
            noise_state,
            spatially_localized=correlated_noise
        )

        # Compute features before event, so near-critical edges can be selected.
        current_pre_event = compute_topological_features(G, prev_features, cfg)

        if t == t_star and scenario != "virtual_drift":
            if scenario == "progressive_msf_weight_degradation":
                progressive_edges = initialize_progressive_event(G, current_pre_event, cfg, rng)
                affected_edges = list(progressive_edges)
            else:
                affected_edges = inject_event(G, scenario, current_pre_event, cfg, rng)

        if scenario == "progressive_msf_weight_degradation" and progressive_edges:
            if t_star <= t < t_star + cfg.progressive_duration:
                apply_progressive_degradation(G, progressive_edges, cfg)

        current_features = compute_topological_features(G, prev_features, cfg)
        certificates[t] = set(current_features["S_minus"]) | set(current_features["S_plus"])

        if t == t_star:
            msf_transition_edges_at_event = list(certificates[t])

        W_G = graph_total_weight(G)
        mean_weight = graph_mean_weight(G)
        edge_count = G.number_of_edges()
        msf_weight = current_features["W_F"]
        lam2 = lambda2_score(G)
        lap_frob, cur_L = laplacian_frobenius_change(G, prev_L, nodes, cfg.eps)

        scores["ScalarWeight"][t] = min(1.0, safe_relative_change(W_G, prev_WG, cfg.eps))
        scores["MeanWeight"][t] = min(1.0, safe_relative_change(mean_weight, prev_mean_weight, cfg.eps))
        scores["EdgeCount"][t] = min(1.0, safe_relative_change(edge_count, prev_edge_count, cfg.eps))
        scores["MSFWeight"][t] = min(1.0, safe_relative_change(msf_weight, prev_msf_weight, cfg.eps))
        scores["SpectralLambda2"][t] = min(1.0, safe_relative_change(lam2, prev_lambda2, cfg.eps))
        scores["LaplacianFrobenius"][t] = lap_frob

        scores["d_H"][t] = current_features["d_H"]
        scores["d_W"][t] = current_features["d_W"]
        scores["d_rho"][t] = current_features["d_rho"]
        scores["DeltaTopo_MSF"][t] = current_features["delta_msf"]
        scores["DeltaTopo_Rho"][t] = current_features["delta_rho"]

        components["d_H"][t] = current_features["d_H"]
        components["d_W"][t] = current_features["d_W"]
        components["d_rho"][t] = current_features["d_rho"]
        components["delta_msf"][t] = current_features["delta_msf"]
        components["delta_rho"][t] = current_features["delta_rho"]

        components["threshold_msf"][t] = rolling_threshold(scores["DeltaTopo_MSF"], t, cfg)
        components["threshold_rho"][t] = rolling_threshold(scores["DeltaTopo_Rho"], t, cfg)

        prev_features = current_features
        prev_WG = W_G
        prev_mean_weight = mean_weight
        prev_edge_count = edge_count
        prev_msf_weight = msf_weight
        prev_lambda2 = lam2
        prev_L = cur_L

    return {
        "scores": scores,
        "components": components,
        "t_star": t_star,
        "affected_edges": affected_edges,
        "certificates": certificates,
        "msf_transition_edges_at_event": msf_transition_edges_at_event,
    }


# =========================================================
# Benchmark aggregation
# =========================================================

def benchmark_scenario(
    scenario: str,
    n: int,
    topologies: List[str],
    runs: int,
    cfg: ExperimentConfig,
    seed0: int = 123
) -> pd.DataFrame:
    rows = []
    methods = [
        "ScalarWeight",
        "MeanWeight",
        "EdgeCount",
        "MSFWeight",
        "SpectralLambda2",
        "LaplacianFrobenius",
        "d_H",
        "d_W",
        "d_rho",
        "DeltaTopo_MSF",
        "DeltaTopo_Rho",
    ]

    cert_methods = {"d_H", "d_W", "d_rho", "DeltaTopo_MSF", "DeltaTopo_Rho"}

    for r in range(runs):
        topology = topologies[r % len(topologies)]
        out = simulate_one_run(
            n=n,
            topology=topology,
            scenario=scenario,
            cfg=cfg,
            seed=seed0 + r,
            correlated_noise=True
        )

        for method in methods:
            m = evaluate_scores(
                out["scores"][method],
                out["t_star"],
                cfg,
                certificates=out.get("certificates"),
                affected_edges=out.get("affected_edges"),
                msf_transition_edges=out.get("msf_transition_edges_at_event"),
                use_certificate=(method in cert_methods)
            )
            m["method"] = method
            m["scenario"] = scenario
            m["run"] = r
            m["topology"] = topology
            m["seed"] = seed0 + r
            rows.append(m)

    return pd.DataFrame(rows)


def _mean_ci95(vals: np.ndarray) -> Tuple[float, float]:
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan
    mean = float(np.mean(vals))
    if len(vals) > 1:
        ci95 = float(1.96 * np.std(vals, ddof=1) / np.sqrt(len(vals)))
    else:
        ci95 = 0.0
    return mean, ci95


def aggregate_table(df: pd.DataFrame, horizon: int = 10) -> pd.DataFrame:
    metric_cols = [
        "AUROC",
        "AUPRC",
        f"TPR@{horizon}",
        "ADD",
        "ADD_penalized",
        "FAR/100",
        "MSFLocF1",
        "CertSize",
    ]
    out_rows = []

    for method, sub in df.groupby("method"):
        row = {"Method": method}
        for col in metric_cols:
            if col not in sub.columns:
                row[col] = "N.R."
                continue
            vals = sub[col].dropna().to_numpy(dtype=float)
            if len(vals) == 0:
                row[col] = "N.R."
            else:
                mean, ci95 = _mean_ci95(vals)
                row[col] = f"{mean:.3f} $\\pm$ {ci95:.3f}"
        out_rows.append(row)

    order = [
        "ScalarWeight",
        "MeanWeight",
        "EdgeCount",
        "MSFWeight",
        "SpectralLambda2",
        "LaplacianFrobenius",
        "d_H",
        "d_W",
        "d_rho",
        "DeltaTopo_MSF",
        "DeltaTopo_Rho",
    ]

    out = pd.DataFrame(out_rows)
    out["order"] = out["Method"].apply(lambda x: order.index(x) if x in order else 999)
    out = out.sort_values("order").drop(columns=["order"])
    return out


def save_latex_table(df: pd.DataFrame, path: str, caption: str, label: str, horizon: int = 10):
    with open(path, "w", encoding="utf-8") as f:
        f.write("\\begin{table*}[!t]\n")
        f.write("\\centering\n")
        f.write(f"\\caption{{{caption}}}\n")
        f.write(f"\\label{{{label}}}\n")
        f.write("\\resizebox{\\textwidth}{!}{\n")
        f.write("\\begin{tabular}{lcccccccc}\n")
        f.write("\\toprule\n")
        f.write(
            "\\textbf{Method} & \\textbf{AUROC} $\\uparrow$ & "
            "\\textbf{AUPRC} $\\uparrow$ & "
            f"\\textbf{{TPR@{horizon}}} $\\uparrow$ & "
            "\\textbf{ADD} $\\downarrow$ & "
            "\\textbf{ADD-P} $\\downarrow$ & "
            "\\textbf{FAR/100} $\\downarrow$ & "
            "\\textbf{MSFLocF1} $\\uparrow$ & "
            "\\textbf{CertSize} \\\\\n"
        )
        f.write("\\midrule\n")

        pretty = {
            "ScalarWeight": "Scalar monitor on $W(\\mathcal{G}_t)$",
            "MeanWeight": "Scalar monitor on mean weight",
            "EdgeCount": "Scalar monitor on $|\\mathcal{E}_t|$",
            "MSFWeight": "Scalar monitor on $W(\\mathcal{F}_t)$",
            "SpectralLambda2": "Spectral $\\lambda_2(L_t)$",
            "LaplacianFrobenius": "Laplacian Frobenius distance",
            "d_H": "Ablation: $d_H$ only",
            "d_W": "Ablation: $d_W$ only",
            "d_rho": "Ablation: $d_\\rho$ only",
            "DeltaTopo_MSF": "$\\Delta_{\\mathrm{Topo}}^{\\mathrm{MSF}}$ -- ours",
            "DeltaTopo_Rho": "$\\Delta_{\\mathrm{Topo}}^{\\rho}$ -- ours",
        }

        for _, row in df.iterrows():
            name = pretty.get(row["Method"], row["Method"])
            f.write(
                f"{name} & {row.get('AUROC', 'N.R.')} & {row.get('AUPRC', 'N.R.')} & "
                f"{row.get(f'TPR@{horizon}', 'N.R.')} & {row.get('ADD', 'N.R.')} & "
                f"{row.get('ADD_penalized', 'N.R.')} & {row.get('FAR/100', 'N.R.')} & "
                f"{row.get('MSFLocF1', 'N.R.')} & {row.get('CertSize', 'N.R.')} \\\\\n"
            )

        f.write("\\bottomrule\n")
        f.write("\\end{tabular}\n")
        f.write("}\n")
        f.write("\\end{table*}\n")


# =========================================================
# Plotting
# =========================================================

def plot_score_dynamics(out: Dict, cfg: ExperimentConfig, path: str):
    t = np.arange(cfg.T + 1)
    comp = out["components"]
    t_star = out["t_star"]

    plt.figure(figsize=(8.8, 4.8))
    plt.axvspan(0, max(0, t_star - 40), color="lightgrey", alpha=0.35, label="virtual drift")
    plt.axvspan(max(0, t_star - 40), t_star, color="lightgreen", alpha=0.25,
                label="pre-event interval")
    plt.axvline(t_star, color="red", linestyle="--", linewidth=1.8, label=r"$t^*$")

    plt.plot(t, comp["d_H"], color="#1f77b4", linewidth=1.7, label=r"$d_H(t)$")
    plt.plot(t, comp["d_W"], color="#9467bd", linewidth=1.7, label=r"$d_W(t)$")
    plt.plot(t, comp["d_rho"], color="#2ca02c", linewidth=1.7, label=r"$d_\rho(t)$")
    plt.plot(t, comp["delta_rho"], color="black", linewidth=2.3,
             label=r"$\Delta_{\mathrm{Topo}}^{\rho}(t)$")
    plt.plot(t, comp["threshold_rho"], color="#ff7f0e", linestyle="--",
             linewidth=2.0, label=r"$S_t$")

    plt.ylim(0, 1.02)
    plt.xlim(0, cfg.T)
    plt.xlabel(r"time steps $t$")
    plt.ylabel("normalized score")
    plt.title("Score dynamics under AR(1) virtual drift and structural event")
    plt.grid(True, linestyle="--", alpha=0.35)
    plt.legend(fontsize=8, ncol=2, loc="upper right")
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def plot_scalability(
    cfg: ExperimentConfig,
    path: str,
    Ns: List[int] = [100, 250, 500, 1000],
    topology: str = "er",
    seed0: int = 777
):
    methods = ["ScalarWeight", "SpectralLambda2", "DeltaTopo_MSF", "DeltaTopo_Rho"]
    labels = {
        "ScalarWeight": "Scalar monitor",
        "SpectralLambda2": r"Spectral $\lambda_2$",
        "DeltaTopo_MSF": r"$\Delta_{\mathrm{Topo}}^{\mathrm{MSF}}$ prototype",
        "DeltaTopo_Rho": r"$\Delta_{\mathrm{Topo}}^{\rho}$ prototype",
    }

    results = {m: [] for m in methods}

    for n in Ns:
        for method in methods:
            rng = np.random.default_rng(seed0 + n)
            G = generate_graph(n, topology, cfg.avg_degree, rng)
            nodes = sorted(G.nodes(), key=str)

            prev_features = None
            features = compute_topological_features(G, prev_features, cfg)
            prev_features = features
            prev_WG = graph_total_weight(G)
            prev_lam2 = lambda2_score(G)
            prev_L = laplacian_matrix_array(G, nodes)
            noise_state: Dict[Tuple, float] = {}

            n_steps = 30 if n >= 1000 else 60
            start = time.perf_counter()

            for _ in range(n_steps):
                apply_ar1_noise(G, rng, cfg, noise_state, spatially_localized=True)

                if method == "ScalarWeight":
                    WG = graph_total_weight(G)
                    _ = safe_relative_change(WG, prev_WG, cfg.eps)
                    prev_WG = WG

                elif method == "SpectralLambda2":
                    lam2 = lambda2_score(G)
                    _ = safe_relative_change(lam2, prev_lam2, cfg.eps)
                    prev_lam2 = lam2

                elif method in ["DeltaTopo_MSF", "DeltaTopo_Rho"]:
                    cur = compute_topological_features(G, prev_features, cfg)
                    _ = cur["delta_msf"] if method == "DeltaTopo_MSF" else cur["delta_rho"]
                    prev_features = cur

            elapsed = max(time.perf_counter() - start, 1e-9)
            results[method].append(n_steps / elapsed)

    plt.figure(figsize=(7.8, 4.7))
    style = {
        "ScalarWeight": dict(color="grey", marker="o", linewidth=2.0),
        "SpectralLambda2": dict(color="red", marker="s", linewidth=2.0),
        "DeltaTopo_MSF": dict(color="#1f77b4", marker="o", linewidth=2.6),
        "DeltaTopo_Rho": dict(color="#2ca02c", marker="o", linewidth=2.6),
    }

    for method in methods:
        plt.plot(Ns, results[method], label=labels[method], **style[method])

    plt.yscale("log")
    plt.xlabel(r"number of nodes $N$")
    plt.ylabel("throughput (updates/s)")
    plt.title("Prototype throughput across graph sizes")
    plt.grid(True, which="both", linestyle="--", alpha=0.35)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()

    return pd.DataFrame({"N": Ns, **results})


# =========================================================
# Reality Mining-style timeline from edge-list snapshots
# =========================================================

def load_snapshot_csv(path: str) -> Dict[int, nx.Graph]:
    """
    Expected CSV columns:
    time,u,v,w
    """
    df = pd.read_csv(path)
    required = {"time", "u", "v", "w"}
    if not required.issubset(df.columns):
        raise ValueError(f"CSV must contain columns: {required}")

    snapshots = {}
    for t, sub in df.groupby("time"):
        G = nx.Graph()
        for _, row in sub.iterrows():
            G.add_edge(row["u"], row["v"], weight=float(row["w"]))
        snapshots[int(t)] = G

    return dict(sorted(snapshots.items(), key=lambda x: x[0]))


def plot_reality_timeline(snapshot_path: str, cfg: ExperimentConfig, out_path: str):
    snapshots = load_snapshot_csv(snapshot_path)
    times = sorted(snapshots.keys())

    prev_features = None
    prev_c = None
    prev_lam2 = None

    tracks = {
        "component": [],
        "dH": [],
        "dW": [],
        "drho": [],
        "alarm_msf": [],
        "alarm_rho": [],
        "spectral": [],
    }

    scores_msf = []
    scores_rho = []
    scores_spec = []

    for idx, t in enumerate(times):
        G = snapshots[t]
        features = compute_topological_features(G, prev_features, cfg)
        c = nx.number_connected_components(G)
        lam2 = lambda2_score(G)

        if prev_features is not None:
            if c != prev_c:
                tracks["component"].append(t)
            if features["d_H"] > 0:
                tracks["dH"].append(t)
            if features["d_W"] > 0.05:
                tracks["dW"].append(t)
            if features["d_rho"] > 0.05:
                tracks["drho"].append(t)
            spec_score = safe_relative_change(lam2, prev_lam2, cfg.eps)
        else:
            spec_score = 0.0

        scores_msf.append(features["delta_msf"])
        scores_rho.append(features["delta_rho"])
        scores_spec.append(spec_score)

        arr_msf = np.asarray(scores_msf)
        arr_rho = np.asarray(scores_rho)
        arr_spec = np.asarray(scores_spec)

        if idx > cfg.warmup:
            S_msf = rolling_threshold(arr_msf, idx, cfg)
            S_rho = rolling_threshold(arr_rho, idx, cfg)
            S_spec = rolling_threshold(arr_spec, idx, cfg)

            if arr_msf[idx] > S_msf:
                tracks["alarm_msf"].append(t)
            if arr_rho[idx] > S_rho:
                tracks["alarm_rho"].append(t)
            if arr_spec[idx] > S_spec:
                tracks["spectral"].append(t)

        prev_features = features
        prev_c = c
        prev_lam2 = lam2

    labels = [
        ("Component-count changes $c_t$", "component", "grey"),
        (r"MSF edge turnover $d_H(t)$", "dH", "grey"),
        (r"MSF weight variation $d_W(t)$", "dW", "grey"),
        (r"Replacement-margin shifts $d_\rho(t)$", "drho", "grey"),
        (r"Alarms: $\Delta_{\mathrm{Topo}}^{\mathrm{MSF}}$", "alarm_msf", "#1f77b4"),
        (r"Alarms: $\Delta_{\mathrm{Topo}}^\rho$", "alarm_rho", "#2ca02c"),
        ("Alarms: spectral baseline", "spectral", "#ff7f0e"),
    ]

    plt.figure(figsize=(10.5, 5.8))
    y_positions = np.arange(len(labels))[::-1]

    for y, (label, key, color) in zip(y_positions, labels):
        plt.hlines(y, min(times), max(times), color="black", linewidth=0.8)
        xs = tracks[key]
        plt.scatter(xs, [y] * len(xs), color=color, s=34, zorder=3)
        plt.text(min(times) - 0.02 * (max(times) - min(times)), y, label,
                 ha="right", va="center", fontsize=8)

    plt.xlabel("days / time windows")
    plt.title("Real-world event timeline")
    plt.yticks([])
    plt.grid(True, axis="x", linestyle="--", alpha=0.25)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()


# =========================================================
# Main
# =========================================================

def main():
    parser = argparse.ArgumentParser(
        description="Reproducible experiments for the MSF-visible topological watchdog."
    )
    parser.add_argument("--runs", type=int, default=30)
    parser.add_argument("--n", type=int, default=500)
    parser.add_argument("--outdir", type=str, default="results_delta_topo_q1")
    parser.add_argument("--topologies", type=str, default="er,ba,ws,rgg")
    parser.add_argument("--scenarios", type=str, default=None,
                        help="Comma-separated scenario list. Default: all scenarios.")
    parser.add_argument("--T", type=int, default=None,
                        help="Override number of time steps; useful for CI smoke tests.")
    parser.add_argument("--warmup", type=int, default=None)
    parser.add_argument("--K", type=int, default=None)
    parser.add_argument("--kappa", type=float, default=None)
    parser.add_argument("--horizon", type=int, default=None)
    parser.add_argument("--avg_degree", type=int, default=None)
    parser.add_argument("--sigma", type=float, default=None)
    parser.add_argument("--phi", type=float, default=None)
    parser.add_argument("--reality_csv", type=str, default=None)
    parser.add_argument("--skip_scalability", action="store_true")
    parser.add_argument("--skip_figures", action="store_true",
                        help="Skip figure generation for fast continuous-integration tests.")
    args = parser.parse_args()

    cfg = ExperimentConfig()
    for name in ["T", "warmup", "K", "kappa", "horizon", "avg_degree", "sigma", "phi"]:
        value = getattr(args, name)
        if value is not None:
            setattr(cfg, name, value)

    ensure_dir(args.outdir)
    ensure_dir(os.path.join(args.outdir, "figures"))
    ensure_dir(os.path.join(args.outdir, "tables"))

    save_experiment_config(cfg, args, args.outdir)

    topologies = [x.strip() for x in args.topologies.split(",") if x.strip()]

    scenario_specs = [
        ("msf_critical_deletion", 1000, "Performance on MSF-critical edge deletions under AR(1) virtual drift.", "tab:results_msf_critical_deletion"),
        ("msf_weight_degradation", 2000, "Performance on MSF-weight degradation events under AR(1) virtual drift.", "tab:results_msf_weight_degradation"),
        ("progressive_msf_weight_degradation", 2500, "Performance on progressive MSF-weight degradation events.", "tab:results_progressive_msf_degradation"),
        ("nearcritical_loss", 3000, "Performance on near-critical redundancy-loss events.", "tab:results_nearcritical"),
        ("msf_invisible_redundant_change", 4000, "Stress test on MSF-invisible redundant-region changes.", "tab:results_msf_invisible"),
        ("virtual_drift", 5000, "False-alarm behavior under virtual drift without injected structural rupture.", "tab:results_virtual_drift"),
    ]

    if args.scenarios:
        requested = {s.strip() for s in args.scenarios.split(",") if s.strip()}
        known = {s[0] for s in scenario_specs}
        unknown = requested - known
        if unknown:
            raise ValueError(f"Unknown scenario(s): {sorted(unknown)}. Known: {sorted(known)}")
        scenario_specs = [s for s in scenario_specs if s[0] in requested]

    all_results = []

    for scenario, seed0, caption, label in scenario_specs:
        print(f"Running scenario: {scenario}")
        df = benchmark_scenario(
            scenario=scenario,
            n=args.n,
            topologies=topologies,
            runs=args.runs,
            cfg=cfg,
            seed0=seed0
        )
        all_results.append(df)

        scenario_csv = os.path.join(args.outdir, "tables", f"raw_{scenario}.csv")
        df.to_csv(scenario_csv, index=False)

        table = aggregate_table(df, horizon=cfg.horizon)
        table.to_csv(os.path.join(args.outdir, "tables", f"table_{scenario}.csv"), index=False)

        save_latex_table(
            table,
            os.path.join(args.outdir, "tables", f"table_{scenario}.tex"),
            caption,
            label,
            horizon=cfg.horizon
        )

    df_all = pd.concat(all_results, ignore_index=True)
    df_all.to_csv(os.path.join(args.outdir, "tables", "all_raw_results.csv"), index=False)

    # Representative dynamics figure.
    if not args.skip_figures:
        rep_t_star = min(300, max(cfg.warmup + 5, cfg.T // 2))
        rep = simulate_one_run(
            n=args.n,
            topology="er",
            scenario="nearcritical_loss",
            cfg=cfg,
            seed=4242,
            correlated_noise=True,
            t_star=rep_t_star
        )
        plot_score_dynamics(
            rep,
            cfg,
            os.path.join(args.outdir, "figures", "score_dynamics_modes.pdf")
        )

    # Scalability figure.
    if not args.skip_scalability:
        throughput_df = plot_scalability(
            cfg,
            os.path.join(args.outdir, "figures", "scalability_throughput.pdf")
        )
        throughput_df.to_csv(os.path.join(args.outdir, "tables", "throughput_scalability.csv"), index=False)

    # Optional real-world timeline.
    if args.reality_csv is not None:
        plot_reality_timeline(
            args.reality_csv,
            cfg,
            os.path.join(args.outdir, "figures", "reality_mining_event_timeline.pdf")
        )

    print("\nDone.")
    print(f"Results saved in: {args.outdir}")
    print("Key outputs:")
    print(f"  {args.outdir}/experiment_config.json")
    print(f"  {args.outdir}/tables/experimental_configuration.tex")
    print(f"  {args.outdir}/tables/all_raw_results.csv")
    if not args.skip_figures:
        print(f"  {args.outdir}/figures/score_dynamics_modes.pdf")
    if not args.skip_scalability:
        print(f"  {args.outdir}/figures/scalability_throughput.pdf")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    main()
