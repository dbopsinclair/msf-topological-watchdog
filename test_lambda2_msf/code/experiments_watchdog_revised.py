#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Revised, reproducible benchmark for selective MSF-based event detection.

The implementation follows the corrected experimental protocol described in the
revised manuscript:

1. AR(1) virtual drift is stationary around an immutable/current physical
   baseline cost: c_e(t) = c_e^(base) + xi_e(t).  Noise is never cumulatively
   added to the previously observed weight.
2. Primary physical events are sampled without access to the minimum spanning
   forest (MSF).  Their MSF visibility is measured only after event generation.
3. Each detector is calibrated on independent no-event streams to a common
   false-alarm target (or a common censored ARL0 target).
4. Evaluation uses a one-shot stopping rule.  A false alarm before the physical
   event terminates the run and cannot later be relabelled as a true positive.
5. Physical-cause localization and event-induced topological-impact
   localization are reported separately.
6. No-event false alarms are counted over the complete post-warm-up horizon.
7. Costs used by the MSF and communication capacities used by spectral/
   consensus diagnostics are represented by distinct edge attributes.
8. Progress is displayed at global, topology, scenario, run, and optional time
   step levels.

The strict MSF score is the validated core:
    Delta_MSF = alpha_H * d_H + alpha_W * d_W.

The replacement-margin channel d_rho and the composite Delta_Rho are evaluated
as separately calibrated exploratory monitors.
"""

from __future__ import annotations

import argparse
import datetime as dt
import copy
import hashlib
import json
import logging
import math
import os
import platform
import sys
import time
import warnings
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, MutableMapping, Optional, Sequence, Set, Tuple

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd

try:
    from scipy.sparse.linalg import eigsh
except Exception:  # pragma: no cover - optional optimized path
    eigsh = None

try:
    from scipy.stats import wilcoxon
except Exception:  # pragma: no cover - paired tests become unavailable
    wilcoxon = None

try:
    from sklearn.metrics import average_precision_score, roc_auc_score
except Exception:  # pragma: no cover - ranking metrics become unavailable
    average_precision_score = None
    roc_auc_score = None


Edge = Tuple[Any, Any]
METHODS: Tuple[str, ...] = (
    "TotalCost",
    "MeanCost",
    "EdgeCount",
    "MSFCost",
    "SpectralLambda2",
    "LaplacianFrobenius",
    "d_H",
    "d_W",
    "d_rho",
    "DeltaTopo_MSF",
    "DeltaTopo_Rho",
)
CERTIFICATE_METHODS: Set[str] = {
    "d_H",
    "d_W",
    "d_rho",
    "DeltaTopo_MSF",
    "DeltaTopo_Rho",
}
PRIMARY_SCENARIOS: Tuple[str, ...] = (
    "random_edge_failure",
    "random_node_failure",
    "spatial_obstacle",
    "community_bridge_degradation",
    "regional_latency_shift",
    "progressive_regional_latency",
    "relay_failure",
    "virtual_drift",
)


# ---------------------------------------------------------------------------
# Configuration and progress reporting
# ---------------------------------------------------------------------------

@dataclass
class ExperimentConfig:
    """All scientifically relevant parameters are serialized with the results."""

    # Stream and evaluation
    T: int = 600
    warmup: int = 60
    horizon: int = 10
    runs: int = 30
    calibration_runs: int = 20
    n: int = 500
    avg_degree: int = 8

    # Virtual drift: stationary AR(1) around baseline physical costs
    sigma: float = 0.02
    phi: float = 0.60
    affected_noise_fraction: float = 0.10
    min_cost: float = 1e-4

    # Fair method-specific calibration
    calibration_mode: str = "far"  # "far" or "arl0"
    target_far_per_100: float = 0.50
    target_arl0: float = 300.0
    calibration_seed_offset: int = 900_000

    # Topological score
    alpha_H_msf: float = 0.70
    alpha_W_msf: float = 0.30
    alpha_H_rho: float = 0.60
    alpha_W_rho: float = 0.20
    alpha_R_rho: float = 0.20
    q_margin: int = 20
    rho_max: float = 2.0
    replacement_margin_mode: str = "cycle_proxy"  # "cycle_proxy" or "exact"
    tie_diagnostic_epsilon: float = 1e-3
    eps: float = 1e-9

    # Physical event generation (never conditioned on the MSF)
    event_edge_fraction: float = 0.08
    event_cost_multiplier: float = 1.80
    obstacle_radius: float = 0.18
    progressive_duration: int = 20
    relay_top_quantile: float = 0.15

    # Operational diagnostic
    consensus_steps: int = 25

    # Statistical reporting
    ci_level: float = 0.95
    bootstrap_samples: int = 500

    # Runtime and console behavior
    progress_every: int = 100
    log_level: str = "INFO"

    # Optional sensitivity study
    sensitivity_runs: int = 5
    sensitivity_scenario: str = "regional_latency_shift"
    sensitivity_grid: Dict[str, List[float]] = field(default_factory=lambda: {
        "sigma": [0.01, 0.02, 0.05],
        "event_cost_multiplier": [1.25, 1.80, 2.50],
        "alpha_H_msf": [0.40, 0.70, 0.90],
        "tie_diagnostic_epsilon": [1e-4, 1e-3, 1e-2],
    })

    def validate(self) -> None:
        if self.T <= self.warmup + 5:
            raise ValueError("T must exceed warmup by at least 5 time steps.")
        if not (0.0 <= self.phi < 1.0):
            raise ValueError("phi must satisfy 0 <= phi < 1 for stationary AR(1) drift.")
        if not (0.0 < self.affected_noise_fraction <= 1.0):
            raise ValueError("affected_noise_fraction must be in (0, 1].")
        if self.calibration_mode not in {"far", "arl0"}:
            raise ValueError("calibration_mode must be 'far' or 'arl0'.")
        if self.replacement_margin_mode not in {"cycle_proxy", "exact"}:
            raise ValueError("replacement_margin_mode must be 'cycle_proxy' or 'exact'.")
        if self.alpha_H_msf < 0 or self.alpha_W_msf < 0:
            raise ValueError("Strict score coefficients must be non-negative.")
        if abs(self.alpha_H_msf + self.alpha_W_msf - 1.0) > 1e-8:
            raise ValueError("alpha_H_msf + alpha_W_msf must equal 1.")
        if abs(self.alpha_H_rho + self.alpha_W_rho + self.alpha_R_rho - 1.0) > 1e-8:
            raise ValueError("Redundancy-aware coefficients must sum to 1.")
        if self.target_far_per_100 < 0 or self.target_far_per_100 >= 100:
            raise ValueError("target_far_per_100 must be in [0, 100).")


class ProgressReporter:
    """Small dependency-free progress logger with hierarchical labels."""

    def __init__(self, logger: logging.Logger, enabled: bool = True):
        self.logger = logger
        self.enabled = enabled
        self.started = time.perf_counter()

    def emit(self, scope: str, message: str, level: int = logging.INFO) -> None:
        if not self.enabled:
            return
        elapsed = time.perf_counter() - self.started
        self.logger.log(level, "[%s][%8.1fs] %s", scope, elapsed, message)

    def step(self, scope: str, current: int, total: int, message: str = "") -> None:
        if not self.enabled:
            return
        pct = 100.0 * current / max(total, 1)
        suffix = f" - {message}" if message else ""
        self.emit(scope, f"{current}/{total} ({pct:5.1f}%){suffix}")


def configure_logging(level: str) -> logging.Logger:
    logger = logging.getLogger("msf_watchdog")
    logger.handlers.clear()
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%H:%M:%S"))
    logger.addHandler(handler)
    logger.setLevel(getattr(logging, level.upper(), logging.INFO))
    logger.propagate = False
    return logger


# ---------------------------------------------------------------------------
# General graph utilities
# ---------------------------------------------------------------------------

def edge_key(u: Any, v: Any) -> Edge:
    """Return a deterministic undirected edge key, even for mixed node types."""
    return (u, v) if (str(u), type(u).__name__) <= (str(v), type(v).__name__) else (v, u)


def ensure_dir(path: os.PathLike[str] | str) -> Path:
    p = Path(path)
    p.mkdir(parents=True, exist_ok=True)
    return p

def atomic_write_text(path: Path, text: str) -> None:
    """Write a small checkpoint atomically so an interruption cannot leave a partial file."""
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def save_json_atomic(path: Path, payload: Mapping[str, Any]) -> None:
    """Atomically persist a JSON checkpoint."""
    atomic_write_text(path, json.dumps(payload, indent=2, sort_keys=True, default=str))


def checkpoint_signature(cfg: "ExperimentConfig", topologies: Sequence[str],
                         scenarios: Sequence[str], seed0: int) -> str:
    """Stable identity of a campaign; prevents accidental resume with incompatible settings."""
    payload = {
        "config": asdict(cfg),
        "topologies": list(topologies),
        "scenarios": list(scenarios),
        "seed0": int(seed0),
    }
    blob = json.dumps(payload, sort_keys=True, default=str).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def prepare_resume_state(
    outdir: Path,
    cfg: "ExperimentConfig",
    topologies: Sequence[str],
    scenarios: Sequence[str],
    seed0: int,
    resume: bool,
) -> Path:
    """Create/validate the persistent checkpoint directory for resumable execution."""
    checkpoint_dir = ensure_dir(outdir / "checkpoints")
    manifest = checkpoint_dir / "campaign_manifest.json"
    signature = checkpoint_signature(cfg, topologies, scenarios, seed0)

    if resume:
        if not manifest.exists():
            raise RuntimeError(
                f"--resume demandé mais aucun état de campagne n'existe dans {checkpoint_dir}. "
                "Lancez d'abord une campagne sans --resume."
            )
        saved = json.loads(manifest.read_text(encoding="utf-8"))
        if saved.get("signature") != signature:
            raise RuntimeError(
                "Le checkpoint existe mais sa configuration ne correspond pas à la campagne "
                "demandée. Utilisez un nouveau --outdir plutôt que de mélanger les expériences."
            )
    else:
        if manifest.exists():
            raise RuntimeError(
                f"Un checkpoint existe déjà dans {checkpoint_dir}. "
                "Pour continuer, utilisez --resume ; pour une nouvelle campagne, choisissez "
                "un autre --outdir."
            )
        save_json_atomic(
            manifest,
            {
                "signature": signature,
                "created_at": dt.datetime.now().isoformat(),
                "status": "running",
                "config": asdict(cfg),
                "topologies": list(topologies),
                "scenarios": list(scenarios),
                "seed0": int(seed0),
            },
        )
    return checkpoint_dir


def mark_stage(checkpoint_dir: Path, stage: str, status: str = "done") -> None:
    """Persist a small stage marker used to skip already completed post-processing."""
    save_json_atomic(
        checkpoint_dir / f"stage_{stage}.json",
        {"stage": stage, "status": status, "timestamp": dt.datetime.now().isoformat()},
    )


def graph_total_cost(G: nx.Graph) -> float:
    return float(sum(float(d.get("weight", d.get("cost", 1.0))) for _, _, d in G.edges(data=True)))


def graph_mean_cost(G: nx.Graph) -> float:
    return graph_total_cost(G) / max(G.number_of_edges(), 1)


def update_capacity_from_cost(G: nx.Graph, u: Any, v: Any, eps: float) -> None:
    """Maintain a distinct communication-capacity attribute from the MSF cost."""
    cost = float(G[u][v].get("weight", G[u][v].get("cost", 1.0)))
    G[u][v]["cost"] = cost
    G[u][v]["capacity"] = 1.0 / (cost + eps)


def _connect_components(G: nx.Graph, rng: np.random.Generator) -> None:
    """Connect generated components without consulting any MSF."""
    components = [list(c) for c in nx.connected_components(G)]
    for left, right in zip(components[:-1], components[1:]):
        u = left[int(rng.integers(len(left)))]
        v = right[int(rng.integers(len(right)))]
        G.add_edge(u, v)


def generate_graph(
    n: int,
    topology: str,
    avg_degree: int,
    rng: np.random.Generator,
    eps: float = 1e-9,
) -> nx.Graph:
    """Generate a connected weighted graph with physical positions and costs."""
    topology = topology.lower().strip()
    seed = int(rng.integers(1_000_000_000))

    if topology == "er":
        p = min(1.0, avg_degree / max(n - 1, 1))
        G = nx.erdos_renyi_graph(n, p, seed=seed)
    elif topology == "ba":
        m = min(max(1, avg_degree // 2), max(1, n - 1))
        G = nx.barabasi_albert_graph(n, m, seed=seed)
    elif topology == "ws":
        k = max(2, min(avg_degree + avg_degree % 2, n - 1))
        if k % 2:
            k -= 1
        G = nx.watts_strogatz_graph(n, max(2, k), 0.15, seed=seed)
    elif topology == "rgg":
        radius = min(0.95, math.sqrt(avg_degree / (math.pi * max(n, 1))) * 1.8)
        G = nx.random_geometric_graph(n, radius, seed=seed)
    else:
        raise ValueError(f"Unknown topology: {topology}")

    G.add_nodes_from(range(n))
    if G.number_of_edges() == 0:
        for u in range(n - 1):
            G.add_edge(u, u + 1)
    _connect_components(G, rng)

    # Non-geometric families receive fixed synthetic positions used only by
    # physical spatial event generators; these positions do not depend on MSF.
    existing_pos = nx.get_node_attributes(G, "pos")
    for node in G.nodes():
        if node not in existing_pos:
            G.nodes[node]["pos"] = (float(rng.random()), float(rng.random()))

    for u, v in G.edges():
        base_cost = float(rng.uniform(0.5, 1.5))
        G[u][v]["base_cost"] = base_cost
        G[u][v]["weight"] = base_cost
        G[u][v]["cost"] = base_cost
        G[u][v]["capacity"] = 1.0 / (base_cost + eps)

    return G


# ---------------------------------------------------------------------------
# Canonical MSF and margin diagnostics
# ---------------------------------------------------------------------------

class UnionFind:
    def __init__(self, nodes: Iterable[Any]):
        self.parent = {x: x for x in nodes}
        self.rank = {x: 0 for x in nodes}

    def find(self, x: Any) -> Any:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: Any, b: Any) -> bool:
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


def compute_canonical_msf(G: nx.Graph) -> Tuple[Set[Edge], float]:
    """Exact Kruskal MSF with deterministic lexicographic tie breaking."""
    uf = UnionFind(G.nodes())
    edges = sorted(
        G.edges(data=True),
        key=lambda x: (
            float(x[2].get("weight", x[2].get("cost", 1.0))),
            str(edge_key(x[0], x[1])[0]),
            str(edge_key(x[0], x[1])[1]),
        ),
    )
    forest: Set[Edge] = set()
    total = 0.0
    for u, v, data in edges:
        if uf.union(u, v):
            forest.add(edge_key(u, v))
            total += float(data.get("weight", data.get("cost", 1.0)))
    return forest, float(total)


def build_forest_graph(G: nx.Graph, forest_edges: Set[Edge]) -> nx.Graph:
    F = nx.Graph()
    F.add_nodes_from(G.nodes())
    for u, v in forest_edges:
        if G.has_edge(u, v):
            F.add_edge(u, v, weight=float(G[u][v].get("weight", 1.0)))
    return F


def max_edge_weight_on_path(F: nx.Graph, u: Any, v: Any) -> Optional[float]:
    if u not in F or v not in F or not nx.has_path(F, u, v):
        return None
    path = nx.shortest_path(F, u, v)
    if len(path) < 2:
        return None
    return float(max(float(F[a][b].get("weight", 1.0)) for a, b in zip(path[:-1], path[1:])))


def compute_cycle_margins(G: nx.Graph, forest_edges: Set[Edge]) -> List[Tuple[Edge, float]]:
    """
    Candidate replacement gap for every off-forest edge:
        gamma(e) = w(e) - max_{f in P_F(e)} w(f).

    Near-zero values expose quasi-ties and are reported as a diagnostic rather
    than silently resolved by lexicographic tie breaking.
    """
    F = build_forest_graph(G, forest_edges)
    margins: List[Tuple[Edge, float]] = []
    for u, v, data in G.edges(data=True):
        e = edge_key(u, v)
        if e in forest_edges:
            continue
        path_max = max_edge_weight_on_path(F, u, v)
        if path_max is None:
            continue
        gap = float(data.get("weight", 1.0)) - path_max
        margins.append((e, max(0.0, gap)))
    margins.sort(key=lambda item: item[1])
    return margins


def compute_exact_replacement_margins(
    G: nx.Graph, forest_edges: Set[Edge]
) -> List[Tuple[Edge, float]]:
    """Exact but expensive replacement margin for each forest edge."""
    F = build_forest_graph(G, forest_edges)
    margins: List[Tuple[Edge, float]] = []
    off_forest = [(a, b, d) for a, b, d in G.edges(data=True) if edge_key(a, b) not in forest_edges]

    for f in sorted(forest_edges, key=lambda e: (str(e[0]), str(e[1]))):
        u, v = f
        if not F.has_edge(u, v):
            continue
        w_f = float(F[u][v].get("weight", 1.0))
        F.remove_edge(u, v)
        comp = set(nx.node_connected_component(F, u))
        best: Optional[float] = None
        for a, b, data in off_forest:
            if (a in comp) ^ (b in comp):
                candidate = max(0.0, float(data.get("weight", 1.0)) - w_f)
                best = candidate if best is None else min(best, candidate)
        F.add_edge(u, v, weight=w_f)
        if best is not None:
            margins.append((f, float(best)))

    margins.sort(key=lambda item: item[1])
    return margins


def margin_profile(
    G: nx.Graph,
    forest_edges: Set[Edge],
    q: int,
    rho_max: float,
    mode: str = "cycle_proxy",
) -> Tuple[np.ndarray, float, float]:
    """
    Return the q smallest clipped margins, the minimum positive margin, and the
    fraction of monitored margins that are effectively near zero.
    """
    if mode == "exact":
        margins = compute_exact_replacement_margins(G, forest_edges)
    else:
        margins = compute_cycle_margins(G, forest_edges)

    values = [min(float(m), rho_max) for _, m in margins[:q]]
    while len(values) < q:
        values.append(rho_max)

    positive = [float(m) for _, m in margins if m > 0.0]
    gamma_min = min(positive) if positive else float("inf")
    return np.asarray(values, dtype=float), float(gamma_min), float(len([v for v in values if v <= 0.0]) / max(q, 1))


def compute_topological_features(
    G: nx.Graph,
    previous: Optional[Mapping[str, Any]],
    cfg: ExperimentConfig,
) -> Dict[str, Any]:
    forest, forest_cost = compute_canonical_msf(G)
    rho_vec, gamma_min, zero_margin_fraction = margin_profile(
        G,
        forest,
        cfg.q_margin,
        cfg.rho_max,
        cfg.replacement_margin_mode,
    )

    if previous is None:
        removed: Set[Edge] = set()
        added: Set[Edge] = set()
        d_h = d_w = d_rho = 0.0
    else:
        previous_forest = set(previous["F_edges"])
        removed = previous_forest - forest
        added = forest - previous_forest
        d_h = (len(removed) + len(added)) / (2.0 * max(len(forest), len(previous_forest), 1))
        d_w = min(
            1.0,
            abs(forest_cost - float(previous["W_F"])) / (abs(float(previous["W_F"])) + cfg.eps),
        )
        d_rho = float(
            min(
                1.0,
                np.linalg.norm(rho_vec - np.asarray(previous["rho_vec"]), ord=1)
                / (cfg.q_margin * cfg.rho_max + cfg.eps),
            )
        )

    delta_msf = cfg.alpha_H_msf * d_h + cfg.alpha_W_msf * d_w
    delta_rho = (
        cfg.alpha_H_rho * d_h
        + cfg.alpha_W_rho * d_w
        + cfg.alpha_R_rho * d_rho
    )
    near_tie = float(gamma_min <= cfg.tie_diagnostic_epsilon)

    return {
        "F_edges": forest,
        "W_F": float(forest_cost),
        "rho_vec": rho_vec,
        "gamma_min": float(gamma_min),
        "near_tie": near_tie,
        "zero_margin_fraction": zero_margin_fraction,
        "d_H": float(np.clip(d_h, 0.0, 1.0)),
        "d_W": float(np.clip(d_w, 0.0, 1.0)),
        "d_rho": float(np.clip(d_rho, 0.0, 1.0)),
        "delta_msf": float(np.clip(delta_msf, 0.0, 1.0)),
        "delta_rho": float(np.clip(delta_rho, 0.0, 1.0)),
        "S_minus": removed,
        "S_plus": added,
    }


# ---------------------------------------------------------------------------
# Stationary AR(1) drift and independent physical event generators
# ---------------------------------------------------------------------------

def initialize_noise_edges(
    G: nx.Graph, rng: np.random.Generator, fraction: float
) -> Set[Edge]:
    edges = [edge_key(u, v) for u, v in G.edges()]
    if not edges:
        return set()
    k = max(1, min(len(edges), int(round(fraction * len(edges)))))
    idx = rng.choice(len(edges), size=k, replace=False)
    return {edges[int(i)] for i in idx}


def apply_ar1_noise(
    G: nx.Graph,
    rng: np.random.Generator,
    cfg: ExperimentConfig,
    noise_state: MutableMapping[Edge, float],
    noise_edges: Set[Edge],
) -> None:
    """
    Apply stationary AR(1) noise around each edge's current physical baseline.

    Correct model:
        xi_e(t) = phi * xi_e(t-1) + eps_e(t)
        c_e(t)  = c_e^(base) + xi_e(t)

    The previous observed cost c_e(t-1) is deliberately not used as the base.
    """
    for u, v in list(G.edges()):
        e = edge_key(u, v)
        if e in noise_edges:
            previous_xi = float(noise_state.get(e, 0.0))
            xi = cfg.phi * previous_xi + float(rng.normal(0.0, cfg.sigma))
            noise_state[e] = xi
        else:
            xi = 0.0
            noise_state[e] = 0.0

        base_cost = float(G[u][v].get("base_cost", G[u][v].get("weight", 1.0)))
        observed = max(cfg.min_cost, base_cost + xi)
        G[u][v]["weight"] = observed
        update_capacity_from_cost(G, u, v, cfg.eps)


@dataclass
class EventPlan:
    scenario: str
    affected_edges: List[Edge] = field(default_factory=list)
    affected_nodes: List[Any] = field(default_factory=list)
    center: Optional[Tuple[float, float]] = None
    metadata: Dict[str, Any] = field(default_factory=dict)


def _edge_midpoint(G: nx.Graph, e: Edge) -> Tuple[float, float]:
    u, v = e
    pu = G.nodes[u].get("pos", (0.0, 0.0))
    pv = G.nodes[v].get("pos", (0.0, 0.0))
    return ((float(pu[0]) + float(pv[0])) / 2.0, (float(pu[1]) + float(pv[1])) / 2.0)


def _nearest_edges_to_center(
    G: nx.Graph,
    center: Tuple[float, float],
    k: int,
    radius: Optional[float] = None,
) -> List[Edge]:
    ranked: List[Tuple[float, Edge]] = []
    for u, v in G.edges():
        e = edge_key(u, v)
        x, y = _edge_midpoint(G, e)
        dist = math.hypot(x - center[0], y - center[1])
        if radius is None or dist <= radius:
            ranked.append((dist, e))
    if not ranked and radius is not None:
        return _nearest_edges_to_center(G, center, k, radius=None)
    ranked.sort(key=lambda item: item[0])
    return [e for _, e in ranked[: max(1, min(k, len(ranked)))]]


def sample_event_plan(
    G: nx.Graph,
    scenario: str,
    cfg: ExperimentConfig,
    rng: np.random.Generator,
) -> EventPlan:
    """
    Select a physical event without receiving or computing the MSF.

    This function's API intentionally contains no forest/features argument.
    """
    scenario = scenario.lower()
    edges = [edge_key(u, v) for u, v in G.edges()]
    k = max(1, min(len(edges), int(round(cfg.event_edge_fraction * max(len(edges), 1)))))

    if scenario == "virtual_drift":
        return EventPlan(scenario=scenario)

    if scenario == "random_edge_failure":
        idx = rng.choice(len(edges), size=k, replace=False)
        return EventPlan(scenario, affected_edges=[edges[int(i)] for i in idx])

    if scenario == "random_node_failure":
        candidates = [u for u in G.nodes() if G.degree(u) > 0]
        node = candidates[int(rng.integers(len(candidates)))]
        affected = [edge_key(node, v) for v in list(G.neighbors(node))]
        return EventPlan(scenario, affected_edges=affected, affected_nodes=[node])

    if scenario in {"spatial_obstacle", "regional_latency_shift", "progressive_regional_latency"}:
        center = (float(rng.random()), float(rng.random()))
        selected = _nearest_edges_to_center(G, center, k, cfg.obstacle_radius)
        return EventPlan(scenario, affected_edges=selected, center=center)

    if scenario == "community_bridge_degradation":
        # The geometric half-plane partition is fixed independently of the MSF.
        cross = []
        for e in edges:
            u, v = e
            xu = float(G.nodes[u].get("pos", (0.0, 0.0))[0])
            xv = float(G.nodes[v].get("pos", (0.0, 0.0))[0])
            if (xu < 0.5) != (xv < 0.5):
                cross.append(e)
        pool = cross if cross else edges
        kk = max(1, min(k, len(pool)))
        idx = rng.choice(len(pool), size=kk, replace=False)
        return EventPlan(scenario, affected_edges=[pool[int(i)] for i in idx])

    if scenario == "relay_failure":
        degrees = sorted(G.degree(), key=lambda item: item[1], reverse=True)
        top_k = max(1, int(math.ceil(cfg.relay_top_quantile * len(degrees))))
        node = degrees[int(rng.integers(top_k))][0]
        affected = [edge_key(node, v) for v in list(G.neighbors(node))]
        return EventPlan(scenario, affected_edges=affected, affected_nodes=[node])

    raise ValueError(f"Unknown scenario: {scenario}")


def _set_degraded_base_cost(G: nx.Graph, e: Edge, factor: float, cfg: ExperimentConfig) -> None:
    u, v = e
    if not G.has_edge(u, v):
        return
    old_base = float(G[u][v].get("base_cost", G[u][v].get("weight", 1.0)))
    G[u][v]["base_cost"] = max(cfg.min_cost, old_base * factor)
    xi = float(G[u][v].get("weight", old_base)) - old_base
    G[u][v]["weight"] = max(cfg.min_cost, float(G[u][v]["base_cost"]) + xi)
    update_capacity_from_cost(G, u, v, cfg.eps)


def apply_abrupt_event(G: nx.Graph, plan: EventPlan, cfg: ExperimentConfig) -> None:
    """Apply an already sampled event plan; no MSF is consulted."""
    if plan.scenario in {"random_edge_failure", "spatial_obstacle"}:
        for u, v in plan.affected_edges:
            if G.has_edge(u, v):
                G.remove_edge(u, v)
    elif plan.scenario in {"random_node_failure", "relay_failure"}:
        for node in plan.affected_nodes:
            if node in G:
                G.remove_node(node)
    elif plan.scenario in {"community_bridge_degradation", "regional_latency_shift"}:
        for e in plan.affected_edges:
            _set_degraded_base_cost(G, e, cfg.event_cost_multiplier, cfg)
    elif plan.scenario == "virtual_drift":
        return
    elif plan.scenario == "progressive_regional_latency":
        return
    else:
        raise ValueError(f"Unsupported abrupt event: {plan.scenario}")


def apply_progressive_event_step(G: nx.Graph, plan: EventPlan, cfg: ExperimentConfig) -> None:
    per_step = cfg.event_cost_multiplier ** (1.0 / max(cfg.progressive_duration, 1))
    for e in plan.affected_edges:
        _set_degraded_base_cost(G, e, per_step, cfg)


# ---------------------------------------------------------------------------
# Scalar, spectral, and operational diagnostics
# ---------------------------------------------------------------------------

def safe_relative_change(current: float, previous: float, eps: float) -> float:
    return float(min(1.0, abs(current - previous) / (abs(previous) + eps)))


def capacity_laplacian(G: nx.Graph, nodes: Sequence[Any]):
    try:
        return nx.laplacian_matrix(G, nodelist=list(nodes), weight="capacity").astype(float)
    except Exception:
        return None


def algebraic_connectivity_capacity(G: nx.Graph) -> float:
    if G.number_of_nodes() < 2 or G.number_of_edges() == 0 or not nx.is_connected(G):
        return 0.0
    nodes = sorted(G.nodes(), key=str)
    try:
        L = capacity_laplacian(G, nodes)
        if L is None:
            return 0.0
        if eigsh is not None and len(nodes) > 50:
            vals = np.sort(np.real(eigsh(L, k=2, which="SM", return_eigenvectors=False)))
        else:
            vals = np.sort(np.real(np.linalg.eigvalsh(L.toarray())))
        return float(max(0.0, vals[1]))
    except Exception:
        return 0.0


def laplacian_frobenius_change(current_L, previous_L, eps: float) -> float:
    if current_L is None or previous_L is None or current_L.shape != previous_L.shape:
        return 0.0
    try:
        diff = current_L - previous_L
        num = float(np.sqrt(diff.multiply(diff).sum()))
        den = float(np.sqrt(previous_L.multiply(previous_L).sum())) + eps
        return float(min(1.0, num / den))
    except Exception:
        A = current_L.toarray()
        B = previous_L.toarray()
        return float(min(1.0, np.linalg.norm(A - B, ord="fro") / (np.linalg.norm(B, ord="fro") + eps)))


def consensus_error_ratio(
    G: nx.Graph,
    initial_values: Mapping[Any, float],
    steps: int,
    eps: float,
) -> float:
    """
    Simulate lazy capacity-weighted averaging and return final/initial variance.

    A ratio near zero indicates fast agreement; a large ratio indicates poor or
    disconnected communication.  This is an operational diagnostic, not a
    component of the detector.
    """
    nodes = sorted(G.nodes(), key=str)
    if len(nodes) < 2:
        return 0.0
    x = np.asarray([float(initial_values.get(u, 0.0)) for u in nodes], dtype=float)
    initial_var = float(np.var(x))
    if initial_var <= eps:
        return 0.0

    A = nx.to_numpy_array(G, nodelist=nodes, weight="capacity", dtype=float)
    degrees = A.sum(axis=1)
    P = np.zeros_like(A)
    valid = degrees > eps
    P[valid, :] = A[valid, :] / degrees[valid, None]
    P[~valid, ~valid] = 1.0
    P = 0.5 * np.eye(len(nodes)) + 0.5 * P

    for _ in range(max(1, steps)):
        x = P @ x
    return float(np.var(x) / (initial_var + eps))


# ---------------------------------------------------------------------------
# Simulation
# ---------------------------------------------------------------------------

def _new_score_arrays(T: int) -> Dict[str, np.ndarray]:
    return {method: np.zeros(T + 1, dtype=float) for method in METHODS}


def simulate_one_run(
    n: int,
    topology: str,
    scenario: str,
    cfg: ExperimentConfig,
    seed: int,
    t_star: Optional[int] = None,
    reporter: Optional[ProgressReporter] = None,
    run_label: str = "",
) -> Dict[str, Any]:
    """Simulate one no-event or event stream and return raw score trajectories."""
    rng = np.random.default_rng(seed)
    no_event = scenario == "virtual_drift"
    if no_event:
        t_star = None
    elif t_star is None:
        low = max(cfg.warmup + 20, int(0.30 * cfg.T))
        high = max(low + 1, min(cfg.T - cfg.horizon - 2, int(0.70 * cfg.T)))
        t_star = int(rng.integers(low, high + 1))

    G = generate_graph(n, topology, cfg.avg_degree, rng, cfg.eps)
    noise_edges = initialize_noise_edges(G, rng, cfg.affected_noise_fraction)
    noise_state: Dict[Edge, float] = {}

    initial_nodes = sorted(G.nodes(), key=str)
    initial_values = {u: float(rng.normal()) for u in initial_nodes}

    previous_features = compute_topological_features(G, None, cfg)
    previous_total = graph_total_cost(G)
    previous_mean = graph_mean_cost(G)
    previous_edge_count = G.number_of_edges()
    previous_msf_cost = float(previous_features["W_F"])
    previous_lambda2 = algebraic_connectivity_capacity(G)
    previous_L = capacity_laplacian(G, sorted(G.nodes(), key=str))

    scores = _new_score_arrays(cfg.T)
    components = {
        "d_H": np.zeros(cfg.T + 1),
        "d_W": np.zeros(cfg.T + 1),
        "d_rho": np.zeros(cfg.T + 1),
        "delta_msf": np.zeros(cfg.T + 1),
        "delta_rho": np.zeros(cfg.T + 1),
        "gamma_min": np.full(cfg.T + 1, np.nan),
        "near_tie": np.zeros(cfg.T + 1),
    }
    certificates: Dict[int, Set[Edge]] = {}
    impact_truth_by_time: Dict[int, Set[Edge]] = {}
    event_plan: Optional[EventPlan] = None
    pre_event_forest: Set[Edge] = set()
    impact_truth_at_event: Set[Edge] = set()
    pre_consensus = post_consensus = np.nan
    pre_components = post_components = np.nan

    for t in range(1, cfg.T + 1):
        apply_ar1_noise(G, rng, cfg, noise_state, noise_edges)

        # Event plans are generated from the physical graph only.  The pre-event
        # MSF is computed afterward solely for post-hoc visibility stratification.
        if t_star is not None and t == t_star:
            event_plan = sample_event_plan(G, scenario, cfg, rng)
            pre_same_snapshot = compute_topological_features(G, None, cfg)
            pre_event_forest = set(pre_same_snapshot["F_edges"])
            pre_consensus = consensus_error_ratio(G, initial_values, cfg.consensus_steps, cfg.eps)
            pre_components = float(nx.number_connected_components(G))

            if scenario != "progressive_regional_latency":
                apply_abrupt_event(G, event_plan, cfg)
                post_same_snapshot = compute_topological_features(G, None, cfg)
                impact_truth_at_event = (
                    pre_event_forest.symmetric_difference(set(post_same_snapshot["F_edges"]))
                )
                impact_truth_by_time[t] = set(impact_truth_at_event)
                post_consensus = consensus_error_ratio(G, initial_values, cfg.consensus_steps, cfg.eps)
                post_components = float(nx.number_connected_components(G))

        if (
            t_star is not None
            and scenario == "progressive_regional_latency"
            and event_plan is not None
            and t_star <= t < t_star + cfg.progressive_duration
        ):
            before_step = compute_topological_features(G, None, cfg)
            apply_progressive_event_step(G, event_plan, cfg)
            after_step = compute_topological_features(G, None, cfg)
            impact_truth_by_time[t] = set(before_step["F_edges"]).symmetric_difference(
                set(after_step["F_edges"])
            )
            impact_truth_at_event |= impact_truth_by_time[t]
            if t == t_star:
                post_consensus = consensus_error_ratio(G, initial_values, cfg.consensus_steps, cfg.eps)
                post_components = float(nx.number_connected_components(G))

        current_features = compute_topological_features(G, previous_features, cfg)
        certificates[t] = set(current_features["S_minus"]) | set(current_features["S_plus"])

        total_cost = graph_total_cost(G)
        mean_cost = graph_mean_cost(G)
        edge_count = G.number_of_edges()
        msf_cost = float(current_features["W_F"])
        lambda2 = algebraic_connectivity_capacity(G)
        nodes_now = sorted(G.nodes(), key=str)
        current_L = capacity_laplacian(G, nodes_now)
        lap_change = 0.0
        if previous_L is not None and current_L is not None and previous_L.shape == current_L.shape:
            lap_change = laplacian_frobenius_change(current_L, previous_L, cfg.eps)

        scores["TotalCost"][t] = safe_relative_change(total_cost, previous_total, cfg.eps)
        scores["MeanCost"][t] = safe_relative_change(mean_cost, previous_mean, cfg.eps)
        scores["EdgeCount"][t] = safe_relative_change(float(edge_count), float(previous_edge_count), cfg.eps)
        scores["MSFCost"][t] = safe_relative_change(msf_cost, previous_msf_cost, cfg.eps)
        scores["SpectralLambda2"][t] = safe_relative_change(lambda2, previous_lambda2, cfg.eps)
        scores["LaplacianFrobenius"][t] = lap_change
        scores["d_H"][t] = current_features["d_H"]
        scores["d_W"][t] = current_features["d_W"]
        scores["d_rho"][t] = current_features["d_rho"]
        scores["DeltaTopo_MSF"][t] = current_features["delta_msf"]
        scores["DeltaTopo_Rho"][t] = current_features["delta_rho"]

        for key in ("d_H", "d_W", "d_rho"):
            components[key][t] = current_features[key]
        components["delta_msf"][t] = current_features["delta_msf"]
        components["delta_rho"][t] = current_features["delta_rho"]
        components["gamma_min"][t] = current_features["gamma_min"]
        components["near_tie"][t] = current_features["near_tie"]

        previous_features = current_features
        previous_total = total_cost
        previous_mean = mean_cost
        previous_edge_count = edge_count
        previous_msf_cost = msf_cost
        previous_lambda2 = lambda2
        previous_L = current_L

        if reporter is not None and cfg.progress_every > 0:
            if t == 1 or t == cfg.T or t % cfg.progress_every == 0:
                reporter.step(
                    "STEP",
                    t,
                    cfg.T,
                    f"{run_label} score={scores['DeltaTopo_MSF'][t]:.4f}",
                )

    physical_edges = set(event_plan.affected_edges) if event_plan is not None else set()
    physical_nodes = list(event_plan.affected_nodes) if event_plan is not None else []
    touches_msf = bool(physical_edges & pre_event_forest) if t_star is not None else False
    changes_msf = bool(impact_truth_at_event)

    return {
        "scores": scores,
        "components": components,
        "t_star": t_star,
        "scenario": scenario,
        "topology": topology,
        "seed": seed,
        "certificates": certificates,
        "physical_edges": physical_edges,
        "physical_nodes": physical_nodes,
        "impact_truth_by_time": impact_truth_by_time,
        "impact_truth_at_event": impact_truth_at_event,
        "touches_pre_event_msf": touches_msf,
        "event_changes_msf": changes_msf,
        "pre_event_forest": pre_event_forest,
        "consensus_error_pre": pre_consensus,
        "consensus_error_post": post_consensus,
        "consensus_degradation": (
            float(post_consensus / (pre_consensus + cfg.eps))
            if np.isfinite(pre_consensus) and np.isfinite(post_consensus)
            else np.nan
        ),
        "components_pre": pre_components,
        "components_post": post_components,
    }


# ---------------------------------------------------------------------------
# Independent calibration
# ---------------------------------------------------------------------------

def _monitoring_scores(out: Mapping[str, Any], method: str, cfg: ExperimentConfig) -> np.ndarray:
    return np.asarray(out["scores"][method][cfg.warmup : cfg.T + 1], dtype=float)


def _far_per_100_from_sequences(sequences: Sequence[np.ndarray], threshold: float) -> float:
    total = sum(len(s) for s in sequences)
    exceed = sum(int(np.sum(np.asarray(s) > threshold)) for s in sequences)
    return 100.0 * exceed / max(total, 1)


def _censored_arl0(sequences: Sequence[np.ndarray], threshold: float) -> float:
    lengths = []
    for seq in sequences:
        hits = np.flatnonzero(np.asarray(seq) > threshold)
        lengths.append(float(hits[0] + 1) if len(hits) else float(len(seq) + 1))
    return float(np.mean(lengths)) if lengths else np.nan


def choose_calibration_threshold(
    sequences: Sequence[np.ndarray],
    cfg: ExperimentConfig,
) -> Tuple[float, Dict[str, float]]:
    pooled = np.concatenate([np.asarray(s, dtype=float) for s in sequences if len(s)])
    pooled = pooled[np.isfinite(pooled)]
    if len(pooled) == 0:
        return float("inf"), {"achieved_far_per_100": 0.0, "achieved_arl0_censored": np.nan}

    if cfg.calibration_mode == "far":
        per_step_probability = cfg.target_far_per_100 / 100.0
        q = float(np.clip(1.0 - per_step_probability, 0.0, 1.0))
        try:
            threshold = float(np.quantile(pooled, q, method="higher"))
        except TypeError:  # NumPy < 1.22 compatibility
            threshold = float(np.quantile(pooled, q, interpolation="higher"))
    else:
        # Candidate search directly targets censored ARL0 on independent streams.
        quantiles = np.unique(np.quantile(pooled, np.linspace(0.50, 1.0, 501)))
        candidates = np.concatenate(([-np.inf], quantiles, [np.inf]))
        arls = np.asarray([_censored_arl0(sequences, float(th)) for th in candidates])
        threshold = float(candidates[int(np.nanargmin(np.abs(arls - cfg.target_arl0)))])

    achieved_far = _far_per_100_from_sequences(sequences, threshold)
    achieved_arl = _censored_arl0(sequences, threshold)
    return threshold, {
        "achieved_far_per_100": float(achieved_far),
        "achieved_arl0_censored": float(achieved_arl),
    }


def calibrate_all_methods(
    topologies: Sequence[str],
    cfg: ExperimentConfig,
    reporter: ProgressReporter,
    checkpoint_dir: Optional[Path] = None,
    resume: bool = False,
) -> Tuple[Dict[Tuple[str, str], float], pd.DataFrame]:
    thresholds: Dict[Tuple[str, str], float] = {}
    rows: List[Dict[str, Any]] = []

    reporter.emit(
        "CALIBRATION",
        f"Independent no-event calibration: {cfg.calibration_runs} runs/topology, "
        f"mode={cfg.calibration_mode}.",
    )
    for ti, topology in enumerate(topologies, start=1):
        reporter.step("CALIBRATION", ti, len(topologies), f"topology={topology}")
        checkpoint_file = (
            checkpoint_dir / f"calibration_{topology}.json"
            if checkpoint_dir is not None else None
        )
        if resume and checkpoint_file is not None and checkpoint_file.exists():
            saved = json.loads(checkpoint_file.read_text(encoding="utf-8"))
            reporter.emit(
                "CAL-RESUME",
                f"Reprise: calibration déjà terminée pour topology={topology}; "
                f"{len(saved.get('methods', []))} méthodes restaurées.",
            )
            for item in saved["methods"]:
                thresholds[(topology, item["method"])] = float(item["threshold"])
                rows.append(item)
            continue

        outputs = []
        for r in range(cfg.calibration_runs):
            seed = cfg.calibration_seed_offset + 10_000 * ti + r
            run_checkpoint = (
                checkpoint_dir / f"calibration_stream_{topology}_{r:05d}.npz"
                if checkpoint_dir is not None else None
            )
            if resume and run_checkpoint is not None and run_checkpoint.exists():
                data = np.load(run_checkpoint)
                scores = {method: np.asarray(data[method], dtype=float) for method in METHODS}
                outputs.append({"scores": scores})
                reporter.step(
                    "CAL-RUN-RESUME",
                    r + 1,
                    cfg.calibration_runs,
                    f"restored topology={topology} seed={seed}",
                )
                continue

            reporter.step(
                "CAL-RUN",
                r + 1,
                cfg.calibration_runs,
                f"topology={topology} seed={seed}",
            )
            simulated = simulate_one_run(
                cfg.n,
                topology,
                "virtual_drift",
                cfg,
                seed,
                reporter=None,
                run_label=f"calibration {topology} {r + 1}",
            )
            outputs.append(simulated)

            if run_checkpoint is not None:
                tmp = run_checkpoint.with_name(run_checkpoint.stem + ".tmp.npz")
                np.savez_compressed(tmp, **{
                    method: np.asarray(simulated["scores"][method], dtype=float)
                    for method in METHODS
                })
                os.replace(tmp, run_checkpoint)
                reporter.emit(
                    "CAL-CHECKPOINT",
                    f"stream saved: {run_checkpoint.name}",
                    logging.INFO,
                )

        topology_rows = []
        for method in METHODS:
            sequences = [_monitoring_scores(out, method, cfg) for out in outputs]
            threshold, achieved = choose_calibration_threshold(sequences, cfg)
            thresholds[(topology, method)] = threshold
            item = {
                "topology": topology,
                "method": method,
                "threshold": threshold,
                "calibration_mode": cfg.calibration_mode,
                "target_far_per_100": cfg.target_far_per_100,
                "target_arl0": cfg.target_arl0,
                "n_calibration_runs": cfg.calibration_runs,
                **achieved,
            }
            rows.append(item)
            topology_rows.append(item)
            reporter.emit(
                "CAL-METHOD",
                f"{topology}/{method}: threshold={threshold:.6g}, "
                f"FAR/100={achieved['achieved_far_per_100']:.3f}, "
                f"ARL0(cens.)={achieved['achieved_arl0_censored']:.1f}",
                logging.INFO,
            )
        if checkpoint_file is not None:
            save_json_atomic(
                checkpoint_file,
                {
                    "topology": topology,
                    "completed": True,
                    "timestamp": dt.datetime.now().isoformat(),
                    "methods": topology_rows,
                },
            )
            reporter.emit("CAL-CHECKPOINT", f"Checkpoint écrit: {checkpoint_file.name}")

    return thresholds, pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# One-shot evaluation and localization
# ---------------------------------------------------------------------------

def localization_metrics(predicted: Set[Edge], truth: Set[Edge], eps: float) -> Dict[str, float]:
    pred = {edge_key(*e) for e in predicted}
    ref = {edge_key(*e) for e in truth}
    if not ref:
        return {"precision": np.nan, "recall": np.nan, "f1": np.nan}
    tp = len(pred & ref)
    precision = tp / (len(pred) + eps)
    recall = tp / (len(ref) + eps)
    f1 = 2.0 * precision * recall / (precision + recall + eps)
    return {"precision": float(precision), "recall": float(recall), "f1": float(f1)}


def ranking_metrics(scores: np.ndarray, t_star: Optional[int], cfg: ExperimentConfig) -> Tuple[float, float]:
    if t_star is None:
        return np.nan, np.nan
    labels = np.zeros(cfg.T + 1, dtype=int)
    labels[t_star : min(cfg.T + 1, t_star + cfg.horizon + 1)] = 1
    y = labels[cfg.warmup : cfg.T + 1]
    s = scores[cfg.warmup : cfg.T + 1]
    if len(np.unique(y)) < 2:
        return np.nan, np.nan
    auroc = float(roc_auc_score(y, s)) if roc_auc_score is not None else np.nan
    auprc = float(average_precision_score(y, s)) if average_precision_score is not None else np.nan
    return auroc, auprc


def evaluate_method(
    out: Mapping[str, Any],
    method: str,
    threshold: float,
    cfg: ExperimentConfig,
) -> Dict[str, Any]:
    scores = np.asarray(out["scores"][method], dtype=float)
    monitored = np.arange(cfg.warmup, cfg.T + 1)
    exceedances = monitored[scores[monitored] > threshold]
    first_alarm = int(exceedances[0]) if len(exceedances) else None
    t_star = out["t_star"]

    if t_star is None:
        false_alarm_rate = 100.0 * len(exceedances) / max(len(monitored), 1)
        run_length = (
            float(first_alarm - cfg.warmup + 1)
            if first_alarm is not None
            else float(len(monitored) + 1)
        )
        outcome = "false_alarm" if first_alarm is not None else "no_alarm"
        false_before = np.nan
        detected = np.nan
        delay = np.nan
        penalized_delay = np.nan
        pre_event_far = np.nan
    else:
        pre_times = monitored[monitored < t_star]
        pre_exceed = pre_times[scores[pre_times] > threshold]
        pre_event_far = 100.0 * len(pre_exceed) / max(len(pre_times), 1)
        false_before = float(first_alarm is not None and first_alarm < t_star)

        # One-shot rule: a pre-event false alarm terminates the run.
        if first_alarm is None:
            outcome = "miss"
            detected = 0.0
            delay = np.nan
            penalized_delay = float(cfg.horizon + 1)
        elif first_alarm < t_star:
            outcome = "false_alarm_before_event"
            detected = 0.0
            delay = np.nan
            penalized_delay = float(cfg.horizon + 1)
        else:
            raw_delay = first_alarm - t_star
            if raw_delay <= cfg.horizon:
                outcome = "detected"
                detected = 1.0
                delay = float(raw_delay)
                penalized_delay = float(raw_delay)
            else:
                outcome = "late_alarm"
                detected = 0.0
                delay = np.nan
                penalized_delay = float(cfg.horizon + 1)
        false_alarm_rate = np.nan
        run_length = np.nan

    valid_detection = bool(t_star is not None and outcome == "detected")
    if valid_detection and method in CERTIFICATE_METHODS and first_alarm is not None:
        predicted_certificate = set(out["certificates"].get(first_alarm, set()))
    else:
        predicted_certificate = set()

    if valid_detection and method in CERTIFICATE_METHODS:
        physical = localization_metrics(
            predicted_certificate,
            set(out.get("physical_edges", set())),
            cfg.eps,
        )
        impact = localization_metrics(
            predicted_certificate,
            set(out.get("impact_truth_at_event", set())),
            cfg.eps,
        )
    else:
        physical = {"precision": np.nan, "recall": np.nan, "f1": np.nan}
        impact = {"precision": np.nan, "recall": np.nan, "f1": np.nan}
    auroc, auprc = ranking_metrics(scores, t_star, cfg)

    return {
        "method": method,
        "scenario": out["scenario"],
        "topology": out["topology"],
        "seed": out["seed"],
        "threshold": threshold,
        "outcome": outcome,
        "first_alarm": first_alarm,
        f"TPR@{cfg.horizon}": detected,
        "ADD": delay,
        "ADD_penalized": penalized_delay,
        "FalseAlarmBeforeEvent": false_before,
        "PreEventFAR/100": pre_event_far,
        "NoEventFAR/100": false_alarm_rate,
        "NoEventPFA": float(first_alarm is not None) if t_star is None else np.nan,
        "ARL0_censored": run_length,
        "AUROC": auroc,
        "AUPRC": auprc,
        "PhysicalLocPrecision": physical["precision"],
        "PhysicalLocRecall": physical["recall"],
        "PhysicalLocF1": physical["f1"],
        "ImpactLocPrecision": impact["precision"],
        "ImpactLocRecall": impact["recall"],
        "ImpactLocF1": impact["f1"],
        "CertificateSize": float(len(predicted_certificate)),
        "PhysicalTruthSize": float(len(out.get("physical_edges", set()))),
        "ImpactTruthSize": float(len(out.get("impact_truth_at_event", set()))),
        "TouchesPreEventMSF": float(bool(out.get("touches_pre_event_msf", False))),
        "EventChangesMSF": float(bool(out.get("event_changes_msf", False))),
        "NearTieRate": float(np.nanmean(out["components"]["near_tie"][cfg.warmup :])),
        "MinGammaObserved": float(np.nanmin(out["components"]["gamma_min"][cfg.warmup :])),
        "ConsensusErrorPre": out.get("consensus_error_pre", np.nan),
        "ConsensusErrorPost": out.get("consensus_error_post", np.nan),
        "ConsensusDegradation": out.get("consensus_degradation", np.nan),
        "ComponentsPre": out.get("components_pre", np.nan),
        "ComponentsPost": out.get("components_post", np.nan),
        "t_star": t_star,
    }


def benchmark(
    scenarios: Sequence[str],
    topologies: Sequence[str],
    thresholds: Mapping[Tuple[str, str], float],
    cfg: ExperimentConfig,
    reporter: ProgressReporter,
    seed0: int = 10_000,
    checkpoint_dir: Optional[Path] = None,
    resume: bool = False,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    representative: Dict[str, Any] = {}
    total_runs = len(scenarios) * len(topologies) * cfg.runs
    run_counter = 0

    checkpoint_file = checkpoint_dir / "benchmark_rows.csv" if checkpoint_dir is not None else None
    completed_keys: Set[Tuple[str, str, int]] = set()
    if resume and checkpoint_file is not None and checkpoint_file.exists():
        previous = pd.read_csv(checkpoint_file)
        if not previous.empty:
            rows.extend(previous.to_dict("records"))
            completed_keys = {
                (str(r["scenario"]), str(r["topology"]), int(r["run"]))
                for _, r in previous.drop_duplicates(["scenario", "topology", "run"]).iterrows()
            }
        reporter.emit(
            "RESUME",
            f"Checkpoint benchmark restauré: {len(completed_keys)} streams déjà terminés; "
            f"{total_runs - len(completed_keys)} restent à exécuter.",
        )

    reporter.emit(
        "BENCHMARK",
        f"Starting/resuming {total_runs} evaluation streams ({len(scenarios)} scenarios, "
        f"{len(topologies)} topologies, {cfg.runs} runs/cell).",
    )
    for si, scenario in enumerate(scenarios):
        reporter.emit("SCENARIO", f"{si + 1}/{len(scenarios)} {scenario}")
        for ti, topology in enumerate(topologies):
            reporter.emit("TOPOLOGY", f"{scenario}: {ti + 1}/{len(topologies)} {topology}")
            for r in range(cfg.runs):
                run_counter += 1
                key = (scenario, topology, r)
                if key in completed_keys:
                    reporter.step(
                        "RUN-SKIP",
                        run_counter,
                        total_runs,
                        f"already complete: scenario={scenario} topology={topology} "
                        f"replicate={r + 1}/{cfg.runs}",
                    )
                    continue

                seed = seed0 + 100_000 * si + 10_000 * ti + r
                reporter.step(
                    "RUN",
                    run_counter,
                    total_runs,
                    f"scenario={scenario} topology={topology} replicate={r + 1}/{cfg.runs}",
                )
                out = simulate_one_run(
                    cfg.n,
                    topology,
                    scenario,
                    cfg,
                    seed,
                    reporter=reporter if cfg.progress_every > 0 else None,
                    run_label=f"{scenario}/{topology}/r{r + 1}",
                )
                if not representative and scenario != "virtual_drift":
                    representative = out
                for method in METHODS:
                    row = evaluate_method(out, method, thresholds[(topology, method)], cfg)
                    row["run"] = r
                    rows.append(row)

                # Atomic per-stream checkpoint: if the machine is interrupted here,
                # all completed streams remain available and the current stream is
                # simply repeated at the next --resume launch.
                if checkpoint_file is not None:
                    checkpoint_df = pd.DataFrame(rows)
                    tmp = checkpoint_file.with_suffix(".csv.tmp")
                    checkpoint_df.to_csv(tmp, index=False)
                    os.replace(tmp, checkpoint_file)
                    reporter.emit(
                        "CHECKPOINT",
                        f"benchmark checkpoint saved after {scenario}/{topology}/r{r + 1}",
                        logging.INFO,
                    )

    return pd.DataFrame(rows), representative


# ---------------------------------------------------------------------------
# Statistical summaries and paired comparisons
# ---------------------------------------------------------------------------

def _bootstrap_ci(values: np.ndarray, cfg: ExperimentConfig, seed: int = 20260807) -> Tuple[float, float, float]:
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return np.nan, np.nan, np.nan
    mean = float(np.mean(vals))
    if len(vals) == 1 or cfg.bootstrap_samples <= 1:
        return mean, mean, mean
    rng = np.random.default_rng(seed)
    draws = rng.choice(vals, size=(cfg.bootstrap_samples, len(vals)), replace=True).mean(axis=1)
    alpha = 1.0 - cfg.ci_level
    return mean, float(np.quantile(draws, alpha / 2.0)), float(np.quantile(draws, 1.0 - alpha / 2.0))


def aggregate_results(df: pd.DataFrame, cfg: ExperimentConfig) -> pd.DataFrame:
    metrics = [
        "AUROC",
        "AUPRC",
        f"TPR@{cfg.horizon}",
        "ADD",
        "ADD_penalized",
        "FalseAlarmBeforeEvent",
        "PreEventFAR/100",
        "NoEventFAR/100",
        "NoEventPFA",
        "ARL0_censored",
        "PhysicalLocF1",
        "ImpactLocF1",
        "CertificateSize",
        "NearTieRate",
        "MinGammaObserved",
        "ConsensusDegradation",
    ]
    rows: List[Dict[str, Any]] = []
    for keys, sub in df.groupby(["scenario", "topology", "method"], dropna=False):
        scenario, topology, method = keys
        for metric in metrics:
            if metric not in sub:
                continue
            mean, lo, hi = _bootstrap_ci(sub[metric].to_numpy(dtype=float), cfg)
            rows.append(
                {
                    "scenario": scenario,
                    "topology": topology,
                    "method": method,
                    "metric": metric,
                    "mean": mean,
                    "ci_low": lo,
                    "ci_high": hi,
                    "n": int(np.sum(np.isfinite(sub[metric].to_numpy(dtype=float)))),
                    "formatted": (
                        "N.A."
                        if not np.isfinite(mean)
                        else f"{mean:.4f} [{lo:.4f}, {hi:.4f}]"
                    ),
                }
            )
    return pd.DataFrame(rows)


def paired_tests_vs_msf(df: pd.DataFrame, cfg: ExperimentConfig) -> pd.DataFrame:
    if wilcoxon is None:
        return pd.DataFrame(
            [{"status": "scipy.stats.wilcoxon unavailable; paired tests were not computed."}]
        )

    metrics = [f"TPR@{cfg.horizon}", "ADD_penalized", "FalseAlarmBeforeEvent"]
    rows: List[Dict[str, Any]] = []
    key_cols = ["scenario", "topology", "run"]
    reference = df[df["method"] == "DeltaTopo_MSF"]

    for (scenario, topology), ref_group in reference.groupby(["scenario", "topology"]):
        for method in METHODS:
            if method == "DeltaTopo_MSF":
                continue
            comp = df[
                (df["scenario"] == scenario)
                & (df["topology"] == topology)
                & (df["method"] == method)
            ]
            merged = ref_group.merge(comp, on=key_cols, suffixes=("_msf", "_other"))
            for metric in metrics:
                a = merged[f"{metric}_msf"].to_numpy(dtype=float)
                b = merged[f"{metric}_other"].to_numpy(dtype=float)
                mask = np.isfinite(a) & np.isfinite(b)
                a, b = a[mask], b[mask]
                if len(a) < 2 or np.allclose(a, b):
                    statistic, pvalue = np.nan, 1.0 if len(a) else np.nan
                else:
                    try:
                        statistic, pvalue = wilcoxon(a, b, zero_method="zsplit")
                    except Exception:
                        statistic, pvalue = np.nan, np.nan
                rows.append(
                    {
                        "scenario": scenario,
                        "topology": topology,
                        "metric": metric,
                        "comparison_method": method,
                        "reference_method": "DeltaTopo_MSF",
                        "n_pairs": len(a),
                        "mean_difference_msf_minus_other": float(np.mean(a - b)) if len(a) else np.nan,
                        "wilcoxon_statistic": statistic,
                        "p_value": pvalue,
                    }
                )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Figures, runtime profiling, and manuscript-facing exports
# ---------------------------------------------------------------------------

def plot_representative_run(
    out: Mapping[str, Any],
    thresholds: Mapping[Tuple[str, str], float],
    cfg: ExperimentConfig,
    path: Path,
) -> None:
    t = np.arange(cfg.T + 1)
    topology = out["topology"]
    threshold = thresholds[(topology, "DeltaTopo_MSF")]
    t_star = out["t_star"]

    plt.figure(figsize=(8.8, 4.8))
    plt.plot(t, out["components"]["d_H"], linewidth=1.4, label=r"$d_H(t)$")
    plt.plot(t, out["components"]["d_W"], linewidth=1.4, label=r"$d_W(t)$")
    plt.plot(t, out["components"]["d_rho"], linewidth=1.4, label=r"$d_\rho(t)$")
    plt.plot(t, out["components"]["delta_msf"], linewidth=2.2, label=r"$\Delta_{\mathrm{MSF}}(t)$")
    plt.axhline(threshold, linestyle="--", linewidth=1.8, label="calibrated threshold")
    if t_star is not None:
        plt.axvline(t_star, linestyle="--", linewidth=1.8, label=r"physical event $t^\star$")
        left = max(cfg.warmup, t_star - 15)
        right = min(cfg.T, t_star + cfg.horizon + 15)
        plt.xlim(left, right)
    plt.ylim(bottom=0.0)
    plt.xlabel("time step")
    plt.ylabel("normalized score")
    plt.title(f"Representative independently generated event: {out['scenario']} ({topology})")
    plt.grid(True, linestyle="--", alpha=0.3)
    plt.legend(fontsize=8, ncol=2)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()


def profile_runtime(
    cfg: ExperimentConfig,
    reporter: ProgressReporter,
    sizes: Sequence[int] = (50, 100, 250, 500),
) -> pd.DataFrame:
    rows: List[Dict[str, Any]] = []
    reporter.emit("RUNTIME", f"Profiling snapshot implementation at sizes {list(sizes)}.")
    for i, n in enumerate(sizes, start=1):
        reporter.step("RUNTIME", i, len(sizes), f"n={n}")
        rng = np.random.default_rng(700_000 + n)
        G = generate_graph(n, "er", cfg.avg_degree, rng, cfg.eps)
        noise_edges = initialize_noise_edges(G, rng, cfg.affected_noise_fraction)
        noise_state: Dict[Edge, float] = {}
        prev = compute_topological_features(G, None, cfg)

        for method in ("TotalCost", "SpectralLambda2", "DeltaTopo_MSF", "DeltaTopo_Rho"):
            repeats = 5 if n >= 500 else 10
            start = time.perf_counter()
            for _ in range(repeats):
                apply_ar1_noise(G, rng, cfg, noise_state, noise_edges)
                if method == "TotalCost":
                    _ = graph_total_cost(G)
                elif method == "SpectralLambda2":
                    _ = algebraic_connectivity_capacity(G)
                else:
                    cur = compute_topological_features(G, prev, cfg)
                    _ = cur["delta_msf"] if method == "DeltaTopo_MSF" else cur["delta_rho"]
                    prev = cur
            elapsed = time.perf_counter() - start
            rows.append(
                {
                    "n": n,
                    "method": method,
                    "repeats": repeats,
                    "seconds_total": elapsed,
                    "milliseconds_per_update": 1000.0 * elapsed / repeats,
                    "updates_per_second": repeats / max(elapsed, 1e-12),
                    "replacement_margin_mode": cfg.replacement_margin_mode,
                }
            )
    return pd.DataFrame(rows)


def export_manuscript_summary(
    raw: pd.DataFrame,
    aggregated: pd.DataFrame,
    calibration: pd.DataFrame,
    paired: pd.DataFrame,
    outdir: Path,
    cfg: ExperimentConfig,
) -> None:
    """Create a human-readable import checklist without inventing conclusions."""
    lines = [
        "# Generated results package for manuscript re-evaluation",
        "",
        "This file is generated from the corrected pipeline. Numerical claims should be",
        "inserted into the manuscript only after the full configured run has completed",
        "and the calibration diagnostics have been reviewed.",
        "",
        "## Protocol identity",
        f"- One-shot stopping rule: yes",
        f"- Calibration mode: {cfg.calibration_mode}",
        f"- Target FAR/100: {cfg.target_far_per_100}",
        f"- Target ARL0: {cfg.target_arl0}",
        f"- Replacement-margin mode: {cfg.replacement_margin_mode}",
        f"- Runs per scenario/topology: {cfg.runs}",
        f"- Calibration runs per topology: {cfg.calibration_runs}",
        "",
        "## Files to inspect and upload for scientific discussion",
        "- tables/raw_results.csv",
        "- tables/aggregated_results_long.csv",
        "- tables/calibration_diagnostics.csv",
        "- tables/paired_tests_vs_msf.csv",
        "- tables/runtime_profile.csv",
        "- figures/representative_score_dynamics.pdf",
        "",
        "## Mandatory checks before any performance claim",
        "1. Confirm achieved calibration FAR/100 or ARL0 is comparable across methods.",
        "2. Separate results by topology and by event visibility (TouchesPreEventMSF).",
        "3. Report physical-cause F1 separately from topological-impact F1.",
        "4. Treat virtual_drift as a no-event regime over the complete monitoring horizon.",
        "5. Do not credit detections after a pre-event false alarm.",
        "6. Discuss consensus degradation only as an operational diagnostic.",
        "",
        f"Raw rows: {len(raw)}",
        f"Aggregated rows: {len(aggregated)}",
        f"Calibration rows: {len(calibration)}",
        f"Paired-test rows: {len(paired)}",
    ]
    (outdir / "MANUSCRIPT_RESULTS_IMPORT_GUIDE.md").write_text("\n".join(lines), encoding="utf-8")


def save_environment(outdir: Path) -> None:
    payload = {
        "python": sys.version,
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "networkx": nx.__version__,
        "timestamp_utc": pd.Timestamp.utcnow().isoformat(),
    }
    (outdir / "environment.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")


def save_config(cfg: ExperimentConfig, args: argparse.Namespace, outdir: Path) -> None:
    payload = {"config": asdict(cfg), "command_line": vars(args), "methods": METHODS}
    (outdir / "experiment_config.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------
# Optional sensitivity study
# ---------------------------------------------------------------------------
def run_sensitivity_analysis(
    base_cfg: ExperimentConfig,
    topology: str,
    reporter: ProgressReporter,
    seed0: int = 800_000,
) -> pd.DataFrame:
    """
    Fully recalibrated one-factor-at-a-time sensitivity study.

    IMPORTANT
    ---------
    The MSF score uses two complementary weights:

        alpha_H_msf + alpha_W_msf = 1

    Therefore, when one of these coefficients is varied during the
    sensitivity analysis, the other coefficient must automatically
    be updated so that the normalization constraint remains satisfied.

    Each sensitivity setting:
        1. creates an independent configuration;
        2. adjusts coupled MSF weights if necessary;
        3. validates the resulting configuration;
        4. recalibrates all detection methods;
        5. runs the selected benchmark scenario;
        6. aggregates the main sensitivity metrics.
    """

    rows: List[Dict[str, Any]] = []

    # Total number of sensitivity configurations to evaluate.
    total = sum(
        len(values)
        for values in base_cfg.sensitivity_grid.values()
    )

    counter = 0

    for parameter, values in base_cfg.sensitivity_grid.items():

        for value in values:

            counter += 1

            # ---------------------------------------------------------
            # Global sensitivity progress display
            # ---------------------------------------------------------
            reporter.step(
                "SENSITIVITY",
                counter,
                total,
                f"{parameter}={value}"
            )

            # Work on an independent copy of the base configuration.
            cfg = copy.deepcopy(base_cfg)

            # =========================================================
            # IMPORTANT FIX:
            # alpha_H_msf and alpha_W_msf are complementary weights.
            #
            # We must always enforce:
            #
            #     alpha_H_msf + alpha_W_msf = 1
            #
            # Otherwise cfg.validate() correctly raises:
            #
            # ValueError:
            # alpha_H_msf + alpha_W_msf must equal 1.
            # =========================================================

            if parameter == "alpha_H_msf":

                alpha_h = float(value)

                if not 0.0 <= alpha_h <= 1.0:
                    raise ValueError(
                        "alpha_H_msf must be in [0, 1], "
                        f"received {alpha_h}"
                    )

                cfg.alpha_H_msf = alpha_h
                cfg.alpha_W_msf = 1.0 - alpha_h

                reporter.emit(
                    "[SENS-WEIGHTS] ",(
                    f"alpha_H_msf={cfg.alpha_H_msf:.6f}, "
                    f"alpha_W_msf={cfg.alpha_W_msf:.6f}, "
                    f"sum="
                    f"{cfg.alpha_H_msf + cfg.alpha_W_msf:.6f}")
                )

            elif parameter == "alpha_W_msf":

                alpha_w = float(value)

                if not 0.0 <= alpha_w <= 1.0:
                    raise ValueError(
                        "alpha_W_msf must be in [0, 1], "
                        f"received {alpha_w}"
                    )

                cfg.alpha_W_msf = alpha_w
                cfg.alpha_H_msf = 1.0 - alpha_w

                reporter.emit(
                    "[SENS-WEIGHTS] ",(
                    f"alpha_H_msf={cfg.alpha_H_msf:.6f}, "
                    f"alpha_W_msf={cfg.alpha_W_msf:.6f}, "
                    f"sum="
                    f"{cfg.alpha_H_msf + cfg.alpha_W_msf:.6f}")
                )

            else:
                # Standard one-factor-at-a-time variation.
                setattr(cfg, parameter, value)

            # ---------------------------------------------------------
            # Sensitivity-study workload
            # ---------------------------------------------------------
            cfg.runs = base_cfg.sensitivity_runs

            cfg.calibration_runs = max(
                3,
                min(
                    base_cfg.calibration_runs,
                    base_cfg.sensitivity_runs
                )
            )

            # ---------------------------------------------------------
            # Validate the complete configuration BEFORE execution.
            # ---------------------------------------------------------
            cfg.validate()

            reporter.emit(
                "[SENS-CONFIG] ",(
                f"{counter}/{total} validated - "
                f"parameter={parameter}, value={value}, "
                f"runs={cfg.runs}, "
                f"calibration_runs={cfg.calibration_runs}")
            )

            # ---------------------------------------------------------
            # Independent recalibration for this sensitivity setting.
            # ---------------------------------------------------------
            reporter.emit(
                "[SENS-CALIBRATION] ",(
                f"Starting calibration for "
                f"{parameter}={value}, topology={topology}")
            )

            thresholds, _ = calibrate_all_methods(
                [topology],
                cfg,
                reporter
            )

            reporter.emit(
                "[SENS-CALIBRATION] ",(
                f"Calibration completed for "
                f"{parameter}={value}, topology={topology}")
            )

            # ---------------------------------------------------------
            # Benchmark for this sensitivity setting.
            # ---------------------------------------------------------
            reporter.emit(
                "[SENS-BENCHMARK] ",(
                f"Starting benchmark for "
                f"{parameter}={value}, "
                f"scenario={cfg.sensitivity_scenario}, "
                f"topology={topology}")
            )

            raw, _ = benchmark(
                [cfg.sensitivity_scenario],
                [topology],
                thresholds,
                cfg,
                reporter,
                seed0=seed0 + 10_000 * counter,
            )

            reporter.emit(
                "[SENS-BENCHMARK] ",(
                f"Benchmark completed for "
                f"{parameter}={value}")
            )

            # ---------------------------------------------------------
            # Keep the MSF detector and its two main components.
            # ---------------------------------------------------------
            subset = raw[
                raw["method"].isin(
                    [
                        "DeltaTopo_MSF",
                        "d_H",
                        "d_W",
                    ]
                )
            ]

            # ---------------------------------------------------------
            # Aggregate metrics by method.
            # ---------------------------------------------------------
            for method, group in subset.groupby("method"):

                rows.append(
                    {
                        "parameter": parameter,
                        "value": value,
                        "topology": topology,
                        "scenario": cfg.sensitivity_scenario,
                        "method": method,

                        f"mean_TPR@{cfg.horizon}":
                            float(
                                np.nanmean(
                                    group[
                                        f"TPR@{cfg.horizon}"
                                    ]
                                )
                            ),

                        "mean_ADD_penalized":
                            float(
                                np.nanmean(
                                    group[
                                        "ADD_penalized"
                                    ]
                                )
                            ),

                        "mean_false_alarm_before_event":
                            float(
                                np.nanmean(
                                    group[
                                        "FalseAlarmBeforeEvent"
                                    ]
                                )
                            ),

                        "mean_physical_F1":
                            float(
                                np.nanmean(
                                    group[
                                        "PhysicalLocF1"
                                    ]
                                )
                            ),

                        "mean_impact_F1":
                            float(
                                np.nanmean(
                                    group[
                                        "ImpactLocF1"
                                    ]
                                )
                            ),
                    }
                )

            reporter.emit(
                "[SENS-DONE] ",(
                f"{counter}/{total} completed - "
                f"{parameter}={value}")
            )

    reporter.emit(
        "[SENSITIVITY] ",(
        f"All {total} sensitivity configurations completed.")
    )

    return pd.DataFrame(rows)
	
# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def load_config_file(path: Optional[str]) -> ExperimentConfig:
    cfg = ExperimentConfig()
    if path is None:
        return cfg
    payload = json.loads(Path(path).read_text(encoding="utf-8"))
    for key, value in payload.items():
        if hasattr(cfg, key):
            setattr(cfg, key, value)
        else:
            raise ValueError(f"Unknown configuration key: {key}")
    return cfg


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Corrected experimental benchmark for the MSF topological watchdog."
    )
    parser.add_argument("--config", type=str, default=None, help="JSON configuration file.")
    parser.add_argument("--outdir", type=str, default="results_revised")
    parser.add_argument("--topologies", type=str, default="er,ba,ws,rgg")
    parser.add_argument("--scenarios", type=str, default=",".join(PRIMARY_SCENARIOS))
    parser.add_argument("--runs", type=int, default=None)
    parser.add_argument("--calibration-runs", type=int, default=None)
    parser.add_argument("--n", type=int, default=None)
    parser.add_argument("--T", type=int, default=None)
    parser.add_argument("--warmup", type=int, default=None)
    parser.add_argument("--horizon", type=int, default=None)
    parser.add_argument("--progress-every", type=int, default=None)
    parser.add_argument("--seed0", type=int, default=10_000)
    parser.add_argument("--skip-runtime", action="store_true")
    parser.add_argument("--skip-figures", action="store_true")
    parser.add_argument("--run-sensitivity", action="store_true")
    parser.add_argument("--quiet", action="store_true")
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Reprend la campagne depuis les checkpoints du --outdir indiqué.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    cfg = load_config_file(args.config)
    for arg_name, cfg_name in (
        ("runs", "runs"),
        ("calibration_runs", "calibration_runs"),
        ("n", "n"),
        ("T", "T"),
        ("warmup", "warmup"),
        ("horizon", "horizon"),
        ("progress_every", "progress_every"),
    ):
        value = getattr(args, arg_name)
        if value is not None:
            setattr(cfg, cfg_name, value)
    cfg.validate()

    logger = configure_logging(cfg.log_level)
    reporter = ProgressReporter(logger, enabled=not args.quiet)
    outdir = ensure_dir(args.outdir)
    tables_dir = ensure_dir(outdir / "tables")
    figures_dir = ensure_dir(outdir / "figures")

    topologies = [x.strip() for x in args.topologies.split(",") if x.strip()]
    scenarios = [x.strip() for x in args.scenarios.split(",") if x.strip()]
    unknown = set(scenarios) - set(PRIMARY_SCENARIOS)
    if unknown:
        raise ValueError(f"Unknown scenarios: {sorted(unknown)}")

    reporter.emit("GLOBAL", "Corrected MSF experiment pipeline started.")
    reporter.emit(
        "GLOBAL",
        f"topologies={topologies}; scenarios={scenarios}; n={cfg.n}; T={cfg.T}; "
        f"runs={cfg.runs}; calibration_runs={cfg.calibration_runs}; resume={args.resume}",
    )
    checkpoint_dir = prepare_resume_state(
        outdir, cfg, topologies, scenarios, args.seed0, resume=args.resume
    )
    save_config(cfg, args, outdir)
    save_environment(outdir)

    thresholds, calibration_df = calibrate_all_methods(
        topologies, cfg, reporter, checkpoint_dir=checkpoint_dir, resume=args.resume
    )
    calibration_df.to_csv(tables_dir / "calibration_diagnostics.csv", index=False)
    mark_stage(checkpoint_dir, "calibration")

    raw_df, representative = benchmark(
        scenarios,
        topologies,
        thresholds,
        cfg,
        reporter,
        seed0=args.seed0,
        checkpoint_dir=checkpoint_dir,
        resume=args.resume,
    )
    raw_df.to_csv(tables_dir / "raw_results.csv", index=False)
    mark_stage(checkpoint_dir, "benchmark")

    aggregated_df = aggregate_results(raw_df, cfg)
    aggregated_df.to_csv(tables_dir / "aggregated_results_long.csv", index=False)

    paired_df = paired_tests_vs_msf(raw_df, cfg)
    paired_df.to_csv(tables_dir / "paired_tests_vs_msf.csv", index=False)
    mark_stage(checkpoint_dir, "statistics")

    runtime_path = tables_dir / "runtime_profile.csv"
    if not args.skip_runtime:
        if args.resume and runtime_path.exists():
            reporter.emit("RUNTIME-RESUME", f"Profil runtime déjà présent: {runtime_path.name}")
            runtime_df = pd.read_csv(runtime_path)
        else:
            runtime_df = profile_runtime(cfg, reporter)
            runtime_df.to_csv(runtime_path, index=False)
        mark_stage(checkpoint_dir, "runtime")
    else:
        runtime_df = pd.DataFrame()

    figure_path = figures_dir / "representative_score_dynamics.pdf"
    if not args.skip_figures and representative:
        if not (args.resume and figure_path.exists()):
            plot_representative_run(
                representative,
                thresholds,
                cfg,
                figure_path,
            )
        mark_stage(checkpoint_dir, "figures")

    sensitivity_path = tables_dir / "sensitivity_analysis.csv"
    if args.run_sensitivity:
        if args.resume and sensitivity_path.exists():
            reporter.emit("SENSITIVITY-RESUME", f"Analyse déjà présente: {sensitivity_path.name}")
        else:
            sensitivity_df = run_sensitivity_analysis(cfg, topologies[0], reporter)
            sensitivity_df.to_csv(sensitivity_path, index=False)
        mark_stage(checkpoint_dir, "sensitivity")

    export_manuscript_summary(
        raw_df,
        aggregated_df,
        calibration_df,
        paired_df,
        outdir,
        cfg,
    )

    mark_stage(checkpoint_dir, "complete")
    save_json_atomic(
        checkpoint_dir / "campaign_manifest.json",
        {
            **json.loads((checkpoint_dir / "campaign_manifest.json").read_text(encoding="utf-8")),
            "status": "complete",
            "completed_at": dt.datetime.now().isoformat(),
        },
    )
    reporter.emit("GLOBAL", "Pipeline completed successfully.")
    reporter.emit("GLOBAL", f"Results directory: {outdir.resolve()}")
    reporter.emit("GLOBAL", f"Raw result rows: {len(raw_df)}")
    reporter.emit("GLOBAL", "Upload MANUSCRIPT_RESULTS_IMPORT_GUIDE.md and the tables folder for re-evaluation.")


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    main()
