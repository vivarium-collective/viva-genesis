"""multicellularity_diversification — S14: ecological diversification after multicellularity.

Drives Cycle-02 S14: *does multicellularity create niches that support divergent evolutionary
strategies?* Two cluster strategies compete under a growth-survival trade-off; niche differentiation
makes fitness negatively frequency-dependent, so each invades when rare and they stably coexist. The
no-trade-off (single-optimum) control collapses to competitive exclusion.

Arms (``mode``): tradeoff (claim arm — coexistence) vs no_tradeoff (control — exclusion).

See ``viva_genesis.cluster_diversification.ClusterDiversificationProcess`` for the model + scope
(grounded by the Bozdag/Pineau 2024 coexistence experiment).
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..cluster_diversification import ClusterDiversificationProcess  # registered via build_core

_STORES = ["reciprocal_invasion_when_rare", "frequency_dependence", "min_lineage_frequency",
           "lineage_freq_a", "lineage_freq_b"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


def _min_over(rows, key, skip_frac=0.25):
    # skip the initial transient (the step-0 init row is 0 before the process writes)
    start = int(len(rows) * skip_frac)
    t = [float(r.get(key, float("nan"))) for r in rows[start:]]
    t = [x for x in t if x == x]
    return min(t) if t else float("nan")


@composite_generator(
    name="multicellularity_diversification",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "tradeoff", "description": "tradeoff (coexistence) | no_tradeoff (exclusion control)"},
        "r_a": {"type": "float", "default": 1.0, "description": "intrinsic growth of strategy A (large-slow)"},
        "r_b": {"type": "float", "default": 1.0, "description": "intrinsic growth of strategy B (small-fast)"},
        "a_aa": {"type": "float", "default": 1.0, "description": "A self-limitation"},
        "a_bb": {"type": "float", "default": 1.0, "description": "B self-limitation"},
        "a_ab": {"type": "float", "default": 0.5, "description": "interspecific B-on-A"},
        "a_ba": {"type": "float", "default": 0.5, "description": "interspecific A-on-B"},
        "selection_rate": {"type": "float", "default": 0.3, "description": "replicator rate"},
        "init_freq_a": {"type": "float", "default": 0.5, "description": "initial frequency of A"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=160,
    preferred_time="competition to equilibrium",
    core_extensions=[build_core],
)
def multicellularity_diversification(core=None, *, mode="tradeoff", r_a=1.0, r_b=1.0, a_aa=1.0, a_bb=1.0,
                                     a_ab=0.5, a_ba=0.5, selection_rate=0.3, init_freq_a=0.5, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "r_a": float(r_a), "r_b": float(r_b), "a_aa": float(a_aa), "a_bb": float(a_bb),
           "a_ab": float(a_ab), "a_ba": float(a_ba), "selection_rate": float(selection_rate),
           "init_freq_a": float(init_freq_a), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "diversification": {"_type": "process", "address": "local:ClusterDiversificationProcess",
                            "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S14 behavior-test measures) ───────────────────────────
def reciprocal_invasion_when_rare(rows) -> float:
    """Settled mutual invasibility — min of each strategy's growth when rare (S14 primary). >0 ⇒ both
    invade when rare ⇒ stable coexistence."""
    return _settled(rows, "reciprocal_invasion_when_rare")


def frequency_dependence(rows) -> float:
    """Settled frequency-dependence of the fitness difference (S14 primary). <0 ⇒ stabilizing (negative
    frequency dependence)."""
    return _settled(rows, "frequency_dependence")


def min_lineage_frequency(rows) -> float:
    """Minimum lineage frequency over the run (S14 discriminating). >0.05 ⇒ both lineages persist
    (stable, not transient); the no-trade-off control collapses toward 0 (exclusion)."""
    return _min_over(rows, "min_lineage_frequency")
