"""multicellularity_individuality — S13: evolutionary individuality under conflict.

Drives Cycle-02 S13: *when does collective selection overcome selfish cellular selection?* A
group-structured metapopulation carries a costly cooperative trait; within-group (cell) selection
opposes it while between-group (collective) selection, fed by relatedness (small propagule
bottleneck), favors it. The global trait change is Price-decomposed into between- and within-group
terms. Collective selection wins when the between term outweighs the (negative) within term.

Arms via ``bottleneck_size`` + ``mode``: high relatedness (small bottleneck — group selection wins),
low relatedness (large bottleneck — cell selection wins), and ``neutral`` (benefit=cost=0 — the
matched drift control).

See ``viva_genesis.multilevel_selection.MultilevelSelectionProcess`` for the model + scope.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..multilevel_selection import MultilevelSelectionProcess  # registered via build_core

_STORES = ["net_trait_change", "between_group_price_term", "within_group_price_term",
           "group_coop_freq", "between_group_variance"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


def _last(rows, key):
    for r in reversed(rows):
        v = r.get(key)
        if v is not None and v == v:
            return float(v)
    return float("nan")


@composite_generator(
    name="multicellularity_individuality",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "selection", "description": "selection | neutral (drift control)"},
        "n_groups": {"type": "integer", "default": 400, "description": "number of groups in the metapopulation"},
        "benefit": {"type": "float", "default": 0.6, "description": "group-productivity benefit per cooperator frequency"},
        "cost": {"type": "float", "default": 0.15, "description": "within-group cost of cooperation (cheater advantage)"},
        "relatedness": {"type": "float", "default": 0.9, "description": "propagule relatedness: hi=clonal founders (between-group variance), lo=well-mixed"},
        "init_coop_freq": {"type": "float", "default": 0.3, "description": "initial cooperator frequency"},
        "mutation": {"type": "float", "default": 0.01, "description": "per-step trait mutation sd"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=120,
    preferred_time="many group generations",
    core_extensions=[build_core],
)
def multicellularity_individuality(core=None, *, mode="selection", n_groups=400, benefit=0.6, cost=0.15,
                                   relatedness=0.9, init_coop_freq=0.3, mutation=0.01, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "n_groups": int(n_groups), "benefit": float(benefit), "cost": float(cost),
           "relatedness": float(relatedness), "init_coop_freq": float(init_coop_freq),
           "mutation": float(mutation), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "individuality": {"_type": "process", "address": "local:MultilevelSelectionProcess",
                          "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S13 behavior-test measures) ───────────────────────────
def net_trait_change(rows) -> float:
    """Realised global change in the cooperative trait over the run (S13 primary). >0 ⇒ collective
    selection overcame cell selection (under high relatedness); <0 ⇒ cell selection won."""
    return _last(rows, "net_trait_change")


def between_group_price_term(rows) -> float:
    """Settled between-group Price term — collective selection (S13 primary). >0 ⇒ group selection
    for the cooperative trait."""
    return _settled(rows, "between_group_price_term")


def within_group_price_term(rows) -> float:
    """Settled within-group Price term — selfish cell selection (S13 discriminating). <0 ⇒ real
    opposing conflict (not merely its absence)."""
    return _settled(rows, "within_group_price_term")
