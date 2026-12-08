"""multicellularity_cooperation — S10: metabolic cooperation and cellular conflict.

Drives Cycle-02 S10: *can local resource sharing drive multicellularity WITHOUT external size
selection?* An invertase public good (Koschwanez 2011/2013): producers hydrolyse sucrose into a
partially-diffusible monosaccharide; local retention (clustering/assortment) lets producers capture
their own product and out-compete non-producing cheaters — with NO predation or settling.

Arms via ``retention``: clustered (high retention — cooperators win) vs well-mixed (low retention —
the public good leaks and cheaters win). ``size_selection`` stays 0 (the S10 point: metabolic
benefit only).

See ``viva_genesis.public_good_cooperation.PublicGoodCooperationProcess`` for the model + scope.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..public_good_cooperation import PublicGoodCooperationProcess  # registered via build_core

_STORES = ["cooperator_advantage", "producer_fixation", "local_product_retention",
           "producer_freq", "collective_growth"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


@composite_generator(
    name="multicellularity_cooperation",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "retention": {"type": "float", "default": 0.8, "description": "fraction of public good retained locally (clustering/assortment)"},
        "production": {"type": "float", "default": 1.0, "description": "monosaccharide produced per producer (sucrose x invertase)"},
        "secretion_cost": {"type": "float", "default": 0.25, "description": "cost of secreting invertase"},
        "selection_rate": {"type": "float", "default": 0.3, "description": "replicator update rate"},
        "init_producer_freq": {"type": "float", "default": 0.5, "description": "initial producer frequency"},
        "size_selection": {"type": "float", "default": 0.0, "description": "external size reward (0 = no predation/settling)"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=120,
    preferred_time="competition over generations",
    core_extensions=[build_core],
)
def multicellularity_cooperation(core=None, *, retention=0.8, production=1.0, secretion_cost=0.25,
                                 selection_rate=0.3, init_producer_freq=0.5, size_selection=0.0, seed=1):
    if core is None:
        core = build_core()
    cfg = {"retention": float(retention), "production": float(production), "secretion_cost": float(secretion_cost),
           "selection_rate": float(selection_rate), "init_producer_freq": float(init_producer_freq),
           "size_selection": float(size_selection), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "cooperation": {"_type": "process", "address": "local:PublicGoodCooperationProcess",
                        "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S10 behavior-test measures) ───────────────────────────
def cooperator_advantage(rows) -> float:
    """Settled producer − cheater per-capita fitness (S10 primary). >0 ⇒ cooperators win WITHOUT
    external size selection (clustered); <0 ⇒ cheaters win (well-mixed)."""
    return _settled(rows, "cooperator_advantage")


def producer_fixation(rows) -> float:
    """Settled change in producer frequency over the run (S10 primary). >0 ⇒ cooperation spreads."""
    return _settled(rows, "producer_fixation")


def local_product_retention(rows) -> float:
    """Realised local retention of the public good (S10 discriminating). >0.5 clustered; low well-mixed."""
    return _settled(rows, "local_product_retention")
