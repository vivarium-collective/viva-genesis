"""multicellularity_development — S11: emergence of developmental regulation.

Drives Cycle-02 S11: *can environmental plasticity evolve into reliable developmental programs?* A
soma-fate reaction-norm (soma = a + b·E) evolves across environments under selection for a group
fitness that peaks at an environment-dependent optimal soma fraction. The evolved plastic program is
judged against no-fate, random-fate and imposed-fixed controls, and tested on HELD-OUT environments.

Arms (``mode``): evolved (claim arm), no_fate, random_fate, imposed_fixed.

See ``viva_genesis.fate_regulation.FateRegulationProcess`` for the model + comparative grounding
(Volvox germ/soma programs) and scope.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..fate_regulation import FateRegulationProcess  # registered via build_core

_STORES = ["evolved_fate_fitness_gain", "pattern_reproducibility", "heldout_fitness_retention",
           "soma_fraction", "training_fitness"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


@composite_generator(
    name="multicellularity_development",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "evolved", "description": "evolved | no_fate | random_fate | imposed_fixed"},
        "s0": {"type": "float", "default": 0.2, "description": "optimal soma fraction intercept"},
        "slope": {"type": "float", "default": 0.6, "description": "optimal soma fraction slope in environment"},
        "sharpness": {"type": "float", "default": 2.0, "description": "fitness peak sharpness"},
        "train_e_max": {"type": "float", "default": 0.7, "description": "training environments drawn from [0, train_e_max]; held-out above"},
        "mutation": {"type": "float", "default": 0.03, "description": "regulation-parameter mutation (hill-climb step)"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=200,
    preferred_time="selection across environments",
    core_extensions=[build_core],
)
def multicellularity_development(core=None, *, mode="evolved", s0=0.2, slope=0.6, sharpness=2.0,
                                 train_e_max=0.7, mutation=0.03, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "s0": float(s0), "slope": float(slope), "sharpness": float(sharpness),
           "train_e_max": float(train_e_max), "mutation": float(mutation), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "development": {"_type": "process", "address": "local:FateRegulationProcess",
                        "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S11 behavior-test measures) ───────────────────────────
def evolved_fate_fitness_gain(rows) -> float:
    """Settled training-fitness gain of the evolved regulation over the no-fate baseline (S11 primary)."""
    return _settled(rows, "evolved_fate_fitness_gain")


def pattern_reproducibility(rows) -> float:
    """Settled reliability of the fate pattern given the environment (S11 primary). ~0 under random fate."""
    return _settled(rows, "pattern_reproducibility")


def heldout_fitness_retention(rows) -> float:
    """Settled held-out / training fitness ratio (S11 discriminating). >0.5 ⇒ genuine plasticity that
    generalises; an imposed fixed rule fails held-out environments."""
    return _settled(rows, "heldout_fitness_retention")
