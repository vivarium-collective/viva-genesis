"""multicellularity_life_cycle — S07: emergence of an autonomous multicellular life cycle.

Drives the Cycle-02 S07 question: *can reproduction arise from growth, adhesion and
fracture without an imposed reproductive schedule?* A collective grows, and when it
reaches a fracture size it sheds a propagule — a new persistent-ID lineage with a
parent->offspring link and an inherited heritable trait. Reproduction is therefore
**emergent** (growth-driven), not scheduled, except in the ``mechanical_fragmentation``
mode, which IMPOSES fracture on a fixed interval as the null baseline.

Four modes (``mode`` parameter) set how the life cycle and inheritance work — clonal
incomplete separation, aggregation (mixed ancestry), mechanical fragmentation (imposed),
and single-cell bottleneck — so the autonomous modes can be judged against the imposed
null and the heritability contrast read out.

See ``viva_genesis.life_cycle.MulticellularLifeCycleProcess`` for the model + its scope.
Reduced group-level life-cycle model; explicit 3-D mechanics / CPM is the S08 fidelity.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..life_cycle import MulticellularLifeCycleProcess  # registered via build_core (top-level scan)

_STORES = [
    "autonomous_reproduction_events", "propagule_size", "time_to_reproduction",
    "independent_offspring_viability", "realized_group_heritability",
    "n_groups", "total_size", "parent_offspring_links",
]


def _last(rows, key):
    for r in reversed(rows):
        v = r.get(key)
        if v is not None and v == v:
            return float(v)
    return float("nan")


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


@composite_generator(
    name="multicellularity_life_cycle",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "clonal",
                 "description": "life-cycle mode: clonal | aggregation | mechanical_fragmentation | single_cell_bottleneck"},
        "growth_rate": {"type": "float", "default": 0.18, "description": "logistic growth of group size per step"},
        "fracture_size": {"type": "float", "default": 8.0, "description": "group size that triggers growth-driven fracture"},
        "propagule_fraction": {"type": "float", "default": 0.35, "description": "fraction of size shed as a propagule"},
        "carrying_capacity": {"type": "float", "default": 600.0, "description": "shared carrying capacity on total size"},
        "imposed_fracture_interval": {"type": "float", "default": 10.0, "description": "mechanical_fragmentation: impose fracture every N steps"},
        "trait_noise": {"type": "float", "default": 0.04, "description": "heritable-trait mutation at reproduction"},
        "init_trait": {"type": "float", "default": 0.6, "description": "founder group heritable trait"},
        "maturity_age": {"type": "float", "default": 6.0, "description": "min offspring age before it counts toward viability"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=120,
    preferred_time="many generations",
    core_extensions=[build_core],
)
def multicellularity_life_cycle(core=None, *, mode="clonal", growth_rate=0.18, fracture_size=8.0,
                                propagule_fraction=0.35, carrying_capacity=600.0,
                                imposed_fracture_interval=10.0, trait_noise=0.04,
                                init_trait=0.6, maturity_age=6.0, seed=1):
    if core is None:
        core = build_core()
    cfg = {
        "mode": str(mode), "growth_rate": float(growth_rate), "fracture_size": float(fracture_size),
        "propagule_fraction": float(propagule_fraction), "carrying_capacity": float(carrying_capacity),
        "imposed_fracture_interval": float(imposed_fracture_interval), "trait_noise": float(trait_noise),
        "init_trait": float(init_trait), "maturity_age": float(maturity_age), "seed": int(seed),
    }
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "life_cycle": {"_type": "process", "address": "local:MulticellularLifeCycleProcess",
                       "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (the S07 behavior-test measures resolve to these) ──────
def autonomous_reproduction_events(rows) -> float:
    """Cumulative count of growth-driven (NON-imposed) reproduction events over the run (S07
    primary). >=3 ⇒ an autonomous life cycle emerged from growth + fracture without a schedule;
    ~0 under mechanical_fragmentation (imposed null)."""
    return _last(rows, "autonomous_reproduction_events")


def independent_offspring_viability(rows) -> float:
    """Settled fraction of propagule groups that themselves grew to reproductive size and
    reproduced (S07 primary). >=0.5 ⇒ offspring are independently viable life-cycle participants."""
    return _settled(rows, "independent_offspring_viability")


def realized_group_heritability(rows) -> float:
    """Settled parent-offspring group-trait correlation (S07 discriminating). >0 under clonal
    incomplete separation; collapses toward 0 under aggregation (mixed ancestry)."""
    return _settled(rows, "realized_group_heritability")


def propagule_size(rows) -> float:
    """Settled mean propagule size at reproduction."""
    return _settled(rows, "propagule_size")


def time_to_reproduction(rows) -> float:
    """Settled mean inter-reproduction interval (steps)."""
    return _settled(rows, "time_to_reproduction")
