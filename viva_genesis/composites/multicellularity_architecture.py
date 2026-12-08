"""multicellularity_architecture — S08: evolution of multicellular architecture.

Drives Cycle-02 S08: *can selection evolve robust bodies through cell shape and branch
topology rather than adhesion alone?* A body lineage evolves three heritable traits
(adhesion, elongation, branching) under selection for mechanical robustness, where
elongated + branched cells **entangle** and that entanglement contributes toughness
independently of adhesion (Day et al. 2024).

Three arms (``mode``): ``geometry_enabled`` (the claim arm — all traits evolve),
``adhesion_only`` (geometry frozen; only adhesion can rise), and ``entanglement_ablated``
(geometry evolves but entanglement contributes no toughness). The claim arm is judged
against the two controls — if geometry/entanglement matter, it out-evolves adhesion-only
and the ablation collapses its advantage.

See ``viva_genesis.architecture_evolution.ArchitectureEvolutionProcess`` for the model + scope.
Reduced trait-evolution model of the entanglement mechanism; explicit 3-D particle/CPM
mechanics is the higher fidelity named in the study's build plan.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..architecture_evolution import ArchitectureEvolutionProcess  # registered via build_core

_STORES = [
    "evolved_robustness", "evolved_geometry_response", "entanglement_toughness_fraction",
    "radius", "packing_fraction", "porosity", "branch_entanglement",
]


def _settled(rows, key, frac=0.1):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


@composite_generator(
    name="multicellularity_architecture",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "geometry_enabled",
                 "description": "geometry_enabled | adhesion_only | entanglement_ablated"},
        "adhesion_coeff": {"type": "float", "default": 0.5, "description": "toughness weight on adhesion"},
        "ent_coeff": {"type": "float", "default": 0.5, "description": "toughness weight on morphological entanglement"},
        "heritability": {"type": "float", "default": 0.5, "description": "h^2 for the selection step"},
        "selection_rate": {"type": "float", "default": 0.25, "description": "learning rate on the toughness gradient"},
        "mutation": {"type": "float", "default": 0.01, "description": "per-step trait mutation sd"},
        "init_adhesion": {"type": "float", "default": 0.2, "description": "initial adhesion trait"},
        "init_elongation": {"type": "float", "default": 0.2, "description": "initial elongation trait"},
        "init_branching": {"type": "float", "default": 0.2, "description": "initial branching trait"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=120,
    preferred_time="many generations of selection",
    core_extensions=[build_core],
)
def multicellularity_architecture(core=None, *, mode="geometry_enabled", adhesion_coeff=0.5, ent_coeff=0.5,
                                  heritability=0.5, selection_rate=0.25, mutation=0.01,
                                  init_adhesion=0.2, init_elongation=0.2, init_branching=0.2, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "adhesion_coeff": float(adhesion_coeff), "ent_coeff": float(ent_coeff),
           "heritability": float(heritability), "selection_rate": float(selection_rate),
           "mutation": float(mutation), "init_adhesion": float(init_adhesion),
           "init_elongation": float(init_elongation), "init_branching": float(init_branching), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "architecture": {"_type": "process", "address": "local:ArchitectureEvolutionProcess",
                         "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S08 behavior-test measures) ───────────────────────────
def evolved_robustness(rows) -> float:
    """Settled evolved mechanical robustness / toughness (0-1) (S08 primary). High under
    geometry-enabled evolution; capped under adhesion-only; falls back to adhesion under ablation."""
    return _settled(rows, "evolved_robustness")


def evolved_geometry_response(rows) -> float:
    """Settled change in (elongation + branching) from the start (S08 primary). >0 ⇒ body
    geometry responded to selection; ~0 under adhesion-only (frozen geometry)."""
    return _settled(rows, "evolved_geometry_response")


def entanglement_toughness_fraction(rows) -> float:
    """Settled fraction of evolved toughness supplied by morphological entanglement (S08
    discriminating). Substantial under geometry-enabled; ~0 under adhesion-only / ablated."""
    return _settled(rows, "entanglement_toughness_fraction")
