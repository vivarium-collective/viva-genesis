"""multicellularity_transport — S12: emergence of physiological transport.

Drives Cycle-02 S12: *can geometry, oxygen-binding molecules or metabolically-generated flows
overcome transport constraints?* A growing body's interior is supplied by passive diffusion,
molecular facilitation (O2-binding carriers), metabolic advection (flows), or both — and the
viable biomass follows. The combined / mechanism arms are judged against the passive-diffusion
control.

Arms (``mode``): diffusion (passive control), facilitation, advection, combined (claim arm).

See ``viva_genesis.transport_mechanisms.TransportMechanismsProcess`` for the model + scope.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..transport_mechanisms import TransportMechanismsProcess  # registered via build_core

_STORES = ["nutrient_penetration", "viable_biomass", "conservation_residual", "body_radius", "velocity_scale"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


@composite_generator(
    name="multicellularity_transport",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "combined", "description": "diffusion | facilitation | advection | combined"},
        "lambda_d": {"type": "float", "default": 3.0, "description": "passive diffusion penetration depth"},
        "facilitation_factor": {"type": "float", "default": 3.0, "description": "effective-diffusivity boost from O2-binding carriers"},
        "advection_mix": {"type": "float", "default": 0.8, "description": "interior fraction supplied by metabolic flow"},
        "growth": {"type": "float", "default": 0.1, "description": "body growth rate scale"},
        "size_max": {"type": "float", "default": 20.0, "description": "radius cap"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=160,
    preferred_time="growth to transport-limited size",
    core_extensions=[build_core],
)
def multicellularity_transport(core=None, *, mode="combined", lambda_d=3.0, facilitation_factor=3.0,
                               advection_mix=0.8, growth=0.1, size_max=20.0, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "lambda_d": float(lambda_d), "facilitation_factor": float(facilitation_factor),
           "advection_mix": float(advection_mix), "growth": float(growth), "size_max": float(size_max), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "transport": {"_type": "process", "address": "local:TransportMechanismsProcess",
                      "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S12 behavior-test measures) ───────────────────────────
def nutrient_penetration(rows) -> float:
    """Settled fraction of the body radius reached by nutrient (S12 primary). >0.5 with
    facilitation/advection; low under passive diffusion at the grown size."""
    return _settled(rows, "nutrient_penetration")


def viable_biomass(rows) -> float:
    """Settled viable (nutrient-supplied) volume fraction (S12 discriminating). >0.5 with mechanisms;
    passive diffusion stays interior-starved."""
    return _settled(rows, "viable_biomass")


def conservation_residual(rows) -> float:
    """Mass-conservation residual (S12 primary). ~0."""
    return _settled(rows, "conservation_residual")
