"""multicellularity_metabolism — S09: metabolic transitions across scales (Yeast9-anchored).

Drives Cycle-02 S09: *how does respiration vs fermentation change the accessibility of large
multicellular bodies?* The respiration growth law is the **real Yeast9 FBA** growth-vs-oxygen
curve (yeast-GEM v9.1.1); a body grows while oxygen diffuses in from the surface, so under
respiration the interior becomes O2-starved as the body grows (size is O2-diffusion-bounded),
while O2-independent fermentation keeps large bodies viable. A diffusion-only phenomenological
model is the comparison control.

Three arms (``mode``): ``respiration`` (claim arm, real Yeast9 growth law), ``fermentation``
(O2-independent), ``diffusion_only`` (no interior-metabolism coupling).

See ``viva_genesis.metabolic_scales.Yeast9MetabolicScalesProcess`` for the model + scope.
"""
from __future__ import annotations

from process_bigraph.composite_generator import composite_generator

from ..core import build_core
from ..metabolic_scales import Yeast9MetabolicScalesProcess  # registered via build_core

_STORES = ["viable_size", "oxygen_responsiveness", "mass_balance_residual", "interior_o2", "growth_rate"]


def _settled(rows, key, frac=0.25):
    n = max(1, int(round(len(rows) * frac)))
    t = [float(r.get(key, float("nan"))) for r in rows[-n:]]
    t = [x for x in t if x == x]
    return sum(t) / len(t) if t else float("nan")


def _overall(rows, key):
    t = [float(r.get(key, float("nan"))) for r in rows]
    t = [x for x in t if x == x]
    return (sum(t) / len(t)) if t else float("nan")


@composite_generator(
    name="multicellularity_metabolism",
    emitters=[{"address": "local:SQLiteEmitter", "paths": ["global_time", *_STORES]}],
    parameters={
        "mode": {"type": "string", "default": "respiration", "description": "respiration | fermentation | diffusion_only"},
        "surface_o2": {"type": "float", "default": 1.0, "description": "oxygen treatment, fraction 0-1 (1=high, ~0=anaerobic)"},
        "diffusion_length": {"type": "float", "default": 3.0, "description": "oxygen penetration length (lambda)"},
        "ferment_growth": {"type": "float", "default": 0.21, "description": "O2-independent fermentative growth rate (Bozdag 2021)"},
        "growth_scale": {"type": "float", "default": 1.0, "description": "body growth rate scale"},
        "size_max": {"type": "float", "default": 30.0, "description": "radius cap"},
        "seed": {"type": "integer", "default": 1, "description": "random seed"},
    },
    default_n_steps=120,
    preferred_time="growth to viable size",
    core_extensions=[build_core],
)
def multicellularity_metabolism(core=None, *, mode="respiration", surface_o2=1.0, diffusion_length=3.0,
                                      ferment_growth=0.21, growth_scale=1.0, size_max=30.0, seed=1):
    if core is None:
        core = build_core()
    cfg = {"mode": str(mode), "surface_o2": float(surface_o2), "diffusion_length": float(diffusion_length),
           "ferment_growth": float(ferment_growth), "growth_scale": float(growth_scale),
           "size_max": float(size_max), "seed": int(seed)}
    io = {k: [k] for k in _STORES}
    init = {k: 0.0 for k in _STORES}
    return {
        "metabolism": {"_type": "process", "address": "local:Yeast9MetabolicScalesProcess",
                       "interval": 1.0, "config": cfg, "inputs": io, "outputs": io},
        **init,
    }


# ── store-less observables (S09 behavior-test measures) ───────────────────────────
def viable_size(rows) -> float:
    """Settled accessible body size (radius) (S09). O2-diffusion-bounded under respiration;
    larger under O2-independent fermentation at low oxygen."""
    return _settled(rows, "viable_size")


def oxygen_responsiveness(rows) -> float:
    """Within-run correlation of growth rate with interior oxygen (S09 primary). High under
    respiration (growth tracks O2 as the interior starves); ~0 under fermentation."""
    return _overall(rows, "oxygen_responsiveness")


def mass_balance_residual(rows) -> float:
    """Mass-balance residual of the metabolic growth law (S09 primary). ~0 — the Yeast9 FBA
    growth law is stoichiometrically balanced."""
    return _settled(rows, "mass_balance_residual")
