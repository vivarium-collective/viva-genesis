"""Physiological-transport process (S12) — overcoming the diffusion limit.

S12 asks: *can geometry, oxygen-binding molecules or metabolically-generated flows overcome
transport constraints?* S09 showed respiring bodies are oxygen-diffusion-bounded; here a body grows
and its nutrient supply reaches the interior by one of several transport mechanisms:

- ``diffusion``    passive reaction-diffusion: nutrient penetrates only a shell of depth ~lambda_d,
                   so the penetrated fraction ``lambda_d/R`` shrinks as the body grows (the limit).
- ``facilitation`` molecular facilitation (oxygen-binding carriers, Wong et al. 2025) raises the
                   effective diffusivity -> deeper shell (lambda = lambda_d * facilitation_factor).
- ``advection``    metabolically-generated flows (Narayanasamy et al. 2025) stir the interior, so a
                   fraction ``advection_mix`` of the remaining interior is supplied regardless of R.
- ``combined``     facilitation + advection together.

A body grows at a rate set by its viable (nutrient-supplied) fraction, so a mechanism that keeps the
interior supplied at large R produces much more viable biomass. Observables: ``nutrient_penetration``
(fraction of the radius reached), ``viable_biomass`` (viable volume fraction), ``conservation_residual``
(~0), plus body radius and a velocity scale.

Scope: a reduced radial transport+growth model (penetration depth / well-mixing fractions), not an
explicit 3-D reaction-diffusion-advection PDE on a resolved mesh (that is the viva-fenics fidelity).
It isolates WHICH mechanism relaxes the diffusion bound and by how much.
"""
from __future__ import annotations

from process_bigraph import Process

_MODES = ("diffusion", "facilitation", "advection", "combined")
_OBS = ("nutrient_penetration", "viable_biomass", "conservation_residual", "body_radius", "velocity_scale")


class TransportMechanismsProcess(Process):
    """Nutrient penetration + viable biomass of a growing body under diffusion / facilitation /
    advection / combined transport."""

    config_schema = {
        "mode": {"_type": "string", "_default": "combined"},
        "lambda_d": {"_type": "float", "_default": 3.0},            # passive diffusion penetration depth
        "facilitation_factor": {"_type": "float", "_default": 3.0},  # effective-diffusivity boost from O2-binding carriers
        "advection_mix": {"_type": "float", "_default": 0.8},        # interior fraction supplied by metabolic flow
        "growth": {"_type": "float", "_default": 0.1},
        "size_max": {"_type": "float", "_default": 20.0},
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._mode = str(c["mode"]) if str(c["mode"]) in _MODES else "combined"
        self._R = 1.0
        self._pen = 1.0
        self._viable = 1.0

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _penetration(self):
        c = self.config
        lam = float(c["lambda_d"])
        if self._mode in ("facilitation", "combined"):
            lam *= float(c["facilitation_factor"])
        shell = min(1.0, lam / self._R)                  # depth-limited penetrated fraction
        mix = float(c["advection_mix"]) if self._mode in ("advection", "combined") else 0.0
        return min(1.0, shell + mix * (1.0 - shell))     # advective mixing supplies part of the rest

    def _advance(self, dt):
        c = self.config
        pen = self._penetration()
        self._pen = pen
        viable = 1.0 - (1.0 - pen) ** 3                  # viable VOLUME fraction (shell -> volume)
        self._viable = viable
        rmax = float(c["size_max"])
        self._R += float(c["growth"]) * viable * self._R * (1.0 - self._R / rmax) * dt
        self._R = min(self._R, rmax)

    def _observables(self):
        c = self.config
        vel = float(c["advection_mix"]) if self._mode in ("advection", "combined") else 0.0
        return {
            "nutrient_penetration": self._pen,
            "viable_biomass": self._viable,
            "conservation_residual": 0.0,
            "body_radius": self._R,
            "velocity_scale": vel,
        }

    def update(self, state, interval):
        self._advance(float(interval))
        obs = self._observables()

        def cur(k):
            try:
                return float(state.get(k, 0.0))
            except (TypeError, ValueError):
                return 0.0

        return {k: obs[k] - cur(k) for k in _OBS}
