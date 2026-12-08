"""Multicellular architecture-evolution process (S08) — evolving robust bodies.

S08 asks: *can selection evolve robust bodies through cell shape and branch topology
rather than adhesion alone?* This is a reduced quantitative-genetics model of a body
lineage with three heritable traits — ``adhesion``, ``elongation`` and ``branching`` —
under selection for mechanical robustness (toughness).

The mechanism (Day et al. 2024, *Morphological Entanglement in Living Systems*): elongated,
branched cells **entangle**, and that entanglement contributes toughness INDEPENDENTLY of
cell-cell adhesion. Here

    toughness = adhesion_coeff * adhesion + entanglement_on * ent_coeff * (elongation * branching)

(bounded to [0, 1]). Selection pushes each *evolvable* trait up its toughness gradient
(a breeder's-equation step: Δtrait = h2 · lr · ∂toughness/∂trait, plus mutation).

Three arms (``mode``) isolate whether geometry — not adhesion — is doing the work:

- ``geometry_enabled``   all three traits evolve (the claim arm).
- ``adhesion_only``      elongation + branching are FROZEN; only adhesion evolves — so
                         entanglement cannot rise. The "adhesion alone" control.
- ``entanglement_ablated`` geometry evolves but ``entanglement_on = 0`` — the ablation that
                         distinguishes entanglement from adhesion (toughness falls back to adhesion).

Observables: ``evolved_robustness`` (final toughness), ``evolved_geometry_response``
(how far elongation+branching moved from their start), ``entanglement_toughness_fraction``
(share of toughness from entanglement), plus geometry proxies.

Inferential scope: a reduced trait-evolution model of the entanglement mechanism, not an
explicit 3-D particle/CPM mechanics simulation (that is the higher fidelity the study's
build plan names as next). It tests whether geometry-driven entanglement is an evolvable,
discriminating route to robustness — not a calibrated force-displacement curve.
"""
from __future__ import annotations

import random

from process_bigraph import Process

_MODES = ("geometry_enabled", "adhesion_only", "entanglement_ablated")

_OBS = (
    "evolved_robustness", "evolved_geometry_response", "entanglement_toughness_fraction",
    "radius", "packing_fraction", "porosity", "branch_entanglement",
)


def _clip01(x):
    return 0.0 if x < 0.0 else (1.0 if x > 1.0 else x)


class ArchitectureEvolutionProcess(Process):
    """Trait evolution of body architecture under selection for toughness, with the
    morphological-entanglement mechanism (geometry contributes toughness beyond adhesion)."""

    config_schema = {
        "mode": {"_type": "string", "_default": "geometry_enabled"},
        "adhesion_coeff": {"_type": "float", "_default": 0.5},      # toughness weight on adhesion
        "ent_coeff": {"_type": "float", "_default": 0.5},           # toughness weight on entanglement
        "heritability": {"_type": "float", "_default": 0.5},        # h^2 for the breeder's-equation step
        "selection_rate": {"_type": "float", "_default": 0.25},     # learning rate on the toughness gradient
        "mutation": {"_type": "float", "_default": 0.01},           # per-step trait mutation sd
        "init_adhesion": {"_type": "float", "_default": 0.2},
        "init_elongation": {"_type": "float", "_default": 0.2},
        "init_branching": {"_type": "float", "_default": 0.2},
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._mode = str(c["mode"]) if str(c["mode"]) in _MODES else "geometry_enabled"
        self._rng = random.Random(int(c["seed"]))
        self._adh = float(c["init_adhesion"])
        self._elong = float(c["init_elongation"])
        self._branch = float(c["init_branching"])
        self._geom0 = self._elong + self._branch
        self._ent_on = 0.0 if self._mode == "entanglement_ablated" else 1.0

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _toughness(self):
        c = self.config
        ent = self._ent_on * float(c["ent_coeff"]) * (self._elong * self._branch)
        return _clip01(float(c["adhesion_coeff"]) * self._adh + ent), ent

    def _advance(self, dt):
        c = self.config
        lr = float(c["selection_rate"]) * float(c["heritability"]) * dt
        mut = float(c["mutation"])
        geom_evolves = self._mode in ("geometry_enabled", "entanglement_ablated")
        # toughness gradients (analytic): d/d adh = adhesion_coeff;
        # d/d elong = ent_on*ent_coeff*branch; d/d branch = ent_on*ent_coeff*elong
        self._adh = _clip01(self._adh + lr * float(c["adhesion_coeff"])
                            + self._rng.gauss(0.0, mut))
        if geom_evolves:
            g_elong = self._ent_on * float(c["ent_coeff"]) * self._branch
            g_branch = self._ent_on * float(c["ent_coeff"]) * self._elong
            self._elong = _clip01(self._elong + lr * g_elong + self._rng.gauss(0.0, mut))
            self._branch = _clip01(self._branch + lr * g_branch + self._rng.gauss(0.0, mut))
        else:  # adhesion_only: geometry frozen (no drift — the clean control)
            pass

    def _observables(self):
        tough, ent = self._toughness()
        entangle = self._elong * self._branch
        return {
            "evolved_robustness": tough,
            "evolved_geometry_response": (self._elong + self._branch) - self._geom0,
            "entanglement_toughness_fraction": (ent / tough) if tough > 1e-9 else 0.0,
            "radius": 1.0 + 2.0 * self._elong,                 # elongated bodies read as larger radius
            "packing_fraction": _clip01(0.9 - 0.5 * self._branch),  # branching lowers packing (more porous)
            "porosity": _clip01(0.1 + 0.5 * self._branch),
            "branch_entanglement": entangle,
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
