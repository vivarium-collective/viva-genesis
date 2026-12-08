"""Public-good cooperation process (S10) — invertase, local retention and cheaters.

S10 asks: *can local resource sharing drive multicellularity WITHOUT external size selection?*
This is a reduced replicator model of the Koschwanez et al. (2011, 2013) invertase public good:
invertase-secreting cells (producers / cooperators) hydrolyse sucrose into monosaccharide, a
partially-diffusible **public good**. A fraction ``retention`` of a producer's product is captured
locally (by itself / its clonal cluster); the rest ``(1 - retention)`` leaks into a shared pool
available to everyone — including non-producing **cheaters**, who pay no secretion cost.

Per-capita benefit:
  producer = retention * production + shared_per_capita  - secretion_cost
  cheater  =                         shared_per_capita
so the cooperator advantage is ``retention * production - secretion_cost`` — the shared pool
cancels. Cooperators win **iff locally-retained benefit exceeds the secretion cost**, i.e. when
clustering (high ``retention``) assorts producers with their own product. Crucially there is **no
predation or settling** here: the only benefit is metabolic, so a cooperator win is cooperation —
not external size selection — driving multicellularity.

Producer frequency evolves by replicator dynamics on that fitness difference. ``retention`` encodes
the spatial regime: high (clustered / assorted) vs low (well-mixed, the public good leaks).

Observables: ``cooperator_advantage`` (producer − cheater fitness), ``producer_fixation`` (change
in producer frequency over the run), ``local_product_retention`` (the realised retention),
``producer_freq``, ``collective_growth``.

Scope: a reduced assortment/public-good replicator, not an explicit spatial reaction-diffusion of
sucrose/monosaccharide (that coupling is the S12 transport fidelity). It isolates whether local
retention alone (no size selection) lets cooperation drive clustering, and the cheater-invasion regime.
"""
from __future__ import annotations

from process_bigraph import Process

_OBS = ("cooperator_advantage", "producer_fixation", "local_product_retention",
        "producer_freq", "collective_growth")


class PublicGoodCooperationProcess(Process):
    """Producer vs cheater replicator under a locally-retained invertase public good (no size selection)."""

    config_schema = {
        "retention": {"_type": "float", "_default": 0.8},        # fraction of product captured locally (clustering/assortment)
        "production": {"_type": "float", "_default": 1.0},       # monosaccharide produced per producer (sucrose availability x invertase)
        "secretion_cost": {"_type": "float", "_default": 0.25},  # cost a producer pays to secrete invertase
        "baseline_fitness": {"_type": "float", "_default": 1.0},
        "selection_rate": {"_type": "float", "_default": 0.3},   # replicator update rate
        "init_producer_freq": {"_type": "float", "_default": 0.5},
        "size_selection": {"_type": "float", "_default": 0.0},   # external size reward (0 = NO predation/settling — the S10 point)
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._p = float(c["init_producer_freq"])
        self._p0 = self._p
        self._growth = 0.0

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _fitness(self):
        c = self.config
        prod = float(c["production"])
        ret = float(c["retention"])
        shared = (1.0 - ret) * prod * self._p          # leaked pool, per capita (shared by all)
        size_bonus = float(c["size_selection"]) * self._p   # OFF by default (no external size selection)
        f_prod = float(c["baseline_fitness"]) + ret * prod + shared - float(c["secretion_cost"]) + size_bonus
        f_cheat = float(c["baseline_fitness"]) + shared + size_bonus
        return f_prod, f_cheat

    def _advance(self, dt):
        c = self.config
        f_prod, f_cheat = self._fitness()
        fbar = self._p * f_prod + (1.0 - self._p) * f_cheat
        # replicator: dp/dt = p (f_prod - fbar)
        if fbar > 1e-9:
            self._p += float(c["selection_rate"]) * self._p * (f_prod - fbar) / fbar * dt
        self._p = 0.0 if self._p < 0.0 else (1.0 if self._p > 1.0 else self._p)
        self._growth = fbar

    def _observables(self):
        f_prod, f_cheat = self._fitness()
        return {
            "cooperator_advantage": f_prod - f_cheat,
            "producer_fixation": self._p - self._p0,
            "local_product_retention": float(self.config["retention"]),
            "producer_freq": self._p,
            "collective_growth": self._growth,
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
