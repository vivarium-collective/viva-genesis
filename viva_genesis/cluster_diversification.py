"""Cluster-diversification process (S14) — niches after multicellularity.

S14 asks: *does multicellularity create niches that support divergent evolutionary strategies?* Two
cluster strategies compete under a growth-survival trade-off (e.g. large-slow vs small-fast), with
Lotka-Volterra competition coefficients: strategy A limits itself (``a_aa``) more than it limits B
(``a_ba``), and vice versa (``a_bb`` > ``a_ab``). That niche differentiation makes fitness negatively
frequency-dependent, so each strategy invades when rare and the two stably coexist.

``mode``:
- ``tradeoff``    differentiated niches (a_aa>a_ba, a_bb>a_ab) -> stable coexistence.
- ``no_tradeoff`` a single optimum / shared niche (symmetric strong competition) -> competitive
                  exclusion (one lineage is lost) — the control.

Replicator dynamics evolve the frequency ``p`` of strategy A. Observables:
``reciprocal_invasion_when_rare`` (min of each strategy's growth rate when rare — >0 ⇒ mutual
invasibility), ``frequency_dependence`` (d(fitness_A − fitness_B)/dp — <0 ⇒ stabilizing),
``min_lineage_frequency`` (min(p, 1−p) at steady state — >0 ⇒ both persist).

Scope: a reduced two-strategy frequency-dependent competition model (Lotka-Volterra / replicator),
grounded by the Bozdag/Pineau 2024 long-term coexistence experiment; not an explicit spatial
resource field. It isolates whether a growth-survival trade-off yields stable coexistence vs exclusion.
"""
from __future__ import annotations

from process_bigraph import Process

_MODES = ("tradeoff", "no_tradeoff")
_OBS = ("reciprocal_invasion_when_rare", "frequency_dependence", "min_lineage_frequency",
        "lineage_freq_a", "lineage_freq_b")


class ClusterDiversificationProcess(Process):
    """Two cluster strategies under frequency-dependent competition: coexistence vs exclusion."""

    config_schema = {
        "mode": {"_type": "string", "_default": "tradeoff"},
        "r_a": {"_type": "float", "_default": 1.0},        # intrinsic growth, strategy A (large-slow)
        "r_b": {"_type": "float", "_default": 1.0},        # intrinsic growth, strategy B (small-fast)
        "a_aa": {"_type": "float", "_default": 1.0},       # A-on-A competition (self-limitation)
        "a_bb": {"_type": "float", "_default": 1.0},       # B-on-B
        "a_ab": {"_type": "float", "_default": 0.5},       # B-on-A (interspecific)
        "a_ba": {"_type": "float", "_default": 0.5},       # A-on-B (interspecific)
        "selection_rate": {"_type": "float", "_default": 0.3},
        "init_freq_a": {"_type": "float", "_default": 0.5},
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._mode = str(c["mode"]) if str(c["mode"]) in _MODES else "tradeoff"
        self._p = float(c["init_freq_a"])
        self._minp = self._p

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _coeffs(self):
        c = self.config
        if self._mode == "no_tradeoff":
            # shared niche / single optimum: interspecific ~ intraspecific, asymmetric -> exclusion
            return 1.0, 1.0, 1.1, 1.1   # a_aa, a_bb, a_ab(B on A strong), a_ba
        return float(c["a_aa"]), float(c["a_bb"]), float(c["a_ab"]), float(c["a_ba"])

    def _fitness(self, p):
        c = self.config
        a_aa, a_bb, a_ab, a_ba = self._coeffs()
        q = 1.0 - p
        f_a = float(c["r_a"]) * (1.0 - (a_aa * p + a_ab * q))
        f_b = float(c["r_b"]) * (1.0 - (a_bb * q + a_ba * p))
        return f_a, f_b

    def _advance(self, dt):
        f_a, f_b = self._fitness(self._p)
        fbar = self._p * f_a + (1.0 - self._p) * f_b
        if abs(fbar) > 1e-9:
            self._p += float(self.config["selection_rate"]) * self._p * (f_a - fbar) / abs(fbar) * dt
        self._p = 0.0 if self._p < 0.0 else (1.0 if self._p > 1.0 else self._p)
        self._minp = min(self._minp, self._p, 1.0 - self._p)

    def _observables(self):
        # invasion-when-rare: growth-rate advantage of each strategy at the opposite extreme
        fa_rare, fb_common = self._fitness(0.02)      # A rare
        fa_common, fb_rare = self._fitness(0.98)      # B rare
        inv_a = fa_rare - fb_common                   # A can invade a B-dominated population if >0
        inv_b = fb_rare - fa_common                   # B can invade an A-dominated population if >0
        # frequency dependence of the fitness difference (should be negative = stabilizing)
        f_a1, f_b1 = self._fitness(0.3); f_a2, f_b2 = self._fitness(0.7)
        freq_dep = ((f_a2 - f_b2) - (f_a1 - f_b1)) / 0.4
        return {
            "reciprocal_invasion_when_rare": min(inv_a, inv_b),
            "frequency_dependence": freq_dep,
            "min_lineage_frequency": min(self._p, 1.0 - self._p),
            "lineage_freq_a": self._p,
            "lineage_freq_b": 1.0 - self._p,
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
