"""Multilevel-selection process (S13) — evolutionary individuality under conflict.

S13 asks: *when does collective selection overcome selfish cellular selection?* A metapopulation
of groups each carries a frequency ``p`` of a **costly cooperative trait** (somatic investment).

- WITHIN a group, selfish proliferators (cheaters) out-reproduce cooperators, so ``p`` falls:
  Δp_within = -cost · p(1-p). This is the cell-level selection AGAINST cooperation.
- BETWEEN groups, more-cooperative groups are more productive (group fitness W = 1 + benefit·p),
  so they contribute more propagules — selection FOR cooperation. Each propagule group is founded
  by a **bottleneck** of ``bottleneck_size`` cells (a binomial founder sample), which regenerates
  between-group variance; a small bottleneck ⇒ high relatedness ⇒ large between-group variance.

Each step applies within-group selection, then group reproduction (parents ∝ W) with the
bottleneck founder sampling. The **Price decomposition** of the global trait change Δz̄ is recorded
directly: ``between_group_price_term = Cov_g(W, p)/W̄`` and ``within_group_price_term =
E_g[Δp_within]`` (negative). Collective selection overcomes conflict when the between term (fed by
relatedness) outweighs the within term, so ``net_trait_change`` (realised Δz̄ over the run) is > 0
**despite** a measurably negative within-group term.

``mode``: ``selection`` (benefit + cost) or ``neutral`` (benefit=cost=0 — the matched drift control
that corrects for boundary drift).

Scope: a reduced metapopulation/Price model on realised group-frequency lineages (not an explicit
agent-resolved within-group lineage tree); it isolates the relatedness/bottleneck conditions under
which group selection wins and verifies the Price decomposition against the observed trait change.
"""
from __future__ import annotations

import numpy as np
from process_bigraph import Process

_OBS = ("net_trait_change", "between_group_price_term", "within_group_price_term",
        "group_coop_freq", "between_group_variance")


class MultilevelSelectionProcess(Process):
    """Group-structured selection on a costly cooperative trait, with an explicit Price decomposition."""

    config_schema = {
        "mode": {"_type": "string", "_default": "selection"},     # selection | neutral
        "n_groups": {"_type": "integer", "_default": 400},
        "benefit": {"_type": "float", "_default": 0.6},           # group-productivity benefit per cooperator freq
        "cost": {"_type": "float", "_default": 0.15},             # within-group cost of cooperation (cheater advantage)
        "relatedness": {"_type": "float", "_default": 0.9},       # propagule relatedness: hi => clonal founders (between-group variance); lo => well-mixed founders
        "init_coop_freq": {"_type": "float", "_default": 0.3},
        "mutation": {"_type": "float", "_default": 0.01},
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._rng = np.random.default_rng(int(c["seed"]))
        self._neutral = str(c["mode"]) == "neutral"
        G = int(c["n_groups"])
        # initialize group cooperator-frequencies with spread (so between-group variance exists)
        self._p = np.clip(self._rng.normal(float(c["init_coop_freq"]), 0.15, G), 0.0, 1.0)
        self._z0 = float(self._p.mean())
        self._between = 0.0
        self._within = 0.0

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _advance(self, dt):
        c = self.config
        benefit = 0.0 if self._neutral else float(c["benefit"])
        cost = 0.0 if self._neutral else float(c["cost"])
        p = self._p
        # 1. within-group selection (cheaters win within): Δp = -cost * p(1-p)
        dp_within = -cost * p * (1.0 - p) * dt
        self._within = float(dp_within.mean())
        p = np.clip(p + dp_within, 0.0, 1.0)
        # 2. between-group selection: group fitness W = 1 + benefit*p
        W = 1.0 + benefit * p
        Wbar = float(W.mean())
        self._between = float(np.cov(W, p, bias=True)[0, 1] / Wbar) if Wbar > 0 else 0.0
        # 3. group reproduction (parents chosen ∝ W — between-group selection) + founding.
        #    relatedness r sets how a propagule is founded:
        #      - clonal (prob r): a single founder lineage from the selected parent -> p = 0 or 1
        #        (bernoulli on the parent's composition). This REGENERATES between-group variance
        #        and TRANSMITS the parent's selected trait -> group selection is effective.
        #      - well-mixed (prob 1-r): founded from the global pool -> p ≈ global mean, so there is
        #        NO between-group variance and the parent's selection is not transmitted -> only the
        #        (negative) within-group term acts.
        G = len(p)
        probs = W / W.sum()
        parents = self._rng.choice(G, size=G, p=probs)
        r = 0.0 if self._neutral else float(c["relatedness"])
        gmean = float(p.mean())
        clonal = self._rng.random(G) < r
        clonal_vals = (self._rng.random(G) < p[parents]).astype(float)   # 0/1 clonal founder from the selected parent
        mixed_vals = np.full(G, gmean)                                   # well-mixed founder: no between-group variance
        founders = np.where(clonal, clonal_vals, mixed_vals)
        mut = float(c["mutation"])
        founders = np.clip(founders + self._rng.normal(0.0, mut, G), 0.0, 1.0)
        self._p = founders

    def _observables(self):
        p = self._p
        return {
            "net_trait_change": float(p.mean() - self._z0),
            "between_group_price_term": self._between,
            "within_group_price_term": self._within,
            "group_coop_freq": float(p.mean()),
            "between_group_variance": float(p.var()),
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
