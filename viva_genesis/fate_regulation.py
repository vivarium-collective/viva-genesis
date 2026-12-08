"""Developmental-regulation process (S11) — does plasticity evolve into reliable programs?

S11 asks: *can environmental plasticity evolve into reliable developmental programs?* A group's
adaptive fate pattern is its soma fraction; the optimal soma fraction depends on the environment,
``s*(E) = s0 + slope * E``. A regulation maps environment -> soma fraction, and group reproductive
fitness peaks when soma matches the optimum: ``fitness = max(0, 1 - sharp*|soma - s*(E)|)``.

Four regimes (``mode``):

- ``evolved``    the regulation ``soma = clip(a + b*E)`` evolves its parameters (a, b) by selection
                 (hill-climbing on fitness across random TRAINING environments) → it learns to track
                 ``s*(E)`` → high fitness AND generalises to HELD-OUT environments (true plasticity).
- ``no_fate``    soma = 0 (no differentiation) — the matched no-differentiation control.
- ``random_fate`` soma ~ U(0,1) each time — differentiation with no reliable pattern.
- ``imposed_fixed`` soma = s*(mean training E), a fixed imposed rule — good on training, FAILS on
                 held-out environments (it is not plastic).

Observables: ``evolved_fate_fitness_gain`` (training fitness over the no-fate baseline),
``pattern_reproducibility`` (1 - variability of the fate given the environment),
``heldout_fitness_retention`` (held-out fitness / training fitness — the generalisation /
not-solely-imposed test).

Scope: a reduced regulation-evolution model (a plastic reaction-norm selected across environments),
grounded COMPARATIVELY by the Volvox germ/soma programs (Matt & Umen 2018; Hanschen 2014; rlsD),
NOT calibrated to a specific gene-regulatory network or to yeast. It tests whether evolvable
plasticity yields reliable, generalising development versus no-fate / random / imposed controls.
"""
from __future__ import annotations

import numpy as np
from process_bigraph import Process

_MODES = ("evolved", "no_fate", "random_fate", "imposed_fixed")
_OBS = ("evolved_fate_fitness_gain", "pattern_reproducibility", "heldout_fitness_retention",
        "soma_fraction", "training_fitness")


def _clip01(x):
    return float(np.clip(x, 0.0, 1.0))


class FateRegulationProcess(Process):
    """Evolving a soma-fate reaction-norm across environments, vs no-fate / random / imposed controls."""

    config_schema = {
        "mode": {"_type": "string", "_default": "evolved"},
        "s0": {"_type": "float", "_default": 0.2},            # optimal soma fraction intercept
        "slope": {"_type": "float", "_default": 0.6},         # optimal soma fraction slope in E
        "sharpness": {"_type": "float", "_default": 2.0},     # fitness peak sharpness around s*(E)
        "train_e_max": {"_type": "float", "_default": 0.7},   # training environments drawn from [0, train_e_max]
        "mutation": {"_type": "float", "_default": 0.03},     # regulation-parameter mutation (hill-climb step)
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._mode = str(c["mode"]) if str(c["mode"]) in _MODES else "evolved"
        self._rng = np.random.default_rng(int(c["seed"]))
        self._a = 0.0    # evolved reaction-norm intercept
        self._b = 0.0    # evolved reaction-norm slope
        self._train_fit = []
        self._heldout_fit = []
        self._nofate_fit = []
        self._soma = 0.0
        self._repro = []   # (E_bucket, soma) to measure reproducibility

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _s_star(self, E):
        return _clip01(float(self.config["s0"]) + float(self.config["slope"]) * E)

    def _fitness(self, soma, E):
        return max(0.0, 1.0 - float(self.config["sharpness"]) * abs(soma - self._s_star(E)))

    def _soma_for(self, E, *, rng):
        c = self.config
        if self._mode == "no_fate":
            return 0.0
        if self._mode == "random_fate":
            return float(rng.uniform(0.0, 1.0))
        if self._mode == "imposed_fixed":
            return self._s_star(0.5 * float(c["train_e_max"]))   # fixed at the mean-training optimum
        return _clip01(self._a + self._b * E)                    # evolved reaction norm

    def _advance(self, dt):
        c = self.config
        E = float(self._rng.uniform(0.0, float(c["train_e_max"])))   # a training environment
        soma = self._soma_for(E, rng=self._rng)
        self._soma = soma
        f_train = self._fitness(soma, E)

        # evolution (hill-climb a,b on fitness) — only in the evolved mode
        if self._mode == "evolved":
            mut = float(c["mutation"])
            a2 = _clip01(self._a + self._rng.normal(0, mut))
            b2 = float(np.clip(self._b + self._rng.normal(0, mut), -1.5, 1.5))
            f2 = self._fitness(_clip01(a2 + b2 * E), E)
            if f2 >= f_train:
                self._a, self._b = a2, b2
                soma = _clip01(self._a + self._b * E)
                f_train = f2

        self._train_fit.append(f_train)
        self._nofate_fit.append(self._fitness(0.0, E))
        # held-out environment (outside the training range)
        Eh = float(self._rng.uniform(float(c["train_e_max"]), 1.0))
        self._heldout_fit.append(self._fitness(self._soma_for(Eh, rng=self._rng), Eh))
        # reproducibility probe: same fixed E, measure soma spread
        self._repro.append(self._soma_for(0.5, rng=np.random.default_rng(0)) if self._mode != "random_fate"
                           else float(self._rng.uniform(0, 1)))

    def _mean_tail(self, xs, frac=0.3):
        if not xs:
            return 0.0
        n = max(1, int(len(xs) * frac))
        return float(np.mean(xs[-n:]))

    def _observables(self):
        tf = self._mean_tail(self._train_fit)
        nf = self._mean_tail(self._nofate_fit)
        hf = self._mean_tail(self._heldout_fit)
        # reproducibility: 1 - normalized spread of the fate at a fixed environment (tail)
        tail = self._repro[-max(1, int(len(self._repro) * 0.3)):] if self._repro else [0.0]
        repro = 1.0 - min(1.0, 2.0 * float(np.std(tail)))
        return {
            "evolved_fate_fitness_gain": tf - nf,
            "pattern_reproducibility": repro,
            "heldout_fitness_retention": (hf / tf) if tf > 1e-9 else 0.0,
            "soma_fraction": self._soma,
            "training_fitness": tf,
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
