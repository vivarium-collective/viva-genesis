"""Multicellular life-cycle process (S07) — emergence of an autonomous life cycle.

A reduced agent/group model of cell collectives in which **reproduction emerges from
growth + adhesion + fracture, with no imposed reproductive schedule** (except in the
``mechanical_fragmentation`` null, where fracture IS imposed — the baseline the
autonomous modes are judged against).

The unit is a *collective* (a connected clonal group) carried in ``self._groups`` as a
persistent-ID lineage:

    gid -> {lineage, size, trait, age, parent, born_step, last_repro_step,
            n_offspring, reproduced, is_propagule}

Each group grows (logistic, shared carrying capacity). When a group reaches
``fracture_size`` it **fractures**: it sheds a propagule — a NEW group with a NEW
persistent id, a parent->offspring link, and an inherited heritable ``trait``. Because
offspring carry a *new* persistent id, a later spatial re-contact never re-merges them
into the parent lineage (the anti-remerge guard: lineage identity is by id, not by
momentary connectivity), so numerical remerging is never miscounted as reproduction.

Four life-cycle modes (``mode``) set HOW reproduction and inheritance work:

- ``clonal``               incomplete separation; propagule trait = parent + small noise
                           (high parent-offspring heritability). Growth-driven (autonomous).
- ``aggregation``          propagule trait drawn from the population pool (mixed ancestry),
                           so parent-offspring heritability collapses. Growth-driven.
- ``mechanical_fragmentation``  fracture is IMPOSED on a fixed interval, not growth-driven:
                           these events are NOT counted as autonomous reproduction
                           (the null baseline the question is posed against).
- ``single_cell_bottleneck``  the propagule is a single cell (size 1) carrying the parent
                           trait exactly — clonal through a tight bottleneck.

Observables emitted (the S07 acceptance measures):
``autonomous_reproduction_events`` (growth-driven only), ``propagule_size``,
``time_to_reproduction``, ``independent_offspring_viability`` (fraction of propagule
groups that themselves grew to reproductive size and reproduced), and
``realized_group_heritability`` (parent-offspring trait correlation).

Inferential scope: a reduced group-level life-cycle model (not explicit 3-D mechanics /
CPM — that is the S08 fidelity). It establishes WHETHER an autonomous, heritable life
cycle emerges from growth+fracture and HOW the mode changes heritability, not a
calibrated propagule geometry.
"""
from __future__ import annotations

import math
import random

from process_bigraph import Process

_MODES = ("clonal", "aggregation", "mechanical_fragmentation", "single_cell_bottleneck")

_OBS = (
    "autonomous_reproduction_events",
    "propagule_size",
    "time_to_reproduction",
    "independent_offspring_viability",
    "realized_group_heritability",
    "n_groups",
    "total_size",
    "parent_offspring_links",
)


def _pearson(xs, ys):
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    syy = sum((y - my) ** 2 for y in ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    if sxx <= 1e-12 or syy <= 1e-12:
        return 0.0
    return sxy / math.sqrt(sxx * syy)


class MulticellularLifeCycleProcess(Process):
    """Emergent multicellular life cycle over a persistent-ID group lineage.

    State is held on the instance (``self._groups`` etc.) and persists across
    ``update`` calls; the typed observable stores receive per-step deltas (the same
    pattern as ``CellCollectiveProcess``).
    """

    config_schema = {
        "mode": {"_type": "string", "_default": "clonal"},
        "growth_rate": {"_type": "float", "_default": 0.18},          # logistic growth of group size per unit time
        "fracture_size": {"_type": "float", "_default": 8.0},         # group size that triggers growth-driven fracture
        "propagule_fraction": {"_type": "float", "_default": 0.35},   # fraction of size shed as a propagule (clonal/aggregation)
        "carrying_capacity": {"_type": "float", "_default": 600.0},   # shared K on total size (keeps the run bounded)
        "imposed_fracture_interval": {"_type": "float", "_default": 10.0},  # mechanical_fragmentation: impose fracture every N steps
        "trait_noise": {"_type": "float", "_default": 0.04},          # heritable-trait mutation at reproduction (clonal)
        "init_trait": {"_type": "float", "_default": 0.6},            # founder group trait (e.g. adhesion propensity)
        "maturity_age": {"_type": "float", "_default": 6.0},          # min age before an offspring counts toward viability
        "seed": {"_type": "integer", "_default": 1},
    }

    def __init__(self, config=None, core=None):
        super().__init__(config, core)
        c = self.config
        self._mode = str(c["mode"]) if str(c["mode"]) in _MODES else "clonal"
        self._rng = random.Random(int(c["seed"]))
        self._step = 0
        self._next_gid = 1
        # founder collective
        self._groups = {
            0: {"lineage": 0, "size": 1.0, "trait": float(c["init_trait"]), "age": 0.0,
                "parent": None, "born_step": 0, "last_repro_step": 0,
                "n_offspring": 0, "reproduced": False, "is_propagule": False},
        }
        # running tallies
        self._auto_events = 0
        self._links = 0
        self._propagule_sizes = []
        self._repro_intervals = []
        self._herit_pairs = []          # (parent_trait, offspring_trait) at each reproduction
        self._offspring_created = 0     # groups born as propagules
        self._offspring_reproduced = 0  # of those, how many reproduced in turn

    def inputs(self):
        return {k: "float" for k in _OBS}

    def outputs(self):
        return self.inputs()

    def _population_trait_pool(self):
        return [g["trait"] for g in self._groups.values()]

    def _reproduce(self, gid, g, *, imposed):
        """Shed a propagule from group ``gid``; returns nothing, mutates world."""
        c = self.config
        mode = self._mode
        if mode == "single_cell_bottleneck":
            prop_size = 1.0
            off_trait = g["trait"]                       # exact clonal copy through the bottleneck
        elif mode == "aggregation":
            prop_size = max(1.0, float(c["propagule_fraction"]) * g["size"])
            pool = self._population_trait_pool()         # mixed ancestry -> low heritability
            off_trait = self._rng.choice(pool) if pool else g["trait"]
            off_trait += self._rng.gauss(0.0, float(c["trait_noise"]))
        else:  # clonal or mechanical_fragmentation
            prop_size = max(1.0, float(c["propagule_fraction"]) * g["size"])
            off_trait = g["trait"] + self._rng.gauss(0.0, float(c["trait_noise"]))
        off_trait = min(1.0, max(0.0, off_trait))
        prop_size = min(prop_size, g["size"] - 1.0) if g["size"] > 2.0 else 1.0

        g["size"] -= prop_size
        oid = self._next_gid
        self._next_gid += 1
        self._groups[oid] = {
            "lineage": oid, "size": prop_size, "trait": off_trait, "age": 0.0,
            "parent": gid, "born_step": self._step, "last_repro_step": self._step,
            "n_offspring": 0, "reproduced": False, "is_propagule": True,
        }
        g["n_offspring"] += 1
        g["reproduced"] = True
        self._links += 1
        self._offspring_created += 1
        self._propagule_sizes.append(prop_size)
        self._repro_intervals.append(max(1.0, self._step - g["last_repro_step"]))
        g["last_repro_step"] = self._step
        self._herit_pairs.append((g["trait"], off_trait))
        if not imposed:
            self._auto_events += 1
        # if the PARENT was itself born as a propagule, it has now reproduced -> viable offspring
        if g.get("is_propagule") and not g.get("_counted_viable"):
            g["_counted_viable"] = True
            self._offspring_reproduced += 1

    def _advance(self, dt):
        c = self.config
        self._step += 1
        total = sum(g["size"] for g in self._groups.values())
        K = float(c["carrying_capacity"])
        gr = float(c["growth_rate"])
        logistic = max(0.0, 1.0 - total / K) if K > 0 else 0.0

        # growth
        for g in self._groups.values():
            g["age"] += dt
            g["size"] += gr * g["size"] * logistic * dt

        # reproduction
        frac = float(c["fracture_size"])
        imposed_mode = self._mode == "mechanical_fragmentation"
        do_imposed = imposed_mode and (self._step % max(1, int(c["imposed_fracture_interval"])) == 0)
        for gid, g in list(self._groups.items()):
            if imposed_mode:
                if do_imposed and g["size"] >= 2.0:
                    self._reproduce(gid, g, imposed=True)
            else:
                if g["size"] >= frac:
                    self._reproduce(gid, g, imposed=False)

        # bound the number of tracked groups (cull the oldest tiny ones) to stay tractable
        if len(self._groups) > 500:
            victims = sorted(self._groups.items(), key=lambda kv: (kv[1]["size"], -kv[1]["age"]))[:len(self._groups) - 500]
            for gid, _ in victims:
                if gid != 0:
                    self._groups.pop(gid, None)

    def _observables(self):
        n = len(self._groups)
        total = sum(g["size"] for g in self._groups.values())
        prop = (sum(self._propagule_sizes) / len(self._propagule_sizes)) if self._propagule_sizes else 0.0
        ttr = (sum(self._repro_intervals) / len(self._repro_intervals)) if self._repro_intervals else 0.0
        # viability: of propagule groups mature enough to have had a chance, fraction that reproduced
        mature = [g for g in self._groups.values()
                  if g.get("is_propagule") and g["age"] >= float(self.config["maturity_age"])]
        if mature:
            viability = sum(1.0 for g in mature if g["reproduced"]) / len(mature)
        elif self._offspring_created:
            viability = self._offspring_reproduced / self._offspring_created
        else:
            viability = 0.0
        xs = [p for p, _ in self._herit_pairs]
        ys = [o for _, o in self._herit_pairs]
        herit = max(0.0, _pearson(xs, ys))    # report the non-negative parent-offspring correlation
        return {
            "autonomous_reproduction_events": float(self._auto_events),
            "propagule_size": float(prop),
            "time_to_reproduction": float(ttr),
            "independent_offspring_viability": float(viability),
            "realized_group_heritability": float(herit),
            "n_groups": float(n),
            "total_size": float(total),
            "parent_offspring_links": float(self._links),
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
