# Cycle-02 build plan — From Collectives to Organisms

Prepared 2026-12-06 from the Cycle-02 report *From Collectives to Organisms: the coevolution
of form, function and individuality*. This is the concrete model-building roadmap for studies
**S07–S14** (scaffolded as Design-stage studies). Nothing here has been built or run yet; the
acceptance criteria on each study are **pre-registered directional priors**, to be made
quantitative after the empirical inventory and pilot variance estimates.

## Principle: compose mechanisms, not disconnected models

One evolving multiscale composite should accumulate validated mechanisms. Each process has an
explicit interface, units, update semantics and observables. **The group is a dynamically
identified lineage (connected component), not a permanently assigned compartment.** Record the
causal paths between scales as typed dependencies, not merely as associated study outcomes.

## Scales / components (the target composite)

| Scale | Method & interface | Status / reuse |
|---|---|---|
| Ecology | Agent-based / population process: resources, selection, migration, competing lineages | extend `cell_collective` (Cycle 1) |
| Collective lineage | Dynamic graph: connected components, fracture events, ancestry, viable-descendant fitness | **build** (S07 core) |
| Spatial mechanics | CPM / 3D particle mechanics: geometry, contact, force, division, fracture | `viva-cpm` (CPM) + **build** 3D branching backend (S08) |
| Transport | Reaction–diffusion & advection: concentration fields, exchange fluxes, porosity | `viva-fenics` (FEM adv–diff–Soret) (S09, S12) |
| Cell cycle & regulation | ODE / SBML / Boolean: growth, division events, sensing, fate, memory | `viva-tellurium` (SBML) + Boolean (S11) |
| Metabolism | Yeast9 dynamic-FBA: local substrates, exchange flux, growth rate, maintenance | **build** Yeast9 dFBA via `viva-cobra` (S09, S10) |
| Genome & inheritance | Stochastic process: mutable traits, ploidy, parent→offspring genotype | **build** (S13) |

## Reusable adapters (each needs explicit unit conversion, scheduling, conservation tests, a reference fixture)

- field→cell sampling and cell→field conservative deposition
- metabolic flux→growth conversion
- division-event→mechanics and inheritance
- geometry→transport porosity
- connectivity→lineage tracking
- lineage→ecological selection

## Feedback across scales (record as typed dependencies)

Genome & regulation determine cell properties → cell properties generate collective geometry →
geometry modifies transport → transport changes metabolism & growth → growth drives mechanical
reproduction → ecological selection changes genotype frequencies.

## Per-study build targets

| Study | Planned composite | Backend(s) to build/reuse | Primary empirical anchors |
|---|---|---|---|
| **S07** life cycle | `multicellularity_life_cycle` | dynamic-lineage graph + mechanics (viva-cpm / particle) | Ratcliff 2015, Pentz 2023 |
| **S08** architecture | `multicellularity_architecture_3d` | 3D branching particle/mechanics (+ CPM cross-check) | Bozdag 2023, Day 2024, Tong 2025 |
| **S09** metabolic scales | `yeast9_spatial_dfba` | Yeast9 dFBA (viva-cobra) ⊗ O2/glucose/ethanol fields (viva-fenics) | Bozdag 2021, Yeast9 (Zhang 2024) |
| **S10** cooperation | `invertase_public_good` | extracellular invertase + sucrose hydrolysis + transport | Koschwanez 2011, 2013 |
| **S11** dev regulation | `fate_regulation` | SBML stemness / Boolean fate + mutable thresholds, memory, signaling | Volvox transcriptome, regA/rlsD (comparative) |
| **S12** physiological transport | `physiological_transport` | 3D morphology ⊗ diffusion–advection ⊗ porous-media/fluid (viva-fenics) | Narayanasamy 2025, Wong 2025 |
| **S13** individuality/conflict | `individuality_conflict` | stochastic inheritance + Price decomposition on realized lineages | (methodological; realized-lineage heritability) |
| **S14** diversification | `cluster_diversification` | competing evolving cluster populations + shared resource fields | Bozdag 2024 (coexistence) |

## Data ingestion protocol (per source)

Record DOI, repo version / accession, license, acquisition date, checksum, units, treatment
definitions, strain, replicate identifiers and measurement uncertainty. Preserve raw files;
generate a versioned normalized table and a mapping to model outputs. **Partition by experimental
treatment or lineage, not by individual observations from the same replicate**, so held-out tests
are not leaky. No claim of data calibration is made at ingestion time.

## Execution priority (gated)

1. **Empirical inventory** — MuLTEE, oxygen, clonal/aggregative and predation data; audit access, create held-out partitions.
2. **Autonomous reproduction** — S07 then S08 on a shared 3D-mechanics + lineage-tracker model.
3. **Spatial metabolism** — S09 (Yeast9 + transport adapters).
4. **Conflict** — S10 and S13 (actual cellular competition).
5. **Development & transport** — S11, S12.
6. **Diversification** — S14, after the reproductive and metabolic foundations are validated.

## What would make the next build real (definition of done for the first milestone)

A shared autonomous life-cycle model (S07) that: tracks connected-component lineages with
persistent IDs across multiple complete cycles; produces independent offspring that themselves grow
and reproduce; and whose held-out propagule-size and reproductive-timing distributions match
empirical uncertainty better than an imposed-fragmentation baseline — **run, persisted via an
emitter, and graded against a pre-registered band set after pilot variance estimates.**
