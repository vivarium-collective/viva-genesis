# AGENTS.md

Guidance for AI coding assistants (and humans following the same flow)
working in this workspace. Read this before opening a PR.

Workspaces built from [viva-template] inherit this file as the seed; extend
it as the workspace grows (see v2ecoli's AGENTS.md for a fully-fleshed
example covering process-bigraph composition, biological domain rules,
etc.). The conventions below are **framework-wide** — they apply to every
viva-superpowers workspace.

[viva-template]: https://github.com/vivarium-collective/viva-template

## What this workspace is

`genesis` is a viva-superpowers **hybrid** repo: it holds BOTH the **simulator** —
the `viva_genesis` package of composites, processes, and genuine-engine bridges
(under `viva_genesis/`) — AND the **scientific content**: investigations under
`workspace/investigations/<slug>/` and per-study YAML + runs under
`workspace/studies/<slug>/`. The genuine engines it composes (PHREEQC, FiPy, FEniCS,
Tellurium, eQuilibrator, OpenMM, CPM) stay in their own simulator-only repos and are
pulled as dependencies (`pyproject.toml` `[tool.uv.sources]`). The default install
is the composition/simulator core; the investigation framework (workbench /
discovery-engine / superpowers) installs via the `[workspace]` extra. Studies
reference composites by their dotted path (`viva_genesis.composites.*`) and declare
the simulator version via `simulator:` in each `study.yaml` (pinned to this repo).
See [`README.md`](README.md) and [`NEXT_STEPS.md`](NEXT_STEPS.md) for the
workspace's purpose + onboarding flow.

## PR conventions

Two distinct PR types live in any viva-superpowers workspace, and they
look different on GitHub:

### Feature / fix PRs (merge candidates)

Standard `gh pr create`. Conventional-commit-style title (`feat(...)`,
`fix(...)`, `chore(...)`, `docs(...)`). Opens **ready-for-review** (not
draft). Targets `main`. CI must pass before merge. Live examples: most
PRs on `main`'s log.

These ship infrastructure: composites, processes, listeners, visualizations,
schema bumps, documentation. They are the unit of change that lands on
`main`.

### Investigation PRs (living integration branches)

A long-running branch hosting an **investigation** (a collection of
related studies under a shared research question). **NOT a merge target**
— the branch lives indefinitely; infrastructure carved out of it ships
via separate feature PRs against `main`.

Two conventions:

1. **Title prefix `investigation:`** — e.g.
   `investigation: <slug> — <one-line research question>`. Visually
   distinguishes investigation branches from feature PRs in the
   GitHub PR list.

2. **Draft state** — open with `gh pr create --draft …` (or, when
   creating from the vivarium-workbench GitHub tab, the `draft=True`
   default applies automatically). Draft signals "don't merge me" to
   both reviewers and to GitHub's auto-merge / branch-policy machinery.

The PR body should call out:

- That this branch is NOT a merge target.
- Companion **feature PRs** (already merged) that ship the infrastructure
  this investigation depends on, vs. **content** that stays on this
  branch (study YAMLs, expert PDFs, rendered reports, references).
- The investigation's primary research question + headline figures.
- The current "verdict" (see the v4 narrative spine's `executive.verdict`
  + `report.verdict` fields on the constituent studies).

### When in doubt: feature first, investigation second

If a change is reusable across investigations — a new Process class, a
schema field, a dashboard endpoint, a script other workspaces could
adopt — it belongs in a **feature PR** against `main`, NOT on an
investigation branch. The investigation branch then consumes the merged
infrastructure rather than carrying it.

## Close-investigation workflow

When an investigation is done (research question answered, narrative
written, report rendered), run:

    /viva:investigate close <slug>

This stamps the investigation YAML with `status: closed`, populates
`contributors[]` (derived from `git log` + agent sessions), copies the
rendered HTML report into `workspace/investigations/<slug>/report.html` (git-
tracked artifact), commits on the branch, and opens a PR. **Never auto-
merges.** Reviewer clicks merge in the GitHub UI.

See `/viva:investigate close --help` for details.

## Consolidation conventions (one-concept, many-arms studies)

When folding several studies into one consolidated `og-<concept>` study (an explicit
`arms:` list, headline bounded by the most-caveated arm), follow these rules — each
was a real hole the consolidation wave hit and now has a guard:

1. **Quote `role:`/prose scalars in `investigation.yaml`.** A multi-line *plain*
   scalar containing `": "` (colon-space) is read by YAML as a mapping indicator, so
   the whole file fails `yaml.safe_load`. An unparseable `investigation.yaml` makes
   the dashboard drop the investigation AND silently skips the gate-member-in-roster
   audit. Block-scalar (`>-` / `|`) **or** single-quote any `role:`/prose scalar that
   contains `: ` — either parses. Enforced by `scripts/lint-workspace.py` (hard-fail
   on parse) + `tests/test_workspace_integrity.py`.

2. **On a fold, repoint EVERY hardcoded artifact path — source AND tests, not just
   `study.yaml`.** A fold `git mv`s `artifacts/`+`viz/` into
   `og-<concept>/{artifacts,viz}/<source-slug>/`. The audit lint only checks
   `study.yaml` refs + run provenance, so a path left at the pre-fold location in
   the `viva_genesis` source (in this repo under `viva_genesis/` — a viz `_default`,
   an evaluator constant) or in a `tests/` file fails only at runtime / in the full
   suite. Grep both for the folded slug's
   artifact paths and repoint. Enforced by the `stale-source-artifact-path` lint
   check + `test_workspace_integrity.py` (source) — tests that read a folded study's
   artifact/sims path must be repointed by hand.

3. **Preserve numeric handoff by adopting the canonical arm's `plan_id`** when any
   other study references it numerically (`builds_on` / `handoff from:`/`to:`), so
   those edges keep resolving after the fold.

4. **Run the FULL not-slow `pytest` suite + `scripts/lint-workspace.py` before every
   consolidation PR** — not just the lint. Tests read committed artifacts (and
   sometimes sims) by path; the lint does not cover that.
