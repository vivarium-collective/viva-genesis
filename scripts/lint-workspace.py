#!/usr/bin/env python3
"""Validate workspace.yaml + cross-references. Exit non-zero on failure."""
from __future__ import annotations
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from collections import Counter

import yaml
from jsonschema import Draft7Validator, FormatChecker


def _try_get_registry(ws_root: Path, ws_data: dict) -> set | None:
    """Try to introspect build_core() and return a set of registered process names.

    Returns None if introspection fails (caller should warn, not fail).
    """
    package_name = ws_data.get("package_path") or ("viva_" + ws_data.get("name", "").replace("-", "_"))
    try:
        py = sys.executable
        script = f"""
import json, sys
try:
    from {package_name}.core import build_core
    core = build_core()
    try:
        names = sorted(core.process_registry.list())
    except Exception:
        try:
            names = sorted(core.process_registry.registry.keys())
        except Exception:
            names = []
    print(json.dumps(names))
except Exception as e:
    print(json.dumps([]))
"""
        result = subprocess.run(
            [py, "-c", script],
            cwd=ws_root, capture_output=True, text=True, timeout=15,
        )
        if result.returncode != 0 or not result.stdout.strip():
            return None
        names = json.loads(result.stdout.strip().split("\n")[-1])
        if isinstance(names, list):
            return set(names)
        return None
    except Exception:
        return None


def _validate_simulation_processes(ws_data: dict, registry: set | None) -> list[str]:
    """Return error strings for simulation process refs not in registry.

    If registry is None (introspection failed), returns empty list (warning only).
    """
    if registry is None:
        return []
    errors = []
    for sim in ws_data.get("simulations", []) or []:
        if not isinstance(sim, dict):
            continue
        for proc in sim.get("processes", []) or []:
            if proc not in registry:
                errors.append(
                    f"simulation '{sim.get('name', '?')}' references missing process '{proc}'"
                )
    return errors


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


WS_ROOT = Path(__file__).resolve().parents[1]
WS_FILE = WS_ROOT / "workspace.yaml"

# Canonical flat layout — keep in sync with the WorkspacePaths resolver
# (vivarium_workbench.lib.workspace_paths.LAYOUT_DEFAULTS). Directory locations
# come from the optional `layout:` map in workspace.yaml; unset keys default to
# the flat name, so a workspace with no `layout:` block is unchanged.
_LAYOUT_DEFAULTS = {
    "studies": "studies", "investigations": "investigations",
    "composites": "composites", "references": "references",
    "datasets": "datasets", "notes": "notes", "experiments": "experiments",
    "reports": "reports", "pbg": ".pbg", "scripts": "scripts",
    "tests": "tests", "docs": "docs",
}


def _load_layout() -> dict:
    cfg = {}
    if WS_FILE.exists():
        try:
            cfg = yaml.safe_load(WS_FILE.read_text()) or {}
        except Exception:
            cfg = {}
    layout = dict(_LAYOUT_DEFAULTS)
    for k, v in (cfg.get("layout") or {}).items():
        if k in _LAYOUT_DEFAULTS and isinstance(v, str) and v:
            layout[k] = v
    return layout


_LAYOUT = _load_layout()


def _dir(name: str) -> Path:
    """Absolute path to a workspace directory, honoring workspace.yaml `layout:`."""
    return WS_ROOT / _LAYOUT[name]


def _schema(name: str) -> dict:
    p = _dir("pbg") / "schemas" / name
    if not p.exists():
        sys.exit(f"missing schema at {p}; was workspace scaffolded?")
    return json.loads(p.read_text())


def _fail(msg: str) -> None:
    print(f"LINT FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def main() -> None:
    if not WS_FILE.exists():
        _fail(f"{WS_FILE} not found — run inside a workspace")
    ws = yaml.safe_load(WS_FILE.read_text())

    # Schema version guard: fail clearly for unsupported (e.g. v1) workspaces.
    # v2 and v3 are both accepted (v3 adds default_baseline); see
    # .pbg/schemas/workspace.schema.json (schema_version enum).
    schema_ver = ws.get("schema_version")
    if schema_ver not in (2, 3):
        _fail(
            f"workspace.yaml is schema v{schema_ver}; "
            "only schema v2 and v3 are supported. "
            "Run `python3 scripts/_migrate_v1_to_v2.py` to migrate a v1 workspace."
        )

    Draft7Validator(_schema("workspace.schema.json"), format_checker=FormatChecker()).validate(ws)

    # Datasets
    for d in ws.get("datasets", []):
        path, url, sha = d.get("path"), d.get("url"), d.get("sha256")
        if path is not None:
            full = WS_ROOT / path
            if not full.exists():
                _fail(f"dataset '{d['name']}' path missing: {path}")
            elif sha:
                actual = _sha256(full)
                if actual != sha:
                    _fail(f"dataset '{d['name']}' sha256 mismatch (recorded={sha[:16]}…, actual={actual[:16]}…)")
        elif url is not None:
            if not sha:
                _fail(f"dataset '{d['name']}' has url but no sha256")
        else:
            _fail(f"dataset '{d['name']}' has neither path nor url")

    # References cross-ref
    refs_yaml = _dir("references") / "claims.yaml"
    bib = _dir("references") / "papers.bib"
    if refs_yaml.exists() and bib.exists():
        claims = (yaml.safe_load(refs_yaml.read_text()) or {}).get("claims", {}) or {}
        bib_text = bib.read_text()
        bib_keys = set(re.findall(r"@\w+\{([A-Za-z0-9_:-]+),", bib_text))
        for claim, key in claims.items():
            if isinstance(key, list):
                for k in key:
                    if k not in bib_keys:
                        _fail(f"claim '{claim}' references missing bib key '{k}'")
            elif isinstance(key, str):
                if key not in bib_keys:
                    _fail(f"claim '{claim}' references missing bib key '{key}'")

    # Expert docs path existence + optional sha256 verification
    for doc in ws.get("expert_docs", []) or []:
        doc_path = doc.get("path", "")
        if doc_path:
            full = WS_ROOT / doc_path
            if not full.exists():
                _fail(
                    f"expert_docs entry '{doc.get('name', '?')}' path missing: {doc_path} "
                    f"(expected at {full})"
                )
            sha = doc.get("sha256")
            if sha:
                actual = _sha256(full)
                if actual != sha:
                    _fail(f"expert_docs '{doc.get('name', '?')}' sha256 mismatch (recorded={sha[:16]}…, actual={actual[:16]}…)")

    # References PDFs: always verify sha256 + bib_key cross-reference
    bib = _dir("references") / "papers.bib"
    bib_keys: set = set()
    if bib.exists():
        bib_text = bib.read_text()
        bib_keys = set(re.findall(r"@\w+\{([A-Za-z0-9_:-]+),", bib_text))
    for pdf_entry in ws.get("references_pdfs", []) or []:
        bib_key = pdf_entry.get("bib_key", "")
        pdf_path = pdf_entry.get("path", "")
        sha = pdf_entry.get("sha256", "")
        if bib_key and bib_keys and bib_key not in bib_keys:
            _fail(f"references_pdfs entry '{bib_key}' has no matching entry in papers.bib")
        if pdf_path:
            full = WS_ROOT / pdf_path
            if not full.exists():
                _fail(f"references_pdfs '{bib_key}' path missing: {pdf_path}")
            elif sha:
                actual = _sha256(full)
                if actual != sha:
                    _fail(f"references_pdfs '{bib_key}' sha256 mismatch (recorded={sha[:16]}…, actual={actual[:16]}…)")

    # Collect registered simulation names.
    registered_sim_names: set = set()
    for sim in ws.get("simulations", []) or []:
        if not isinstance(sim, dict):
            continue
        sim_name = sim.get("name", "?")
        registered_sim_names.add(sim_name)
        # t_end > t_start
        t_start = sim.get("t_start")
        t_end = sim.get("t_end")
        if t_start is not None and t_end is not None:
            if float(t_end) <= float(t_start):
                _fail(f"simulation '{sim_name}' has t_end ({t_end}) <= t_start ({t_start})")

    # Visualization simulation references.
    for viz in ws.get("visualizations", []) or []:
        if not isinstance(viz, dict):
            continue
        viz_name = viz.get("name", "?")
        # simulation reference
        viz_sim = viz.get("simulation")
        if viz_sim and registered_sim_names and viz_sim not in registered_sim_names:
            _fail(f"visualization '{viz_name}' references missing simulation '{viz_sim}'")

    # Simulation process references (best-effort: warn if registry unavailable).
    has_process_refs = any(
        isinstance(s, dict) and s.get("processes")
        for s in ws.get("simulations", []) or []
    )
    if has_process_refs:
        registry = _try_get_registry(WS_ROOT, ws)
        if registry is None:
            print(
                "LINT WARNING: Could not introspect build_core() — "
                "simulation process references not validated.",
                file=sys.stderr,
            )
        else:
            for err in _validate_simulation_processes(ws, registry):
                _fail(err)

    # ---- Summary -------------------------------------------------------
    # Count expert_docs
    expert_docs = ws.get("expert_docs", []) or []
    n_expert = len(expert_docs)

    # Count bib keys
    bib_file = _dir("references") / "papers.bib"
    bib_keys_found: set = set()
    if bib_file.exists():
        bib_keys_found = set(re.findall(r"@\w+\{([A-Za-z0-9_:-]+),", bib_file.read_text()))
    n_bib = len(bib_keys_found)

    # Count claims
    claims_file = _dir("references") / "claims.yaml"
    n_claims = 0
    if claims_file.exists():
        try:
            claims_data = yaml.safe_load(claims_file.read_text()) or {}
            if isinstance(claims_data, dict):
                n_claims = len(claims_data.get("claims", claims_data) or {})
            elif isinstance(claims_data, list):
                n_claims = len(claims_data)
        except Exception:
            # Fall back to line count
            n_claims = sum(1 for ln in claims_file.read_text().splitlines() if ln.strip() and not ln.startswith("#"))

    # Enumerate studies
    study_schema_path = _dir("pbg") / "schemas" / "study.schema.json"
    study_schema: dict | None = None
    if study_schema_path.exists():
        try:
            study_schema = json.loads(study_schema_path.read_text())
        except Exception:
            pass

    # Try to import vivarium_workbench for dashboard-equivalent validation.
    _dashboard_load_spec = None
    _dashboard_spec_error = None
    _dashboard_importable = False
    try:
        from vivarium_workbench.lib.investigations import (  # type: ignore[import]
            load_spec as _dashboard_load_spec,
            InvestigationSpecError as _dashboard_spec_error,
        )
        _dashboard_importable = True
    except ImportError:
        pass  # warn once in summary; don't hard-fail

    study_names: list[str] = []
    study_statuses: list[str] = []
    study_warnings: list[str] = []
    studies_by_dir: dict[str, dict] = {}  # for the audit checks below
    # F-friction #6: keep a separate count of studies that fail dashboard
    # load so the summary line can swap ✓ for ✗ when any fail. Without this,
    # the summary said `dashboard ✓` while WARN lines underneath said
    # `fails dashboard load`. Headline + body must agree.
    n_studies_failed_dashboard = 0

    for study_yaml_path in sorted((_dir("studies")).glob("*/study.yaml")):
        study_dir = study_yaml_path.parent.name
        try:
            study_data = yaml.safe_load(study_yaml_path.read_text()) or {}
            s_name = study_data.get("name", study_dir)
            s_status = study_data.get("status", "unknown")
            study_names.append(s_name)
            study_statuses.append(s_status)
            studies_by_dir[study_dir] = study_data

            # Validate against JSON schema if available
            if study_schema is not None:
                try:
                    from jsonschema import Draft202012Validator
                    validator = Draft202012Validator(study_schema)
                    errs = sorted(validator.iter_errors(study_data), key=lambda e: list(e.path))
                    for err in errs:
                        path_str = ".".join(str(p) for p in err.path) if err.path else "(root)"
                        study_warnings.append(f"  WARN study {s_name}: [{path_str}] {err.message}")
                except ImportError:
                    # jsonschema draft 2020-12 validator not available; fall back silently
                    try:
                        Draft7Validator(study_schema, format_checker=FormatChecker()).validate(study_data)
                    except Exception as ve:
                        study_warnings.append(f"  WARN study {s_name}: {ve.message}")
                except Exception as ve:
                    study_warnings.append(f"  WARN study {s_name}: {ve}")

            # Dashboard-equivalent validation: run the same migration + validation
            # path that the running dashboard uses (catches v3→v4 field collisions
            # and other issues that JSON Schema alone cannot detect).
            if _dashboard_load_spec is not None:
                try:
                    _dashboard_load_spec(study_yaml_path)
                except _dashboard_spec_error as e:
                    study_warnings.append(
                        f"  WARN study {s_name} fails dashboard load: {e}"
                    )
                    n_studies_failed_dashboard += 1
        except Exception as exc:
            study_warnings.append(f"  WARN could not parse {study_yaml_path}: {exc}")

    # ---- Audit checks (hard-fail) --------------------------------------
    # Pure checks live in viva_genesis.audit_checks; resolve their inputs here.
    _audit_errors: list[str] = []
    try:
        from viva_genesis.audit_checks import (
            check_baseline_params,
            check_unguarded_optional_imports,
            check_dangling_refs,
            check_dangling_edge_targets,
            check_artifacts_exist,
            check_planned_not_passed,
            check_verdict_evidence,
            check_knife_edge_margins,
            check_units_present,
            check_gate_matched_null,
            check_gate_members_in_roster,
            check_used_imports_declared,
            check_evidence_basis_enum,
            check_evidence_basis_coverage,
            check_vacuous_inferred_coverage,
            check_arm_resource_refs,
        )
    except Exception as _e:  # viva_genesis not importable here — warn, don't fail
        print(f"LINT WARNING: audit checks skipped ({_e})", file=sys.stderr)
    else:
        # (1) baseline params must be declared parameters of their composite.
        gen_parameters: dict[str, set] | None = None
        try:
            import viva_genesis.composites  # noqa: F401  (registers generators)
            from process_bigraph.composite_generator import _REGISTRY as _CG
            gen_parameters = {
                k: set((getattr(e, "parameters", None) or {}).keys())
                for k, e in _CG.items()
                if k.startswith("viva_genesis.composites.")
            }
        except Exception as _e:
            print(f"LINT WARNING: baseline-param check skipped — "
                  f"could not introspect composite parameters ({_e})", file=sys.stderr)
        if gen_parameters is not None:
            _audit_errors += [f"baseline-param: {e}"
                              for e in check_baseline_params(studies_by_dir, gen_parameters)]

        # (3) optional-dep imports in tests/ must be importorskip-guarded.
        optional_deps = {"viva_openmm", "openmm", "rdkit", "phreeqpython",
                         "reaktoro", "fipy", "simtk"}
        try:
            import tomllib
            _pp = tomllib.loads((WS_ROOT / "pyproject.toml").read_text())
            # The project's OWN distribution is never optional to its own tests —
            # a hybrid repo's `dev` extra may self-reference it (e.g.
            # `viva-genesis[workspace]`), which must not make `import viva_genesis`
            # an unguarded-optional violation.
            _own = str(_pp.get("project", {}).get("name", "")).strip().replace("-", "_")
            for _deps in (_pp.get("project", {}).get("optional-dependencies", {}) or {}).values():
                for _d in _deps or []:
                    _nm = re.split(r"[<>=!~;\[ ]", str(_d))[0].strip().replace("-", "_")
                    if _nm and _nm not in ("pytest", "pytest_cov", _own):
                        optional_deps.add(_nm)
        except Exception:
            pass  # fall back to the hardcoded set
        _test_files = []
        _tests_dir = WS_ROOT / "tests"
        if _tests_dir.exists():
            for _tf in sorted(_tests_dir.rglob("test_*.py")):
                try:
                    _test_files.append((str(_tf.relative_to(WS_ROOT)), _tf.read_text()))
                except Exception:
                    pass
        _audit_errors += [f"optional-import: {e}"
                          for e in check_unguarded_optional_imports(_test_files, optional_deps)]

        # ---- Batch 2: evidence-integrity checks ------------------------
        _all_slugs = set(studies_by_dir)
        # A — dangling cross-references (from_test / run_ids / cites / prerequisites).
        _audit_errors += [f"dangling-ref: {e}"
                          for e in check_dangling_refs(studies_by_dir, _all_slugs, bib_keys_found)]
        # A2 — study-graph EDGE targets (builds_on / parent_studies / handoff from,to)
        # must resolve to a CURRENT study: by slug, or by a current study's plan_id.
        # Closes the stale-folded-edge gap (cites resolved but edge targets did not).
        # The allowlist is EXPLICIT + documented (never a silent skip) and a last resort.
        _all_plan_ids = {s["plan_id"] for s in studies_by_dir.values()
                         if isinstance(s.get("plan_id"), int)}
        _EDGE_TARGET_ALLOWLIST: set = set()   # e.g. {"plan:NN"} for a documented planned-but-unscaffolded concept
        _audit_errors += [f"dangling-edge-target: {e}"
                          for e in check_dangling_edge_targets(
                              studies_by_dir, _all_slugs, _all_plan_ids, _EDGE_TARGET_ALLOWLIST)]

        # A3 — study-arm `resource:` refs must resolve to a registered Resource id
        # in viva_genesis/data/vg_data/structured_resources.yaml (resources[].id).
        # Same fail-loud "points at something that isn't there" class as the edge
        # check, for the Resource layer (#153 introduced arm resource refs).
        _resource_ids: set = set()
        _sr_path = WS_ROOT / "viva_genesis" / "data" / "vg_data" / "structured_resources.yaml"
        if _sr_path.exists():
            try:
                _sr = yaml.safe_load(_sr_path.read_text()) or {}
                _resource_ids = {r.get("id") for r in (_sr.get("resources") or [])
                                 if isinstance(r, dict) and r.get("id")}
            except Exception as _exc:
                print(f"LINT WARNING: arm-resource-ref check skipped — could not read "
                      f"structured_resources.yaml ({_exc})", file=sys.stderr)
        _audit_errors += [f"arm-resource-ref: {e}"
                          for e in check_arm_resource_refs(studies_by_dir, _resource_ids)]

        # B — committed artifacts must exist for ran/passed studies. Artifact paths
        # are workspace-root-relative; run store_paths are study-dir-relative and
        # usually git-ignored (run DBs aren't committed) — those are skipped.
        import subprocess as _sp

        def _resolve_artifact(_slug: str, _rel: str) -> str:
            _full = (WS_ROOT / _rel) if str(_rel).startswith("workspace/") \
                else (_dir("studies") / _slug / _rel)
            try:
                if _sp.run(["git", "check-ignore", str(_full)],
                           capture_output=True, cwd=str(WS_ROOT)).returncode == 0:
                    return "ignored"
            except Exception:
                pass
            return "ok" if _full.exists() else "missing"

        _audit_errors += [f"artifact-missing: {e}"
                          for e in check_artifacts_exist(studies_by_dir, _resolve_artifact)]

        # C — a planned canonical baseline cannot be a passed result.
        _audit_errors += [f"planned-but-passed: {e}"
                          for e in check_planned_not_passed(studies_by_dir)]

        # D — a supported verdict / passed gate needs its primary test outcome == PASS.
        _audit_errors += [f"verdict-evidence: {e}"
                          for e in check_verdict_evidence(studies_by_dir)]

        # Roster — every plan_gates member must be in the investigation studies roster.
        for _inv_path in sorted((_dir("investigations")).glob("*/investigation.yaml")):
            try:
                _inv = yaml.safe_load(_inv_path.read_text()) or {}
            except Exception as _exc:
                # HARD-FAIL: an unparseable investigation.yaml silently skipped the
                # gate-member-in-roster check for the whole consolidation wave. A
                # skipped check is worse than no check. Most common cause: a
                # multi-line plain `role:`/prose scalar containing ": " (colon-space),
                # which YAML reads as a mapping indicator — quote such scalars.
                _audit_errors.append(
                    f"investigation-parse: {_inv_path.relative_to(WS_ROOT)} is not valid YAML "
                    f"({_exc}) — quote any multi-line role/prose scalar containing ': '")
                continue
            if _inv.get("plan_gates"):
                _roster = set(_inv.get("studies") or [])
                _audit_errors += [f"gate-member-roster: {e}" for e in
                                  check_gate_members_in_roster(_inv.get("name", _inv_path.parent.name),
                                                               _inv["plan_gates"], _roster)]

        # G — a gate authored passed must be derivation-passed (matched-null confirmed).
        # Best-effort: inert until plan_progress + plan_gates land on this branch.
        try:
            from viva_genesis.plan_progress import build_plan_progress
            for _inv_path in sorted((_dir("investigations")).glob("*/investigation.yaml")):
                _inv = yaml.safe_load(_inv_path.read_text()) or {}
                if _inv.get("plan_gates"):
                    _rows = build_plan_progress(_inv, studies_by_dir)
                    _audit_errors += [f"gate-matched-null: {e}"
                                      for e in check_gate_matched_null(_rows, _inv["plan_gates"])]
        except Exception:
            pass

        # H — every external simulator-wrapper package the code uses must be
        # declared in workspace.yaml imports: (so the dashboard Repositories tab
        # and affected-study attribution see it). Detected DETERMINISTICALLY by a
        # source scan — NOT via build_core's registry, whose resolution needs the
        # optional sim deps (viva_openmm/OpenMM, dolfinx) that CI does not install
        # and whose import drags in viva_genesis/__init__'s heavy deps:
        #   (a) `import viva_X` / `from viva_X import` across viva_genesis/**, and
        #   (b) `local:<ProcessName>` composite addresses whose class is a known
        #       external wrapper (the curated map below) — those imports are
        #       guarded/optional, so (a) alone can miss a guarded-only reference.
        # The workspace's own package and framework/toolchain packages (e.g.
        # viva_superpowers — the authoring plugin, not a referenced simulator
        # repo) are excluded: only reference-imported wrappers belong in imports:.
        _FRAMEWORK_PACKAGES = {"viva_superpowers"}
        _EXTERNAL_LOCAL_PROCESS_PACKAGE = {
            "EquilibratorThermoStep": "viva_equilibrator",
            "FenicsReactiveTransportProcess": "viva_fenics",
            "FenicsThermophoreticTrapProcess": "viva_fenics",
            "OpenMMMartiniProcess": "viva_openmm",
        }
        _pkg_root = WS_ROOT / "viva_genesis"
        _used_pkgs: dict[str, str] = {}
        # The simulator package (viva_genesis) now lives in its own repo
        # (viva-genesis-sim), so it is NOT checked out here. Source scans below
        # (import-declaration + stale-artifact-path) then simply have nothing to
        # scan — keep _srcs bound so they no-op instead of raising.
        _srcs: list = []
        if _pkg_root.exists():
            _imp_re = re.compile(r"^[ \t]*(?:from|import)[ \t]+(viva_[a-z0-9_]+)", re.M)
            _addr_re = re.compile(r"local:([A-Za-z0-9_]+)")
            _py_files = [(p.relative_to(WS_ROOT), p) for p in sorted(_pkg_root.rglob("*.py"))]
            _srcs = []
            for _rel, _py in _py_files:
                try:
                    _srcs.append((_rel, _py.read_text()))
                except Exception:
                    continue
            # Pass 1: direct imports (the authoritative, strongest evidence).
            for _rel, _src in _srcs:
                for _name in _imp_re.findall(_src):
                    if _name.startswith("viva_genesis") or _name in _FRAMEWORK_PACKAGES:
                        continue
                    _used_pkgs.setdefault(_name, f"imported in {_rel}")
            # Pass 2: local:<Process> addresses for external wrappers whose import
            # is guarded/optional — only add a package not already seen via import.
            for _rel, _src in _srcs:
                for _proc in _addr_re.findall(_src):
                    _pkg = _EXTERNAL_LOCAL_PROCESS_PACKAGE.get(_proc)
                    if _pkg and _pkg not in _FRAMEWORK_PACKAGES:
                        _used_pkgs.setdefault(_pkg, f"local:{_proc} in {_rel}")
        _declared_pkgs = {
            (_v or {}).get("package")
            for _v in (ws.get("imports") or {}).values()
            if isinstance(_v, dict) and (_v or {}).get("package")
        }
        _audit_errors += [f"used-import-undeclared: {e}"
                          for e in check_used_imports_declared(_used_pkgs, _declared_pkgs)]

        # I — every workspace artifact/viz path hardcoded in viva_genesis/ source
        # must resolve on disk. A consolidation fold git-mv's artifacts into the
        # consolidated study dir; a source reader left at the pre-fold path then
        # fails only at RUNTIME (a dashboard viz / an evaluator read), which neither
        # the audit lint nor pytest covers. This catches that class deterministically
        # from the same source scan as H. Matches both full ".../X.json|.html" paths
        # and split-literal ".../artifacts/<slug>/" directory prefixes.
        _path_re = re.compile(r"workspace/studies/[A-Za-z0-9_./-]+")
        for _rel, _src in _srcs:
            for _tok in _path_re.findall(_src):
                if _tok.endswith((".json", ".html")):
                    if not (WS_ROOT / _tok).is_file():
                        _audit_errors.append(
                            f"stale-source-artifact-path: {_rel} references '{_tok}' "
                            f"which is not a file on disk (a fold moved it? repoint the source path)")
                elif _tok.endswith("/") and ("/artifacts/" in _tok or "/viz/" in _tok):
                    if not (WS_ROOT / _tok).is_dir():
                        _audit_errors.append(
                            f"stale-source-artifact-path: {_rel} references directory '{_tok}' "
                            f"which does not exist (a fold moved it? repoint the source path)")

        # §6.2 — calibration-vs-prediction tagging. An out-of-enum evidence_basis
        # value is an authoring error (hard-fail); absence is tolerated while
        # tagging lands study by study (WARN, study-level coverage). Field shape
        # locked with genesis-writer; distinct axis from band_basis.
        _audit_errors += [f"evidence-basis-enum: {e}"
                          for e in check_evidence_basis_enum(studies_by_dir)]

        # §6.6 — avoid vacuous gates: a DELIVERED finding must not credit a
        # zero-count inferred-tier gate (zero inferred reactions) or a
        # balance-by-construction write-gate as substantive coverage/chemistry.
        # Forward guard — inert while the study honestly keeps such findings
        # status: planned; fails loud the moment a vacuous gate is credited.
        # Resolve coverage reports (atlas-style {"headline": {...}}) keyed by the
        # behavior_test artifact path, so rule (b) reads the authoritative
        # balance_violations_held signal rather than guessing from a 0 count.
        _coverage_reports: dict[str, dict] = {}
        for _spec in studies_by_dir.values():
            for _bt in _spec.get("behavior_tests") or []:
                _art = isinstance(_bt, dict) and _bt.get("artifact")
                if not _art or not str(_art).endswith(".json") or _art in _coverage_reports:
                    continue
                _full = (WS_ROOT / _art) if str(_art).startswith("workspace/") else None
                if _full and _full.is_file():
                    try:
                        _doc = json.loads(_full.read_text())
                        if isinstance(_doc, dict) and isinstance(_doc.get("headline"), dict):
                            _coverage_reports[_art] = _doc["headline"]
                    except Exception:
                        pass
        _audit_errors += [f"vacuous-inferred-gate: {e}"
                          for e in check_vacuous_inferred_coverage(studies_by_dir, _coverage_reports)]

        # E/F — WARN only (don't fail): knife-edge margins + missing units.
        for _w in check_knife_edge_margins(studies_by_dir):
            print(f"LINT WARNING: knife-edge: {_w}", file=sys.stderr)
        for _w in check_units_present(studies_by_dir):
            print(f"LINT WARNING: units: {_w}", file=sys.stderr)
        for _w in check_evidence_basis_coverage(studies_by_dir):
            print(f"LINT WARNING: evidence-basis: {_w}", file=sys.stderr)

    # G (BLOCKING, scoped to changed studies) — the readiness-linter gate.
    #
    # WHY THIS IS BLOCKING NOW: the shared report linter (the same gate /viva:report
    # and the dashboard run) already flags a study that "looks done but isn't" —
    # study_claim_empty, verdict_divergence, missing_visualizations,
    # visualization_address_unresolved, incomplete_summaries, missing_provenance.
    # This script USED to import it and surface only `missing_visualizations` as a
    # non-blocking WARNING, so those findings never failed CI. That is exactly how a
    # batch of studies merged "evaluated" with empty claims, divergent verdicts, and
    # dead viz addresses (eukaryogenesis, PR #247) — nothing gated it.
    #
    # The fix is a gate, but scoped to the studies THIS branch changed (diff vs the
    # merge base), not the whole workspace: that blocks NEW regressions without
    # requiring the entire pre-existing backlog be cleaned first. It blocks on
    # error-level findings AND the STUDY_COMPLETENESS family (e.g. the warning-level
    # study_claim_empty), and honours the authored opt-outs in
    # .pbg/report-lint-overrides.json. A study legitimately still in design records an
    # override there (documented) rather than silently shipping incomplete.
    try:
        try:
            from discovery_engine.reporting.linter import (
                lint_workspace_report as _lwr,
                load_overrides as _load_ov,
                STUDY_COMPLETENESS_CHECKS as _COMPLETENESS,
            )
        except Exception:  # pragma: no cover — forward-compat alias
            from viva_superpowers.report_linter import (  # type: ignore
                lint_workspace_report as _lwr,
                load_overrides as _load_ov,
                STUDY_COMPLETENESS_CHECKS as _COMPLETENESS,
            )

        def _changed_study_slugs(ws_root: Path) -> set[str] | None:
            """Slugs of studies changed vs the base branch plus any uncommitted/staged
            edits. Returns None when git can't tell us (never block spuriously on a
            weird checkout). Robust to the SHALLOW checkout CI uses: it fetches the
            base ref and uses a two-dot diff (tree-vs-tree), which does not need a
            common merge-base the shallow history may lack."""
            import os as _os

            def _diff(a: str, b: str) -> list[str] | None:
                r = subprocess.run(["git", "diff", "--name-only", a, b],
                                   cwd=ws_root, capture_output=True, text=True)
                return r.stdout.split() if r.returncode == 0 else None

            paths: set[str] = set()
            determined = False
            base_rev: str | None = None  # the revision studies are diffed against
            base_ref = _os.environ.get("GITHUB_BASE_REF")  # set on a PR
            if base_ref:
                # CI (pull_request): the checkout is shallow and may lack origin/<base>,
                # so fetch it explicitly, then two-dot diff against it.
                subprocess.run(
                    ["git", "fetch", "--no-tags", "--depth=1", "origin",
                     f"+refs/heads/{base_ref}:refs/remotes/origin/{base_ref}"],
                    cwd=ws_root, capture_output=True, text=True)
                d = _diff(f"origin/{base_ref}", "HEAD")
                if d is not None:
                    paths.update(d)
                    determined = True
                    base_rev = f"origin/{base_ref}"
            if not determined:
                # Local / push: three-dot vs origin/main (uses merge-base; fine with
                # full history), then fallbacks.
                for b in ("origin/main", "origin/master", "main", "master"):
                    mb = subprocess.run(["git", "merge-base", b, "HEAD"],
                                        cwd=ws_root, capture_output=True, text=True)
                    if mb.returncode != 0:
                        continue
                    d = _diff(mb.stdout.strip(), "HEAD")
                    if d is not None:
                        paths.update(d)
                        determined = True
                        base_rev = mb.stdout.strip()
                        break
            # Local WIP (unstaged + staged), so a pre-commit / pre-push run catches it too.
            for args in (["git", "diff", "--name-only"], ["git", "diff", "--cached", "--name-only"]):
                r = subprocess.run(args, cwd=ws_root, capture_output=True, text=True)
                if r.returncode == 0:
                    paths.update(r.stdout.split())
            if not determined and not paths:
                return None
            slugs: set[str] = set()
            slug_paths: dict[str, set[str]] = {}
            for p in paths:
                m = re.search(r"(?:^|/)studies/([^/]+)/", p)
                if m:
                    slugs.add(m.group(1))
                    slug_paths.setdefault(m.group(1), set()).add(p)
            # Exempt pin-only repoints: a study whose ONLY changed file is its
            # study.yaml, and whose study.yaml differs from base ONLY in the
            # `simulator:` block, is not a substantive change — don't drag it (and
            # the pre-existing incompleteness backlog) into the blocking gate. A
            # whole-workspace simulator version bump (e.g. an un-split) is the
            # canonical case. Any non-pin edit keeps the study in the gate.
            if base_rev:
                try:
                    from viva_genesis.audit_checks import study_diff_is_pin_only
                except Exception:
                    study_diff_is_pin_only = None  # type: ignore
                if study_diff_is_pin_only is not None:
                    for slug, ps in slug_paths.items():
                        if len(ps) != 1:
                            continue  # other files for this study changed too
                        path = next(iter(ps))
                        if not path.endswith("study.yaml"):
                            continue
                        base_r = subprocess.run(["git", "show", f"{base_rev}:{path}"],
                                                cwd=ws_root, capture_output=True, text=True)
                        head_r = subprocess.run(["git", "show", f"HEAD:{path}"],
                                                cwd=ws_root, capture_output=True, text=True)
                        head_text = head_r.stdout if head_r.returncode == 0 else None
                        if head_text is None:
                            fp = ws_root / path
                            head_text = fp.read_text(encoding="utf-8") if fp.exists() else None
                        if (base_r.returncode == 0 and head_text is not None
                                and study_diff_is_pin_only(base_r.stdout, head_text)):
                            slugs.discard(slug)
            return slugs

        _changed = _changed_study_slugs(WS_ROOT)
        if _changed is None:
            print("LINT WARNING: readiness gate skipped — could not determine changed "
                  "studies from git (not a repo / no base).", file=sys.stderr)
        elif _changed:
            _overrides = _load_ov(WS_ROOT)
            _blocking = [
                _f for _f in _lwr(WS_ROOT)
                if getattr(_f, "study_slug", None) in _changed
                and (getattr(_f, "level", None) == "error"
                     or getattr(_f, "check", None) in _COMPLETENESS)
                and getattr(_f, "override_key", None) not in _overrides
            ]
            if _blocking:
                print(f"\nLINT ERROR: readiness gate — {len(_blocking)} blocking "
                      f"finding(s) on studies changed by this branch "
                      f"({', '.join(sorted(_changed))}):", file=sys.stderr)
                for _f in _blocking:
                    print(f"  [{_f.level}] {_f.check}: {_f.study_slug} @ {_f.field_path}",
                          file=sys.stderr)
                    print(f"      {_f.message}", file=sys.stderr)
                    print(f"      fix it, or (if the study is genuinely still in design) "
                          f"record this override_key in .pbg/report-lint-overrides.json: "
                          f"{_f.override_key}", file=sys.stderr)
                _audit_errors.append(
                    f"readiness gate: {len(_blocking)} blocking finding(s) on changed studies "
                    f"(see details above) — author the missing content or record a documented override."
                )
    except Exception as _e:
        print(f"LINT WARNING: readiness gate skipped "
              f"(report linter unavailable: {_e})", file=sys.stderr)

    if _audit_errors:
        for _e in _audit_errors:
            print(f"LINT ERROR: {_e}", file=sys.stderr)
        sys.exit(1)

    n_studies = len(study_names)
    status_counts = Counter(study_statuses)
    status_summary = ", ".join(f"{v} {k}" for k, v in sorted(status_counts.items()))

    # Enumerate investigations (added 2026-05-18 per mem3dg-readdy friction §8 —
    # "Lint summary doesn't mention investigations". Investigations are lighter
    # than studies — typically just name, title, studies[] — but they're the
    # first artifact a workspace promotion lands, so the lint summary should
    # confirm they exist + parse.)
    inv_schema_path = _dir("pbg") / "schemas" / "investigation.schema.json"
    inv_schema: dict | None = None
    if inv_schema_path.exists():
        try:
            inv_schema = json.loads(inv_schema_path.read_text())
        except Exception:
            pass

    inv_names: list[str] = []
    inv_warnings: list[str] = []
    # Cross-reference target — the slugs we'll check investigation references
    # against. Computed once from the studies directory rather than per-iter.
    on_disk_study_slugs = {p.parent.name for p in
                            (_dir("studies")).glob("*/study.yaml")}

    for inv_yaml_path in sorted((_dir("investigations")).glob("*/investigation.yaml")):
        inv_dir = inv_yaml_path.parent.name
        try:
            inv_data = yaml.safe_load(inv_yaml_path.read_text()) or {}
            i_name = inv_data.get("name", inv_dir)
            inv_names.append(i_name)
            if inv_schema is not None:
                try:
                    from jsonschema import Draft202012Validator
                    validator = Draft202012Validator(inv_schema)
                    errs = sorted(validator.iter_errors(inv_data),
                                  key=lambda e: list(e.path))
                    for err in errs:
                        path_str = ".".join(str(p) for p in err.path) if err.path else "(root)"
                        inv_warnings.append(
                            f"  WARN investigation {i_name}: [{path_str}] {err.message}"
                        )
                except ImportError:
                    pass
                except Exception as ve:
                    inv_warnings.append(f"  WARN investigation {i_name}: {ve}")

            # Cross-reference check (mem3dg-readdy friction #18 — "Investigations
            # don't validate that their study slugs exist"). Without this, an
            # investigation seeded with `studies: [fixed-boundary, ...]` against
            # an empty studies/ dir passes lint and 404s in the dashboard.
            referenced_slugs: set[str] = set()
            for slug in (inv_data.get("studies") or []):
                if isinstance(slug, str):
                    referenced_slugs.add(slug)
            for ac in (inv_data.get("acceptance_criteria") or []):
                if isinstance(ac, dict) and isinstance(ac.get("study"), str):
                    referenced_slugs.add(ac["study"])
            for slug in sorted(referenced_slugs):
                if slug not in on_disk_study_slugs:
                    inv_warnings.append(
                        f"  WARN investigation {i_name}: references study "
                        f"{slug!r} which has no studies/{slug}/study.yaml on "
                        "disk. Seed it with `/viva:study new` or remove the "
                        "reference."
                    )
        except Exception as exc:
            inv_warnings.append(f"  WARN could not parse {inv_yaml_path}: {exc}")
    n_investigations = len(inv_names)
    inv_names_preview = ", ".join(inv_names[:3])
    if n_investigations > 3:
        inv_names_preview += f", ... (+{n_investigations - 3} more)"

    # Count runs (by checking for runs.db files)
    n_active_runs = 0
    n_completed_runs = 0
    for runs_db in (_dir("studies")).glob("*/runs.db"):
        try:
            import sqlite3
            conn = sqlite3.connect(str(runs_db))
            try:
                cur = conn.execute("SELECT status FROM runs")
                for (row_status,) in cur.fetchall():
                    if row_status in ("running", "pending"):
                        n_active_runs += 1
                    elif row_status == "completed":
                        n_completed_runs += 1
            except Exception:
                pass
            finally:
                conn.close()
        except Exception:
            pass

    # v2ecoli friction #2: `_type: 'any'` is not a registered bigraph-schema
    # type; it slips through inline python composite builds but explodes
    # inside the subprocess runner with "schema is not found". Surface
    # any literal use as an advisory warning — the fix is to switch to
    # `'node'` (the registered alias for "untyped node").
    any_type_warnings: list[str] = []
    pkg_path = ws.get("package_path")
    if pkg_path:
        pkg_dir = WS_ROOT / pkg_path
        if pkg_dir.exists():
            _any_pat = re.compile(r"""['"]_type['"]\s*:\s*['"]any['"]""")
            for py_file in pkg_dir.rglob("*.py"):
                try:
                    text = py_file.read_text()
                except OSError:
                    continue
                for lineno, line in enumerate(text.splitlines(), 1):
                    if _any_pat.search(line):
                        any_type_warnings.append(
                            f"WARN {py_file.relative_to(WS_ROOT)}:{lineno}: "
                            f"'_type': 'any' — use 'node' (registered alias); "
                            f"'any' raises 'schema is not found' inside the "
                            f"dashboard's subprocess runner. (v2ecoli friction #2)"
                        )

    # Composite hygiene: a "composite" that wraps a SINGLE process with no extra
    # wiring and no parameters is really a config preset of one process, not a
    # composition. Parameterize a config family into ONE @composite_generator
    # (parameters=...), or reference the process + config from the study.
    composite_warnings: list[str] = []
    _cpkg = ws.get("package_path") or ("viva_" + ws.get("name", "").replace("-", "_"))
    try:
        import importlib as _il
        _il.import_module(_cpkg)  # fire @composite_generator decorators
        from process_bigraph.composite_generator import (
            _REGISTRY as _CG, build_generator as _bg)
        for _gid, _entry in list(_CG.items()):
            if not _gid.startswith(_cpkg + ".") or getattr(_entry, "parameters", None):
                continue  # foreign, or a parameterized family (the correct pattern)
            try:
                _doc = _bg(_entry)
            except Exception:
                continue
            _procs = [k for k, v in _doc.items()
                      if isinstance(v, dict) and v.get("_type") == "process"
                      and "emitter" not in str(v.get("address", "")).lower()]
            if len(_procs) == 1:
                composite_warnings.append(
                    f"  WARN composite {_gid}: wraps a single process ({_procs[0]}) "
                    f"with no parameters — a config preset, not a composition. "
                    f"Parameterize a config family into ONE "
                    f"@composite_generator(parameters=...), or reference the process "
                    f"+ config from the study.")
    except Exception:
        pass  # process-bigraph too old / no generators — skip silently

    # ---- Handoff-contract audit (upgrade plan §"Explicit interfaces") ----
    # Verify each scaffolded builds-on handoff edge actually transfers the
    # required state (viva_genesis.handoff). Advisory WARN: the validator skips
    # edges whose downstream study isn't scaffolded yet, so a partial spine won't
    # false-fire. Import from WS_ROOT so the worktree's OWN module is audited,
    # not whatever viva_genesis is pip-installed. Promote to hard-fail once the
    # investigation is fully scaffolded.
    handoff_warnings: list[str] = []
    _hdir = WS_ROOT / "viva_genesis" / "handoff"
    if (_hdir / "validate.py").exists() and (_hdir / "load.py").exists():
        # Load the worktree's OWN handoff modules by file path, so the audit runs
        # against the code being linted regardless of which viva_genesis is
        # pip-installed (both modules are self-contained — no relative imports).
        try:
            import importlib.util as _iu

            def _load_mod(_name, _path):
                _spec = _iu.spec_from_file_location(_name, _path)
                _mod = _iu.module_from_spec(_spec)
                _spec.loader.exec_module(_mod)
                return _mod

            _valmod = _load_mod("_wf_handoff_validate", _hdir / "validate.py")
            _loadmod = _load_mod("_wf_handoff_load", _hdir / "load.py")
            for _v in _valmod.validate_investigation(_loadmod.load_investigation(_dir("studies"))):
                handoff_warnings.append(f"  WARN handoff: {_v}")
        except Exception as _e:
            handoff_warnings.append(f"  WARN handoff audit skipped: {_e}")

    # ---- Study-finding cite resolution (capability gap 16) ----
    # Every external cite key on a study finding must resolve against papers.bib
    # on THIS branch — catches the cross-branch dangling-cite hazard where a
    # study cites a key that only exists on another branch's bib.
    cite_warnings: list[str] = []
    for _sy in sorted((_dir("studies")).glob("*/study.yaml")):
        try:
            _sd = yaml.safe_load(_sy.read_text()) or {}
        except Exception:
            continue
        _sname = _sd.get("name", _sy.parent.name)
        _keys: set[str] = set()
        for _f in (_sd.get("findings") or []):
            if not isinstance(_f, dict):
                continue
            _exp = _f.get("expected") or {}
            _ev = _f.get("evidence") or {}
            for _k in (_exp.get("cites") or []):
                if isinstance(_k, str):
                    _keys.add(_k)
            for _k in (_ev.get("source_keys") or []):
                if isinstance(_k, str):
                    _keys.add(_k)
            _sk = _ev.get("source_key")
            if isinstance(_sk, str) and _sk:
                _keys.add(_sk)
        for _k in sorted(_keys):
            if bib_keys_found and _k not in bib_keys_found:
                cite_warnings.append(
                    f"  WARN study {_sname}: finding cite '{_k}' not in papers.bib "
                    f"(dangling on this branch — see capability gap 16)")

    # Print summary
    ws_name = ws.get("name", "?")
    ws_pkg = ws.get("package_path", "")
    study_names_preview = ", ".join(study_names[:3])
    if n_studies > 3:
        study_names_preview += f", ... (+{n_studies - 3} more)"

    # Build study validation label. F-friction #6: when any study fails
    # dashboard load, the summary must say ✗ — the WARN lines underneath
    # already say "fails dashboard load", and the headline contradicting
    # them is exactly the bug.
    schema_check = "schema ✓" if study_schema is not None else "schema skipped"
    if not _dashboard_importable:
        dashboard_check = "dashboard skipped — install vivarium-workbench"
    elif n_studies_failed_dashboard > 0:
        dashboard_check = f"dashboard ✗ ({n_studies_failed_dashboard} failing)"
    else:
        dashboard_check = "dashboard ✓"

    print("workspace lint: OK")
    print(f"  workspace: {ws_name}  (package: {ws_pkg})")
    print(f"  {n_expert} expert_docs, {n_bib} bib keys, {n_claims} claims")
    if n_investigations == 0:
        print("  0 investigations")
    else:
        print(f"  {n_investigations} investigations: {inv_names_preview}")
    if n_studies == 0:
        print("  0 studies")
    else:
        print(
            f"  {n_studies} studies: {study_names_preview}  "
            f"(status: {status_summary})  "
            f"(validated: {schema_check}, {dashboard_check})"
        )
    print(f"  {n_active_runs} active runs, {n_completed_runs} completed runs")
    print(
        f"  handoff audit: {len(handoff_warnings)} issue(s); "
        f"cite resolution: {len(cite_warnings)} dangling"
    )

    # Surface investigation validation warnings (one line per error). These
    # don't fail the lint — they're advisory; the dashboard does strict
    # validation when an investigation is loaded.
    for w in inv_warnings:
        print(w, file=sys.stderr)

    if not _dashboard_importable and n_studies > 0:
        print(
            "  (vivarium-workbench not importable; dashboard-equivalent validation skipped)",
            file=sys.stderr,
        )

    for w in study_warnings:
        print(w, file=sys.stderr)
    for w in any_type_warnings:
        print(w, file=sys.stderr)
    for w in composite_warnings:
        print(w, file=sys.stderr)
    for w in handoff_warnings:
        print(w, file=sys.stderr)
    for w in cite_warnings:
        print(w, file=sys.stderr)


if __name__ == "__main__":
    main()
