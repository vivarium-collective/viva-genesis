"""Packaging contract for the un-split viva-genesis (hybrid) distribution.

viva-genesis now ships BOTH the viva_genesis composition package and the
investigation workspace. The DEFAULT install is the composition/simulator core
(which pulls the separate engine repos as deps); the investigation framework
(vivarium-workbench / viva-superpowers / viva-discovery-engine) lives in the
`[workspace]` extra. The genuine engines stay in their own repos and are pulled as
dependencies, never vendored. These tests pin those invariants.
"""

import pathlib
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]
PY = ROOT / "pyproject.toml"


def _cfg():
    return tomllib.loads(PY.read_text())


def test_distribution_is_viva_genesis():
    assert _cfg()["project"]["name"] == "viva-genesis"


def test_core_install_is_framework_free():
    core = " ".join(_cfg()["project"]["dependencies"])
    assert "vivarium-workbench" not in core
    assert "viva-superpowers" not in core
    assert "viva-discovery-engine" not in core
    assert "viva-genesis-sim" not in core


def test_framework_lives_in_workspace_extra():
    ws = " ".join(_cfg()["project"]["optional-dependencies"]["workspace"])
    assert "vivarium-workbench" in ws
    assert "viva-discovery-engine" in ws
    assert "viva-superpowers" in ws


def test_engines_are_external_dependencies_not_vendored():
    """The genuine engines stay in their own simulator-only repos and are pulled as
    deps; none is vendored into this repo's package tree."""
    core = " ".join(_cfg()["project"]["dependencies"])
    for engine in ("viva-phreeqc", "viva-fipy", "viva-fenics", "viva-tellurium", "viva-equilibrator"):
        assert engine in core, f"{engine} should be an external dependency"
        assert not (ROOT / "viva_genesis" / engine.replace("-", "_")).exists(), \
            f"{engine} appears vendored into the package tree"


def test_package_is_shipped():
    assert _cfg()["tool"]["hatch"]["build"]["targets"]["wheel"]["packages"] == [
        "viva_genesis"
    ]


def test_dockerfile_installs_the_package():
    """Container runs `vivarium-workbench serve`; studies reference composites by
    dotted path (viva_genesis.composites.*). viva_genesis is now the ROOT project,
    so `uv sync --no-install-project` would skip it and import would fail at serve
    time. The image must install it."""
    dockerfile = (ROOT / "Dockerfile").read_text()
    sync_lines = [
        ln.strip()
        for ln in dockerfile.splitlines()
        if "uv sync" in ln and not ln.strip().startswith("#")
    ]
    assert sync_lines, "Dockerfile has no `uv sync` step"
    assert all(
        "--no-install-project" not in ln for ln in sync_lines
    ), f"Dockerfile uv sync must install the root package, got: {sync_lines}"
