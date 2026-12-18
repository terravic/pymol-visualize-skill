"""
pytest configuration and shared fixtures for PyMOL testing.
Enforces OSMesa headless environment and provides synthetic test assets.
"""

import gzip
import os
import shutil
import subprocess
import sys
import pytest

# Ensure headless OSMesa rendering on Linux before any PyMOL imports occur
if sys.platform.startswith("linux"):
    os.environ.setdefault("PYOPENGL_PLATFORM", "osmesa")

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ASSETS_DIR = os.path.join(ROOT_DIR, "assets")
PROXY_ENV_KEYS = frozenset({"HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "FTP_PROXY", "NO_PROXY"})


def _clean_env() -> dict:
    """Builds an isolated subprocess environment without ambient proxy leakage."""
    env = {k: v for k, v in os.environ.items() if k.upper() not in PROXY_ENV_KEYS}
    env["UV_OFFLINE"] = "1"
    if sys.platform.startswith("linux"):
        env.setdefault("PYOPENGL_PLATFORM", "osmesa")
    return env


@pytest.fixture(scope="session")
def pymol_cmd():
    """
    Session-scoped PyMOL initialization fixture.
    Initializes headless PyMOL once and yields the `cmd` module.
    """
    import pymol
    pymol.pymol_argv = ["pymol", "-cq"]
    pymol.finish_launching()
    from pymol import cmd

    yield cmd

    try:
        cmd.delete("all")
    except Exception:
        pass


@pytest.fixture(autouse=True)
def clean_pymol_session(request):
    """
    Resets the shared PyMOL session around tests that explicitly request `pymol_cmd`.
    """
    if "pymol_cmd" not in request.fixturenames:
        yield
        return
    cmd = request.getfixturevalue("pymol_cmd")
    cmd.reinitialize()
    yield
    cmd.delete("all")


@pytest.fixture
def run_cli():
    """Executes a CLI command in an isolated subprocess without ambient proxy variables."""
    def _runner(cmd: list[str], timeout: int = 120) -> subprocess.CompletedProcess:
        return subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=_clean_env(),
            timeout=timeout,
            check=False,
        )
    return _runner


@pytest.fixture
def write_gzip_copy():
    """Compresses src into dst using streaming stdlib copyfileobj."""
    def _writer(src: str, dst) -> None:
        with open(src, "rb") as f_in, gzip.open(dst, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
    return _writer


@pytest.fixture
def synthetic_monomer_path():
    return os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")


@pytest.fixture
def synthetic_complex_cif_path():
    return os.path.join(ASSETS_DIR, "synthetic_complex.cif")


@pytest.fixture
def synthetic_ligand_pocket_path():
    return os.path.join(ASSETS_DIR, "synthetic_ligand_pocket.pdb")


@pytest.fixture
def synthetic_nmr_ensemble_path():
    return os.path.join(ASSETS_DIR, "synthetic_nmr_ensemble.pdb")


@pytest.fixture
def synthetic_homolog_path():
    return os.path.join(ASSETS_DIR, "synthetic_homolog.pdb")
