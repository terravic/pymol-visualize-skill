"""
test_system_runner.py
End-to-end system tests verifying CLI interfaces, subprocess isolation,
and error-handling workflows for scripts/pymol_runner.py and scripts/validate_structure.py.
"""

import json
import os
import sys

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS_DIR = os.path.join(ROOT_DIR, "scripts")
ASSETS_DIR = os.path.join(ROOT_DIR, "assets")


def test_cli_validate_structure_pdb(run_cli):
    """Verify validate_structure CLI successfully parses PDB file."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")

    proc = run_cli([sys.executable, script, pdb_path, "--json"])
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert data["valid"] is True
    assert data["format"] == "PDB"
    assert data["total_atoms"] == 100
    assert data["chains"] == ["A"]


def test_cli_validate_structure_cif(run_cli):
    """Verify validate_structure CLI successfully parses mmCIF file with multi-chain complex."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    cif_path = os.path.join(ASSETS_DIR, "synthetic_complex.cif")

    proc = run_cli([sys.executable, script, cif_path, "--json"])
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert data["valid"] is True
    assert data["format"] == "mmCIF"
    assert data["total_atoms"] == 100
    assert data["chains"] == ["A", "B"]


def test_cli_validate_structure_nmr_ensemble(run_cli):
    """Verify validate_structure CLI detects multi-model NMR ensemble with model-1 atom parity."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    nmr_path = os.path.join(ASSETS_DIR, "synthetic_nmr_ensemble.pdb")

    proc = run_cli([sys.executable, script, nmr_path, "--json"])
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert data["is_multi_state"] is True
    assert data["model_count"] == 2
    assert data["total_atoms"] == 40


def test_cli_validate_structure_nonexistent_file(run_cli):
    """Verify validate_structure CLI exits non-zero on non-existent file."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    proc = run_cli([sys.executable, script, "nonexistent.pdb"])
    assert proc.returncode != 0
    assert "not found" in proc.stderr.lower()


def test_cli_validate_structure_empty_file(tmp_path, run_cli):
    """Verify validate_structure CLI exits non-zero on empty coordinate file."""
    empty_file = str(tmp_path / "empty.pdb")
    with open(empty_file, "w", encoding="utf-8"):
        pass

    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    proc = run_cli([sys.executable, script, empty_file])
    assert proc.returncode != 0


def test_cli_pymol_runner_execution(tmp_path, run_cli):
    """Verify pymol_runner CLI renders recipe and generates PNG and PSE outputs."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    out_png = str(tmp_path / "cli_render.png")
    out_pse = str(tmp_path / "cli_session.pse")

    cmd = [
        sys.executable, script,
        "--recipe", "alphafold_plddt",
        "--structure", pdb_path,
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--json",
    ]
    proc = run_cli(cmd)
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"

    data = json.loads(proc.stdout)
    assert data["success"] is True
    assert os.path.exists(out_png)
    assert os.path.exists(out_pse)


def test_cli_pymol_runner_script_generation(tmp_path, run_cli):
    """Verify pymol_runner generates valid standalone PEP 723 script and executes cleanly."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    out_script = str(tmp_path / "standalone_secstruct.py")
    out_png = str(tmp_path / "gen_render.png")
    out_pse = str(tmp_path / "gen_session.pse")

    gen_cmd = [
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", pdb_path,
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--generate-script", out_script,
    ]
    proc = run_cli(gen_cmd)
    assert proc.returncode == 0
    assert os.path.exists(out_script)

    with open(out_script, "r", encoding="utf-8") as f:
        script_content = f.read()
    assert "# /// script" in script_content
    assert "pymol-open-source-whl" in script_content
    assert "cmd.quit()" in script_content

    # Execute generated standalone script using current PyMOL-equipped interpreter (offline)
    run_proc = run_cli([sys.executable, out_script])
    assert run_proc.returncode == 0, f"STDOUT: {run_proc.stdout}\nSTDERR: {run_proc.stderr}"
    assert os.path.exists(out_png)
    assert os.path.exists(out_pse)


def test_cli_pymol_runner_missing_structure(tmp_path, run_cli):
    """Verify pymol_runner returns non-zero error when structure is absent."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    cmd = [
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", "nonexistent_file.pdb",
        "--out-png", str(tmp_path / "out.png"),
        "--out-pse", str(tmp_path / "out.pse"),
    ]
    proc = run_cli(cmd)
    assert proc.returncode != 0


def test_cli_validate_structure_gzipped(tmp_path, run_cli, write_gzip_copy):
    """Verify validate_structure CLI handles gzip-compressed (.pdb.gz) structures."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    src_pdb = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    gz_pdb = str(tmp_path / "test_compressed.pdb.gz")
    write_gzip_copy(src_pdb, gz_pdb)

    proc = run_cli([sys.executable, script, gz_pdb, "--json"])
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert data["valid"] is True
    assert data["is_compressed"] is True
    assert data["total_atoms"] == 100


def test_cli_validate_structure_ligand_detection(run_cli):
    """Verify validate_structure CLI detects small-molecule organic ligands."""
    script = os.path.join(SCRIPTS_DIR, "validate_structure.py")
    pocket_path = os.path.join(ASSETS_DIR, "synthetic_ligand_pocket.pdb")

    proc = run_cli([sys.executable, script, pocket_path, "--json"])
    assert proc.returncode == 0
    data = json.loads(proc.stdout)
    assert "LIG" in data["detected_ligands"]


def test_cli_fetch_structure_invalid_id(run_cli):
    """Verify fetch_structure CLI safely handles invalid PDB ID length."""
    script = os.path.join(SCRIPTS_DIR, "fetch_structure.py")
    proc = run_cli([sys.executable, script, "--pdb", "TOO_LONG_PDB_ID"])
    assert proc.returncode != 0
    assert "Invalid PDB accession code" in proc.stderr or "Invalid PDB accession code" in proc.stdout


def test_cli_pymol_runner_gzipped_input(tmp_path, run_cli, write_gzip_copy):
    """Verify pymol_runner executes cleanly when given gzip-compressed coordinates."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    src_pdb = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    gz_pdb = str(tmp_path / "monomer.pdb.gz")
    out_png = str(tmp_path / "gz_render.png")
    out_pse = str(tmp_path / "gz_session.pse")
    write_gzip_copy(src_pdb, gz_pdb)

    cmd = [
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", gz_pdb,
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--json",
    ]
    proc = run_cli(cmd)
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    assert os.path.exists(out_png)
    assert os.path.exists(out_pse)


def _assert_dashboard_html(content: str) -> None:
    assert "<!DOCTYPE html>" in content
    assert 'id="themeSelector"' in content
    assert 'id="themeBtnLight"' in content
    assert 'id="themeBtnDark"' in content
    assert 'id="themeBtnSystem"' in content
    assert 'id="themeToggle"' not in content
    assert 'id="structure-coords"' in content
    assert 'id="session-datasets"' in content
    assert "synthetic_monomer.pdb" in content
    assert "/usr/local/google" not in content
    assert "structural_inspection" not in content


def test_cli_generate_dashboard(tmp_path, run_cli):
    """Verify generate_dashboard CLI produces a valid interactive HTML dashboard without synthetic fixture leakage."""
    script = os.path.join(SCRIPTS_DIR, "generate_dashboard.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    out_html = str(tmp_path / "test_dashboard.html")

    cmd = [
        sys.executable, script,
        "--structure", pdb_path,
        "--recipe", "secondary_structure",
        "--output", out_html,
    ]
    proc = run_cli(cmd)
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    assert os.path.exists(out_html)

    with open(out_html, "r", encoding="utf-8") as f:
        content = f.read()

    _assert_dashboard_html(content)
    assert "synthetic_ligand_pocket.pdb" not in content
    assert "100" in content
    assert "Confidence Distribution" in content


def test_prebuilt_ui_dashboard_exists():
    """Verify that ui/dashboard.html is pre-built cleanly without leaked workstation paths."""
    ui_dashboard = os.path.join(ROOT_DIR, "ui", "dashboard.html")
    assert os.path.exists(ui_dashboard), "ui/dashboard.html must be pre-built in repository"
    with open(ui_dashboard, "r", encoding="utf-8") as f:
        content = f.read()
    _assert_dashboard_html(content)


def test_pymol_runner_dashboard_integration(tmp_path, run_cli):
    """Verify that pymol_runner generates dashboard when --dashboard is passed."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    out_png = str(tmp_path / "test_dash_render.png")
    out_pse = str(tmp_path / "test_dash_session.pse")
    out_dash = str(tmp_path / "test_runner_dash.html")

    cmd = [
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", pdb_path,
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--dashboard", out_dash,
    ]
    proc = run_cli(cmd)
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    assert os.path.exists(out_dash)
    with open(out_dash, "r", encoding="utf-8") as f:
        content = f.read()
    assert "synthetic_monomer.pdb" in content
    assert "mol-container" in content
