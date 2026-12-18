"""
test_regressions.py
Unit and regression tests covering security, boundary validation, recipe parity,
mmCIF/NMR/compressed parsing, CLI fail-closed semantics, and package importability.
"""

import ast
from html.parser import HTMLParser
import importlib
import json
import os
import re
import subprocess
import sys
from unittest.mock import patch

import pytest

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SCRIPTS_DIR = os.path.join(ROOT_DIR, "scripts")
ASSETS_DIR = os.path.join(ROOT_DIR, "assets")

if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

from scripts import fetch_structure, generate_dashboard, pymol_runner, validate_structure  # noqa: E402


# --- Package importability ---

def test_scripts_package_imports():
    """All modules under scripts/ must be importable as package modules."""
    for mod_name in (
        "scripts.validate_structure",
        "scripts.fetch_structure",
        "scripts.pymol_runner",
        "scripts.generate_dashboard",
    ):
        mod = importlib.import_module(mod_name)
        assert mod is not None


# --- PEP 723 code injection & Windows backslash path safety ---

def test_pep723_injection_and_windows_paths(tmp_path):
    """Paths with quotes or Windows backslashes compile safely; unsafe selections fail closed."""
    out_script = str(tmp_path / "safe_script.py")
    params = {
        "structure_path": r"C:\Users\new_user\test.pdb",
        "output_png": 'x.png"; print("INJECTED_CODE_EXECUTED"); #',
        "output_pse": r"C:\temp\out.pse",
        "active_residues": "57+102+195",
        "ligand_resn": "LIG",
    }
    pymol_runner.generate_pep723_script("secondary_structure", params, out_script)
    with open(out_script, "r", encoding="utf-8") as f:
        src = f.read()

    # Must compile cleanly without unicodeescape SyntaxError
    tree = ast.parse(src, filename=out_script)
    compile(tree, out_script, "exec")

    # Verify injected string was NOT parsed as a print("INJECTED_CODE_EXECUTED") call
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "print":
            for arg in node.args:
                if isinstance(arg, ast.Constant) and "INJECTED_CODE_EXECUTED" in str(arg.value):
                    pytest.fail("Injected print statement found in AST")

    # Invalid selection tokens must be rejected before script generation
    for bad_key, bad_val in [
        ("active_residues", '57" + str(print("RESI_INJECTED")) + "'),
        ("ligand_resn", 'LIG"; import os #'),
        ("chain_a", "A; import os"),
        ("target_aa", "XXX"),
    ]:
        bad_params = dict(params, **{bad_key: bad_val})
        with pytest.raises(ValueError):
            pymol_runner.generate_pep723_script("highlight_residues", bad_params, out_script)


# --- All 16 SUPPORTED_RECIPES implemented & verified ---

def test_all_16_recipes_generate_distinct_valid_scripts(tmp_path):
    """Every recipe in SUPPORTED_RECIPES compiles cleanly, checks count_atoms, and has no generic fallback."""
    assert len(pymol_runner.SUPPORTED_RECIPES) == 16
    assert "batch_rendering" in pymol_runner.SUPPORTED_RECIPES

    base_params = {
        "structure_path": os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "mobile_structure": os.path.join(ASSETS_DIR, "synthetic_homolog.pdb"),
        "output_png": str(tmp_path / "r.png"),
        "output_pse": str(tmp_path / "r.pse"),
        "active_residues": "1+2",
        "ligand_resn": "LIG",
    }

    expected_markers = {
        "secondary_structure": 'cartoon_fancy_helices',
        "bfactor_spectrum": 'red_white_blue',
        "alphafold_plddt": 'af_very_high',
        "highlight_residues": 'util.cnc(active_sel)',
        "transparent_surface": 'cmd.set("transparency", 0.35',
        "electrostatic_surface": 'protein_vacuum_esp',
        "multichain_palette": 'cmd.get_chains(obj_name)',
        "bfactor_putty": 'cmd.cartoon("putty"',
        "cavity_detection": 'surface_cavity_mode',
        "batch_rendering": 'batch_obj_',
        "distance_measurement": 'cmd.get_distance(',
        "pocket_zoom": 'util.cbac(pocket_sel)',
        "protein_ligand_contacts": 'polar_contacts',
        "mutagenesis": 'cmd.wizard("mutagenesis")',
        "superposition": 'cmd.cealign(',
        "session_modify": 'cmd.load(structure_path)',
    }

    for recipe in pymol_runner.SUPPORTED_RECIPES:
        script_path = str(tmp_path / f"{recipe}.py")
        pymol_runner.generate_pep723_script(recipe, base_params, script_path)
        with open(script_path, "r", encoding="utf-8") as f:
            src = f.read()
        compile(src, script_path, "exec")
        assert "cmd.count_atoms(" in src, f"Missing non-zero atom count guard in {recipe}"
        assert expected_markers[recipe] in src, f"Missing recipe logic in {recipe}"

    with pytest.raises(ValueError, match="Unsupported recipe"):
        pymol_runner.generate_pep723_script("structural_inspection", base_params, str(tmp_path / "bad.py"))


@pytest.mark.parametrize(
    "recipe,asset_name,extra_args",
    [
        ("multichain_palette", "synthetic_complex.cif", []),
        ("transparent_surface", "synthetic_monomer.pdb", []),
        ("electrostatic_surface", "synthetic_monomer.pdb", []),
        ("bfactor_putty", "synthetic_monomer.pdb", []),
        ("cavity_detection", "synthetic_monomer.pdb", []),
        ("distance_measurement", "synthetic_monomer.pdb", ["--chain-a", "A", "--resi-a", "1", "--chain-b", "A", "--resi-b", "10"]),
        ("pocket_zoom", "synthetic_ligand_pocket.pdb", ["--ligand-resn", "LIG"]),
        ("protein_ligand_contacts", "synthetic_ligand_pocket.pdb", ["--ligand-resn", "LIG"]),
        ("mutagenesis", "synthetic_monomer.pdb", ["--mutant-chain", "A", "--mutant-resi", "2", "--target-aa", "ALA"]),
        ("superposition", "synthetic_monomer.pdb", ["--mobile-structure", os.path.join(ASSETS_DIR, "synthetic_homolog.pdb")]),
        ("batch_rendering", "synthetic_monomer.pdb", []),
    ],
)
def test_pymol_runner_executes_all_previously_stub_recipes(recipe, asset_name, extra_args, tmp_path, run_cli):
    """End-to-end execution through pymol_runner.py across recipe catalog entries."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    out_png = str(tmp_path / f"{recipe}.png")
    out_pse = str(tmp_path / f"{recipe}.pse")
    cmd = [
        sys.executable, script,
        "--recipe", recipe,
        "--structure", os.path.join(ASSETS_DIR, asset_name),
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--json",
        *extra_args,
    ]
    proc = run_cli(cmd)
    assert proc.returncode == 0, f"recipe={recipe}\nSTDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    payload = json.loads(proc.stdout)
    assert payload["success"] is True
    assert os.path.isfile(out_png) and os.path.getsize(out_png) > 0
    assert os.path.isfile(out_pse) and os.path.getsize(out_pse) > 0


def test_pymol_runner_session_modify_and_empty_selection_fail_closed(tmp_path, run_cli):
    """Verify session_modify runs end-to-end on a .pse file and empty highlight/pocket selections fail closed."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    init_png = str(tmp_path / "init.png")
    init_pse = str(tmp_path / "init.pse")
    proc1 = run_cli([
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "--out-png", init_png,
        "--out-pse", init_pse,
        "--json",
    ])
    assert proc1.returncode == 0

    mod_png = str(tmp_path / "mod.png")
    mod_pse = str(tmp_path / "mod.pse")
    proc2 = run_cli([
        sys.executable, script,
        "--recipe", "session_modify",
        "--structure", init_pse,
        "--out-png", mod_png,
        "--out-pse", mod_pse,
        "--json",
    ])
    assert proc2.returncode == 0, f"STDOUT: {proc2.stdout}\nSTDERR: {proc2.stderr}"
    assert os.path.isfile(mod_png) and os.path.getsize(mod_png) > 0
    assert os.path.isfile(mod_pse) and os.path.getsize(mod_pse) > 0

    # Nonexistent residue in highlight_residues must fail closed with non-zero exit
    proc_bad = run_cli([
        sys.executable, script,
        "--recipe", "highlight_residues",
        "--structure", os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "--active-residues", "9999",
        "--out-png", str(tmp_path / "bad.png"),
        "--out-pse", str(tmp_path / "bad.pse"),
        "--json",
    ])
    assert proc_bad.returncode != 0
    assert json.loads(proc_bad.stdout)["success"] is False


# --- fetch_structure validation, path traversal, atomic cleanup, bounded reads ---

@pytest.mark.parametrize("bad_pdb", ["", "../a", "a/b1", "?x=1", "0ABC", "1UBQ2"])
def test_fetch_rcsb_rejects_invalid_and_traversal_ids(bad_pdb, tmp_path):
    with pytest.raises(ValueError):
        fetch_structure.fetch_rcsb_pdb(bad_pdb, str(tmp_path))


@pytest.mark.parametrize("bad_uniprot", ["", "../evil", "../../evil", "output.pdb", "P123"])
def test_fetch_alphafold_rejects_invalid_and_traversal_ids(bad_uniprot, tmp_path):
    with pytest.raises(ValueError):
        fetch_structure.fetch_alphafold_db(bad_uniprot, str(tmp_path))


def test_fetch_alphafold_rejects_invalid_format(tmp_path):
    with pytest.raises(ValueError, match="Unsupported format"):
        fetch_structure.fetch_alphafold_db("P04637", str(tmp_path), file_format="../evil")


def test_fetch_cli_empty_pdb_flag_does_not_crash_with_attribute_error(run_cli):
    script = os.path.join(SCRIPTS_DIR, "fetch_structure.py")
    proc = run_cli([sys.executable, script, "--pdb", ""])
    assert proc.returncode != 0
    assert "Invalid PDB accession code" in proc.stderr
    assert "AttributeError" not in proc.stderr


class _FakeHTTPResponse:
    def __init__(self, chunks, raise_timeout=False):
        self._chunks = list(chunks)
        self._raise_timeout = raise_timeout

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        return False

    def read(self, _size=-1):
        if self._chunks:
            return self._chunks.pop(0)
        if self._raise_timeout:
            raise TimeoutError("socket timed out during body read")
        return b""


def test_fetch_corrupt_response_leaves_no_file_on_disk(tmp_path):
    with patch("urllib.request.urlopen", return_value=_FakeHTTPResponse([b"<html>404 error</html>"])):
        with pytest.raises(ValueError):
            fetch_structure.fetch_rcsb_pdb("1UBQ", str(tmp_path), file_format="cif")
    assert list(tmp_path.iterdir()) == []


def test_fetch_bounded_download_and_timeout_cleanup(tmp_path):
    with patch("urllib.request.urlopen", return_value=_FakeHTTPResponse([b"A" * 64, b"B" * 64])):
        with pytest.raises(RuntimeError, match="exceeded maximum allowed size"):
            fetch_structure.fetch_rcsb_pdb("1UBQ", str(tmp_path), file_format="cif", max_bytes=100)
    assert list(tmp_path.iterdir()) == []

    with patch("urllib.request.urlopen", return_value=_FakeHTTPResponse([b"ATOM"], raise_timeout=True)):
        with pytest.raises(RuntimeError, match="Timed out"):
            fetch_structure.fetch_alphafold_db("A0A024RBG1", str(tmp_path), file_format="pdb")
    assert list(tmp_path.iterdir()) == []


# --- resolve_coordinate_input classification ---

def test_resolve_coordinate_input_never_misclassifies_local_paths():
    with (
        patch.object(pymol_runner, "fetch_rcsb_pdb") as mock_pdb,
        patch.object(pymol_runner, "fetch_alphafold_db") as mock_af,
    ):
        for local_name in ("output.pdb", "prot.pdb", "p53.pdb", "pdb/a.pdb", "missing.cif"):
            resolved = pymol_runner.resolve_coordinate_input(local_name)
            assert resolved == local_name
        mock_pdb.assert_not_called()
        mock_af.assert_not_called()

        mock_af.return_value = "data/structures/AF-A0A024RBG1-F1-model_v4.pdb"
        assert pymol_runner.resolve_coordinate_input("A0A024RBG1").endswith("AF-A0A024RBG1-F1-model_v4.pdb")
        mock_af.assert_called_once()
        assert mock_af.call_args.args[0] == "A0A024RBG1"

        mock_pdb.return_value = "data/structures/1ubq.cif"
        assert pymol_runner.resolve_coordinate_input("1UBQ").endswith("1ubq.cif")
        mock_pdb.assert_called_once()
        assert mock_pdb.call_args.args[0] == "1UBQ"


# --- --json exit code, pure stdout, and --dashboard "" fail-closed ---

def test_pymol_runner_json_error_exits_nonzero_and_dashboard_json_is_pure(tmp_path, run_cli):
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")

    # Failure under --json MUST exit non-zero and emit valid JSON
    proc_fail = run_cli([
        sys.executable, script,
        "--structure", str(tmp_path / "does_not_exist.pdb"),
        "--out-png", str(tmp_path / "x.png"),
        "--out-pse", str(tmp_path / "x.pse"),
        "--json",
    ])
    assert proc_fail.returncode != 0
    err_payload = json.loads(proc_fail.stdout)
    assert err_payload["success"] is False

    # Empty --dashboard "" MUST fail closed
    proc_empty_dash = run_cli([
        sys.executable, script,
        "--structure", os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "--dashboard", "",
    ])
    assert proc_empty_dash.returncode != 0

    # --json + --dashboard MUST emit pure JSON without plain-text prefix
    out_dash = str(tmp_path / "combo_dash.html")
    proc_combo = run_cli([
        sys.executable, script,
        "--recipe", "secondary_structure",
        "--structure", os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "--out-png", str(tmp_path / "c.png"),
        "--out-pse", str(tmp_path / "c.pse"),
        "--dashboard", out_dash,
        "--json",
    ])
    assert proc_combo.returncode == 0, f"STDOUT: {proc_combo.stdout}\nSTDERR: {proc_combo.stderr}"
    combo_payload = json.loads(proc_combo.stdout)
    assert combo_payload["success"] is True
    assert combo_payload["dashboard"] == out_dash
    assert os.path.isfile(out_dash)


# --- Stored XSS / </script> breakout escaping & OSS hygiene ---

def test_dashboard_escapes_script_breakout_and_xss_filenames(tmp_path):
    # Windows forbids '<' and '>' in filenames; test them in filename on POSIX and in pse_path/recipe everywhere.
    fname = "xss'test.pdb" if os.name == "nt" else "xss'test<img src=x>.pdb"
    evil_pdb = tmp_path / fname
    evil_pdb.write_text(
        "TITLE     </script><script>alert(1)</script>\n"
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 85.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    html_out = generate_dashboard.build_dashboard_html(
        structure_path=str(evil_pdb),
        png_path="",
        pse_path="evil<img src=x>.pse",
        recipe="secondary_structure<img src=y>",
    )
    assert "</script><script>alert(1)</script>" not in html_out
    assert "<img src=x>" not in html_out
    assert "<img src=y>" not in html_out
    assert "tr.innerHTML" not in html_out
    assert "synthetic_ligand_pocket.pdb" not in html_out
    assert "structural_inspection" not in html_out
    assert "/usr/local/google" not in html_out
    assert str(tmp_path) not in html_out

    # Extract embedded JSON scripts and verify valid JSON round-trip
    coords_match = re.search(
        r'<script type="application/json" id="structure-coords">(.*?)</script>',
        html_out,
        re.S,
    )
    assert coords_match is not None
    recovered_coords = json.loads(coords_match.group(1))
    assert "alert(1)" in recovered_coords  # Preserved safely inside JSON data, never executed as HTML

    ds_match = re.search(
        r'<script type="application/json" id="session-datasets">(.*?)</script>',
        html_out,
        re.S,
    )
    assert ds_match is not None
    ds_obj = json.loads(ds_match.group(1))
    assert list(ds_obj.keys()) == [evil_pdb.name]


class _ThemeSelectorParser(HTMLParser):
    """Extracts #themeSelector attributes and child <button> metadata from dashboard HTML."""

    def __init__(self):
        super().__init__()
        self.selector_attrs: dict[str, str | None] | None = None
        self.buttons: list[dict] = []
        self._selector_depth = 0
        self._current_button: dict | None = None

    def handle_starttag(self, tag, attrs):
        attr_map = dict(attrs)
        if self._selector_depth == 0 and tag == "div" and attr_map.get("id") == "themeSelector":
            self.selector_attrs = attr_map
            self._selector_depth = 1
            return
        if self._selector_depth > 0:
            if tag == "div":
                self._selector_depth += 1
            elif tag == "button":
                self._current_button = {"attrs": attr_map, "has_svg": False, "text": []}
            elif tag == "svg" and self._current_button is not None:
                self._current_button["has_svg"] = True

    def handle_endtag(self, tag):
        if self._selector_depth == 0:
            return
        if tag == "div":
            self._selector_depth -= 1
        elif tag == "button" and self._current_button is not None:
            self.buttons.append(self._current_button)
            self._current_button = None

    def handle_data(self, data):
        if self._current_button is not None:
            self._current_button["text"].append(data)


@pytest.mark.parametrize("source", ["generated", "prebuilt"])
def test_dashboard_icon_only_three_way_theme_selector(source):
    """Verify generated and prebuilt dashboards expose an icon-only Light/Dark/System theme selector."""
    if source == "generated":
        pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
        html_doc = generate_dashboard.build_dashboard_html(
            structure_path=pdb_path,
            png_path="",
            pse_path="",
            recipe="secondary_structure",
        )
    else:
        prebuilt_path = os.path.join(ROOT_DIR, "ui", "dashboard.html")
        with open(prebuilt_path, "r", encoding="utf-8") as f:
            html_doc = f.read()

    assert 'id="themeToggle"' not in html_doc, f"{source} still has legacy themeToggle"
    assert ':root[data-theme="light"]' in html_doc, f"{source} missing scoped :root[data-theme=\"light\"]"
    assert ':root[data-theme="dark"]' in html_doc, f"{source} missing scoped :root[data-theme=\"dark\"]"
    assert not re.search(r"(?m)^\s*\[data-theme=", html_doc), f"{source} has unscoped [data-theme=...] CSS selector"

    parser = _ThemeSelectorParser()
    parser.feed(html_doc)
    assert parser.selector_attrs is not None, f"{source} missing #themeSelector"
    assert parser.selector_attrs.get("role") == "group"
    assert parser.selector_attrs.get("aria-label") == "Color theme"
    assert "onclick" not in parser.selector_attrs

    assert len(parser.buttons) == 3, f"{source} expected 3 theme buttons, got {len(parser.buttons)}"
    expected = [
        ("themeBtnLight", "light"),
        ("themeBtnDark", "dark"),
        ("themeBtnSystem", "system"),
    ]
    for btn, (btn_id, mode) in zip(parser.buttons, expected):
        attrs = btn["attrs"]
        assert attrs.get("id") == btn_id
        assert attrs.get("data-theme") == mode
        assert attrs.get("aria-pressed") == "false"
        assert attrs.get("aria-label")
        assert attrs.get("title")
        assert "onclick" not in attrs
        assert btn["has_svg"], f"{source} {btn_id} missing inline <svg>"
        visible_text = "".join(btn["text"]).strip()
        assert visible_text == "", f"{source} {btn_id} must be icon-only, found text: {visible_text!r}"

    head_match = re.search(r"<head>(.*?)</head>", html_doc, re.S)
    assert head_match is not None
    head_html = head_match.group(1)
    assert "localStorage.getItem('pymol-dashboard-theme')" in head_html
    assert "prefers-color-scheme: dark" in head_html

    assert "window.matchMedia('(prefers-color-scheme: dark)')" in html_doc
    assert "addEventListener('change'" in html_doc
    apply_theme_match = re.search(r"function applyThemeMode\b.*?\n  \}", html_doc, re.S)
    assert apply_theme_match is not None
    assert "refreshVisualizations();" in apply_theme_match.group(0)


@pytest.mark.parametrize(
    "asset_name",
    ["synthetic_monomer.pdb", "synthetic_complex.cif", "synthetic_nmr_ensemble.pdb", "synthetic_ligand_pocket.pdb"],
)
def test_single_pass_dashboard_analyzer_matches_public_apis(asset_name):
    """Single-pass streaming analyzer must match standalone validator, B-factor, geometry, and snippet APIs."""
    path = os.path.join(ASSETS_DIR, asset_name)
    val_sp, b_sp, geom_sp, snippet_sp, trunc_sp = generate_dashboard._analyze_structure_single_pass(path)
    assert val_sp == validate_structure.validate_structure(path)
    atoms = generate_dashboard.parse_atoms_from_file(path)
    assert b_sp == generate_dashboard._summarize_bfactors(atoms)
    assert geom_sp == generate_dashboard.compute_structural_geometry(atoms)
    assert snippet_sp == generate_dashboard.read_coordinate_snippet(path)
    assert trunc_sp is False


# --- mmCIF loop termination, B="?", NMR parity, .PDB.GZ, dirs, HETATM chains, icodes ---

def test_mmcif_loop_termination_missing_bfactor_and_multimodel_parity(tmp_path):
    cif_file = tmp_path / "edge_case.cif"
    cif_file.write_text(
        "data_edge\n"
        "loop_\n"
        "_atom_site.group_PDB\n"
        "_atom_site.id\n"
        "_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n"
        "_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n"
        "_atom_site.Cartn_x\n"
        "_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n"
        "_atom_site.B_iso_or_equiv\n"
        "_atom_site.pdbx_PDB_model_num\n"
        "ATOM 1 C CA ALA A 1 1.0 2.0 3.0 ? 1\n"
        "ATOM 2 C CA GLY A 2 4.0 5.0 6.0 . 1\n"
        "HETATM 3 C C1 LIG B 1 7.0 8.0 9.0 40.0 1\n"
        "ATOM 4 C CA ALA A 1 1.5 2.5 3.5 ? 2\n"
        "ATOM 5 C CA GLY A 2 4.5 5.5 6.5 . 2\n"
        "HETATM 6 C C1 LIG B 1 7.5 8.5 9.5 40.0 2\n"
        "#\n"
        "_citation.title\n"
        "This citation line has more than twelve whitespace separated tokens to trigger bug\n",
        encoding="utf-8",
    )

    val = validate_structure.validate_structure(str(cif_file))
    assert val["total_atoms"] == 3
    assert val["polymer_atoms"] == 2
    assert val["hetero_atoms"] == 1
    assert val["model_count"] == 2
    assert val["is_multi_state"] is True
    assert val["detected_ligands"] == ["LIG"]
    assert val["chains"] == ["A", "B"]

    atoms = generate_dashboard.parse_atoms_from_file(str(cif_file))
    assert len(atoms) == 3
    assert atoms[0]["b"] == 0.0
    assert atoms[1]["b"] == 0.0
    assert atoms[2]["b"] == 40.0
    # Must NOT fabricate HELIX/SHEET when no secondary structure records exist
    assert atoms[0]["ss"] == "LOOP"
    assert atoms[1]["ss"] == "LOOP"
    assert atoms[2]["ss"] == "HETATM"


def test_uppercase_gz_nmr_parity_directory_hetatm_chain_and_icodes(tmp_path, write_gzip_copy):
    # Uppercase .PDB.GZ
    src_pdb = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    upper_gz = tmp_path / "UPPER.PDB.GZ"
    write_gzip_copy(src_pdb, upper_gz)
    val_gz = validate_structure.validate_structure(str(upper_gz))
    assert val_gz["is_compressed"] is True
    assert val_gz["total_atoms"] == 100
    assert len(generate_dashboard.parse_atoms_from_file(str(upper_gz))) == 100

    # NMR ensemble parity between validator and dashboard
    nmr_path = os.path.join(ASSETS_DIR, "synthetic_nmr_ensemble.pdb")
    val_nmr = validate_structure.validate_structure(nmr_path)
    atoms_nmr = generate_dashboard.parse_atoms_from_file(nmr_path)
    assert val_nmr["model_count"] == 2
    assert val_nmr["total_atoms"] == len(atoms_nmr) == 40

    # Directory passed to validate_structure raises ValueError (not IsADirectoryError)
    with pytest.raises(ValueError, match="not a file"):
        validate_structure.validate_structure(str(tmp_path))

    # HETATM-only chain & PDB insertion codes (column 27)
    icode_pdb = tmp_path / "het_icode.pdb"
    icode_pdb.write_text(
        "HETATM    1  C1  LIG Z  10A      1.000   2.000   3.000  1.00 20.00           C\n"
        "HETATM    2  C2  LIG Z  10B      2.000   3.000   4.000  1.00 20.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    val_het = validate_structure.validate_structure(str(icode_pdb))
    assert val_het["chains"] == ["Z"]
    assert val_het["unique_residues"] == 2
    assert val_het["detected_ligands"] == ["LIG"]


# --- generate_dashboard fail-closed CLI flags & metric validation ---

def test_generate_dashboard_cli_fail_closed_flags_and_metrics(tmp_path, run_cli):
    script = os.path.join(SCRIPTS_DIR, "generate_dashboard.py")
    pdb_path = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    out_html = str(tmp_path / "dash.html")

    # Missing --metrics file fails closed
    p_missing = run_cli([sys.executable, script, "--structure", pdb_path, "--metrics", str(tmp_path / "nope.json"), "--output", out_html])
    assert p_missing.returncode != 0

    # Empty --metrics "" fails closed
    p_empty = run_cli([sys.executable, script, "--structure", pdb_path, "--metrics", "", "--output", out_html])
    assert p_empty.returncode != 0

    # Non-object JSON array fails closed without AttributeError
    arr_metrics = tmp_path / "arr.json"
    arr_metrics.write_text("[1, 2, 3]", encoding="utf-8")
    p_arr = run_cli([sys.executable, script, "--structure", pdb_path, "--metrics", str(arr_metrics), "--output", out_html])
    assert p_arr.returncode != 0
    assert "AttributeError" not in p_arr.stderr

    # String numeric metrics succeed cleanly
    str_metrics = tmp_path / "str_nums.json"
    str_metrics.write_text('{"rmsd": "0.42", "distance": "3.14"}', encoding="utf-8")
    p_ok = run_cli([sys.executable, script, "--structure", pdb_path, "--metrics", str(str_metrics), "--output", out_html])
    assert p_ok.returncode == 0, p_ok.stderr
    html_text = (tmp_path / "dash.html").read_text(encoding="utf-8")
    assert "0.420" in html_text
    assert "3.140" in html_text

    # Missing --png fails closed
    p_png = run_cli([sys.executable, script, "--structure", pdb_path, "--png", str(tmp_path / "missing.png"), "--output", out_html])
    assert p_png.returncode != 0

    # Empty --output "" fails closed
    p_out = run_cli([sys.executable, script, "--structure", pdb_path, "--output", ""])
    assert p_out.returncode != 0


# --- Single-CA streaming geometry, TimeoutExpired bytes stdout, and blank-chain selections ---

def test_single_pass_analyzer_single_ca_geometry_parity(tmp_path):
    """Single-pass analyzer must retain the sole CA atom in fallback_coords when <2 CA atoms exist."""
    single_ca_pdb = tmp_path / "single_ca.pdb"
    single_ca_pdb.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 80.00           C\n"
        "ATOM      2  N   ALA A   1       1.000   0.000   0.000  1.00 80.00           N\n"
        "ATOM      3  C   ALA A   1       5.000   0.000   0.000  1.00 80.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    val_sp, b_sp, geom_sp, _, _ = generate_dashboard._analyze_structure_single_pass(str(single_ca_pdb))
    atoms = generate_dashboard.parse_atoms_from_file(str(single_ca_pdb))
    assert val_sp == validate_structure.validate_structure(str(single_ca_pdb))
    assert b_sp == generate_dashboard._summarize_bfactors(atoms)
    assert geom_sp == generate_dashboard.compute_structural_geometry(atoms)
    assert geom_sp["span"] == 5.0
    assert geom_sp["contacts"] == 1


def test_execute_recipe_timeout_decodes_bytes_stdout_for_json(tmp_path):
    """subprocess.TimeoutExpired.stdout is bytes even under text=True and must be decoded to str."""
    timeout_exc = subprocess.TimeoutExpired(
        cmd=["pymol"],
        timeout=1,
        output=b"Loaded 100 atoms\xff\n",
    )
    params = {
        "structure_path": os.path.join(ASSETS_DIR, "synthetic_monomer.pdb"),
        "output_png": str(tmp_path / "t.png"),
        "output_pse": str(tmp_path / "t.pse"),
    }
    with patch.object(pymol_runner.subprocess, "run", side_effect=timeout_exc):
        result = pymol_runner.execute_recipe_in_process("secondary_structure", params, timeout=1)

    assert result["success"] is False
    assert result["exit_code"] == 124
    assert isinstance(result["stdout"], str)
    assert "Loaded 100 atoms" in result["stdout"]
    # Must serialize cleanly under --json without TypeError
    encoded = json.dumps(result)
    assert json.loads(encoded)["exit_code"] == 124


def test_blank_chain_pdb_multichain_palette_and_ligand_contacts(tmp_path, run_cli):
    """Valid PDBs with blank chain IDs must not fail with malformed PyMOL selections."""
    blank_pdb = tmp_path / "blank_chain.pdb"
    blank_pdb.write_text(
        "ATOM      1  N   HIS    57       0.000   0.000   0.000  1.00 20.00           N\n"
        "ATOM      2  CA  HIS    57       1.450   0.000   0.000  1.00 20.00           C\n"
        "ATOM      3  C   HIS    57       2.000   1.420   0.000  1.00 20.00           C\n"
        "HETATM    4  C1  LIG   201       0.100  -2.300   1.200  1.00 30.00           C\n"
        "HETATM    5  O1  LIG   201       0.200  -1.100   1.450  1.00 30.00           O\n"
        "END\n",
        encoding="utf-8",
    )
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    for recipe in ("multichain_palette", "protein_ligand_contacts"):
        out_png = str(tmp_path / f"{recipe}.png")
        out_pse = str(tmp_path / f"{recipe}.pse")
        proc = run_cli([
            sys.executable, script,
            "--recipe", recipe,
            "--structure", str(blank_pdb),
            "--out-png", out_png,
            "--out-pse", out_pse,
            "--json",
        ])
        assert proc.returncode == 0, f"recipe={recipe}\nSTDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
        assert json.loads(proc.stdout)["success"] is True
        assert os.path.isfile(out_png) and os.path.getsize(out_png) > 0
        assert os.path.isfile(out_pse) and os.path.getsize(out_pse) > 0


# --- P1/P2 regressions: BOM, explicit override fail-closed, bool env, batch, altloc, NaN/hybrid-36 ---

def test_utf8_bom_handling_for_pdb_cif_gz_and_metrics(tmp_path, write_gzip_copy, run_cli):
    """UTF-8 BOM must not corrupt line-1 PDB records, mmCIF headers, or --metrics JSON."""
    bom_pdb = tmp_path / "bom.pdb"
    bom_pdb.write_bytes(
        "\ufeffATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 80.00           C\n"
        "END\n".encode("utf-8")
    )
    val_pdb = validate_structure.validate_structure(str(bom_pdb))
    assert val_pdb["total_atoms"] == 1

    bom_gz = tmp_path / "bom.pdb.gz"
    write_gzip_copy(str(bom_pdb), bom_gz)
    assert validate_structure.validate_structure(str(bom_gz))["total_atoms"] == 1

    bom_cif = tmp_path / "bom.cif"
    bom_cif.write_bytes(
        (
            "\ufeffloop_\n"
            "_atom_site.group_PDB\n"
            "_atom_site.id\n"
            "_atom_site.label_atom_id\n"
            "_atom_site.label_comp_id\n"
            "_atom_site.label_asym_id\n"
            "_atom_site.label_seq_id\n"
            "_atom_site.Cartn_x\n"
            "_atom_site.Cartn_y\n"
            "_atom_site.Cartn_z\n"
            "_atom_site.B_iso_or_equiv\n"
            "ATOM 1 CA ALA A 1 1.0 2.0 3.0 80.0\n"
        ).encode("utf-8")
    )
    assert validate_structure.validate_structure(str(bom_cif))["total_atoms"] == 1

    bom_metrics = tmp_path / "metrics_bom.json"
    bom_metrics.write_bytes('\ufeff{"rmsd": 1.25}'.encode("utf-8"))
    out_html = str(tmp_path / "bom_dash.html")
    proc = run_cli([
        sys.executable, os.path.join(SCRIPTS_DIR, "generate_dashboard.py"),
        "--structure", str(bom_pdb),
        "--metrics", str(bom_metrics),
        "--output", out_html,
    ])
    assert proc.returncode == 0, proc.stderr
    assert "1.250" in (tmp_path / "bom_dash.html").read_text(encoding="utf-8")


def test_protein_ligand_contacts_explicit_override_fails_closed_and_omitted_autodetects(tmp_path, run_cli):
    """Explicit --ligand-resn must fail closed when absent; omitted flag auto-detects organic ligand."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")
    pocket_pdb = os.path.join(ASSETS_DIR, "synthetic_ligand_pocket.pdb")

    # Explicit missing ligand must NOT silently fall back to LIG
    proc_bad = run_cli([
        sys.executable, script,
        "--recipe", "protein_ligand_contacts",
        "--structure", pocket_pdb,
        "--ligand-resn", "MISSING",
        "--out-png", str(tmp_path / "miss.png"),
        "--out-pse", str(tmp_path / "miss.pse"),
        "--json",
    ])
    assert proc_bad.returncode != 0
    payload = json.loads(proc_bad.stdout)
    assert payload["success"] is False
    assert "MISSING" in payload["stderr"]

    # Non-LIG organic ligand auto-detects when --ligand-resn is omitted
    atp_pdb = tmp_path / "atp_pocket.pdb"
    with open(pocket_pdb, encoding="utf-8") as f:
        atp_pdb.write_text(f.read().replace(" LIG ", " ATP "), encoding="utf-8")
    out_png = str(tmp_path / "atp.png")
    out_pse = str(tmp_path / "atp.pse")
    proc_ok = run_cli([
        sys.executable, script,
        "--recipe", "protein_ligand_contacts",
        "--structure", str(atp_pdb),
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--json",
    ])
    assert proc_ok.returncode == 0, f"STDOUT: {proc_ok.stdout}\nSTDERR: {proc_ok.stderr}"
    assert json.loads(proc_ok.stdout)["success"] is True


def test_build_script_command_boolean_env_parsing(monkeypatch):
    """Falsy strings like '0'/'false' must not act as truthy; invalid explicit values fail closed."""
    monkeypatch.setenv("PYMOL_RUNNER_USE_UV", "0")
    monkeypatch.delenv("UV_OFFLINE", raising=False)
    with patch.object(pymol_runner.importlib.util, "find_spec", return_value=object()):
        assert pymol_runner._build_script_command("x.py") == [sys.executable, "x.py"]

    monkeypatch.setenv("PYMOL_RUNNER_USE_UV", "true")
    monkeypatch.setenv("UV_OFFLINE", "false")
    assert pymol_runner._build_script_command("x.py") == ["uv", "run", "x.py"]

    monkeypatch.setenv("UV_OFFLINE", "1")
    assert pymol_runner._build_script_command("x.py") == ["uv", "run", "--offline", "x.py"]

    monkeypatch.setenv("PYMOL_RUNNER_USE_UV", "maybe")
    with pytest.raises(ValueError, match="PYMOL_RUNNER_USE_UV"):
        pymol_runner._build_script_command("x.py")


def test_batch_rendering_directory_parity_and_dashboard(tmp_path, write_gzip_copy, run_cli):
    """batch_rendering ignores non-coordinate .gz, separates PNG/PSE dirs, disambiguates stems, and supports --dashboard."""
    script = os.path.join(SCRIPTS_DIR, "pymol_runner.py")

    # Empty directory fails closed at preflight
    empty_dir = tmp_path / "empty_batch"
    empty_dir.mkdir()
    (empty_dir / "notes.txt.gz").write_bytes(b"not a structure")
    proc_empty = run_cli([
        sys.executable, script,
        "--recipe", "batch_rendering",
        "--structure", str(empty_dir),
        "--out-png", str(tmp_path / "e.png"),
        "--out-pse", str(tmp_path / "e.pse"),
        "--json",
    ])
    assert proc_empty.returncode != 0
    assert "No supported coordinate files" in json.loads(proc_empty.stdout)["stderr"]

    # Directory with colliding stems (.pdb + .cif) + non-coord .txt.gz + separate png/pse dirs + --dashboard
    batch_dir = tmp_path / "batch_in"
    batch_dir.mkdir()
    monomer_src = os.path.join(ASSETS_DIR, "synthetic_monomer.pdb")
    cif_src = os.path.join(ASSETS_DIR, "synthetic_complex.cif")
    with open(monomer_src, encoding="utf-8") as f:
        (batch_dir / "dup.pdb").write_text(f.read(), encoding="utf-8")
    with open(cif_src, encoding="utf-8") as f:
        (batch_dir / "dup.cif").write_text(f.read(), encoding="utf-8")
    write_gzip_copy(monomer_src, batch_dir / "notes.txt.gz")

    png_dir = tmp_path / "png_out"
    pse_dir = tmp_path / "pse_out"
    dash_path = tmp_path / "batch_dash.html"
    proc = run_cli([
        sys.executable, script,
        "--recipe", "batch_rendering",
        "--structure", str(batch_dir),
        "--out-png", str(png_dir / "summary.png"),
        "--out-pse", str(pse_dir / "summary.pse"),
        "--dashboard", str(dash_path),
        "--json",
    ])
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    payload = json.loads(proc.stdout)
    assert payload["success"] is True
    assert (png_dir / "summary.png").is_file()
    assert (pse_dir / "summary.pse").is_file()
    # Both colliding stems rendered into their respective output dirs
    assert len(list(png_dir.glob("dup*.png"))) == 2
    assert len(list(pse_dir.glob("dup*.pse"))) == 2
    assert dash_path.is_file()


def test_distance_measurement_handles_altloc_and_negative_resi(tmp_path, run_cli):
    """distance_measurement must not crash when CA has alternate conformations or negative residue IDs."""
    alt_pdb = tmp_path / "altloc.pdb"
    alt_pdb.write_text(
        "ATOM      1  CA AALA A  -1       0.000   0.000   0.000  0.50 20.00           C\n"
        "ATOM      2  CA BALA A  -1       0.500   0.000   0.000  0.50 20.00           C\n"
        "ATOM      3  CA  GLY A  10      10.000   0.000   0.000  1.00 20.00           C\n"
        "END\n",
        encoding="utf-8",
    )
    out_png = str(tmp_path / "dist.png")
    out_pse = str(tmp_path / "dist.pse")
    proc = run_cli([
        sys.executable, os.path.join(SCRIPTS_DIR, "pymol_runner.py"),
        "--recipe", "distance_measurement",
        "--structure", str(alt_pdb),
        "--chain-a", "A", "--resi-a", "-1",
        "--chain-b", "A", "--resi-b", "10",
        "--out-png", out_png,
        "--out-pse", out_pse,
        "--json",
    ])
    assert proc.returncode == 0, f"STDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
    payload = json.loads(proc.stdout)
    assert payload["success"] is True
    assert "10.000 Angstroms" in payload["stdout"]


def test_dashboard_nonfinite_coords_hybrid36_parity_empty_png_and_a11y(tmp_path):
    """Non-finite coords/B-factors are skipped safely, hybrid-36 serials maintain parity, and empty PNG returns ''."""
    edge_pdb = tmp_path / "edge_hybrid_nan.pdb"
    edge_pdb.write_text(
        "ATOM  A0000  CA  ALA    1       0.000   0.000   0.000  1.00 80.00           C\n"
        "ATOM  A0001  CA  GLY    2       4.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM  A0002  CA  VAL    3       NaN     0.000   0.000  1.00 70.00           C\n"
        "ATOM  A0003  CA  LEU    4       8.000   0.000   0.000  1.00   Inf           C\n"
        "END\n",
        encoding="utf-8",
    )
    val_sp, b_sp, geom_sp, _, _ = generate_dashboard._analyze_structure_single_pass(str(edge_pdb))
    atoms = generate_dashboard.parse_atoms_from_file(str(edge_pdb))
    assert len(atoms) == 2
    assert atoms[0]["chain"] == "_"
    assert b_sp == generate_dashboard._summarize_bfactors(atoms)
    assert geom_sp == generate_dashboard.compute_structural_geometry(atoms)

    empty_png = tmp_path / "empty.png"
    empty_png.write_bytes(b"")
    assert generate_dashboard.get_base64_image(str(empty_png)) == ""

    html_doc = generate_dashboard.build_dashboard_html(
        structure_path=str(edge_pdb),
        png_path=str(empty_png),
        pse_path="",
        recipe="secondary_structure",
    )
    # Embedded JSON must be strictly valid JSON (no NaN/Infinity tokens)
    ds_match = re.search(
        r'<script type="application/json" id="session-datasets">(.*?)</script>',
        html_doc,
        re.S,
    )
    assert ds_match is not None
    json.loads(ds_match.group(1))
    assert 'id="raytraceStaticImg"' not in html_doc
    # Confidence filter items must be accessible <button> elements with aria-pressed
    assert '<button type="button" class="plddt-item" data-tier="vh" aria-pressed="false"' in html_doc
    # NaN in _safe_json_for_script must fail closed
    with pytest.raises(ValueError):
        generate_dashboard._safe_json_for_script({"bad": float("nan")})
