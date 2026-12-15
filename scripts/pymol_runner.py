#!/usr/bin/env python3
"""
pymol_runner.py
Execution harness and script generator for PyMOL headless workflows.
Supports real-world user data, on-demand fetching (PDB/AlphaFold), metric extraction,
and PEP 723 standalone script synthesis.
"""

import argparse
import importlib.util
import json
import logging
import math
import os
import re
import stat
import subprocess
import sys
import tempfile
from typing import Any, Dict

try:
    from .fetch_structure import PDB_ID_RE, UNIPROT_ID_RE, fetch_alphafold_db, fetch_rcsb_pdb
    from .validate_structure import validate_structure
except ImportError:
    from fetch_structure import PDB_ID_RE, UNIPROT_ID_RE, fetch_alphafold_db, fetch_rcsb_pdb
    from validate_structure import validate_structure

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("pymol_runner")

SUPPORTED_RECIPES = [
    "secondary_structure",
    "bfactor_spectrum",
    "alphafold_plddt",
    "highlight_residues",
    "transparent_surface",
    "electrostatic_surface",
    "multichain_palette",
    "bfactor_putty",
    "cavity_detection",
    "batch_rendering",
    "distance_measurement",
    "pocket_zoom",
    "protein_ligand_contacts",
    "mutagenesis",
    "superposition",
    "session_modify",
]

RESI_SEL_RE = re.compile(r"^[0-9A-Za-z_+\-:]+$")
# Also reused for single residue-index arguments (resi_a, resi_b, mutant_resi) to disallow ':' ranges.
RESN_SEL_RE = re.compile(r"^[0-9A-Za-z_+\-]+$")
CHAIN_SEL_RE = re.compile(r"^[0-9A-Za-z_]+$")
STANDARD_AA_CODES = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}
_DEFAULT_RECIPE_PARAMS = {
    "active_residues": "57+102+195",
    "ligand_resn": "LIG",
    "pocket_radius": 5.0,
    "chain_a": "A",
    "resi_a": "1",
    "chain_b": "A",
    "resi_b": "10",
    "mutant_chain": "A",
    "mutant_resi": "2",
    "target_aa": "ALA",
}
_STATIC_OBJECT_RECIPES: dict[str, tuple[str, tuple[str, ...]]] = {
    "secondary_structure": (
        "protein_secstruct",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.color("gray75", f"{obj_name} and ss l+\'\'")',
            '        cmd.color("firebrick", f"{obj_name} and ss h")',
            '        cmd.color("brightorange", f"{obj_name} and ss s")',
            '        cmd.set("cartoon_fancy_helices", 1)',
        ),
    ),
    "bfactor_spectrum": (
        "protein_bfactor",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.spectrum("b", "red_white_blue", f"{obj_name} and polymer.protein")',
        ),
    ),
    "alphafold_plddt": (
        "af_structure",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.set_color("af_very_low", [1.000, 0.490, 0.271])',
            '        cmd.set_color("af_low", [1.000, 0.859, 0.075])',
            '        cmd.set_color("af_confident", [0.396, 0.796, 0.953])',
            '        cmd.set_color("af_very_high", [0.000, 0.325, 0.839])',
            '        cmd.color("af_very_low", f"{obj_name} and b < 50")',
            '        cmd.color("af_low", f"{obj_name} and b >= 50 and b < 70")',
            '        cmd.color("af_confident", f"{obj_name} and b >= 70 and b < 90")',
            '        cmd.color("af_very_high", f"{obj_name} and b >= 90")',
        ),
    ),
    "transparent_surface": (
        "surface_model",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.color("slate", obj_name)',
            '        cmd.show("surface", obj_name)',
            '        cmd.set("transparency", 0.35, obj_name)',
            '        cmd.set("surface_quality", 1)',
            '        cmd.set("surface_color", "white", obj_name)',
        ),
    ),
    "electrostatic_surface": (
        "esp_model",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            "        try:",
            "            util.protein_vacuum_esp(obj_name, mode=2, quiet=1)",
            "        except Exception:",
            '            cmd.alter(obj_name, "q=0.0")',
            '            cmd.alter(f"{obj_name} and resn LYS+ARG and name NZ+NH1+NH2", "q=1.0")',
            '            cmd.alter(f"{obj_name} and resn ASP+GLU and name OD1+OD2+OE1+OE2", "q=-0.5")',
            '            cmd.alter(f"{obj_name} and name N", "q=-0.3")',
            '            cmd.alter(f"{obj_name} and name O", "q=-0.38")',
            '            cmd.alter(f"{obj_name} and name C", "q=0.38")',
            '            map_name = f"{obj_name}_e_map"',
            '            pot_name = f"{obj_name}_e_pot"',
            '            cmd.map_new(map_name, "coulomb_local", 1.0, obj_name, 5.0)',
            '            cmd.ramp_new(pot_name, map_name, selection=obj_name, zero=1)',
            '            cmd.show("surface", obj_name)',
            '            cmd.set("surface_color", pot_name, obj_name)',
            '        cmd.set("two_sided_lighting", 1)',
        ),
    ),
    "multichain_palette": (
        "complex_assembly",
        (
            "        chains = cmd.get_chains(obj_name)",
            '        print(f"Discovered {len(chains)} chains: {chains}")',
            '        palette = ["deepteal", "salmon", "forest", "orange", "marine", "ruby", "warmpink", "slate", "sand"]',
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            "        for i, chain_id in enumerate(chains):",
            "            color_choice = palette[i % len(palette)]",
            '            chain_sel = f"{obj_name} and chain {chain_id}"',
            "            cmd.color(color_choice, chain_sel)",
            '            residue_count = cmd.count_atoms(f"{chain_sel} and name CA")',
            '            print(f"Chain {chain_id}: {residue_count} amino acid residues, color: {color_choice}")',
        ),
    ),
    "bfactor_putty": (
        "putty_model",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.cartoon("putty", obj_name)',
            '        cmd.set("cartoon_putty_scale_min", 0.3)',
            '        cmd.set("cartoon_putty_scale_max", 3.0)',
            '        cmd.set("cartoon_putty_radius", 0.35)',
            '        cmd.spectrum("b", "rainbow", f"{obj_name} and polymer.protein")',
        ),
    ),
    "cavity_detection": (
        "cavity_target",
        (
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.color("gray80", obj_name)',
            '        cmd.set("surface_cavity_mode", 1)',
            '        cmd.set("surface_cavity_radius", 5)',
            '        cmd.set("surface_cavity_cutoff", 4)',
            '        cmd.set("cavity_cull", 15)',
            '        cmd.show("surface", obj_name)',
            '        cmd.set("transparency", 0.45, obj_name)',
            '        cmd.set("surface_color", "tv_yellow", obj_name)',
        ),
    ),
}


def _to_repo_relative_path(path_str: str) -> str:
    """Normalizes path_str, returning a CWD-relative path only when strictly inside CWD."""
    expanded = os.path.abspath(os.path.expanduser(path_str))
    cwd = os.path.abspath(os.getcwd())
    try:
        if os.path.commonpath([expanded, cwd]) == cwd:
            return os.path.relpath(expanded, cwd)
    except ValueError:
        pass
    return expanded


def _validate_selection_token(value: Any, pattern: re.Pattern, flag_name: str) -> str:
    if not isinstance(value, str) or not pattern.fullmatch(value):
        raise ValueError(f"Invalid {flag_name} selection: {value!r}")
    return value


def _validate_positive_float(value: Any, flag_name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"Invalid {flag_name} value: {value!r}")
    try:
        num = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid {flag_name} value: {value!r}") from exc
    if not math.isfinite(num) or num <= 0.0:
        raise ValueError(f"Invalid {flag_name} value (must be > 0): {value!r}")
    return num


def resolve_coordinate_input(input_target: str, cache_dir: str = "data/structures") -> str:
    """
    Resolves input_target to a local coordinate file path.
    - Existing file (or directory for batch_rendering): returns normalized local path.
    - 4-char PDB accession matching [1-9][A-Z0-9]{3}: downloads from RCSB PDB.
    - UniProt accession matching standard format: downloads from AlphaFold DB.
    - Otherwise returns expanded path (fails closed at pre-flight validation).
    """
    if not isinstance(input_target, str) or not input_target.strip():
        raise ValueError("Structure input cannot be empty.")

    expanded = os.path.expanduser(input_target)
    if os.path.isfile(expanded) or os.path.isdir(expanded):
        return _to_repo_relative_path(expanded)

    stripped = input_target.strip()
    # Never classify paths containing separators or dots (e.g. output.pdb, pdb/a.pdb) as accessions
    if "/" not in stripped and "\\" not in stripped and "." not in stripped:
        upper = stripped.upper()
        if PDB_ID_RE.fullmatch(upper):
            logger.info("Target '%s' recognized as PDB accession. Fetching from RCSB PDB...", upper)
            return fetch_rcsb_pdb(upper, cache_dir, file_format="cif")
        if UNIPROT_ID_RE.fullmatch(upper):
            logger.info("Target '%s' recognized as UniProt accession. Fetching from AlphaFold DB...", upper)
            return fetch_alphafold_db(upper, cache_dir, file_format="pdb")

    return expanded


def _emit_load_and_check(obj_name: str) -> list[str]:
    return [
        f"        obj_name = {obj_name!r}",
        "        cmd.load(structure_path, obj_name)",
        "        atom_count = cmd.count_atoms(obj_name)",
        "        if atom_count == 0:",
        '            sys.stderr.write(f"Error: Zero atoms parsed from {structure_path}\\n")',
        "            sys.exit(2)",
        '        print(f"Loaded {atom_count} atoms from {structure_path}")',
    ]


def _emit_render_and_save(
    zoom_expr: str = "obj_name",
    buffer: float = 2.0,
    orient_expr: str | None = "obj_name",
) -> list[str]:
    lines = [
        '        cmd.set("ray_opaque_background", 1)',
        '        cmd.bg_color("white")',
    ]
    if orient_expr is not None:
        lines.append(f"        cmd.orient({orient_expr})")
    lines.extend([
        f"        cmd.zoom({zoom_expr}, buffer={buffer!r})",
        "        cmd.png(output_png, width=1600, height=1200, dpi=300, ray=1)",
        "        cmd.save(output_pse)",
        '        print(f"Artifacts exported:\\n - {output_png}\\n - {output_pse}")',
    ])
    return lines


def _parse_recipe_params(recipe: str, params: Dict[str, Any]) -> Dict[str, Any]:
    """Validates all supplied recipe parameters eagerly regardless of the selected recipe."""
    if recipe not in SUPPORTED_RECIPES:
        raise ValueError(f"Unsupported recipe: {recipe!r}")

    defaults = _DEFAULT_RECIPE_PARAMS
    target_aa = str(params.get("target_aa", defaults["target_aa"])).strip().upper()
    if target_aa not in STANDARD_AA_CODES:
        raise ValueError(f"Invalid --target-aa amino acid code: {target_aa!r}")

    mobile_structure = params.get("mobile_structure")
    if recipe == "superposition" and (not isinstance(mobile_structure, str) or not mobile_structure.strip()):
        raise ValueError("--mobile-structure is required for the 'superposition' recipe.")

    return {
        "structure_path": str(params.get("structure_path", "")),
        "output_png": str(params.get("output_png", "output.png")),
        "output_pse": str(params.get("output_pse", "output.pse")),
        "active_residues": _validate_selection_token(
            params.get("active_residues", defaults["active_residues"]), RESI_SEL_RE, "--active-residues"
        ),
        "ligand_resn": _validate_selection_token(
            params.get("ligand_resn", defaults["ligand_resn"]), RESN_SEL_RE, "--ligand-resn"
        ),
        "chain_a": _validate_selection_token(params.get("chain_a", defaults["chain_a"]), CHAIN_SEL_RE, "--chain-a"),
        "resi_a": _validate_selection_token(params.get("resi_a", defaults["resi_a"]), RESN_SEL_RE, "--resi-a"),
        "chain_b": _validate_selection_token(params.get("chain_b", defaults["chain_b"]), CHAIN_SEL_RE, "--chain-b"),
        "resi_b": _validate_selection_token(params.get("resi_b", defaults["resi_b"]), RESN_SEL_RE, "--resi-b"),
        "pocket_radius": _validate_positive_float(
            params.get("pocket_radius", defaults["pocket_radius"]), "--pocket-radius"
        ),
        "mutant_chain": _validate_selection_token(
            params.get("mutant_chain", defaults["mutant_chain"]), CHAIN_SEL_RE, "--mutant-chain"
        ),
        "mutant_resi": _validate_selection_token(
            params.get("mutant_resi", defaults["mutant_resi"]), RESN_SEL_RE, "--mutant-resi"
        ),
        "target_aa": target_aa,
        "mobile_structure": mobile_structure,
    }


def _emit_recipe_body(recipe: str, cfg: Dict[str, Any]) -> list[str]:
    if recipe in _STATIC_OBJECT_RECIPES:
        obj_name, body_lines = _STATIC_OBJECT_RECIPES[recipe]
        return [*_emit_load_and_check(obj_name), *body_lines, *_emit_render_and_save()]

    if recipe == "highlight_residues":
        return [
            *_emit_load_and_check("active_site_view"),
            f"        active_resi = {cfg['active_residues']!r}",
            '        active_sel = f"{obj_name} and resi {active_resi}"',
            "        if cmd.count_atoms(active_sel) == 0:",
            '            sys.stderr.write(f"Error: No atoms matched active residue selection {active_resi!r}\\n")',
            "            sys.exit(2)",
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", f"{obj_name} and polymer.protein")',
            '        cmd.color("gray80", f"{obj_name} and polymer.protein")',
            '        cmd.show("sticks", active_sel)',
            "        util.cnc(active_sel)",
            '        cmd.set("stick_radius", 0.25)',
            *_emit_render_and_save(zoom_expr="active_sel", buffer=4.0, orient_expr="active_sel"),
        ]

    if recipe == "batch_rendering":
        return [
            "        import shutil",
            '        valid_exts = {".pdb", ".cif", ".mmcif", ".gz"}',
            '        out_dir = os.path.dirname(output_png) or "."',
            "        if os.path.isdir(structure_path):",
            "            with os.scandir(structure_path) as it:",
            "                entries = sorted(",
            "                    entry.path for entry in it",
            "                    if entry.is_file() and os.path.splitext(entry.name)[1].lower() in valid_exts",
            "                )",
            "        else:",
            "            entries = [structure_path]",
            "        rendered = 0",
            "        for idx, entry_path in enumerate(entries):",
            "            base_name = os.path.splitext(os.path.basename(entry_path))[0]",
            '            obj_name = f"batch_obj_{idx}"',
            "            cmd.load(entry_path, obj_name)",
            "            atom_count = cmd.count_atoms(obj_name)",
            "            if atom_count == 0:",
            '                sys.stderr.write(f"Skipping empty structure: {entry_path}\\n")',
            "                cmd.delete(obj_name)",
            "                continue",
            '            cmd.hide("everything", obj_name)',
            '            cmd.show("cartoon", obj_name)',
            '            cmd.color("marine", obj_name)',
            '            cmd.set("ray_opaque_background", 1)',
            '            cmd.bg_color("white")',
            "            cmd.orient(obj_name)",
            "            cmd.zoom(obj_name, buffer=2.0)",
            '            entry_png = output_png if len(entries) == 1 else os.path.join(out_dir, f"{base_name}.png")',
            '            entry_pse = output_pse if len(entries) == 1 else os.path.join(out_dir, f"{base_name}.pse")',
            "            cmd.png(entry_png, width=1200, height=900, dpi=150, ray=1)",
            "            cmd.save(entry_pse)",
            "            if rendered == 0 and len(entries) > 1:",
            "                for src, dst in ((entry_png, output_png), (entry_pse, output_pse)):",
            "                    if os.path.abspath(src) != os.path.abspath(dst):",
            "                        shutil.copyfile(src, dst)",
            "            cmd.delete(obj_name)",
            "            rendered += 1",
            '            print(f"Batch rendered {entry_path}: {atom_count} atoms -> {entry_png}")',
            "        if rendered == 0:",
            '            sys.stderr.write(f"Error: Zero valid structures rendered from {structure_path}\\n")',
            "            sys.exit(2)",
        ]

    if recipe == "distance_measurement":
        return [
            *_emit_load_and_check("dist_target"),
            f"        chain_a, resi_a = {cfg['chain_a']!r}, {cfg['resi_a']!r}",
            f"        chain_b, resi_b = {cfg['chain_b']!r}, {cfg['resi_b']!r}",
            '        sel_a = f"{obj_name} and chain {chain_a} and resi {resi_a} and name CA"',
            '        sel_b = f"{obj_name} and chain {chain_b} and resi {resi_b} and name CA"',
            "        if cmd.count_atoms(sel_a) == 0 or cmd.count_atoms(sel_b) == 0:",
            '            sys.stderr.write(f"Error: Target C-alpha atoms not found for {chain_a}:{resi_a} and {chain_b}:{resi_b}\\n")',
            "            sys.exit(2)",
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.color("gray75", obj_name)',
            '        dist_name = f"dist_{resi_a}_{resi_b}"',
            "        cmd.distance(dist_name, sel_a, sel_b)",
            "        dist_value = cmd.get_distance(sel_a, sel_b)",
            '        print(f"Euclidean distance between {chain_a}:{resi_a} and {chain_b}:{resi_b}: {dist_value:.3f} Angstroms")',
            '        cmd.set("dash_color", "ruby")',
            '        cmd.set("dash_width", 3.0)',
            '        cmd.set("dash_gap", 0.3)',
            '        pair_sel = f"byres (({sel_a}) or ({sel_b}))"',
            '        cmd.show("sticks", pair_sel)',
            "        util.cnc(pair_sel)",
            *_emit_render_and_save(zoom_expr="pair_sel", buffer=5.0, orient_expr="pair_sel"),
        ]

    if recipe == "pocket_zoom":
        return [
            *_emit_load_and_check("complex_view"),
            f"        ligand_resn = {cfg['ligand_resn']!r}",
            f"        radius_angstrom = {cfg['pocket_radius']!r}",
            '        ligand_sel = f"{obj_name} and resn {ligand_resn} and organic"',
            "        if cmd.count_atoms(ligand_sel) == 0:",
            '            sys.stderr.write(f"Error: Ligand {ligand_resn!r} not found in {structure_path}\\n")',
            "            sys.exit(2)",
            '        pocket_sel = f"byres (({obj_name} and polymer.protein) within {radius_angstrom} of ({ligand_sel}))"',
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", f"{obj_name} and polymer.protein")',
            '        cmd.color("gray85", f"{obj_name} and polymer.protein")',
            '        cmd.show("sticks", pocket_sel)',
            "        util.cbac(pocket_sel)",
            '        cmd.show("sticks", ligand_sel)',
            "        util.cbag(ligand_sel)",
            '        cmd.set("stick_radius", 0.3, ligand_sel)',
            '        focus_sel = f"({ligand_sel}) or ({pocket_sel})"',
            *_emit_render_and_save(zoom_expr="focus_sel", buffer=3.0, orient_expr="focus_sel"),
        ]

    if recipe == "protein_ligand_contacts":
        return [
            *_emit_load_and_check("interaction_complex"),
            f"        ligand_resn = {cfg['ligand_resn']!r}",
            '        preferred_sel = f"{obj_name} and resn {ligand_resn} and organic"',
            "        ligand_atoms = (",
            '            cmd.get_model(f"first ({preferred_sel})").atom',
            '            or cmd.get_model(f"first ({obj_name} and organic)").atom',
            "        )",
            "        if not ligand_atoms:",
            '            sys.stderr.write(f"Error: No organic ligand detected in {structure_path}\\n")',
            "            sys.exit(2)",
            "        first_lig = ligand_atoms[0]",
            '        lig_sel = f"{obj_name} and chain {first_lig.chain} and resi {first_lig.resi} and resn {first_lig.resn}"',
            '        pocket_residues = f"byres (({obj_name} and polymer.protein) within 4.5 of ({lig_sel}))"',
            '        pocket_waters = f"({obj_name} and solvent) within 3.5 of ({lig_sel})"',
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", f"{obj_name} and polymer.protein")',
            '        cmd.color("gray90", f"{obj_name} and polymer.protein")',
            '        cmd.show("sticks", pocket_residues)',
            "        util.cbac(pocket_residues)",
            '        cmd.show("sticks", lig_sel)',
            "        util.cbag(lig_sel)",
            '        cmd.set("stick_radius", 0.35, lig_sel)',
            "        if cmd.count_atoms(pocket_waters) > 0:",
            '            cmd.show("spheres", pocket_waters)',
            '            cmd.set("sphere_scale", 0.25, pocket_waters)',
            '            cmd.color("red", pocket_waters)',
            '        polar_obj = "polar_contacts"',
            '        cmd.distance(polar_obj, lig_sel, f"({pocket_residues}) or ({pocket_waters})", cutoff=3.5, mode=2)',
            '        cmd.set("dash_color", "yellow")',
            '        cmd.set("dash_width", 3.0)',
            '        cmd.set("dash_gap", 0.25)',
            '        cmd.hide("labels", polar_obj)',
            '        focus_sel = f"({lig_sel}) or ({pocket_residues})"',
            *_emit_render_and_save(zoom_expr="focus_sel", buffer=3.0, orient_expr="focus_sel"),
        ]

    if recipe == "mutagenesis":
        return [
            *_emit_load_and_check("mutant_model"),
            f"        mutant_chain = {cfg['mutant_chain']!r}",
            f"        mutant_resi = {cfg['mutant_resi']!r}",
            f"        target_aa = {cfg['target_aa']!r}",
            '        mutant_resi_sel = f"{obj_name} and chain {mutant_chain} and resi {mutant_resi}"',
            "        if cmd.count_atoms(mutant_resi_sel) == 0:",
            '            sys.stderr.write(f"Error: Mutation target {mutant_chain}:{mutant_resi} not found\\n")',
            "            sys.exit(2)",
            '        cmd.wizard("mutagenesis")',
            "        cmd.refresh_wizard()",
            "        cmd.get_wizard().set_mode(target_aa)",
            '        cmd.get_wizard().do_select(f"/{obj_name}//{mutant_chain}/{mutant_resi}")',
            "        cmd.get_wizard().apply()",
            "        cmd.set_wizard(None)",
            '        cmd.hide("everything", obj_name)',
            '        cmd.show("cartoon", obj_name)',
            '        cmd.color("gray80", obj_name)',
            '        cmd.show("sticks", mutant_resi_sel)',
            "        util.cnc(mutant_resi_sel)",
            *_emit_render_and_save(zoom_expr="mutant_resi_sel", buffer=5.0, orient_expr="mutant_resi_sel"),
        ]

    if recipe == "superposition":
        return [
            '        target_obj = "target_struct"',
            '        mobile_obj = "mobile_struct"',
            "        cmd.load(structure_path, target_obj)",
            "        cmd.load(mobile_path, mobile_obj)",
            "        if cmd.count_atoms(target_obj) == 0 or cmd.count_atoms(mobile_obj) == 0:",
            '            sys.stderr.write("Error: Zero atoms parsed for superposition alignment\\n")',
            "            sys.exit(2)",
            "        try:",
            "            align_result = cmd.align(mobile_obj, target_obj, cutoff=2.0, cycles=5)",
            "            rmsd, aligned_atoms = align_result[0], align_result[1]",
            '            print(f"Sequence alignment succeeded: RMSD={rmsd:.3f} across {aligned_atoms} atoms")',
            "            if aligned_atoms < 15:",
            '                raise RuntimeError("Fewer than 15 atoms aligned")',
            "        except Exception as exc:",
            '            print(f"Standard align fallback ({exc}); running cealign.")',
            "            ce_result = cmd.cealign(target=target_obj, mobile=mobile_obj)",
            '            rmsd = ce_result["RMSD"]',
            '            aligned_atoms = ce_result["alignment_length"]',
            '            print(f"CEAlign succeeded: RMSD={rmsd:.3f} across {aligned_atoms} aligned residues")',
            '        cmd.hide("everything", "all")',
            '        cmd.show("cartoon", "all")',
            '        cmd.color("marine", target_obj)',
            '        cmd.color("salmon", mobile_obj)',
            *_emit_render_and_save(zoom_expr='"all"', buffer=2.0, orient_expr="target_obj"),
        ]

    # session_modify
    return [
        "        cmd.load(structure_path)",
        '        atom_count = cmd.count_atoms("all")',
        "        if atom_count == 0:",
        '            sys.stderr.write(f"Error: Zero atoms loaded from session {structure_path}\\n")',
        "            sys.exit(2)",
        '        target_sel = "polymer.protein" if cmd.count_atoms("polymer.protein") > 0 else "all"',
        '        cmd.show("surface", target_sel)',
        '        cmd.set("transparency", 0.3, target_sel)',
        '        cmd.color("lightteal", target_sel)',
        *_emit_render_and_save(zoom_expr='"all"', buffer=2.0, orient_expr=None),
    ]


def generate_pep723_script(recipe: str, params: Dict[str, Any], output_script: str) -> str:
    """
    Generates a standalone PEP 723 compliant Python script for a given recipe.
    All external values are strictly validated and serialized with repr() to prevent
    code injection and Windows path escape bugs.
    """
    cfg = _parse_recipe_params(recipe, params)
    code_lines = [
        "#!/usr/bin/env python3",
        "# /// script",
        '# requires-python = ">=3.10, <3.13"',
        "# dependencies = [",
        '#     "pymol-open-source-whl",',
        "# ]",
        "# ///",
        "",
        "import os",
        "import sys",
        "",
        "",
        "def main():",
        f"    structure_path = {cfg['structure_path']!r}",
        f"    output_png = {cfg['output_png']!r}",
        f"    output_pse = {cfg['output_pse']!r}",
    ]
    if recipe == "superposition":
        code_lines.append(f"    mobile_path = {cfg['mobile_structure']!r}")

    code_lines.extend([
        "",
        "    if not os.path.exists(structure_path):",
        '        sys.stderr.write(f"Error: Structure path not found: {structure_path}\\n")',
        "        sys.exit(1)",
    ])
    if recipe == "superposition":
        code_lines.extend([
            "    if not os.path.isfile(mobile_path):",
            '        sys.stderr.write(f"Error: Mobile structure file not found: {mobile_path}\\n")',
            "        sys.exit(1)",
        ])

    code_lines.extend([
        "",
        '    os.makedirs(os.path.dirname(output_png) or ".", exist_ok=True)',
        '    os.makedirs(os.path.dirname(output_pse) or ".", exist_ok=True)',
        "",
        '    if sys.platform.startswith("linux"):',
        '        os.environ.setdefault("PYOPENGL_PLATFORM", "osmesa")',
        "    import pymol",
        '    pymol.pymol_argv = ["pymol", "-cq"]',
        "    pymol.finish_launching()",
        "    from pymol import cmd, util",
        "",
        "    exit_code = 0",
        "    try:",
        *_emit_recipe_body(recipe, cfg),
        "    except SystemExit as exc:",
        "        exit_code = exc.code if isinstance(exc.code, int) else 1",
        "    except Exception as exc:",
        '        sys.stderr.write(f"Error: {exc}\\n")',
        "        exit_code = 1",
        "    finally:",
        "        if exit_code == 0:",
        "            cmd.quit()",
        "        else:",
        "            # Bypass cmd.quit() so headless PyMOL cannot terminate with exit status 0.",
        '            cmd.delete("all")',
        "            sys.stdout.flush()",
        "            sys.stderr.flush()",
        "            os._exit(exit_code)",
        "",
        "",
        'if __name__ == "__main__":',
        "    main()",
        "",
    ])

    script_content = "\n".join(code_lines)
    os.makedirs(os.path.dirname(output_script) or ".", exist_ok=True)
    with open(output_script, "w", encoding="utf-8") as f:
        f.write(script_content)
    try:
        os.chmod(output_script, 0o755)
    except OSError:
        pass
    return output_script


def _build_script_command(script_path: str) -> list[str]:
    """
    Uses the active Python interpreter when pymol is already importable (fast & offline),
    otherwise delegates to `uv run` honoring UV_OFFLINE.
    """
    if not os.environ.get("PYMOL_RUNNER_USE_UV") and importlib.util.find_spec("pymol") is not None:
        return [sys.executable, script_path]
    if os.environ.get("UV_OFFLINE"):
        return ["uv", "run", "--offline", script_path]
    return ["uv", "run", script_path]


def _make_result(
    recipe: str,
    exit_code: int,
    stdout: str,
    stderr: str,
    output_png: str | None,
    output_pse: str | None,
) -> Dict[str, Any]:
    return {
        "recipe": recipe,
        "success": exit_code == 0,
        "exit_code": exit_code,
        "stdout": stdout,
        "stderr": stderr,
        "output_png": output_png,
        "output_pse": output_pse,
    }


def execute_recipe_in_process(recipe: str, params: Dict[str, Any], timeout: int = 300) -> Dict[str, Any]:
    """
    Executes a PyMOL recipe directly in a dedicated headless sub-process.
    """
    with tempfile.TemporaryDirectory() as tmp_dir:
        temp_script = os.path.join(tmp_dir, "recipe.py")
        generate_pep723_script(recipe, params, temp_script)
        cmd_run = _build_script_command(temp_script)
        try:
            proc = subprocess.run(
                cmd_run,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=timeout,
                check=False,
            )
            return _make_result(
                recipe, proc.returncode, proc.stdout, proc.stderr, params.get("output_png"), params.get("output_pse")
            )
        except subprocess.TimeoutExpired as exc:
            return _make_result(
                recipe,
                124,
                exc.stdout or "",
                f"PyMOL execution timed out after {timeout} seconds.",
                params.get("output_png"),
                params.get("output_pse"),
            )


def _preflight_validate(recipe: str, resolved_structure: str, resolved_mobile: str | None) -> None:
    expanded = os.path.expanduser(resolved_structure)
    if recipe == "session_modify":
        try:
            st = os.stat(expanded)
        except FileNotFoundError:
            raise FileNotFoundError(f"Session file not found: {expanded}") from None
        if not stat.S_ISREG(st.st_mode):
            raise FileNotFoundError(f"Session file not found: {expanded}")
        if st.st_size == 0:
            raise ValueError(f"Session file is empty: {expanded}")
        return

    if recipe == "batch_rendering":
        if os.path.isdir(expanded):
            return
        validate_structure(expanded)
        return

    validate_structure(expanded)
    if recipe == "superposition":
        if not resolved_mobile:
            raise ValueError("--mobile-structure is required for the 'superposition' recipe.")
        validate_structure(os.path.expanduser(resolved_mobile))


def _write_dashboard(dash_arg: str, structure_path: str, out_png: str, out_pse: str, recipe: str) -> str:
    try:
        from .generate_dashboard import build_dashboard_html
    except ImportError:
        from generate_dashboard import build_dashboard_html

    dash_path = os.path.expanduser(dash_arg)
    os.makedirs(os.path.dirname(dash_path) or ".", exist_ok=True)
    html_content = build_dashboard_html(
        structure_path=structure_path,
        png_path=out_png,
        pse_path=out_pse,
        recipe=recipe,
    )
    with open(dash_path, "w", encoding="utf-8") as f:
        f.write(html_content)
    return dash_path


def _emit_error(args: argparse.Namespace, message: str, exit_code: int = 1) -> None:
    if args.json:
        payload = _make_result(args.recipe, exit_code, "", message, args.out_png, args.out_pse)
        print(json.dumps(payload, indent=2))
    else:
        sys.stderr.write(f"Error: {message}\n")
    sys.exit(exit_code)


def main():
    defaults = _DEFAULT_RECIPE_PARAMS
    parser = argparse.ArgumentParser(description="pymol-visualize: PyMOL Skill Execution Harness and Script Generator.")
    parser.add_argument("--recipe", choices=SUPPORTED_RECIPES, default="secondary_structure", help="Recipe name")
    parser.add_argument(
        "--structure",
        required=True,
        help="Input coordinate structure (PDB/CIF path, .gz path, directory for batch_rendering, 4-letter PDB ID, or UniProt ID)",
    )
    parser.add_argument("--mobile-structure", default=None, help="Second coordinate file for superposition recipe")
    parser.add_argument("--active-residues", default=defaults["active_residues"], help="Active residue numbers (for highlight_residues recipe)")
    parser.add_argument("--ligand-resn", default=defaults["ligand_resn"], help="Ligand residue name (for pocket recipes)")
    parser.add_argument("--pocket-radius", type=float, default=defaults["pocket_radius"], help="Binding pocket radius in Angstroms")
    parser.add_argument("--chain-a", default=defaults["chain_a"], help="First chain ID for distance_measurement")
    parser.add_argument("--resi-a", default=defaults["resi_a"], help="First residue number for distance_measurement")
    parser.add_argument("--chain-b", default=defaults["chain_b"], help="Second chain ID for distance_measurement")
    parser.add_argument("--resi-b", default=defaults["resi_b"], help="Second residue number for distance_measurement")
    parser.add_argument("--mutant-chain", default=defaults["mutant_chain"], help="Target chain ID for mutagenesis")
    parser.add_argument("--mutant-resi", default=defaults["mutant_resi"], help="Target residue number for mutagenesis")
    parser.add_argument("--target-aa", default=defaults["target_aa"], help="Target 3-letter amino acid code for mutagenesis")
    parser.add_argument("--out-png", default="outputs/render.png", help="Path for rendered PNG")
    parser.add_argument("--out-pse", default="outputs/session.pse", help="Path for saved session PSE")
    parser.add_argument("--generate-script", default=None, help="Generate standalone PEP 723 script to target path instead of executing")
    parser.add_argument(
        "--dashboard",
        nargs="?",
        const="ui/dashboard.html",
        default=None,
        help="Path to generate HTML dashboard after rendering (defaults to ui/dashboard.html)",
    )
    parser.add_argument("--json", action="store_true", help="Format CLI output as JSON")
    args = parser.parse_args()

    for flag_name, flag_val in (
        ("--dashboard", args.dashboard),
        ("--generate-script", args.generate_script),
        ("--out-png", args.out_png),
        ("--out-pse", args.out_pse),
    ):
        if flag_val is not None and not flag_val.strip():
            _emit_error(args, f"{flag_name} path cannot be empty.", exit_code=2)

    try:
        resolved_structure = resolve_coordinate_input(args.structure)
        resolved_mobile = (
            resolve_coordinate_input(args.mobile_structure)
            if args.mobile_structure is not None
            else None
        )
    except Exception as exc:
        _emit_error(args, str(exc), exit_code=1)

    out_png = _to_repo_relative_path(args.out_png)
    out_pse = _to_repo_relative_path(args.out_pse)

    params = {
        "structure_path": resolved_structure,
        "mobile_structure": resolved_mobile,
        "active_residues": args.active_residues,
        "ligand_resn": args.ligand_resn,
        "pocket_radius": args.pocket_radius,
        "chain_a": args.chain_a,
        "resi_a": args.resi_a,
        "chain_b": args.chain_b,
        "resi_b": args.resi_b,
        "mutant_chain": args.mutant_chain,
        "mutant_resi": args.mutant_resi,
        "target_aa": args.target_aa,
        "output_png": out_png,
        "output_pse": out_pse,
    }

    if args.generate_script is not None:
        target_path = os.path.abspath(os.path.expanduser(args.generate_script))
        try:
            generate_pep723_script(args.recipe, params, target_path)
        except Exception as exc:
            _emit_error(args, str(exc), exit_code=1)
        if args.json:
            print(json.dumps({"recipe": args.recipe, "success": True, "script": target_path}, indent=2))
        else:
            print(f"Generated standalone script: {target_path}")
        sys.exit(0)

    try:
        _preflight_validate(args.recipe, resolved_structure, resolved_mobile)
    except Exception as exc:
        _emit_error(args, str(exc), exit_code=1)

    try:
        result = execute_recipe_in_process(args.recipe, params)
    except Exception as exc:
        _emit_error(args, str(exc), exit_code=1)

    if result["success"] and args.dashboard is not None:
        try:
            dash_path = _write_dashboard(args.dashboard, resolved_structure, out_png, out_pse, args.recipe)
            result["dashboard"] = dash_path
            if not args.json:
                print(f"Generated Dashboard: {dash_path}")
        except Exception as exc:
            result["success"] = False
            result["exit_code"] = 1
            result["stderr"] = f"{result['stderr']}\nDashboard generation failed: {exc}".strip()

    if args.json:
        print(json.dumps(result, indent=2))
    elif result["success"]:
        print(f"PyMOL recipe '{args.recipe}' executed successfully.")
        if result["stdout"].strip():
            print(result["stdout"].strip())
    else:
        sys.stderr.write(f"PyMOL execution error (exit code {result['exit_code']}):\n")
        sys.stderr.write(result["stderr"])

    if not result["success"]:
        sys.exit(result["exit_code"] or 1)


if __name__ == "__main__":
    main()
