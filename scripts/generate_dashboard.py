#!/usr/bin/env python3
"""
generate_dashboard.py
Generates an interactive, self-contained HTML5 Canvas evaluation dashboard
displaying macromolecular structural data processed by the pymol-visualize skill.
Strictly adheres to DESIGN.md specifications:
- Characterful typography (DM Sans & IBM Plex Mono)
- Minimalist icon-only 3-way theme selector supporting Light (#FAFAF9/#FFFFFF), Dark (#0D0E11/#16171D), and System modes
- Flat bento-style layout with 1px solid borders (#E7E5E4 / #292A30) and 6-8px border radius
- Vibrant semantic data visualization palette (#0D9488, #D97706, #4F46E5, #059669, #E11D48)
- Real coordinate parsing for 3D molecular node maps, C-alpha distance heatmaps, and sequence profiles
"""

import argparse
import base64
from bisect import bisect_right
from collections import defaultdict
import html
import itertools
import json
import math
import os
import sys
from typing import NamedTuple

if __package__:
    from .validate_structure import (
        CIF_MISSING_VALUES,
        CIF_STOP_PREFIXES,
        WATER_RESNS,
        _build_validation_result,
        _cif_field,
        _format_from_extension,
        _is_cif_file,
        _iter_cif_atom_site_rows,
        _iter_cif_rows_from_lines,
        _open_coordinate_file,
        _resolve_cif_columns,
        normalize_cwd_relative_path,
        validate_structure,
        write_text_atomic,
    )
else:
    from validate_structure import (
        CIF_MISSING_VALUES,
        CIF_STOP_PREFIXES,
        WATER_RESNS,
        _build_validation_result,
        _cif_field,
        _format_from_extension,
        _is_cif_file,
        _iter_cif_atom_site_rows,
        _iter_cif_rows_from_lines,
        _open_coordinate_file,
        _resolve_cif_columns,
        normalize_cwd_relative_path,
        validate_structure,
        write_text_atomic,
    )

_NEIGHBOR_OFFSETS = tuple(itertools.product((-1, 0, 1), repeat=3))
_CONTACT_CUTOFF = 8.0
_CONTACT_CUTOFF_SQ = _CONTACT_CUTOFF * _CONTACT_CUTOFF


class _DashboardCifColumns(NamedTuple):
    model: int
    group: int
    atom_id: int
    atom_name: int
    comp: int
    asym: int
    seq: int
    x: int
    y: int
    z: int
    bfactor: int
    elem: int


def _safe_json_for_script(obj) -> str:
    """Serializes JSON safely for embedding inside HTML <script> tags."""
    return (
        json.dumps(obj, separators=(",", ":"), allow_nan=False)
        .replace("&", "\\u0026")
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _parse_int_or_default(raw: str, default: int) -> int:
    try:
        return int(raw)
    except ValueError:
        return default


def _to_safe_display_path(path_str: str) -> str:
    """Returns CWD-relative path when inside CWD, otherwise basename to avoid leaking host paths."""
    return normalize_cwd_relative_path(path_str, basename_if_outside=True)


def _parse_optional_float(value, name: str):
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError(f"Metric '{name}' must be numeric, got boolean.")
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Metric '{name}' must be numeric, got {value!r}.") from exc
    if not math.isfinite(parsed):
        raise ValueError(f"Metric '{name}' must be finite, got {value!r}.")
    return parsed


def _build_ss_index(intervals: list[tuple[str, int, int]]) -> dict[str, tuple[list[int], list[int]]]:
    grouped: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for chain_id, start_resi, end_resi in intervals:
        grouped[chain_id].append((start_resi, end_resi))

    index: dict[str, tuple[list[int], list[int]]] = {}
    for chain_id, spans in grouped.items():
        spans.sort()
        starts: list[int] = []
        ends: list[int] = []
        for start_resi, end_resi in spans:
            if starts and start_resi <= ends[-1] + 1:
                if end_resi > ends[-1]:
                    ends[-1] = end_resi
            else:
                starts.append(start_resi)
                ends.append(end_resi)
        index[chain_id] = (starts, ends)
    return index


def _in_ss_index(index: dict[str, tuple[list[int], list[int]]], chain_id: str, resi: int) -> bool:
    entry = index.get(chain_id)
    if entry is None:
        return False
    starts, ends = entry
    pos = bisect_right(starts, resi) - 1
    return pos >= 0 and resi <= ends[pos]


def _parse_pdb_atoms(structure_path: str) -> tuple[list, list[tuple[str, int, int]], list[tuple[str, int, int]]]:
    atoms = []
    helices: list[tuple[str, int, int]] = []
    sheets: list[tuple[str, int, int]] = []
    model_count = 0

    with _open_coordinate_file(structure_path) as f:
        for line in f:
            rec = line[:6].strip()
            if rec == "MODEL":
                model_count += 1
            elif rec == "HELIX":
                try:
                    chain_id = line[19:20].strip() or "_"
                    helices.append((chain_id, int(line[21:25].strip()), int(line[33:37].strip())))
                except ValueError:
                    pass
            elif rec == "SHEET":
                try:
                    chain_id = line[21:22].strip() or "_"
                    sheets.append((chain_id, int(line[22:26].strip()), int(line[33:37].strip())))
                except ValueError:
                    pass
            elif (rec == "ATOM" or rec == "HETATM") and model_count <= 1:
                try:
                    x = float(line[30:38].strip())
                    y = float(line[38:46].strip())
                    z = float(line[46:54].strip())
                    bfactor = float(line[60:66].strip() or 0.0)
                    if not (
                        math.isfinite(x)
                        and math.isfinite(y)
                        and math.isfinite(z)
                        and math.isfinite(bfactor)
                    ):
                        continue
                    serial = _parse_int_or_default(line[6:11].strip(), len(atoms) + 1)
                    name = line[12:16].strip()
                    resn = line[17:20].strip()
                    chain = line[21:22].strip() or "_"
                    resi = _parse_int_or_default(line[22:26].strip(), 0)
                    elem = line[76:78].strip() if len(line) >= 78 else name[:1]
                    atoms.append({
                        "serial": serial,
                        "group": rec,
                        "name": name,
                        "resn": resn,
                        "chain": chain,
                        "resi": resi,
                        "x": round(x, 3),
                        "y": round(y, 3),
                        "z": round(z, 3),
                        "b": round(bfactor, 2),
                        "elem": elem,
                    })
                except ValueError:
                    pass
    return atoms, helices, sheets


def _resolve_dashboard_cif_columns(col: dict[str, int]) -> _DashboardCifColumns:
    return _DashboardCifColumns(
        model=col.get("_atom_site.pdbx_PDB_model_num", -1),
        group=col.get("_atom_site.group_PDB", -1),
        atom_id=col.get("_atom_site.id", -1),
        atom_name=col.get("_atom_site.auth_atom_id", col.get("_atom_site.label_atom_id", -1)),
        comp=col.get("_atom_site.auth_comp_id", col.get("_atom_site.label_comp_id", -1)),
        asym=col.get("_atom_site.auth_asym_id", col.get("_atom_site.label_asym_id", -1)),
        seq=col.get("_atom_site.auth_seq_id", col.get("_atom_site.label_seq_id", -1)),
        x=col.get("_atom_site.Cartn_x", -1),
        y=col.get("_atom_site.Cartn_y", -1),
        z=col.get("_atom_site.Cartn_z", -1),
        bfactor=col.get("_atom_site.B_iso_or_equiv", -1),
        elem=col.get("_atom_site.type_symbol", -1),
    )


def _parse_cif_atoms(structure_path: str) -> list:
    atoms = []
    first_model = None
    last_col_index = None
    cols = _DashboardCifColumns(-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1)

    for col_index, tokens in _iter_cif_atom_site_rows(structure_path):
        if col_index is not last_col_index:
            cols = _resolve_dashboard_cif_columns(col_index)
            last_col_index = col_index

        model_val = _cif_field(tokens, cols.model, "")
        if model_val not in CIF_MISSING_VALUES:
            if first_model is None:
                first_model = model_val
            elif model_val != first_model:
                continue

        try:
            x = float(tokens[cols.x]) if cols.x >= 0 else 0.0
            y = float(tokens[cols.y]) if cols.y >= 0 else 0.0
            z = float(tokens[cols.z]) if cols.z >= 0 else 0.0
            b_raw = _cif_field(tokens, cols.bfactor, "0.0")
            bfactor = 0.0 if b_raw in CIF_MISSING_VALUES else float(b_raw)
            if not (
                math.isfinite(x)
                and math.isfinite(y)
                and math.isfinite(z)
                and math.isfinite(bfactor)
            ):
                continue
            group = _cif_field(tokens, cols.group, "ATOM")
            serial = _parse_int_or_default(tokens[cols.atom_id], len(atoms) + 1) if cols.atom_id >= 0 else len(atoms) + 1
            name = _cif_field(tokens, cols.atom_name, "CA")
            resn = _cif_field(tokens, cols.comp, "ALA")
            chain = _cif_field(tokens, cols.asym, "A")
            if chain in CIF_MISSING_VALUES:
                chain = "_"
            resi_str = _cif_field(tokens, cols.seq, "1")
            resi = _parse_int_or_default(resi_str, len(atoms) + 1)
            elem = _cif_field(tokens, cols.elem, name[:1])
            atoms.append({
                "serial": serial,
                "group": group,
                "name": name,
                "resn": resn,
                "chain": chain,
                "resi": resi,
                "x": round(x, 3),
                "y": round(y, 3),
                "z": round(z, 3),
                "b": round(bfactor, 2),
                "elem": elem,
                "ss": "HETATM" if group == "HETATM" else "LOOP",
            })
        except ValueError:
            pass
    return atoms


def parse_atoms_from_file(structure_path: str) -> list:
    """
    Parses atomic records from PDB or mmCIF coordinate files into structured dicts.
    """
    if _is_cif_file(structure_path):
        return _parse_cif_atoms(structure_path)

    atoms, helices, sheets = _parse_pdb_atoms(structure_path)
    if not helices and not sheets:
        for atom in atoms:
            atom["ss"] = "HETATM" if atom["group"] == "HETATM" else "LOOP"
        return atoms

    helix_index = _build_ss_index(helices)
    sheet_index = _build_ss_index(sheets)
    for atom in atoms:
        if atom["group"] == "HETATM":
            atom["ss"] = "HETATM"
        elif _in_ss_index(helix_index, atom["chain"], atom["resi"]):
            atom["ss"] = "HELIX"
        elif _in_ss_index(sheet_index, atom["chain"], atom["resi"]):
            atom["ss"] = "SHEET"
        else:
            atom["ss"] = "LOOP"
    return atoms


def _finalize_bfactor_summary(
    total: int,
    very_high: int,
    confident: int,
    low: int,
    very_low: int,
    sum_b: float,
    min_b: float,
    max_b: float,
) -> dict:
    if total == 0:
        return {
            "total": 0,
            "very_high": 0, "very_high_pct": 0.0,
            "confident": 0, "confident_pct": 0.0,
            "low": 0, "low_pct": 0.0,
            "very_low": 0, "very_low_pct": 0.0,
            "mean_b": 0.0,
            "min_b": 0.0,
            "max_b": 0.0,
        }
    return {
        "total": total,
        "very_high": very_high,
        "very_high_pct": round((very_high / total) * 100, 1),
        "confident": confident,
        "confident_pct": round((confident / total) * 100, 1),
        "low": low,
        "low_pct": round((low / total) * 100, 1),
        "very_low": very_low,
        "very_low_pct": round((very_low / total) * 100, 1),
        "mean_b": round(sum_b / total, 2),
        "min_b": round(min_b, 2),
        "max_b": round(max_b, 2),
    }


def _summarize_bfactors(atoms: list) -> dict:
    if not atoms:
        return _finalize_bfactor_summary(0, 0, 0, 0, 0, 0.0, 0.0, 0.0)

    very_high = confident = low = very_low = 0
    min_b = max_b = atoms[0]["b"]
    b_values = []
    for atom in atoms:
        bfactor = atom["b"]
        b_values.append(bfactor)
        if bfactor < min_b:
            min_b = bfactor
        elif bfactor > max_b:
            max_b = bfactor
        if bfactor >= 90.0:
            very_high += 1
        elif bfactor >= 70.0:
            confident += 1
        elif bfactor >= 50.0:
            low += 1
        else:
            very_low += 1

    return _finalize_bfactor_summary(
        len(atoms), very_high, confident, low, very_low, math.fsum(b_values), min_b, max_b
    )


def calculate_bfactor_distribution(structure_path: str) -> dict:
    """
    Parses B-factors (pLDDT scores) directly from real coordinate records.
    Calculates exact counts and percentages across canonical confidence bins:
    - >= 90: Very high confidence
    - 70-90: Confident
    - 50-70: Low confidence
    - < 50:  Very low confidence (Critical anomaly)
    """
    return _summarize_bfactors(parse_atoms_from_file(structure_path))


def _count_spatial_contacts(coords: list[tuple[float, float, float]]) -> int:
    """Counts non-adjacent pairs (i - j >= 2) within _CONTACT_CUTOFF using an 8.0 A spatial hash grid."""
    # Spatial hash grid with 8.0 A cells (exact power of two) counts pairs (j, i) with i - j >= 2 once.
    floor = math.floor
    grid: dict[tuple[int, int, int], list[tuple[float, float, float]]] = defaultdict(list)
    contacts = 0
    for i in range(2, len(coords)):
        px, py, pz = coords[i - 2]
        grid[(floor(px / _CONTACT_CUTOFF), floor(py / _CONTACT_CUTOFF), floor(pz / _CONTACT_CUTOFF))].append((px, py, pz))
        xi, yi, zi = coords[i]
        gx, gy, gz = floor(xi / _CONTACT_CUTOFF), floor(yi / _CONTACT_CUTOFF), floor(zi / _CONTACT_CUTOFF)
        for ox, oy, oz in _NEIGHBOR_OFFSETS:
            bucket = grid.get((gx + ox, gy + oy, gz + oz))
            if not bucket:
                continue
            for xj, yj, zj in bucket:
                dx = xi - xj
                dy = yi - yj
                dz = zi - zj
                if dx * dx + dy * dy + dz * dz < _CONTACT_CUTOFF_SQ:
                    contacts += 1
    return contacts


def compute_structural_geometry(atoms: list) -> dict:
    """
    Computes real geometric parameters from atomic coordinates:
    Radius of gyration (Rg), end-to-end C-alpha span, and intramolecular contact count (< 8.0 A).
    """
    if not atoms:
        return {"rg": 0.0, "span": 0.0, "contacts": 0}

    n = len(atoms)
    cx = math.fsum(a["x"] for a in atoms) / n
    cy = math.fsum(a["y"] for a in atoms) / n
    cz = math.fsum(a["z"] for a in atoms) / n
    sq_dist = math.fsum(
        (a["x"] - cx) ** 2 + (a["y"] - cy) ** 2 + (a["z"] - cz) ** 2 for a in atoms
    )
    rg = math.sqrt(sq_dist / n)

    ca_coords = [(a["x"], a["y"], a["z"]) for a in atoms if a["name"] == "CA"]
    ref_coords = ca_coords if len(ca_coords) >= 2 else [(a["x"], a["y"], a["z"]) for a in atoms]
    span = math.dist(ref_coords[0], ref_coords[-1])

    return {
        "rg": round(rg, 2),
        "span": round(span, 2),
        "contacts": _count_spatial_contacts(ref_coords),
    }


class _StreamingAtomStats:
    """Accumulates B-factor distribution, online Welford Rg, and reference coords in O(1) extra atom memory."""

    __slots__ = (
        "count", "very_high", "confident", "low", "very_low",
        "sum_b", "min_b", "max_b",
        "mean_x", "mean_y", "mean_z", "m2",
        "ca_coords", "fallback_coords",
    )

    def __init__(self):
        self.count = 0
        self.very_high = 0
        self.confident = 0
        self.low = 0
        self.very_low = 0
        self.sum_b = 0.0
        self.min_b = 0.0
        self.max_b = 0.0
        self.mean_x = 0.0
        self.mean_y = 0.0
        self.mean_z = 0.0
        self.m2 = 0.0
        self.ca_coords: list[tuple[float, float, float]] = []
        self.fallback_coords: list[tuple[float, float, float]] | None = []

    def add(self, x: float, y: float, z: float, bfactor: float, is_ca: bool) -> None:
        rx, ry, rz, rb = round(x, 3), round(y, 3), round(z, 3), round(bfactor, 2)
        n = self.count + 1
        self.count = n

        self.sum_b += rb
        if n == 1:
            self.min_b = self.max_b = rb
        elif rb < self.min_b:
            self.min_b = rb
        elif rb > self.max_b:
            self.max_b = rb

        if rb >= 90.0:
            self.very_high += 1
        elif rb >= 70.0:
            self.confident += 1
        elif rb >= 50.0:
            self.low += 1
        else:
            self.very_low += 1

        # Online Welford update for squared distance to centroid avoids cancellation and atom buffering.
        dx = rx - self.mean_x
        self.mean_x += dx / n
        dy = ry - self.mean_y
        self.mean_y += dy / n
        dz = rz - self.mean_z
        self.mean_z += dz / n
        self.m2 += dx * (rx - self.mean_x) + dy * (ry - self.mean_y) + dz * (rz - self.mean_z)

        if is_ca:
            self.ca_coords.append((rx, ry, rz))
            if self.fallback_coords is not None and len(self.ca_coords) >= 2:
                self.fallback_coords = None
        if self.fallback_coords is not None:
            self.fallback_coords.append((rx, ry, rz))

    def finalize(self) -> tuple[dict, dict]:
        b_dist = _finalize_bfactor_summary(
            self.count,
            self.very_high,
            self.confident,
            self.low,
            self.very_low,
            self.sum_b,
            self.min_b,
            self.max_b,
        )
        if self.count == 0:
            return b_dist, {"rg": 0.0, "span": 0.0, "contacts": 0}

        rg = math.sqrt(max(0.0, self.m2) / self.count)
        ref_coords = self.ca_coords if len(self.ca_coords) >= 2 else (self.fallback_coords or self.ca_coords)
        span = math.dist(ref_coords[0], ref_coords[-1])
        geom = {
            "rg": round(rg, 2),
            "span": round(span, 2),
            "contacts": _count_spatial_contacts(ref_coords),
        }
        return b_dist, geom


def _analyze_structure_single_pass(
    structure_path: str,
    max_snippet_lines: int = 5000,
) -> tuple[dict, dict, dict, str, bool]:
    """
    Opens structure_path once and computes validation metadata, B-factor stats,
    structural geometry, and the embedded coordinate snippet in a single streaming pass.
    """
    snippet_lines: list[str] = []
    was_truncated = False

    def _capture_snippet(lines):
        nonlocal was_truncated
        for line in lines:
            if len(snippet_lines) < max_snippet_lines:
                snippet_lines.append(line.rstrip())
            else:
                was_truncated = True
            yield line

    with _open_coordinate_file(structure_path) as f:
        detected_fmt = _format_from_extension(structure_path)
        if detected_fmt is None:
            head_lines: list[str] = []
            sniff_chars = 0
            for line in f:
                head_lines.append(line)
                sniff_chars += len(line)
                if sniff_chars >= 1024:
                    break
            head_text = "".join(head_lines)
            is_cif = "data_" in head_text or "_atom_site" in head_text
            line_stream = _capture_snippet(itertools.chain(head_lines, f))
        else:
            is_cif = detected_fmt == "mmCIF"
            line_stream = _capture_snippet(f)

        stats = _StreamingAtomStats()
        polymer_atoms = 0
        hetero_atoms = 0
        chains: set[str] = set()
        residues: set[tuple[str, str]] = set()
        ligands: set[str] = set()
        last_chain = None
        last_res = None

        if is_cif:
            models: set[str] = set()
            first_model = None
            last_col_index = None
            val_cols = None
            x_idx = y_idx = z_idx = b_idx = name_idx = -1

            for col_index, tokens in _iter_cif_rows_from_lines(line_stream):
                if col_index is not last_col_index:
                    val_cols = _resolve_cif_columns(col_index)
                    name_idx = col_index.get("_atom_site.auth_atom_id", col_index.get("_atom_site.label_atom_id", -1))
                    x_idx = col_index.get("_atom_site.Cartn_x", -1)
                    y_idx = col_index.get("_atom_site.Cartn_y", -1)
                    z_idx = col_index.get("_atom_site.Cartn_z", -1)
                    b_idx = col_index.get("_atom_site.B_iso_or_equiv", -1)
                    last_col_index = col_index

                model_val = _cif_field(tokens, val_cols.model, "")
                if model_val not in CIF_MISSING_VALUES:
                    models.add(model_val)
                    if first_model is None:
                        first_model = model_val
                    elif model_val != first_model:
                        continue

                grp_val = _cif_field(tokens, val_cols.group, "ATOM")
                chain_val = _cif_field(tokens, val_cols.asym, "A")
                if chain_val in CIF_MISSING_VALUES:
                    chain_val = "_"
                seq_val = tokens[val_cols.seq] if val_cols.seq >= 0 else str(polymer_atoms + hetero_atoms + 1)
                icode_val = _cif_field(tokens, val_cols.icode, "")
                if icode_val not in CIF_MISSING_VALUES:
                    seq_val = f"{seq_val}{icode_val}"
                comp_val = _cif_field(tokens, val_cols.comp, "")

                if chain_val != last_chain:
                    chains.add(chain_val)
                    last_chain = chain_val
                if grp_val == "HETATM":
                    hetero_atoms += 1
                    if comp_val not in WATER_RESNS and comp_val not in CIF_MISSING_VALUES:
                        ligands.add(comp_val)
                        res_key = (chain_val, seq_val)
                        if res_key != last_res:
                            residues.add(res_key)
                            last_res = res_key
                else:
                    polymer_atoms += 1
                    res_key = (chain_val, seq_val)
                    if res_key != last_res:
                        residues.add(res_key)
                        last_res = res_key

                try:
                    x = float(tokens[x_idx]) if x_idx >= 0 else 0.0
                    y = float(tokens[y_idx]) if y_idx >= 0 else 0.0
                    z = float(tokens[z_idx]) if z_idx >= 0 else 0.0
                    b_raw = _cif_field(tokens, b_idx, "0.0")
                    bfactor = 0.0 if b_raw in CIF_MISSING_VALUES else float(b_raw)
                    if (
                        math.isfinite(x)
                        and math.isfinite(y)
                        and math.isfinite(z)
                        and math.isfinite(bfactor)
                    ):
                        atom_name = _cif_field(tokens, name_idx, "CA")
                        stats.add(x, y, z, bfactor, atom_name == "CA")
                except ValueError:
                    pass

            if polymer_atoms + hetero_atoms == 0:
                raise ValueError(f"No valid _atom_site records parsed from CIF file: {structure_path}")
            val_data = _build_validation_result(
                structure_path, "mmCIF", polymer_atoms, hetero_atoms, len(residues), chains, ligands, len(models), False
            )
        else:
            model_count = 0
            has_conect = False
            for line in line_stream:
                rec = line[:6].strip()
                if rec == "MODEL":
                    model_count += 1
                elif rec == "CONECT":
                    has_conect = True
                elif (rec == "ATOM" or rec == "HETATM") and model_count <= 1:
                    chain_id = line[21:22].strip() or "_"
                    resi = line[22:27].strip()
                    if chain_id != last_chain:
                        chains.add(chain_id)
                        last_chain = chain_id
                    if rec == "ATOM":
                        polymer_atoms += 1
                        res_key = (chain_id, resi)
                        if res_key != last_res:
                            residues.add(res_key)
                            last_res = res_key
                    else:
                        hetero_atoms += 1
                        resn = line[17:20].strip()
                        if resn and resn not in WATER_RESNS:
                            ligands.add(resn)
                            res_key = (chain_id, resi)
                            if res_key != last_res:
                                residues.add(res_key)
                                last_res = res_key

                    try:
                        x = float(line[30:38].strip())
                        y = float(line[38:46].strip())
                        z = float(line[46:54].strip())
                        bfactor = float(line[60:66].strip() or 0.0)
                        if (
                            math.isfinite(x)
                            and math.isfinite(y)
                            and math.isfinite(z)
                            and math.isfinite(bfactor)
                        ):
                            atom_name = line[12:16].strip()
                            stats.add(x, y, z, bfactor, atom_name == "CA")
                    except ValueError:
                        pass

            if polymer_atoms + hetero_atoms == 0:
                raise ValueError(f"No ATOM or HETATM records found in PDB file: {structure_path}")
            val_data = _build_validation_result(
                structure_path, "PDB", polymer_atoms, hetero_atoms, len(residues), chains, ligands, model_count, has_conect
            )

    b_dist, geom = stats.finalize()
    coord_content = "\n".join(snippet_lines).strip()
    return val_data, b_dist, geom, coord_content, was_truncated


def _read_coordinate_snippet_with_status(structure_path: str, max_lines: int = 5000) -> tuple[str, bool]:
    """
    Reads coordinate text to embed in the dashboard and reports whether truncation occurred.
    """
    with _open_coordinate_file(structure_path) as f:
        chunk = list(itertools.islice(f, max_lines + 1))
    truncated = len(chunk) > max_lines
    return "\n".join(line.rstrip() for line in chunk[:max_lines]).strip(), truncated


def read_coordinate_snippet(structure_path: str, max_lines: int = 5000) -> str:
    """
    Reads the coordinate file text to embed in the dashboard for client-side parsing.
    """
    snippet, _ = _read_coordinate_snippet_with_status(structure_path, max_lines=max_lines)
    return snippet


def get_base64_image(image_path: str) -> str:
    """
    Encodes PNG image as Base64 Data URI.
    """
    if not image_path:
        return ""
    expanded = os.path.expanduser(image_path)
    try:
        with open(expanded, "rb") as f:
            raw_bytes = f.read()
    except (FileNotFoundError, IsADirectoryError):
        return ""
    except PermissionError:
        # Windows raises PermissionError instead of IsADirectoryError when opening a directory.
        if os.path.isdir(expanded):
            return ""
        raise
    if not raw_bytes:
        return ""
    encoded = base64.b64encode(raw_bytes).decode("utf-8")
    return f"data:image/png;base64,{encoded}"


def collect_session_datasets(
    primary_path: str,
    primary_recipe: str,
    val_data: dict = None,
    b_dist: dict = None,
    geom: dict = None,
    truncated: bool = False,
) -> dict:
    """
    Builds session dataset metadata strictly from the active user structure
    without auto-injecting synthetic repository fixtures or absolute host paths.
    """
    bname = os.path.basename(primary_path)
    safe_path = _to_safe_display_path(primary_path)
    if val_data is None:
        val_data = validate_structure(primary_path)
    if b_dist is None or geom is None:
        atoms = parse_atoms_from_file(primary_path)
        if b_dist is None:
            b_dist = _summarize_bfactors(atoms)
        if geom is None:
            geom = compute_structural_geometry(atoms)

    sanitized_val = dict(val_data)
    sanitized_val["file_path"] = safe_path

    return {
        bname: {
            "filename": bname,
            "path": safe_path,
            "recipe": primary_recipe,
            "validation": sanitized_val,
            "bfactor": b_dist,
            "geometry": geom,
            "truncated": truncated,
            "raw": "",
        }
    }


_HEAD_THEME_SCRIPT = """    (function() {
      /* Resolve theme before first paint to prevent FOUC. */
      var mode = 'system';
      try {
        var saved = localStorage.getItem('pymol-dashboard-theme');
        if (saved === 'light' || saved === 'dark' || saved === 'system') {
          mode = saved;
        }
      } catch (e) {}
      var effective = mode;
      if (mode === 'system') {
        var prefersDark = window.matchMedia && window.matchMedia('(prefers-color-scheme: dark)').matches;
        effective = prefersDark ? 'dark' : 'light';
      }
      document.documentElement.setAttribute('data-theme', effective);
      document.documentElement.setAttribute('data-theme-mode', mode);
    })();"""


_DASHBOARD_CSS = """    :root {
      --font-sans: 'DM Sans', 'Geist Sans', -apple-system, BlinkMacSystemFont, sans-serif;
      --font-mono: 'IBM Plex Mono', 'Geist Mono', ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;

      /* Semantic Data Visualization Palette */
      --viz-teal: #0D9488;
      --viz-amber: #D97706;
      --viz-indigo: #4F46E5;
      --viz-emerald: #059669;
      --viz-rose: #E11D48;
    }

    :root[data-theme="light"] {
      --bg-base: #FAFAF9;
      --bg-surface: #FFFFFF;
      --bg-subtle: #F5F5F4;
      --border-color: #E7E5E4;
      --text-primary: #1C1917;
      --text-secondary: #787774;
    }

    :root[data-theme="dark"] {
      --bg-base: #0D0E11;
      --bg-surface: #16171D;
      --bg-subtle: #1E2028;
      --border-color: #292A30;
      --text-primary: #ECE8E2;
      --text-secondary: #9A9895;
    }

    * {
      box-sizing: border-box;
      margin: 0;
      padding: 0;
    }

    body {
      font-family: var(--font-sans);
      background-color: var(--bg-base);
      color: var(--text-primary);
      line-height: 1.45;
      padding: 20px 24px;
      min-height: 100vh;
      -webkit-font-smoothing: antialiased;
    }

    .dashboard-shell {
      max-width: 1480px;
      margin: 0 auto;
      display: flex;
      flex-direction: column;
      gap: 16px;
    }

    /* Top Header Bar */
    .top-bar {
      display: flex;
      justify-content: space-between;
      align-items: center;
      flex-wrap: wrap;
      gap: 12px;
      background-color: var(--bg-surface);
      border: 1px solid var(--border-color);
      border-radius: 8px;
      padding: 14px 20px;
    }

    .title-group {
      display: flex;
      flex-direction: column;
      gap: 2px;
    }

    .title-row {
      display: flex;
      align-items: center;
      gap: 12px;
      flex-wrap: wrap;
    }

    .title-row h1 {
      font-size: 1.15rem;
      font-weight: 700;
      letter-spacing: -0.02em;
      color: var(--text-primary);
      font-family: var(--font-mono);
    }

    .critical-indicator {
      font-family: var(--font-mono);
      font-size: 0.72rem;
      font-weight: 600;
      color: var(--viz-rose);
      border: 1px solid var(--viz-rose);
      border-radius: 6px;
      padding: 2px 8px;
      background-color: transparent;
    }

    .critical-indicator.hidden {
      display: none;
    }

    .subtitle-meta {
      font-size: 0.8rem;
      color: var(--text-secondary);
      font-family: var(--font-mono);
    }

    .header-actions {
      display: flex;
      align-items: center;
      gap: 10px;
    }

    .structure-select {
      font-family: var(--font-mono);
      font-size: 0.78rem;
      color: var(--text-primary);
      background-color: var(--bg-base);
      border: 1px solid var(--border-color);
      border-radius: 6px;
      padding: 6px 10px;
      cursor: pointer;
      outline: none;
    }

    .structure-select:focus {
      border-color: var(--viz-teal);
    }

    /* Minimalist Icon-Only 3-Way Theme Selector */
    .theme-selector {
      display: inline-flex;
      align-items: center;
      gap: 2px;
      padding: 2px;
      background-color: var(--bg-base);
      border: 1px solid var(--border-color);
      border-radius: 6px;
    }

    .theme-selector-btn {
      width: 28px;
      height: 28px;
      display: inline-flex;
      align-items: center;
      justify-content: center;
      background-color: transparent;
      border: 1px solid transparent;
      border-radius: 4px;
      color: var(--text-secondary);
      cursor: pointer;
      padding: 0;
      transition: color 0.15s ease, background-color 0.15s ease, border-color 0.15s ease;
    }

    .theme-selector-btn:hover {
      color: var(--text-primary);
      background-color: var(--bg-subtle);
    }

    .theme-selector-btn:focus-visible {
      outline: 2px solid var(--viz-teal);
      outline-offset: 1px;
    }

    .theme-selector-btn[aria-pressed="true"] {
      color: #FFFFFF;
      background-color: var(--viz-teal);
      border-color: var(--viz-teal);
    }

    .theme-selector-btn svg {
      width: 15px;
      height: 15px;
      display: block;
      pointer-events: none;
      fill: none;
      stroke: currentColor;
      stroke-width: 2;
      stroke-linecap: round;
      stroke-linejoin: round;
    }

    /* Flat Bento KPI Row */
    .kpi-bento-row {
      display: grid;
      grid-template-columns: repeat(5, 1fr);
      gap: 12px;
    }

    @media (max-width: 1100px) {
      .kpi-bento-row {
        grid-template-columns: repeat(3, 1fr);
      }
    }

    @media (max-width: 640px) {
      .kpi-bento-row {
        grid-template-columns: 1fr 1fr;
      }
    }

    .kpi-cell {
      background-color: var(--bg-surface);
      border: 1px solid var(--border-color);
      border-radius: 8px;
      padding: 14px 16px;
      display: flex;
      flex-direction: column;
      gap: 4px;
    }

    .kpi-label {
      font-size: 0.74rem;
      font-weight: 600;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      color: var(--text-secondary);
    }

    .kpi-value {
      font-family: var(--font-mono);
      font-size: 1.45rem;
      font-weight: 600;
      color: var(--text-primary);
      letter-spacing: -0.02em;
    }

    .kpi-sub {
      font-family: var(--font-mono);
      font-size: 0.75rem;
      color: var(--text-secondary);
    }

    /* Main Flat Bento Grid */
    .bento-grid {
      display: grid;
      grid-template-columns: 1.55fr 1fr;
      gap: 16px;
    }

    @media (max-width: 1120px) {
      .bento-grid {
        grid-template-columns: 1fr;
      }
    }

    .bento-cell {
      background-color: var(--bg-surface);
      border: 1px solid var(--border-color);
      border-radius: 8px;
      display: flex;
      flex-direction: column;
      overflow: hidden;
    }

    .bento-span-full {
      grid-column: 1 / -1;
    }

    .cell-header {
      display: flex;
      justify-content: space-between;
      align-items: center;
      flex-wrap: wrap;
      gap: 10px;
      padding: 12px 16px;
      border-bottom: 1px solid var(--border-color);
    }

    .cell-title {
      font-size: 0.88rem;
      font-weight: 600;
      color: var(--text-primary);
      letter-spacing: -0.01em;
    }

    .cell-meta {
      font-family: var(--font-mono);
      font-size: 0.74rem;
      color: var(--text-secondary);
    }

    .cell-section {
      padding: 16px;
    }

    .cell-divider {
      border: 0;
      border-top: 1px solid var(--border-color);
      margin: 0;
    }

    /* Interactive Controls & Segmented Buttons */
    .btn-group {
      display: inline-flex;
      flex-wrap: wrap;
      gap: 6px;
    }

    .ui-btn {
      font-family: var(--font-sans);
      font-size: 0.76rem;
      font-weight: 500;
      color: var(--text-secondary);
      background-color: var(--bg-base);
      border: 1px solid var(--border-color);
      border-radius: 6px;
      padding: 5px 10px;
      cursor: pointer;
      white-space: nowrap;
      text-decoration: none;
    }

    .ui-btn:hover {
      color: var(--text-primary);
      border-color: var(--text-secondary);
    }

    .ui-btn.active {
      color: #FFFFFF;
      background-color: var(--viz-teal);
      border-color: var(--viz-teal);
    }

    .ui-btn-primary {
      color: #FFFFFF;
      background-color: var(--viz-teal);
      border-color: var(--viz-teal);
      font-weight: 600;
      text-align: center;
    }

    .ui-btn-primary:hover {
      opacity: 0.92;
      color: #FFFFFF;
    }

    /* 3D & Network Viewport Area */
    .viewport-stage {
      position: relative;
      width: 100%;
      height: 460px;
      background-color: var(--bg-surface);
    }

    .viewport-pane {
      width: 100%;
      height: 100%;
      display: none;
      position: relative;
    }

    .viewport-pane.active {
      display: block;
    }

    #mol-container {
      width: 100%;
      height: 460px;
      position: relative;
    }

    #network-canvas,
    #surface-canvas,
    #raytrace-canvas {
      width: 100%;
      height: 460px;
      display: block;
      cursor: grab;
    }

    #network-canvas:active,
    #surface-canvas:active,
    #raytrace-canvas:active {
      cursor: grabbing;
    }

    .viewport-hud {
      position: absolute;
      bottom: 12px;
      left: 12px;
      font-family: var(--font-mono);
      font-size: 0.73rem;
      color: var(--text-primary);
      background-color: var(--bg-surface);
      border: 1px solid var(--border-color);
      border-radius: 6px;
      padding: 6px 10px;
      pointer-events: none;
      z-index: 10;
    }

    .controls-bar {
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      justify-content: space-between;
      gap: 12px;
      padding: 10px 16px;
      border-top: 1px solid var(--border-color);
    }

    .control-cluster {
      display: flex;
      align-items: center;
      gap: 8px;
      flex-wrap: wrap;
    }

    .control-caption {
      font-size: 0.74rem;
      font-weight: 600;
      color: var(--text-secondary);
      text-transform: uppercase;
      letter-spacing: 0.03em;
    }

    /* Confidence Distribution (pLDDT) */
    .plddt-list {
      display: flex;
      flex-direction: column;
      gap: 12px;
    }

    .plddt-item {
      display: flex;
      flex-direction: column;
      gap: 5px;
      width: 100%;
      padding: 4px 6px;
      margin: -4px -6px;
      background-color: transparent;
      border: 1px solid transparent;
      border-radius: 6px;
      font: inherit;
      color: inherit;
      text-align: left;
      cursor: pointer;
    }

    .plddt-item:hover {
      background-color: var(--bg-subtle);
    }

    .plddt-item:focus-visible {
      outline: 2px solid var(--viz-teal);
      outline-offset: 1px;
    }

    .plddt-item[aria-pressed="true"] {
      background-color: var(--bg-subtle);
      border-color: var(--viz-teal);
    }

    .plddt-row-header {
      display: flex;
      justify-content: space-between;
      align-items: baseline;
      font-size: 0.78rem;
    }

    .plddt-tier-name {
      font-weight: 600;
      display: inline-flex;
      align-items: center;
      gap: 8px;
    }

    .tier-dot {
      width: 8px;
      height: 8px;
      border-radius: 2px;
      display: inline-block;
    }

    .plddt-tier-stats {
      font-family: var(--font-mono);
      font-size: 0.75rem;
      color: var(--text-secondary);
    }

    .plddt-track {
      height: 7px;
      width: 100%;
      background-color: var(--bg-base);
      border-radius: 4px;
      overflow: hidden;
    }

    .plddt-fill {
      height: 100%;
      border-radius: 4px;
      transition: width 0.25s ease;
    }

    /* Monospaced Tables with Thin Horizontal Dividers */
    .mono-table {
      width: 100%;
      border-collapse: collapse;
      font-family: var(--font-mono);
      font-size: 0.78rem;
    }

    .mono-table th,
    .mono-table td {
      padding: 8px 10px;
      text-align: left;
      border-bottom: 1px solid var(--border-color);
    }

    .mono-table th {
      font-weight: 600;
      color: var(--text-secondary);
      font-size: 0.72rem;
      text-transform: uppercase;
      letter-spacing: 0.04em;
    }

    .mono-table tr:last-child td {
      border-bottom: none;
    }

    .mono-table tbody tr.interactive-row {
      cursor: pointer;
    }

    .mono-table tbody tr.interactive-row:hover {
      background-color: var(--bg-subtle);
    }

    .mono-table tbody tr.selected-row {
      background-color: var(--bg-subtle);
    }

    .text-right {
      text-align: right !important;
    }

    /* Secondary Visualizations: Sequence Profile & Contact Matrix */
    .viz-split-grid {
      display: grid;
      grid-template-columns: 1.35fr 1fr;
      gap: 16px;
    }

    @media (max-width: 1024px) {
      .viz-split-grid {
        grid-template-columns: 1fr;
      }
    }

    .chart-stage {
      width: 100%;
      height: 270px;
      position: relative;
      padding: 12px 16px;
    }

    .chart-stage canvas {
      width: 100%;
      height: 100%;
      display: block;
    }

    .legend-strip {
      display: flex;
      flex-wrap: wrap;
      gap: 14px;
      align-items: center;
      padding: 10px 16px;
      border-top: 1px solid var(--border-color);
      font-family: var(--font-mono);
      font-size: 0.72rem;
      color: var(--text-secondary);
    }

    .legend-item {
      display: inline-flex;
      align-items: center;
      gap: 6px;
    }

    .swatch {
      width: 10px;
      height: 10px;
      border-radius: 2px;
      display: inline-block;
    }

    .export-row {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(135px, 1fr));
      gap: 8px;
    }

    .table-scroll {
      max-height: 310px;
      overflow-y: auto;
    }

    .filter-input {
      font-family: var(--font-mono);
      font-size: 0.76rem;
      color: var(--text-primary);
      background-color: var(--bg-base);
      border: 1px solid var(--border-color);
      border-radius: 6px;
      padding: 5px 10px;
      outline: none;
      width: 210px;
    }

    .filter-input:focus {
      border-color: var(--viz-teal);
    }"""


_DASHBOARD_JS = r"""  const PALETTE = {
    teal: '#0D9488',
    amber: '#D97706',
    indigo: '#4F46E5',
    emerald: '#059669',
    rose: '#E11D48'
  };

  const CHAIN_COLORS = [
    PALETTE.teal,
    PALETTE.indigo,
    PALETTE.amber,
    PALETTE.emerald,
    PALETTE.rose
  ];

  const VDW_RADII = { C: 1.85, O: 1.55, N: 1.65 };
  const CONFIDENCE_TIER_FILTERS = {
    vh: (b) => b >= 90,
    conf: (b) => b >= 70 && b < 90,
    low: (b) => b >= 50 && b < 70,
    vl: (b) => b < 50
  };

  const CIF_STOP_PREFIXES = __CIF_STOP_PREFIXES__;
  const SESSION_DATASETS = JSON.parse(document.getElementById('session-datasets').textContent);
  let activeDatasetKey = __ACTIVE_DATASET_KEY__;
  if (SESSION_DATASETS[activeDatasetKey] && !SESSION_DATASETS[activeDatasetKey].raw) {
    SESSION_DATASETS[activeDatasetKey].raw = JSON.parse(document.getElementById('structure-coords').textContent).trim();
  }
  let currentStyle = 'cartoon';
  let currentScheme = 'plddt';
  let activeViewTab = 'network';
  let selectedResidueKey = null;
  let confidenceFilterTier = null;
  let networkEngine = null;
  let surfaceEngine = null;
  let raytraceEngine = null;
  let turntableActive = false;
  let turntableRaf = null;
  let resizeRaf = null;

  function getThemeColors() {
    const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
    return {
      isDark,
      bgBase: isDark ? '#0D0E11' : '#FAFAF9',
      bgSurface: isDark ? '#16171D' : '#FFFFFF',
      border: isDark ? '#292A30' : '#E7E5E4',
      textPrimary: isDark ? '#ECE8E2' : '#1C1917',
      textSecondary: isDark ? '#9A9895' : '#787774'
    };
  }

  const RGB_CACHE = new Map();
  function hexToRgb(hex) {
    let rgb = RGB_CACHE.get(hex);
    if (!rgb) {
      const clean = hex.charAt(0) === '#' ? hex.slice(1) : hex;
      rgb = [
        parseInt(clean.substring(0, 2), 16),
        parseInt(clean.substring(2, 4), 16),
        parseInt(clean.substring(4, 6), 16)
      ];
      RGB_CACHE.set(hex, rgb);
    }
    return rgb;
  }

  function hexToRgba(hex, alpha) {
    const [r, g, b] = hexToRgb(hex);
    return `rgba(${r}, ${g}, ${b}, ${alpha})`;
  }

  function getConfidenceColor(b) {
    if (b >= 90) return PALETTE.emerald;
    if (b >= 70) return PALETTE.teal;
    if (b >= 50) return PALETTE.amber;
    return PALETTE.rose;
  }

  function getVdwRadius(atom) {
    const elem = (atom.elem || atom.name.charAt(0)).toUpperCase();
    return VDW_RADII[elem] ?? 1.95;
  }

  function parsePdbAtomsClient(lines) {
    const atoms = [];
    const helices = [];
    const sheets = [];
    let inFirstModel = true;
    let seenModel = false;

    for (const line of lines) {
      const rec = line.substring(0, 6).trim();
      if (rec === 'MODEL') {
        if (seenModel) inFirstModel = false;
        seenModel = true;
      } else if (rec === 'HELIX') {
        const cId = line.substring(19, 20).trim() || '_';
        const sR = parseInt(line.substring(21, 25).trim(), 10);
        const eR = parseInt(line.substring(33, 37).trim(), 10);
        if (!isNaN(sR) && !isNaN(eR)) helices.push([cId, sR, eR]);
      } else if (rec === 'SHEET') {
        const cId = line.substring(21, 22).trim() || '_';
        const sR = parseInt(line.substring(22, 26).trim(), 10);
        const eR = parseInt(line.substring(33, 37).trim(), 10);
        if (!isNaN(sR) && !isNaN(eR)) sheets.push([cId, sR, eR]);
      } else if ((rec === 'ATOM' || rec === 'HETATM') && inFirstModel) {
        const x = parseFloat(line.substring(30, 38).trim());
        const y = parseFloat(line.substring(38, 46).trim());
        const z = parseFloat(line.substring(46, 54).trim());
        const bRaw = line.substring(60, 66).trim();
        const b = bRaw ? parseFloat(bRaw) : 0;
        if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z) || !Number.isFinite(b)) continue;
        const parsedSerial = parseInt(line.substring(6, 11).trim(), 10);
        const serial = Number.isNaN(parsedSerial) ? (atoms.length + 1) : parsedSerial;
        const name = line.substring(12, 16).trim();
        const resn = line.substring(17, 20).trim();
        const chain = line.substring(21, 22).trim() || '_';
        const parsedResi = parseInt(line.substring(22, 26).trim(), 10);
        const resi = Number.isNaN(parsedResi) ? 0 : parsedResi;
        const icode = line.substring(26, 27).trim();
        const resLabel = `${resi}${icode}`;
        const elem = line.length >= 78 ? line.substring(76, 78).trim() : name.charAt(0);
        atoms.push({ serial, group: rec, name, resn, chain, resi, resLabel, x, y, z, b, elem });
      }
    }
    return { atoms, helices, sheets };
  }

  function parseCifAtomsClient(lines) {
    const atoms = [];
    let headers = [];
    let col = null;
    let firstModel = null;

    for (const rawLine of lines) {
      const s = rawLine.trim();
      if (!s) continue;
      if (s === 'loop_') {
        headers = [];
        col = null;
        continue;
      }
      if (s.startsWith('_atom_site.')) {
        if (col !== null) {
          headers = [];
          col = null;
        }
        headers.push(s);
        continue;
      }
      if (!headers.length) continue;
      if (s.startsWith('_') || CIF_STOP_PREFIXES.some(p => s.startsWith(p))) {
        headers = [];
        col = null;
        continue;
      }

      const tokens = s.split(/\s+/);
      if (tokens.length < headers.length) continue;

      if (col === null) {
        const idxMap = new Map(headers.map((h, idx) => [h, idx]));
        const pick = (a, b) => (idxMap.has(a) ? idxMap.get(a) : (b && idxMap.has(b) ? idxMap.get(b) : -1));
        col = {
          model: pick('_atom_site.pdbx_PDB_model_num'),
          group: pick('_atom_site.group_PDB'),
          id: pick('_atom_site.id'),
          name: pick('_atom_site.auth_atom_id', '_atom_site.label_atom_id'),
          resn: pick('_atom_site.auth_comp_id', '_atom_site.label_comp_id'),
          chain: pick('_atom_site.auth_asym_id', '_atom_site.label_asym_id'),
          seq: pick('_atom_site.auth_seq_id', '_atom_site.label_seq_id'),
          icode: pick('_atom_site.pdbx_PDB_ins_code'),
          x: pick('_atom_site.Cartn_x'),
          y: pick('_atom_site.Cartn_y'),
          z: pick('_atom_site.Cartn_z'),
          b: pick('_atom_site.B_iso_or_equiv'),
          elem: pick('_atom_site.type_symbol')
        };
      }

      const modelVal = col.model >= 0 ? tokens[col.model] : '';
      if (modelVal && modelVal !== '.' && modelVal !== '?') {
        if (firstModel === null) firstModel = modelVal;
        else if (modelVal !== firstModel) continue;
      }

      const x = col.x >= 0 ? parseFloat(tokens[col.x]) : 0;
      const y = col.y >= 0 ? parseFloat(tokens[col.y]) : 0;
      const z = col.z >= 0 ? parseFloat(tokens[col.z]) : 0;
      const bRaw = col.b >= 0 ? tokens[col.b] : '';
      const b = (!bRaw || bRaw === '?' || bRaw === '.') ? 0 : parseFloat(bRaw);
      if (!Number.isFinite(x) || !Number.isFinite(y) || !Number.isFinite(z) || !Number.isFinite(b)) continue;

      const group = col.group >= 0 ? tokens[col.group] : 'ATOM';
      const parsedSerial = col.id >= 0 ? parseInt(tokens[col.id], 10) : NaN;
      const serial = Number.isNaN(parsedSerial) ? (atoms.length + 1) : parsedSerial;
      const name = col.name >= 0 ? tokens[col.name] : 'CA';
      const resn = col.resn >= 0 ? tokens[col.resn] : 'ALA';
      const rawChain = col.chain >= 0 ? tokens[col.chain] : 'A';
      const chain = (!rawChain || rawChain === '.' || rawChain === '?') ? '_' : rawChain;
      const seqRaw = col.seq >= 0 ? tokens[col.seq] : '';
      const parsedResi = parseInt(seqRaw, 10);
      const resi = Number.isNaN(parsedResi) ? (atoms.length + 1) : parsedResi;
      const rawIcode = col.icode >= 0 ? tokens[col.icode] : '';
      const icode = (rawIcode && rawIcode !== '.' && rawIcode !== '?') ? rawIcode : '';
      const resLabel = `${Number.isNaN(parsedResi) ? (seqRaw && seqRaw !== '.' && seqRaw !== '?' ? seqRaw : resi) : resi}${icode}`;
      const elem = col.elem >= 0 ? tokens[col.elem] : name.charAt(0);
      atoms.push({ serial, group, name, resn, chain, resi, resLabel, x, y, z, b, elem });
    }
    return atoms;
  }

  function assignSecondaryStructureClient(atoms, helices, sheets) {
    if (!helices.length && !sheets.length) {
      for (const a of atoms) {
        a.ss = a.group === 'HETATM' ? 'HETATM' : 'LOOP';
      }
      return;
    }

    const indexByChain = (spans) => {
      const map = new Map();
      for (const [cId, sR, eR] of spans) {
        if (!map.has(cId)) map.set(cId, []);
        map.get(cId).push([sR, eR]);
      }
      return map;
    };
    const helixMap = indexByChain(helices);
    const sheetMap = indexByChain(sheets);
    const inMap = (map, chain, resi) => {
      const spans = map.get(chain);
      if (!spans) return false;
      for (const [sR, eR] of spans) {
        if (resi >= sR && resi <= eR) return true;
      }
      return false;
    };

    for (const a of atoms) {
      if (a.group === 'HETATM') a.ss = 'HETATM';
      else if (inMap(helixMap, a.chain, a.resi)) a.ss = 'HELIX';
      else if (inMap(sheetMap, a.chain, a.resi)) a.ss = 'SHEET';
      else a.ss = 'LOOP';
    }
  }

  function parseCoordinateTextClient(rawText, format) {
    const lines = (rawText || '').split('\n');
    const isCif = (format || '').toLowerCase() === 'mmcif';
    if (isCif) {
      const atoms = parseCifAtomsClient(lines);
      assignSecondaryStructureClient(atoms, [], []);
      return atoms;
    }
    const { atoms, helices, sheets } = parsePdbAtomsClient(lines);
    assignSecondaryStructureClient(atoms, helices, sheets);
    return atoms;
  }

  function getAtomSemanticColor(atom, index, total) {
    if (currentScheme === 'plddt') return getConfidenceColor(atom.b || 0);
    if (currentScheme === 'ss') {
      if (atom.group === 'HETATM' || atom.ss === 'HETATM') return PALETTE.rose;
      if (atom.ss === 'HELIX') return PALETTE.teal;
      if (atom.ss === 'SHEET') return PALETTE.amber;
      return PALETTE.indigo;
    }
    if (currentScheme === 'chain') {
      const code = (atom.chain || 'A').charCodeAt(0);
      return CHAIN_COLORS[code % CHAIN_COLORS.length];
    }
    const ratio = total > 1 ? index / (total - 1) : 0;
    if (ratio < 0.25) return PALETTE.indigo;
    if (ratio < 0.5) return PALETTE.teal;
    if (ratio < 0.75) return PALETTE.emerald;
    return PALETTE.amber;
  }

  function buildSpatialGrid(points, cellSize) {
    const grid = new Map();
    const inv = 1 / cellSize;
    for (let i = 0; i < points.length; i++) {
      const p = points[i];
      const key = `${Math.floor(p.x * inv)},${Math.floor(p.y * inv)},${Math.floor(p.z * inv)}`;
      let bucket = grid.get(key);
      if (!bucket) {
        bucket = [];
        grid.set(key, bucket);
      }
      bucket.push(i);
    }
    return grid;
  }

  function forEachSpatialPair(points, cutoff, minIndexDelta, callback) {
    const cutoffSq = cutoff * cutoff;
    const inv = 1 / cutoff;
    const grid = new Map();
    for (let i = minIndexDelta; i < points.length; i++) {
      const prevIdx = i - minIndexDelta;
      const pp = points[prevIdx];
      const pKey = `${Math.floor(pp.x * inv)},${Math.floor(pp.y * inv)},${Math.floor(pp.z * inv)}`;
      let pBucket = grid.get(pKey);
      if (!pBucket) {
        pBucket = [];
        grid.set(pKey, pBucket);
      }
      pBucket.push(prevIdx);

      const pi = points[i];
      const gx = Math.floor(pi.x * inv);
      const gy = Math.floor(pi.y * inv);
      const gz = Math.floor(pi.z * inv);
      for (let ox = -1; ox <= 1; ox++) {
        for (let oy = -1; oy <= 1; oy++) {
          for (let oz = -1; oz <= 1; oz++) {
            const bucket = grid.get(`${gx + ox},${gy + oy},${gz + oz}`);
            if (!bucket) continue;
            for (const j of bucket) {
              const pj = points[j];
              const dx = pi.x - pj.x;
              const dy = pi.y - pj.y;
              const dz = pi.z - pj.z;
              const d2 = dx * dx + dy * dy + dz * dz;
              if (d2 < cutoffSq) callback(j, i, d2);
            }
          }
        }
      }
    }
  }

  function buildResidueSummaries(atoms) {
    const map = new Map();
    for (const a of atoms) {
      const label = a.resLabel ?? String(a.resi);
      const key = `${a.chain}:${label}`;
      let entry = map.get(key);
      if (!entry) {
        entry = {
          key,
          chain: a.chain,
          resi: a.resi,
          resLabel: label,
          resn: a.resn,
          ss: a.ss,
          group: a.group,
          atoms: [],
          ca: a,
          sumB: 0
        };
        map.set(key, entry);
      }
      entry.atoms.push(a);
      entry.sumB += a.b || 0;
      if (a.name === 'CA') entry.ca = a;
    }

    const residues = Array.from(map.values());
    for (const r of residues) {
      r.meanB = Number((r.sumB / r.atoms.length).toFixed(2));
      r.x = r.ca.x;
      r.y = r.ca.y;
      r.z = r.ca.z;
      r.contacts = 0;
    }

    forEachSpatialPair(residues, 8.0, 2, (j, i) => {
      residues[j].contacts++;
      residues[i].contacts++;
    });
    return residues;
  }

  function catmullRomPoint(p0, p1, p2, p3, t) {
    const t2 = t * t;
    const t3 = t2 * t;
    const f0 = -0.5 * t3 + t2 - 0.5 * t;
    const f1 = 1.5 * t3 - 2.5 * t2 + 1.0;
    const f2 = -1.5 * t3 + 2.0 * t2 + 0.5 * t;
    const f3 = 0.5 * t3 - 0.5 * t2;
    return {
      x: p0.x * f0 + p1.x * f1 + p2.x * f2 + p3.x * f3,
      y: p0.y * f0 + p1.y * f1 + p2.y * f2 + p3.y * f3,
      z: p0.z * f0 + p1.z * f1 + p2.z * f2 + p3.z * f3
    };
  }

  function getSharedTopology(ds) {
    if (ds.topology) return ds.topology;
    const atoms = ds.atoms;
    const residues = ds.residues;
    const bonds = [];
    const splineSegments = [];
    const n = atoms.length;

    const minBondSq = 0.65 * 0.65;
    const stdBondSq = 2.08 * 2.08;
    const sameResBondSq = 2.45 * 2.45;
    for (let i = 0; i < n; i++) {
      const a1 = atoms[i];
      const limit = Math.min(i + 28, n);
      for (let j = i + 1; j < limit; j++) {
        const a2 = atoms[j];
        const dx = a1.x - a2.x, dy = a1.y - a2.y, dz = a1.z - a2.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 <= minBondSq) continue;
        const sameRes = a1.chain === a2.chain && (a1.resLabel ?? String(a1.resi)) === (a2.resLabel ?? String(a2.resi));
        if (d2 < stdBondSq || (sameRes && d2 < sameResBondSq)) {
          bonds.push([i, j]);
        }
      }
    }

    const chainGroups = new Map();
    residues.forEach((r, rIdx) => {
      if (r.group === 'HETATM') return;
      let list = chainGroups.get(r.chain);
      if (!list) {
        list = [];
        chainGroups.set(r.chain, list);
      }
      list.push({ r, rIdx });
    });

    for (const list of chainGroups.values()) {
      for (let i = 0; i < list.length - 1; i++) {
        const cur = list[i].r;
        const nxt = list[i + 1].r;
        const dx = cur.x - nxt.x, dy = cur.y - nxt.y, dz = cur.z - nxt.z;
        if (dx * dx + dy * dy + dz * dz < 36.0) {
          const prev = list[Math.max(0, i - 1)].r;
          const after = list[Math.min(list.length - 1, i + 2)].r;
          const steps = 4;
          for (let s = 0; s < steps; s++) {
            splineSegments.push({
              p0: catmullRomPoint(prev, cur, nxt, after, s / steps),
              p1: catmullRomPoint(prev, cur, nxt, after, (s + 1) / steps),
              atom: cur.ca,
              resIndex: list[i].rIdx
            });
          }
        }
      }
    }

    ds.topology = { bonds, splineSegments };
    return ds.topology;
  }

  function buildSurfaceFacets(atoms, residues) {
    const hullNodes = residues.length >= 10
      ? residues.map((r, idx) => ({ x: r.x, y: r.y, z: r.z, atom: r.ca, idx }))
      : atoms.map((a, idx) => ({ x: a.x, y: a.y, z: a.z, atom: a, idx }));

    const maxEdge = residues.length < 10 ? 4.2 : 7.8;
    const maxEdgeSq = maxEdge * maxEdge;
    const inv = 1 / maxEdge;
    const grid = buildSpatialGrid(hullNodes, maxEdge);
    const facets = [];

    for (let i = 0; i < hullNodes.length && facets.length < 120; i++) {
      const ni = hullNodes[i];
      const gx = Math.floor(ni.x * inv);
      const gy = Math.floor(ni.y * inv);
      const gz = Math.floor(ni.z * inv);
      const neighbors = [];

      for (let ox = -1; ox <= 1; ox++) {
        for (let oy = -1; oy <= 1; oy++) {
          for (let oz = -1; oz <= 1; oz++) {
            const bucket = grid.get(`${gx + ox},${gy + oy},${gz + oz}`);
            if (!bucket) continue;
            for (const j of bucket) {
              if (j <= i) continue;
              const nj = hullNodes[j];
              const dx = ni.x - nj.x, dy = ni.y - nj.y, dz = ni.z - nj.z;
              if (dx * dx + dy * dy + dz * dz <= maxEdgeSq) neighbors.push(j);
            }
          }
        }
      }
      neighbors.sort((a, b) => a - b);

      for (let a = 0; a < neighbors.length && facets.length < 120; a++) {
        const nj = hullNodes[neighbors[a]];
        for (let b = a + 1; b < neighbors.length && facets.length < 120; b++) {
          const nk = hullNodes[neighbors[b]];
          const dx = nj.x - nk.x, dy = nj.y - nk.y, dz = nj.z - nk.z;
          if (dx * dx + dy * dy + dz * dz <= maxEdgeSq) {
            facets.push([ni, nj, nk]);
          }
        }
      }
    }
    return facets;
  }

  /* Shared 3D Spatial Floor Stage, Cast Shadow & Orientation Triad Helpers */
  function draw3DSpatialStage(ctx, w, h, cosX, sinX, cosY, sinY, s, span, panX, panY, cx, cz, projectedItems, theme) {
    const floorY = -span * 0.48;
    const projectStagePt = (x, y, z) => {
      const x1 = x * cosY + z * sinY;
      const z1 = -x * sinY + z * cosY;
      const y2 = y * cosX - z1 * sinX;
      const z2 = y * sinX + z1 * cosX;
      const persp = Math.max(0.45, 1 + (z2 / (span * 2.4)));
      return {
        px: w / 2 + panX + x1 * s * persp,
        py: h / 2 + panY - y2 * s * persp,
        persp
      };
    };

    const radii = [span * 0.28, span * 0.54];
    for (let rIdx = 0; rIdx < radii.length; rIdx++) {
      const rad = radii[rIdx];
      const steps = 40;
      ctx.beginPath();
      for (let i = 0; i <= steps; i++) {
        const ang = (i / steps) * Math.PI * 2;
        const pt = projectStagePt(Math.cos(ang) * rad, floorY, Math.sin(ang) * rad);
        if (i === 0) ctx.moveTo(pt.px, pt.py);
        else ctx.lineTo(pt.px, pt.py);
      }
      ctx.strokeStyle = theme.border;
      ctx.lineWidth = rIdx === 1 ? 1.2 : 0.9;
      if (rIdx === 0) ctx.setLineDash([3, 4]);
      ctx.stroke();
      ctx.setLineDash([]);
    }

    const outerR = span * 0.58;
    for (let a = 0; a < 4; a++) {
      const ang = (a * Math.PI) / 4;
      const pA = projectStagePt(-Math.cos(ang) * outerR, floorY, -Math.sin(ang) * outerR);
      const pB = projectStagePt(Math.cos(ang) * outerR, floorY, Math.sin(ang) * outerR);
      ctx.beginPath();
      ctx.moveTo(pA.px, pA.py);
      ctx.lineTo(pB.px, pB.py);
      ctx.strokeStyle = theme.border;
      ctx.lineWidth = 0.8;
      ctx.stroke();
    }

    if (projectedItems && projectedItems.length) {
      const shadowAlpha = theme.isDark ? 0.24 : 0.09;
      const step = projectedItems.length > 45 ? 2 : 1;
      ctx.fillStyle = `rgba(0, 0, 0, ${shadowAlpha})`;
      for (let i = 0; i < projectedItems.length; i += step) {
        const a = projectedItems[i].atom;
        const sp = projectStagePt(a.x - cx, floorY, a.z - cz);
        const sr = Math.max(4, 7.5 * (s / 10) * sp.persp);
        ctx.beginPath();
        ctx.ellipse(sp.px, sp.py, sr * 1.35, sr * 0.55, 0, 0, Math.PI * 2);
        ctx.fill();
      }
    }
  }

  function draw3DOrientationGizmo(ctx, w, h, rotX, rotY, scale, theme, modeTitle) {
    const cosX = Math.cos(rotX), sinX = Math.sin(rotX);
    const cosY = Math.cos(rotY), sinY = Math.sin(rotY);
    const ox = w - 48;
    const oy = h - 42;
    const len = 23;
    const axes = [
      { label: 'X', x: 1, y: 0, z: 0, color: PALETTE.rose },
      { label: 'Y', x: 0, y: 1, z: 0, color: PALETTE.emerald },
      { label: 'Z', x: 0, y: 0, z: 1, color: PALETTE.indigo }
    ];

    ctx.font = '600 10px "IBM Plex Mono", monospace';
    for (const ax of axes) {
      const x1 = ax.x * cosY + ax.z * sinY;
      const z1 = -ax.x * sinY + ax.z * cosY;
      const y2 = ax.y * cosX - z1 * sinX;
      const ex = ox + x1 * len;
      const ey = oy - y2 * len;

      ctx.beginPath();
      ctx.moveTo(ox, oy);
      ctx.lineTo(ex, ey);
      ctx.strokeStyle = ax.color;
      ctx.lineWidth = 2;
      ctx.stroke();

      ctx.beginPath();
      ctx.arc(ex, ey, 2.8, 0, Math.PI * 2);
      ctx.fillStyle = ax.color;
      ctx.fill();

      ctx.fillStyle = ax.color;
      ctx.fillText(ax.label, ex + (x1 >= 0 ? 4 : -10), ey + (y2 >= 0 ? -4 : 10));
    }

    const degX = Math.round((rotX * 180) / Math.PI);
    const degY = Math.round((rotY * 180) / Math.PI);
    ctx.fillStyle = theme.textSecondary;
    ctx.font = '400 10px "IBM Plex Mono", monospace';
    ctx.textAlign = 'right';
    ctx.fillText(
      `${modeTitle} · Zoom: ${scale.toFixed(2)}x · Orbit: (${degX}°, ${degY}°) · Style: ${currentStyle.toUpperCase()}`,
      w - 14,
      22
    );
    ctx.textAlign = 'left';
  }

  function drawShaded3DSphere(ctx, px, py, r, hexColor, theme, isRaytraced) {
    const safeR = Math.max(2.2, r);
    const lx = px - safeR * 0.32;
    const ly = py - safeR * 0.32;
    const grad = ctx.createRadialGradient(lx, ly, safeR * 0.06, px, py, safeR);
    if (isRaytraced) {
      grad.addColorStop(0, '#FFFFFF');
      grad.addColorStop(0.22, hexColor);
      grad.addColorStop(0.76, hexColor);
      grad.addColorStop(1, theme.isDark ? '#090A0D' : '#292524');
    } else {
      grad.addColorStop(0, '#FFFFFF');
      grad.addColorStop(0.28, hexColor);
      grad.addColorStop(0.88, hexColor);
      grad.addColorStop(1, hexToRgba(hexColor, 0.72));
    }

    ctx.beginPath();
    ctx.arc(px, py, safeR, 0, Math.PI * 2);
    ctx.fillStyle = grad;
    ctx.fill();

    ctx.strokeStyle = isRaytraced
      ? (theme.isDark ? 'rgba(9, 10, 13, 0.88)' : 'rgba(28, 25, 23, 0.65)')
      : theme.bgSurface;
    ctx.lineWidth = isRaytraced ? 1.4 : 1.1;
    ctx.stroke();

    if (isRaytraced && safeR > 4.5) {
      ctx.beginPath();
      ctx.arc(px - safeR * 0.3, py - safeR * 0.3, Math.max(1.1, safeR * 0.2), 0, Math.PI * 2);
      ctx.fillStyle = 'rgba(255, 255, 255, 0.65)';
      ctx.fill();
    }
  }

  class Base3DViewportEngine {
    constructor(canvas, hudElement, opts) {
      this.canvas = canvas;
      this.ctx = canvas.getContext('2d');
      this.hud = hudElement;
      this.defaultRotX = opts.rotX;
      this.defaultRotY = opts.rotY;
      this.baseScaleFactor = opts.baseScaleFactor;
      this.hoverRadius = opts.hoverRadius;
      this.wheelZoomIn = opts.wheelZoomIn || 1.12;
      this.wheelZoomOut = opts.wheelZoomOut || 0.89;
      this.hoverPrefix = opts.hoverPrefix;
      this.defaultHudText = opts.defaultHudText;
      this.atoms = [];
      this.residues = [];
      this.cx = 0;
      this.cy = 0;
      this.cz = 0;
      this.span = 20;
      this.rotX = opts.rotX;
      this.rotY = opts.rotY;
      this.scale = 1.0;
      this.panX = 0;
      this.panY = 0;
      this.isDragging = false;
      this.dragMoved = false;
      this.lastX = 0;
      this.lastY = 0;
      this.hoveredItem = null;
      this.projectedItems = [];
      this.needsRender = false;
      this.bindEvents();
    }

    setData(ds) {
      this.dataset = ds;
      this.atoms = ds.atoms || [];
      this.residues = ds.residues || [];
      this.hoveredItem = null;
      this.projectedItems = [];
      this.computeBounds();
      this.onDataLoaded(ds);
      this.resize();
      this.render();
    }

    onDataLoaded(_ds) {}

    computeBounds() {
      if (!this.atoms.length) return;
      let minX = Infinity, maxX = -Infinity;
      let minY = Infinity, maxY = -Infinity;
      let minZ = Infinity, maxZ = -Infinity;
      for (const a of this.atoms) {
        if (a.x < minX) minX = a.x;
        if (a.x > maxX) maxX = a.x;
        if (a.y < minY) minY = a.y;
        if (a.y > maxY) maxY = a.y;
        if (a.z < minZ) minZ = a.z;
        if (a.z > maxZ) maxZ = a.z;
      }
      this.cx = (minX + maxX) / 2;
      this.cy = (minY + maxY) / 2;
      this.cz = (minZ + maxZ) / 2;
      this.span = Math.max(maxX - minX, maxY - minY, maxZ - minZ, 8);
    }

    resize() {
      const parent = this.canvas.parentElement;
      const rect = parent ? parent.getBoundingClientRect() : { width: 760, height: 460 };
      const dpr = window.devicePixelRatio || 1;
      this.width = rect.width > 20 ? rect.width : 760;
      this.height = rect.height > 20 ? rect.height : 460;
      this.canvas.width = this.width * dpr;
      this.canvas.height = this.height * dpr;
      this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      this.baseScale = (Math.min(this.width, this.height) * this.baseScaleFactor) / (this.span || 20);
    }

    zoomBy(factor) {
      this.scale = Math.max(0.35, Math.min(4.5, this.scale * factor));
      this.render();
    }

    projectPoint(pt, cosX, sinX, cosY, sinY, s) {
      const x = pt.x - this.cx;
      const y = pt.y - this.cy;
      const z = pt.z - this.cz;

      const x1 = x * cosY + z * sinY;
      const z1 = -x * sinY + z * cosY;
      const y2 = y * cosX - z1 * sinX;
      const z2 = y * sinX + z1 * cosX;

      const perspective = Math.max(0.45, 1 + (z2 / (this.span * 2.4)));
      return {
        px: this.width / 2 + this.panX + x1 * s * perspective,
        py: this.height / 2 + this.panY - y2 * s * perspective,
        pz: z2,
        vx: x1,
        vy: y2,
        vz: z2,
        perspective
      };
    }

    bindEvents() {
      this.canvas.addEventListener('mousedown', (e) => {
        this.isDragging = true;
        this.dragMoved = false;
        this.lastX = e.clientX;
        this.lastY = e.clientY;
      });

      this.canvas.addEventListener('mousemove', (e) => {
        if (this.isDragging) return;
        const rect = this.canvas.getBoundingClientRect();
        if (rect.width <= 0) return;
        this.updateHover(e.clientX - rect.left, e.clientY - rect.top);
      });

      window.addEventListener('mousemove', (e) => {
        if (!this.isDragging) return;
        const dx = e.clientX - this.lastX;
        const dy = e.clientY - this.lastY;
        if (Math.abs(dx) > 2 || Math.abs(dy) > 2) this.dragMoved = true;
        this.lastX = e.clientX;
        this.lastY = e.clientY;

        if (e.shiftKey || e.buttons === 2) {
          this.panX += dx;
          this.panY += dy;
        } else {
          this.rotY += dx * 0.011;
          this.rotX += dy * 0.011;
        }
        this.render();
      });

      window.addEventListener('mouseup', () => {
        if (!this.isDragging) return;
        const wasClick = !this.dragMoved;
        this.isDragging = false;
        if (wasClick && this.hoveredItem) {
          selectResidue(this.hoveredItem.resKey);
        }
      });

      this.canvas.addEventListener('wheel', (e) => {
        e.preventDefault();
        this.zoomBy(e.deltaY < 0 ? this.wheelZoomIn : this.wheelZoomOut);
      }, { passive: false });

      this.canvas.addEventListener('dblclick', () => this.resetCamera());
    }

    updateHover(mx, my) {
      let closest = null;
      let minDistSq = this.hoverRadius * this.hoverRadius;
      for (let i = this.projectedItems.length - 1; i >= 0; i--) {
        const p = this.projectedItems[i];
        const dx = mx - p.px;
        const dy = my - p.py;
        const d2 = dx * dx + dy * dy;
        if (d2 < minDistSq) {
          minDistSq = d2;
          closest = p;
        }
      }
      if (this.hoveredItem !== closest) {
        this.hoveredItem = closest;
        if (this.hud) {
          this.hud.textContent = closest
            ? `${this.hoverPrefix} · ${closest.atom.resn} ${closest.atom.chain}${closest.atom.resLabel ?? closest.atom.resi} (${closest.atom.name}) · B: ${closest.atom.b} Å² · Class: ${closest.atom.ss}`
            : this.defaultHudText;
        }
        this.render();
      }
    }

    resetCamera(shouldRender = true) {
      this.rotX = this.defaultRotX;
      this.rotY = this.defaultRotY;
      this.scale = 1.0;
      this.panX = 0;
      this.panY = 0;
      this.hoveredItem = null;
      if (this.hud) this.hud.textContent = this.defaultHudText;
      if (shouldRender) {
        this.resize();
        this.render();
      } else {
        this.needsRender = true;
      }
    }
  }

  /* Interactive 3D Relationship Node Map Engine (#viewNetwork) */
  class RelationshipNodeMapEngine extends Base3DViewportEngine {
    constructor(canvas, hudElement) {
      super(canvas, hudElement, {
        rotX: 0.32,
        rotY: -0.52,
        baseScaleFactor: 0.70,
        hoverRadius: 18,
        hoverPrefix: 'Node Map',
        defaultHudText: 'Drag: Rotate 3D · Scroll: Zoom · Double-Click or Reset View: Original Size & Position'
      });
      this.residueNodes = [];
      this.spatialBridges = [];
      this.backboneEdges = [];
      this.covalentEdges = [];
    }

    onDataLoaded(_ds) {
      this.residueNodes = this.residues.map(r => r.ca);
      this.spatialBridges = [];
      this.backboneEdges = [];
      this.covalentEdges = [];

      // Precompute rigid-body-invariant 3D edges once per dataset instead of per frame.
      forEachSpatialPair(this.residueNodes, 8.5, 2, (j, i, d2) => {
        this.spatialBridges.push([j, i, Math.sqrt(d2)]);
      });

      for (let i = 0; i < this.residueNodes.length - 1; i++) {
        const a1 = this.residueNodes[i];
        const a2 = this.residueNodes[i + 1];
        if (a1.chain !== a2.chain) continue;
        const dx = a1.x - a2.x, dy = a1.y - a2.y, dz = a1.z - a2.z;
        if (dx * dx + dy * dy + dz * dz < 30.25) {
          this.backboneEdges.push([i, i + 1]);
        }
      }

      const minCovSq = 0.65 * 0.65;
      const maxCovSq = 2.1 * 2.1;
      for (let i = 0; i < this.atoms.length; i++) {
        const a1 = this.atoms[i];
        const limit = Math.min(i + 14, this.atoms.length);
        for (let j = i + 1; j < limit; j++) {
          const a2 = this.atoms[j];
          const dx = a1.x - a2.x, dy = a1.y - a2.y, dz = a1.z - a2.z;
          const d2 = dx * dx + dy * dy + dz * dz;
          if (d2 > minCovSq && d2 < maxCovSq) {
            this.covalentEdges.push([i, j]);
          }
        }
      }
    }

    render() {
      this.needsRender = false;
      const ctx = this.ctx;
      const w = this.width;
      const h = this.height;
      const theme = getThemeColors();

      ctx.clearRect(0, 0, w, h);
      ctx.fillStyle = theme.bgSurface;
      ctx.fillRect(0, 0, w, h);
      if (!this.atoms.length) return;

      const cosX = Math.cos(this.rotX), sinX = Math.sin(this.rotX);
      const cosY = Math.cos(this.rotY), sinY = Math.sin(this.rotY);
      const s = (this.baseScale || 10) * this.scale;
      const sqrtScale = Math.sqrt(this.scale);

      const sourceNodes = currentStyle === 'stick' ? this.atoms : this.residueNodes;
      const projected = sourceNodes.map((atom, idx) => {
        const proj = this.projectPoint(atom, cosX, sinX, cosY, sinY, s);
        return {
          atom,
          resKey: `${atom.chain}:${atom.resLabel ?? atom.resi}`,
          px: proj.px,
          py: proj.py,
          pz: proj.pz,
          perspective: proj.perspective,
          color: getAtomSemanticColor(atom, idx, sourceNodes.length)
        };
      });

      draw3DSpatialStage(
        ctx, w, h, cosX, sinX, cosY, sinY, s, this.span, this.panX, this.panY, this.cx, this.cz, projected, theme
      );

      if (currentStyle !== 'stick') {
        const hoveredKey = this.hoveredItem ? this.hoveredItem.resKey : null;
        for (const [i, j, dist] of this.spatialBridges) {
          const a1 = projected[i];
          const a2 = projected[j];
          const isFocus =
            (hoveredKey && (hoveredKey === a1.resKey || hoveredKey === a2.resKey)) ||
            (selectedResidueKey && (selectedResidueKey === a1.resKey || selectedResidueKey === a2.resKey));

          ctx.beginPath();
          ctx.moveTo(a1.px, a1.py);
          ctx.lineTo(a2.px, a2.py);
          ctx.strokeStyle = isFocus ? PALETTE.rose : hexToRgba(a1.color, 0.34);
          ctx.lineWidth = isFocus ? 2.0 : 1.3;
          ctx.setLineDash(isFocus ? [2, 2] : [3, 4]);
          ctx.stroke();
          ctx.setLineDash([]);

          if (isFocus) {
            ctx.font = '600 9px "IBM Plex Mono", monospace';
            ctx.fillStyle = PALETTE.rose;
            ctx.fillText(`${dist.toFixed(1)}Å`, (a1.px + a2.px) / 2 + 3, (a1.py + a2.py) / 2 - 3);
          }
        }
      }

      const activeEdges = currentStyle === 'stick' ? this.covalentEdges : this.backboneEdges;
      for (const [i, j] of activeEdges) {
        const p1 = projected[i];
        const p2 = projected[j];
        const avgPersp = (p1.perspective + p2.perspective) / 2;
        const tubeW = currentStyle === 'cartoon'
          ? Math.max(3.5, 6.2 * this.scale * avgPersp)
          : Math.max(2.0, 3.2 * this.scale * avgPersp);

        ctx.beginPath();
        ctx.moveTo(p1.px, p1.py);
        ctx.lineTo(p2.px, p2.py);
        ctx.strokeStyle = theme.bgSurface;
        ctx.lineWidth = tubeW + 2.0;
        ctx.lineCap = 'round';
        ctx.stroke();

        ctx.beginPath();
        ctx.moveTo(p1.px, p1.py);
        ctx.lineTo(p2.px, p2.py);
        ctx.strokeStyle = hexToRgba(p1.color, 0.86);
        ctx.lineWidth = tubeW;
        ctx.lineCap = 'round';
        ctx.stroke();

        ctx.beginPath();
        ctx.moveTo(p1.px, p1.py - 0.8);
        ctx.lineTo(p2.px, p2.py - 0.8);
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.35)';
        ctx.lineWidth = Math.max(1.0, tubeW * 0.28);
        ctx.lineCap = 'round';
        ctx.stroke();
      }

      const sorted = [...projected].sort((a, b) => a.pz - b.pz);
      this.projectedItems = sorted;

      for (const node of sorted) {
        const isSelected = selectedResidueKey === node.resKey;
        const isHovered = this.hoveredItem && this.hoveredItem.resKey === node.resKey;

        let radius = 6.2 * sqrtScale * node.perspective;
        if (currentStyle === 'sphere') radius = 11.2 * sqrtScale * node.perspective;
        else if (currentStyle === 'stick') radius = 4.2 * sqrtScale * node.perspective;
        if (currentStyle === 'surface') {
          ctx.beginPath();
          ctx.arc(node.px, node.py, 18 * sqrtScale * node.perspective, 0, Math.PI * 2);
          ctx.fillStyle = hexToRgba(node.color, 0.18);
          ctx.fill();
        }

        if (isSelected || isHovered) {
          ctx.beginPath();
          ctx.arc(node.px, node.py, radius + 5.5, 0, Math.PI * 2);
          ctx.strokeStyle = PALETTE.rose;
          ctx.lineWidth = 2.2;
          ctx.stroke();
        }

        drawShaded3DSphere(ctx, node.px, node.py, radius, node.color, theme, false);

        if (currentStyle !== 'stick' && (projected.length <= 30 || isSelected || isHovered)) {
          ctx.font = '500 10px "IBM Plex Mono", monospace';
          ctx.fillStyle = theme.textPrimary;
          ctx.fillText(`${node.atom.resn}${node.atom.resLabel ?? node.atom.resi}`, node.px + radius + 4, node.py + 3);
        }
      }

      draw3DOrientationGizmo(ctx, w, h, this.rotX, this.rotY, this.scale, theme, '3D Relationship Node Map');
    }
  }

  /* Interactive 3D Ray-Traced Shader Engine (#viewRaytrace / #raytrace-canvas) */
  class Raytraced3DEngine extends Base3DViewportEngine {
    constructor(canvas, hudElement) {
      super(canvas, hudElement, {
        rotX: 0.35,
        rotY: -0.58,
        baseScaleFactor: 0.70,
        hoverRadius: 18,
        hoverPrefix: 'Ray-Traced Shader',
        defaultHudText: 'Ray-Traced 3D Shader · Drag: Rotate 3D · Scroll: Zoom · Reset View: Original Size & Position'
      });
      this.bonds = [];
      this.splineSegments = [];
    }

    onDataLoaded(ds) {
      const topo = getSharedTopology(ds);
      this.bonds = topo.bonds;
      this.splineSegments = topo.splineSegments;
    }

    render() {
      this.needsRender = false;
      const ctx = this.ctx;
      const w = this.width;
      const h = this.height;
      const theme = getThemeColors();

      ctx.clearRect(0, 0, w, h);
      ctx.fillStyle = theme.bgSurface;
      ctx.fillRect(0, 0, w, h);
      if (!this.atoms.length) return;

      const cosX = Math.cos(this.rotX), sinX = Math.sin(this.rotX);
      const cosY = Math.cos(this.rotY), sinY = Math.sin(this.rotY);
      const s = (this.baseScale || 10) * this.scale;
      const sqrtScale = Math.sqrt(this.scale);

      const pts = this.atoms.map((a, idx) => {
        const proj = this.projectPoint(a, cosX, sinX, cosY, sinY, s);
        return {
          atom: a,
          resKey: `${a.chain}:${a.resLabel ?? a.resi}`,
          px: proj.px,
          py: proj.py,
          pz: proj.pz,
          perspective: proj.perspective,
          vdw: getVdwRadius(a),
          color: getAtomSemanticColor(a, idx, this.atoms.length)
        };
      });

      draw3DSpatialStage(
        ctx, w, h, cosX, sinX, cosY, sinY, s, this.span, this.panX, this.panY, this.cx, this.cz, pts, theme
      );

      const sortedAtoms = [...pts].sort((a, b) => a.pz - b.pz);
      this.projectedItems = sortedAtoms;

      if (currentStyle === 'surface') {
        for (const p of sortedAtoms) {
          const surfR = Math.max(14, p.vdw * s * p.perspective * 2.25);
          const grad = ctx.createRadialGradient(
            p.px - surfR * 0.22, p.py - surfR * 0.22, surfR * 0.08,
            p.px, p.py, surfR
          );
          grad.addColorStop(0, hexToRgba(p.color, 0.34));
          grad.addColorStop(0.7, hexToRgba(p.color, 0.16));
          grad.addColorStop(1, hexToRgba(p.color, 0.0));
          ctx.beginPath();
          ctx.arc(p.px, p.py, surfR, 0, Math.PI * 2);
          ctx.fillStyle = grad;
          ctx.fill();
        }
      }

      const hasContinuousBackbone = this.splineSegments.length > 0;
      const outlineColor = theme.isDark ? 'rgba(8, 9, 12, 0.92)' : 'rgba(28, 25, 23, 0.72)';

      if ((currentStyle === 'cartoon' || currentStyle === 'surface') && hasContinuousBackbone) {
        const projSplines = this.splineSegments.map(seg => {
          const a = this.projectPoint(seg.p0, cosX, sinX, cosY, sinY, s);
          const b = this.projectPoint(seg.p1, cosX, sinX, cosY, sinY, s);
          return {
            a,
            b,
            avgZ: (a.pz + b.pz) / 2,
            color: getAtomSemanticColor(seg.atom, seg.resIndex, this.residues.length)
          };
        });
        projSplines.sort((x, y) => x.avgZ - y.avgZ);

        for (const seg of projSplines) {
          const rw = Math.max(5.5, 9.2 * this.scale * ((seg.a.perspective + seg.b.perspective) / 2));
          ctx.beginPath();
          ctx.moveTo(seg.a.px, seg.a.py);
          ctx.lineTo(seg.b.px, seg.b.py);
          ctx.strokeStyle = outlineColor;
          ctx.lineWidth = rw + 2.6;
          ctx.lineCap = 'round';
          ctx.stroke();

          ctx.beginPath();
          ctx.moveTo(seg.a.px, seg.a.py);
          ctx.lineTo(seg.b.px, seg.b.py);
          ctx.strokeStyle = seg.color;
          ctx.lineWidth = rw;
          ctx.lineCap = 'round';
          ctx.stroke();

          ctx.beginPath();
          ctx.moveTo(seg.a.px, seg.a.py - rw * 0.18);
          ctx.lineTo(seg.b.px, seg.b.py - rw * 0.18);
          ctx.strokeStyle = 'rgba(255, 255, 255, 0.48)';
          ctx.lineWidth = Math.max(1.4, rw * 0.26);
          ctx.lineCap = 'round';
          ctx.stroke();
        }
      }

      if (currentStyle !== 'sphere') {
        const projBonds = this.bonds.map(([i, j]) => ({
          p1: pts[i],
          p2: pts[j],
          avgZ: (pts[i].pz + pts[j].pz) / 2
        }));
        projBonds.sort((a, b) => a.avgZ - b.avgZ);

        const bondScale = (currentStyle === 'stick' ? 5.4 : 3.8) * sqrtScale;
        for (const b of projBonds) {
          const avgPersp = (b.p1.perspective + b.p2.perspective) / 2;
          const bw = Math.max(2.8, bondScale * avgPersp);

          ctx.beginPath();
          ctx.moveTo(b.p1.px, b.p1.py);
          ctx.lineTo(b.p2.px, b.p2.py);
          ctx.strokeStyle = outlineColor;
          ctx.lineWidth = bw + 2.0;
          ctx.lineCap = 'round';
          ctx.stroke();

          ctx.beginPath();
          ctx.moveTo(b.p1.px, b.p1.py);
          ctx.lineTo(b.p2.px, b.p2.py);
          ctx.strokeStyle = hexToRgba(b.p1.color, 0.92);
          ctx.lineWidth = bw;
          ctx.lineCap = 'round';
          ctx.stroke();

          ctx.beginPath();
          ctx.moveTo(b.p1.px, b.p1.py - 0.8);
          ctx.lineTo(b.p2.px, b.p2.py - 0.8);
          ctx.strokeStyle = 'rgba(255, 255, 255, 0.42)';
          ctx.lineWidth = Math.max(1.0, bw * 0.28);
          ctx.lineCap = 'round';
          ctx.stroke();
        }
      }

      for (const p of sortedAtoms) {
        const isSelected = selectedResidueKey === p.resKey;
        const isHovered = this.hoveredItem && this.hoveredItem.resKey === p.resKey;
        const isCA = p.atom.name === 'CA';
        const isHetero = p.atom.group === 'HETATM';

        let r = (isCA ? 7.8 : 5.4) * sqrtScale * p.perspective;
        if (currentStyle === 'sphere') r = Math.max(9.0, p.vdw * s * p.perspective * 0.92);
        else if (currentStyle === 'stick') r = (isCA ? 6.4 : 5.2) * sqrtScale * p.perspective;
        else if (isHetero) r = 7.4 * sqrtScale * p.perspective;

        if (isSelected || isHovered) {
          ctx.beginPath();
          ctx.arc(p.px, p.py, r + 5.5, 0, Math.PI * 2);
          ctx.strokeStyle = PALETTE.rose;
          ctx.lineWidth = 2.2;
          ctx.stroke();
        }

        drawShaded3DSphere(ctx, p.px, p.py, r, p.color, theme, true);

        if ((isCA && (this.residues.length <= 24 || isSelected || isHovered)) || (isHetero && p.atom.name === 'C1')) {
          ctx.font = '600 10px "IBM Plex Mono", monospace';
          ctx.fillStyle = theme.textPrimary;
          ctx.fillText(`${p.atom.resn}${p.atom.resLabel ?? p.atom.resi}`, p.px + r + 4, p.py + 3);
        }
      }

      draw3DOrientationGizmo(ctx, w, h, this.rotX, this.rotY, this.scale, theme, 'Ray-Traced 3D Shader');
    }
  }

  /* Interactive 3D Molecular Surface & Volumetric Hull Engine (#view3d / #mol-container) */
  class MolecularSurface3DEngine extends Base3DViewportEngine {
    constructor(canvas, hudElement) {
      super(canvas, hudElement, {
        rotX: 0.28,
        rotY: -0.46,
        baseScaleFactor: 0.66,
        hoverRadius: 20,
        wheelZoomIn: 1.1,
        wheelZoomOut: 0.91,
        hoverPrefix: 'Surface Probe',
        defaultHudText: '3D Molecular Surface (VDW Envelope) · Drag: Rotate 3D · Scroll: Zoom · Reset View: Original Size & Position'
      });
      this.bonds = [];
      this.splineSegments = [];
      this.surfaceFacets = [];
    }

    onDataLoaded(ds) {
      const topo = getSharedTopology(ds);
      this.bonds = topo.bonds;
      this.splineSegments = topo.splineSegments;
      this.surfaceFacets = buildSurfaceFacets(this.atoms, this.residues);
    }

    render() {
      this.needsRender = false;
      const ctx = this.ctx;
      const w = this.width;
      const h = this.height;
      const theme = getThemeColors();

      ctx.clearRect(0, 0, w, h);
      ctx.fillStyle = theme.bgSurface;
      ctx.fillRect(0, 0, w, h);
      if (!this.atoms.length) return;

      const cosX = Math.cos(this.rotX), sinX = Math.sin(this.rotX);
      const cosY = Math.cos(this.rotY), sinY = Math.sin(this.rotY);
      const s = (this.baseScale || 10) * this.scale;
      const sqrtScale = Math.sqrt(this.scale);
      const totalAtoms = this.atoms.length;

      const projected = this.atoms.map((atom, idx) => {
        const proj = this.projectPoint(atom, cosX, sinX, cosY, sinY, s);
        return {
          atom,
          idx,
          resKey: `${atom.chain}:${atom.resLabel ?? atom.resi}`,
          px: proj.px,
          py: proj.py,
          pz: proj.pz,
          perspective: proj.perspective,
          vdw: getVdwRadius(atom),
          color: getAtomSemanticColor(atom, idx, totalAtoms)
        };
      });

      draw3DSpatialStage(
        ctx, w, h, cosX, sinX, cosY, sinY, s, this.span || 20, this.panX, this.panY, this.cx, this.cz, projected, theme
      );

      const sortedAtoms = [...projected].sort((a, b) => a.pz - b.pz);
      this.projectedItems = sortedAtoms;

      const surfaceAlphaBoost = currentStyle === 'surface' ? 1.38 : 1.0;
      const probeScale = currentStyle === 'surface' ? 2.55 : 2.15;

      for (const node of sortedAtoms) {
        const surfR = Math.max(12, node.vdw * s * node.perspective * probeScale);
        const grad = ctx.createRadialGradient(
          node.px - surfR * 0.22,
          node.py - surfR * 0.22,
          surfR * 0.08,
          node.px,
          node.py,
          surfR
        );
        grad.addColorStop(0, hexToRgba(node.color, Math.min(0.48, 0.26 * surfaceAlphaBoost)));
        grad.addColorStop(0.62, hexToRgba(node.color, Math.min(0.32, 0.15 * surfaceAlphaBoost)));
        grad.addColorStop(1, hexToRgba(node.color, 0.0));

        ctx.beginPath();
        ctx.arc(node.px, node.py, surfR, 0, Math.PI * 2);
        ctx.fillStyle = grad;
        ctx.fill();

        ctx.beginPath();
        ctx.arc(node.px, node.py, surfR * 0.72, 0, Math.PI * 2);
        ctx.strokeStyle = hexToRgba(node.color, Math.min(0.28, 0.12 * surfaceAlphaBoost));
        ctx.lineWidth = 1.1;
        ctx.stroke();
      }

      if (this.surfaceFacets.length > 0) {
        const colorDenom = Math.max(totalAtoms, this.residues.length);
        const projectedFacets = this.surfaceFacets.map(tri => {
          const p0 = this.projectPoint(tri[0], cosX, sinX, cosY, sinY, s);
          const p1 = this.projectPoint(tri[1], cosX, sinX, cosY, sinY, s);
          const p2 = this.projectPoint(tri[2], cosX, sinX, cosY, sinY, s);
          const ux = p1.vx - p0.vx, uy = p1.vy - p0.vy, uz = p1.vz - p0.vz;
          const vx = p2.vx - p0.vx, vy = p2.vy - p0.vy, vz = p2.vz - p0.vz;
          const nx = uy * vz - uz * vy;
          const ny = uz * vx - ux * vz;
          const nz = ux * vy - uy * vx;
          const norm = Math.hypot(nx, ny, nz) || 1;
          const lightDot = Math.abs((nx / norm) * -0.42 + (ny / norm) * 0.58 + (nz / norm) * 0.69);
          return {
            p0,
            p1,
            p2,
            avgZ: (p0.pz + p1.pz + p2.pz) / 3,
            lightDot,
            color: getAtomSemanticColor(tri[0].atom, tri[0].idx, colorDenom)
          };
        });

        projectedFacets.sort((a, b) => a.avgZ - b.avgZ);

        const fillScale = currentStyle === 'surface' ? 0.22 : 0.14;
        const strokeAlpha = currentStyle === 'surface' ? 0.36 : 0.2;
        for (const f of projectedFacets) {
          ctx.beginPath();
          ctx.moveTo(f.p0.px, f.p0.py);
          ctx.lineTo(f.p1.px, f.p1.py);
          ctx.lineTo(f.p2.px, f.p2.py);
          ctx.closePath();
          ctx.fillStyle = hexToRgba(f.color, fillScale * (0.45 + 0.55 * f.lightDot));
          ctx.fill();
          ctx.strokeStyle = hexToRgba(f.color, strokeAlpha);
          ctx.lineWidth = 0.85;
          ctx.stroke();
        }
      }

      const hasContinuousBackbone = this.splineSegments.length > 0;
      if ((currentStyle === 'cartoon' || currentStyle === 'surface') && hasContinuousBackbone) {
        const projSplines = this.splineSegments.map(seg => {
          const a = this.projectPoint(seg.p0, cosX, sinX, cosY, sinY, s);
          const b = this.projectPoint(seg.p1, cosX, sinX, cosY, sinY, s);
          return {
            a,
            b,
            avgZ: (a.pz + b.pz) / 2,
            color: getAtomSemanticColor(seg.atom, seg.resIndex, this.residues.length)
          };
        });
        projSplines.sort((x, y) => x.avgZ - y.avgZ);

        for (const seg of projSplines) {
          const ribbonW = Math.max(4.5, 7.5 * this.scale * ((seg.a.perspective + seg.b.perspective) / 2));
          ctx.beginPath();
          ctx.moveTo(seg.a.px, seg.a.py);
          ctx.lineTo(seg.b.px, seg.b.py);
          ctx.strokeStyle = seg.color;
          ctx.lineWidth = ribbonW;
          ctx.lineCap = 'round';
          ctx.stroke();

          ctx.beginPath();
          ctx.moveTo(seg.a.px, seg.a.py - 1);
          ctx.lineTo(seg.b.px, seg.b.py - 1);
          ctx.strokeStyle = 'rgba(255, 255, 255, 0.35)';
          ctx.lineWidth = Math.max(1.2, ribbonW * 0.28);
          ctx.lineCap = 'round';
          ctx.stroke();
        }
      }

      const drawAllBonds = currentStyle === 'stick' || !hasContinuousBackbone;
      for (const [i, j] of this.bonds) {
        const p1 = projected[i];
        const p2 = projected[j];
        const isHeteroBond = p1.atom.group === 'HETATM' || p2.atom.group === 'HETATM';
        if (!drawAllBonds && !isHeteroBond) continue;

        ctx.beginPath();
        ctx.moveTo(p1.px, p1.py);
        ctx.lineTo(p2.px, p2.py);
        ctx.strokeStyle = hexToRgba(p1.color, 0.88);
        ctx.lineWidth = Math.max(2.4, (isHeteroBond ? 4.2 : 3.2) * sqrtScale);
        ctx.lineCap = 'round';
        ctx.stroke();
      }

      for (const node of sortedAtoms) {
        const isSelected = selectedResidueKey === node.resKey;
        const isHovered = this.hoveredItem && this.hoveredItem.resKey === node.resKey;
        const isHetero = node.atom.group === 'HETATM';
        const isCA = node.atom.name === 'CA';

        let atomR = 4.2 * sqrtScale * node.perspective;
        if (currentStyle === 'sphere') atomR = Math.max(7.5, node.vdw * s * node.perspective * 0.85);
        else if (currentStyle === 'stick') atomR = 4.6 * sqrtScale * node.perspective;
        else if (isHetero) atomR = 6.2 * sqrtScale * node.perspective;
        else if (!hasContinuousBackbone || isCA) atomR = 5.2 * sqrtScale * node.perspective;
        else if (currentStyle === 'surface') atomR = 3.2 * sqrtScale * node.perspective;

        if (isSelected || isHovered) {
          ctx.beginPath();
          ctx.arc(node.px, node.py, atomR + 6, 0, Math.PI * 2);
          ctx.strokeStyle = PALETTE.rose;
          ctx.lineWidth = 2.2;
          ctx.stroke();
        }

        drawShaded3DSphere(ctx, node.px, node.py, atomR, node.color, theme, false);

        if ((isCA && (this.residues.length <= 26 || isSelected || isHovered)) || (isHetero && node.atom.name === 'C1')) {
          ctx.font = '500 10px "IBM Plex Mono", monospace';
          ctx.fillStyle = theme.textPrimary;
          ctx.fillText(`${node.atom.resn}${node.atom.resLabel ?? node.atom.resi}`, node.px + atomR + 4, node.py + 3);
        }
      }

      ctx.fillStyle = theme.isDark ? 'rgba(255, 255, 255, 0.08)' : 'rgba(255, 255, 255, 0.24)';
      for (const node of sortedAtoms) {
        if (node.pz < 0 || (node.atom.name !== 'CA' && node.atom.group !== 'HETATM' && this.residues.length > 8)) continue;
        const surfR = Math.max(12, node.vdw * s * node.perspective * probeScale);
        ctx.beginPath();
        ctx.arc(node.px - surfR * 0.24, node.py - surfR * 0.24, surfR * 0.22, 0, Math.PI * 2);
        ctx.fill();
      }

      draw3DOrientationGizmo(
        ctx, w, h, this.rotX, this.rotY, this.scale, theme, 'VDW + SAS 3D Surface (Probe 1.4 Å)'
      );
    }
  }

  /* Sequence B-Factor & Spatial Density Profile Chart */
  let cachedProfileState = null;

  function renderProfileChart(residues) {
    const canvas = document.getElementById('profile-canvas');
    if (!canvas) return;
    const rect = canvas.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    const w = Math.max(120, (rect.width || 620) - 32);
    const h = Math.max(120, (rect.height || 270) - 24);
    canvas.width = w * dpr;
    canvas.height = h * dpr;
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    const theme = getThemeColors();
    const padL = 38, padR = 16, padT = 14, padB = 28;
    const plotW = Math.max(10, w - padL - padR);
    const plotH = Math.max(10, h - padT - padB);

    const thresholds = [25, 50, 70, 90, 100];
    ctx.font = '400 10px "IBM Plex Mono", monospace';
    for (const val of thresholds) {
      const y = padT + plotH - (val / 100) * plotH;
      ctx.beginPath();
      ctx.moveTo(padL, y);
      ctx.lineTo(padL + plotW, y);
      ctx.strokeStyle = theme.border;
      ctx.lineWidth = 1;
      ctx.stroke();

      ctx.fillStyle = theme.textSecondary;
      ctx.textAlign = 'right';
      ctx.fillText(String(val), padL - 6, y + 3);
    }

    if (!residues.length) {
      cachedProfileState = null;
      return;
    }

    const slotW = plotW / residues.length;
    const barW = Math.max(4, Math.min(22, slotW * 0.68));
    cachedProfileState = { residues, padL, plotW, slotW };

    let maxContacts = 4;
    const step = residues.length > 16 ? 2 : 1;
    for (let idx = 0; idx < residues.length; idx++) {
      const r = residues[idx];
      if (r.contacts > maxContacts) maxContacts = r.contacts;
      const val = Math.min(100, Math.max(0, r.meanB));
      const barH = (val / 100) * plotH;
      const x = padL + idx * slotW + (slotW - barW) / 2;
      const y = padT + plotH - barH;

      const isSelected = selectedResidueKey === r.key;
      ctx.fillStyle = isSelected ? PALETTE.indigo : getConfidenceColor(r.meanB);
      ctx.fillRect(x, y, barW, barH);

      if (isSelected) {
        ctx.strokeStyle = theme.textPrimary;
        ctx.lineWidth = 1.5;
        ctx.strokeRect(x - 1, y - 1, barW + 2, barH + 2);
      }

      if (idx % step === 0) {
        ctx.fillStyle = theme.textSecondary;
        ctx.textAlign = 'center';
        ctx.fillText(`${r.resLabel ?? r.resi}`, x + barW / 2, padT + plotH + 16);
      }
    }

    ctx.beginPath();
    for (let idx = 0; idx < residues.length; idx++) {
      const cx = padL + idx * slotW + slotW / 2;
      const cy = padT + plotH - (residues[idx].contacts / maxContacts) * (plotH * 0.85);
      if (idx === 0) ctx.moveTo(cx, cy);
      else ctx.lineTo(cx, cy);
    }
    ctx.strokeStyle = PALETTE.indigo;
    ctx.lineWidth = 2;
    ctx.stroke();

    ctx.fillStyle = PALETTE.indigo;
    for (let idx = 0; idx < residues.length; idx++) {
      const cx = padL + idx * slotW + slotW / 2;
      const cy = padT + plotH - (residues[idx].contacts / maxContacts) * (plotH * 0.85);
      ctx.beginPath();
      ctx.arc(cx, cy, 3, 0, Math.PI * 2);
      ctx.fill();
    }
  }

  /* Pairwise C-Alpha Distance Matrix Heatmap */
  let cachedMatrixState = null;

  function renderDistanceMatrix(residues) {
    const canvas = document.getElementById('matrix-canvas');
    if (!canvas) return;
    const rect = canvas.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    const w = Math.max(120, (rect.width || 440) - 32);
    const h = Math.max(120, (rect.height || 270) - 24);
    canvas.width = w * dpr;
    canvas.height = h * dpr;
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);

    const n = residues.length;
    if (!n) {
      cachedMatrixState = null;
      return;
    }

    const theme = getThemeColors();
    const size = Math.max(40, Math.min(w - 48, h - 24));
    const offsetX = Math.floor((w - size) / 2);
    const offsetY = 6;
    const cellS = size / n;

    cachedMatrixState = { residues, offsetX, offsetY, size, cellS };

    // Rasterize symmetric upper triangle into an n x n offscreen ImageData and blit once.
    const offscreen = document.createElement('canvas');
    offscreen.width = n;
    offscreen.height = n;
    const octx = offscreen.getContext('2d');
    const imgData = octx.createImageData(n, n);
    const data = imgData.data;

    const bgRgb = hexToRgb(theme.bgBase);
    const emeraldRgb = hexToRgb(PALETTE.emerald);
    const roseRgb = hexToRgb(PALETTE.rose);
    const tealRgb = hexToRgb(PALETTE.teal);
    const indigoRgb = hexToRgb(PALETTE.indigo);
    const blend = (fg, alpha) => [
      Math.round(fg[0] * alpha + bgRgb[0] * (1 - alpha)),
      Math.round(fg[1] * alpha + bgRgb[1] * (1 - alpha)),
      Math.round(fg[2] * alpha + bgRgb[2] * (1 - alpha))
    ];
    const diagRgb = blend(emeraldRgb, 0.85);

    const setPixel = (row, col, r, g, b) => {
      const idx = (row * n + col) * 4;
      data[idx] = r;
      data[idx + 1] = g;
      data[idx + 2] = b;
      data[idx + 3] = 255;
    };

    for (let i = 0; i < n; i++) {
      setPixel(i, i, diagRgb[0], diagRgb[1], diagRgb[2]);
      const r1 = residues[i];
      for (let j = i + 1; j < n; j++) {
        const r2 = residues[j];
        const dx = r1.x - r2.x;
        const dy = r1.y - r2.y;
        const dz = r1.z - r2.z;
        const d2 = dx * dx + dy * dy + dz * dz;

        let rgb = bgRgb;
        if (d2 < 36.0) {
          rgb = roseRgb;
        } else if (d2 < 144.0) {
          const t = 1 - (Math.sqrt(d2) - 6.0) / 6.0;
          rgb = blend(tealRgb, 0.35 + t * 0.6);
        } else if (d2 < 484.0) {
          const t = 1 - (Math.sqrt(d2) - 12.0) / 10.0;
          rgb = blend(indigoRgb, 0.15 + t * 0.55);
        }
        setPixel(i, j, rgb[0], rgb[1], rgb[2]);
        setPixel(j, i, rgb[0], rgb[1], rgb[2]);
      }
    }

    octx.putImageData(imgData, 0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(offscreen, offsetX, offsetY, size, size);
    ctx.imageSmoothingEnabled = true;

    ctx.strokeStyle = theme.border;
    ctx.lineWidth = 1;
    ctx.strokeRect(offsetX, offsetY, size, size);
  }

  function populateResidueTable(residues) {
    const tbody = document.getElementById('residueTableBody');
    const query = (document.getElementById('residueFilterInput').value || '').trim().toLowerCase();
    const tierPredicate = confidenceFilterTier ? CONFIDENCE_TIER_FILTERS[confidenceFilterTier] : null;
    tbody.textContent = '';

    const filtered = residues.filter(r => {
      if (tierPredicate && !tierPredicate(r.meanB)) return false;
      if (!query) return true;
      return (
        r.resn.toLowerCase().includes(query) ||
        String(r.resLabel ?? r.resi).toLowerCase().includes(query) ||
        r.chain.toLowerCase().includes(query) ||
        r.ss.toLowerCase().includes(query)
      );
    });

    document.getElementById('tableSummaryMeta').textContent =
      `Displaying ${filtered.length} of ${residues.length} residues`;

    const makeCell = (text, className, styleObj) => {
      const td = document.createElement('td');
      if (className) td.className = className;
      if (styleObj) Object.assign(td.style, styleObj);
      td.textContent = text;
      return td;
    };

    const fragment = document.createDocumentFragment();
    for (const r of filtered) {
      const tr = document.createElement('tr');
      tr.dataset.resKey = r.key;
      tr.className = 'interactive-row' + (selectedResidueKey === r.key ? ' selected-row' : '');

      tr.appendChild(makeCell(`${r.resn} ${r.resLabel ?? r.resi}`));
      tr.appendChild(makeCell(String(r.chain)));
      tr.appendChild(makeCell(String(r.ss)));
      tr.appendChild(makeCell(String(r.atoms.length), 'text-right'));
      tr.appendChild(makeCell(r.x.toFixed(2), 'text-right'));
      tr.appendChild(makeCell(r.y.toFixed(2), 'text-right'));
      tr.appendChild(makeCell(r.z.toFixed(2), 'text-right'));
      tr.appendChild(makeCell(r.meanB.toFixed(1), 'text-right', { color: getConfidenceColor(r.meanB), fontWeight: '600' }));
      tr.appendChild(makeCell(String(r.contacts), 'text-right'));

      const statusTd = document.createElement('td');
      const statusSpan = document.createElement('span');
      if (r.meanB < 50) {
        statusSpan.style.color = PALETTE.rose;
        statusSpan.style.fontWeight = '600';
        statusSpan.textContent = 'Critical (<50)';
      } else {
        statusSpan.style.color = 'var(--text-secondary)';
        statusSpan.textContent = '—';
      }
      statusTd.appendChild(statusSpan);
      tr.appendChild(statusTd);
      fragment.appendChild(tr);
    }
    tbody.appendChild(fragment);
  }

  function syncSelectedTableRow() {
    const tbody = document.getElementById('residueTableBody');
    if (!tbody) return;
    for (const row of tbody.children) {
      row.classList.toggle('selected-row', row.dataset.resKey === selectedResidueKey);
    }
  }

  function getActiveEngine() {
    if (activeViewTab === 'network') return networkEngine;
    if (activeViewTab === '3d') return surfaceEngine;
    return raytraceEngine;
  }

  function markInactiveEnginesDirty() {
    const active = getActiveEngine();
    for (const eng of [networkEngine, surfaceEngine, raytraceEngine]) {
      if (eng && eng !== active) eng.needsRender = true;
    }
  }

  function renderActiveViewport() {
    const engine = getActiveEngine();
    if (engine) engine.render();
    markInactiveEnginesDirty();
  }

  function selectResidue(resKey) {
    selectedResidueKey = selectedResidueKey === resKey ? null : resKey;
    document.getElementById('selectedResidueBadge').textContent =
      selectedResidueKey ? `Selected: ${selectedResidueKey}` : 'All Residues';
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds || !ds.residues) return;
    renderActiveViewport();
    renderProfileChart(ds.residues);
    syncSelectedTableRow();
  }

  function syncConfidenceFilterButtons() {
    document.querySelectorAll('.plddt-item[data-tier]').forEach(btn => {
      btn.setAttribute('aria-pressed', btn.dataset.tier === confidenceFilterTier ? 'true' : 'false');
    });
  }

  function filterByConfidence(tier) {
    confidenceFilterTier = confidenceFilterTier === tier ? null : tier;
    syncConfidenceFilterButtons();
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (ds && ds.residues) populateResidueTable(ds.residues);
  }

  function clearResidueFilter() {
    document.getElementById('residueFilterInput').value = '';
    confidenceFilterTier = null;
    syncConfidenceFilterButtons();
    const hadSelection = selectedResidueKey !== null;
    selectedResidueKey = null;
    document.getElementById('selectedResidueBadge').textContent = 'All Residues';
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds || !ds.residues) return;
    populateResidueTable(ds.residues);
    if (hadSelection) {
      renderActiveViewport();
      renderProfileChart(ds.residues);
    }
  }

  function ensureEngineForTab(tab, ds) {
    if (!ds) return null;
    if (tab === 'network') {
      if (!networkEngine) {
        networkEngine = new RelationshipNodeMapEngine(
          document.getElementById('network-canvas'),
          document.getElementById('networkHud')
        );
      }
      if (networkEngine.dataset !== ds) networkEngine.setData(ds);
      return networkEngine;
    }
    if (tab === '3d') {
      const surfaceCanvas = document.getElementById('surface-canvas');
      if (!surfaceCanvas) return null;
      if (!surfaceEngine) {
        surfaceEngine = new MolecularSurface3DEngine(surfaceCanvas, document.getElementById('surfaceHud'));
      }
      if (surfaceEngine.dataset !== ds) surfaceEngine.setData(ds);
      return surfaceEngine;
    }
    const rayCanvas = document.getElementById('raytrace-canvas');
    if (!rayCanvas) return null;
    if (!raytraceEngine) {
      raytraceEngine = new Raytraced3DEngine(rayCanvas, document.getElementById('raytraceHud'));
    }
    if (raytraceEngine.dataset !== ds) raytraceEngine.setData(ds);
    return raytraceEngine;
  }

  function renderActiveDataset() {
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds) return;

    const val = ds.validation;
    const b = ds.bfactor;
    const geom = ds.geometry;
    if (!ds.atoms) {
      ds.atoms = parseCoordinateTextClient(ds.raw, val.format);
    }
    if (!ds.residues) {
      ds.residues = buildResidueSummaries(ds.atoms);
    }

    document.getElementById('headerFilename').textContent = ds.filename;
    document.getElementById('headerMeta').textContent =
      `Format: ${val.format} · Recipe: ${ds.recipe} · ${val.total_atoms} Atoms · Chain ${val.chains.join(', ')}`;

    const critEl = document.getElementById('criticalIndicator');
    if (b.very_low > 0) {
      critEl.textContent = `${b.very_low} Critical Low-Confidence Atoms (<50 pLDDT)`;
      critEl.classList.remove('hidden');
    } else {
      critEl.classList.add('hidden');
    }

    document.getElementById('kpiTotalAtoms').textContent = val.total_atoms;
    document.getElementById('kpiAtomBreakdown').textContent = `${val.polymer_atoms} polymer / ${val.hetero_atoms} hetero`;
    document.getElementById('kpiChainCount').textContent = val.chains.length;
    document.getElementById('kpiChainList').textContent = `Chains: ${val.chains.join(', ')}`;
    document.getElementById('kpiResidueCount').textContent = val.unique_residues;
    document.getElementById('kpiMeanB').textContent = `Mean B-Factor: ${b.mean_b} Å²`;
    document.getElementById('kpiRg').textContent = `${geom.rg} Å`;
    document.getElementById('kpiSpan').textContent = `Cα Span: ${geom.span} Å`;
    document.getElementById('kpiLigandCount').textContent = val.detected_ligands.length;
    document.getElementById('kpiLigandNames').textContent =
      `${val.detected_ligands.length ? val.detected_ligands.join(', ') : 'None'} · Models: ${val.model_count}`;

    document.getElementById('plddtRangeMeta').textContent = `Range: ${b.min_b} – ${b.max_b} Å²`;
    document.getElementById('plddtStatVh').textContent = `${b.very_high_pct}% (${b.very_high} atoms)`;
    document.getElementById('plddtBarVh').style.width = `${b.very_high_pct}%`;
    document.getElementById('plddtStatConf').textContent = `${b.confident_pct}% (${b.confident} atoms)`;
    document.getElementById('plddtBarConf').style.width = `${b.confident_pct}%`;
    document.getElementById('plddtStatLow').textContent = `${b.low_pct}% (${b.low} atoms)`;
    document.getElementById('plddtBarLow').style.width = `${b.low_pct}%`;
    document.getElementById('plddtStatVl').textContent = `${b.very_low_pct}% (${b.very_low} atoms)`;
    document.getElementById('plddtBarVl').style.width = `${b.very_low_pct}%`;

    document.getElementById('paramRecipe').textContent = ds.recipe;
    document.getElementById('paramFormat').textContent = val.format + (val.is_compressed ? ' (.gz)' : '');
    document.getElementById('paramContacts').textContent = `${geom.contacts} pairs`;
    document.getElementById('paramConect').textContent = val.has_conect ? 'Present' : 'None';

    ensureEngineForTab(activeViewTab, ds);
    renderProfileChart(ds.residues);
    renderDistanceMatrix(ds.residues);
    populateResidueTable(ds.residues);
  }

  function refreshVisualizations() {
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds || !ds.residues) return;
    renderActiveViewport();
    renderProfileChart(ds.residues);
    renderDistanceMatrix(ds.residues);
    populateResidueTable(ds.residues);
  }

  /* 3-Way Icon-Only Theme Selector (Light / Dark / System) */
  const THEME_STORAGE_KEY = 'pymol-dashboard-theme';
  const VALID_THEME_MODES = new Set(['light', 'dark', 'system']);
  const themeMediaQuery = window.matchMedia
    ? window.matchMedia('(prefers-color-scheme: dark)')
    : null;
  const themeButtons = Array.from(document.querySelectorAll('#themeSelector .theme-selector-btn'));

  function getSavedThemeMode() {
    try {
      const saved = localStorage.getItem(THEME_STORAGE_KEY);
      if (VALID_THEME_MODES.has(saved)) return saved;
    } catch (e) {}
    return 'system';
  }

  function resolveEffectiveTheme(mode) {
    if (mode === 'light' || mode === 'dark') return mode;
    return themeMediaQuery && themeMediaQuery.matches ? 'dark' : 'light';
  }

  function applyThemeMode(mode, { persist = true, refresh = true } = {}) {
    const normalized = VALID_THEME_MODES.has(mode) ? mode : 'system';
    const prevEffective = document.documentElement.getAttribute('data-theme');
    const effective = resolveEffectiveTheme(normalized);
    document.documentElement.setAttribute('data-theme', effective);
    document.documentElement.setAttribute('data-theme-mode', normalized);

    if (persist) {
      try {
        localStorage.setItem(THEME_STORAGE_KEY, normalized);
      } catch (e) {}
    }

    themeButtons.forEach((btn) => {
      const isActive = btn.getAttribute('data-theme') === normalized;
      btn.setAttribute('aria-pressed', isActive ? 'true' : 'false');
    });

    if (refresh && effective !== prevEffective) {
      refreshVisualizations();
    }
  }

  themeButtons.forEach((btn) => {
    btn.addEventListener('click', () => {
      applyThemeMode(btn.getAttribute('data-theme'));
    });
  });

  if (themeMediaQuery) {
    const handleSystemThemeChange = () => {
      if (document.documentElement.getAttribute('data-theme-mode') === 'system') {
        applyThemeMode('system', { persist: false });
      }
    };
    if (typeof themeMediaQuery.addEventListener === 'function') {
      themeMediaQuery.addEventListener('change', handleSystemThemeChange);
    } else if (typeof themeMediaQuery.addListener === 'function') {
      themeMediaQuery.addListener(handleSystemThemeChange);
    }
  }

  const VIEW_TABS = {
    network: {
      paneId: 'viewNetwork',
      subtitle: 'Interactive 3D coordinates and spatial residue connectivity'
    },
    '3d': {
      paneId: 'view3d',
      subtitle: 'Solvent-excluded 3D van der Waals molecular surface and atomic hull'
    },
    raytrace: {
      paneId: 'viewRaytrace',
      subtitle: 'Interactive 3D ray-traced structural rendering (PyMOL ray_trace_mode = 1)'
    }
  };

  function switchView(tab) {
    const cfg = VIEW_TABS[tab] || VIEW_TABS.raytrace;
    activeViewTab = tab;
    document.querySelectorAll('#viewModeGroup .ui-btn').forEach(btn => {
      btn.classList.toggle('active', btn.getAttribute('data-view') === tab);
    });
    document.querySelectorAll('.viewport-pane').forEach(pane => pane.classList.remove('active'));
    document.getElementById(cfg.paneId).classList.add('active');

    const subtitleEl = document.getElementById('viewportSubtitle');
    if (tab === 'raytrace') {
      const staticImg = document.getElementById('raytraceStaticImg');
      const rayCanvas = document.getElementById('raytrace-canvas');
      const rayHud = document.getElementById('raytraceHud');
      if (staticImg && staticImg.getAttribute('src')) {
        staticImg.style.display = 'block';
        if (rayCanvas) rayCanvas.style.display = 'none';
        if (rayHud) rayHud.style.display = 'none';
        if (subtitleEl) subtitleEl.textContent = 'PyMOL high-resolution ray-traced render (embedded PNG)';
        return;
      }
      if (rayHud) rayHud.style.display = '';
    }

    if (subtitleEl) subtitleEl.textContent = cfg.subtitle;
    const ds = SESSION_DATASETS[activeDatasetKey];
    const engine = ensureEngineForTab(tab, ds);
    if (engine) {
      engine.resize();
      engine.render();
    }
  }

  function setStyle(styleName) {
    currentStyle = styleName;
    document.querySelectorAll('#styleGroup .ui-btn').forEach(b => {
      b.classList.toggle('active', b.dataset.style === styleName);
    });
    renderActiveViewport();
  }

  function setColorScheme(schemeName) {
    currentScheme = schemeName;
    document.querySelectorAll('#colorGroup .ui-btn').forEach(b => {
      b.classList.toggle('active', b.dataset.scheme === schemeName);
    });
    renderActiveViewport();
  }

  function zoomActiveViewport(factor) {
    const engine = getActiveEngine();
    if (engine) engine.zoomBy(factor);
  }

  function toggleTurntable() {
    turntableActive = !turntableActive;
    const btn = document.getElementById('turntableBtn');
    if (btn) btn.classList.toggle('active', turntableActive);

    if (turntableActive) {
      const step = () => {
        if (!turntableActive) return;
        const engine = getActiveEngine();
        if (engine && !engine.isDragging) {
          engine.rotY += 0.012;
          engine.render();
        }
        turntableRaf = requestAnimationFrame(step);
      };
      turntableRaf = requestAnimationFrame(step);
    } else if (turntableRaf) {
      cancelAnimationFrame(turntableRaf);
      turntableRaf = null;
    }
  }

  function resetCamera() {
    if (turntableActive) {
      turntableActive = false;
      const btn = document.getElementById('turntableBtn');
      if (btn) btn.classList.remove('active');
      if (turntableRaf) {
        cancelAnimationFrame(turntableRaf);
        turntableRaf = null;
      }
    }
    const active = getActiveEngine();
    for (const eng of [networkEngine, surfaceEngine, raytraceEngine]) {
      if (eng) eng.resetCamera(eng === active);
    }
  }

  function downloadRenderImage() {
    const ds = SESSION_DATASETS[activeDatasetKey];
    const staticImg = document.getElementById('raytraceStaticImg');
    const rayCanvas = document.getElementById('raytrace-canvas');
    const surfCanvas = document.getElementById('surface-canvas');
    const netCanvas = document.getElementById('network-canvas');
    let url = '';
    if (activeViewTab === '3d' && surfCanvas) {
      url = surfCanvas.toDataURL('image/png');
    } else if (activeViewTab === 'raytrace' && staticImg && staticImg.getAttribute('src')) {
      url = staticImg.getAttribute('src');
    } else if (activeViewTab === 'raytrace' && rayCanvas) {
      url = rayCanvas.toDataURL('image/png');
    } else if (netCanvas) {
      url = netCanvas.toDataURL('image/png');
    }
    if (!url) return;
    const a = document.createElement('a');
    a.href = url;
    a.download = `${ds ? ds.filename : 'structure'}_${activeViewTab}_render.png`;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
  }

  function downloadCoordinates() {
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds) return;
    const blob = new Blob([ds.raw], { type: 'text/plain;charset=utf-8' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = ds.filename;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);
  }

  function shellQuotePosix(arg) {
    const str = String(arg);
    if (/^[A-Za-z0-9_./:-]+$/.test(str)) return str;
    return `'${str.replace(/'/g, "'\\''")}'`;
  }

  function copyPyMolScript() {
    const ds = SESSION_DATASETS[activeDatasetKey];
    if (!ds) return;
    const cmd = `uv run scripts/pymol_runner.py --recipe ${shellQuotePosix(ds.recipe)} --structure ${shellQuotePosix(ds.path)}`;
    const btn = document.getElementById('copyCmdBtn');
    const showStatus = (label) => {
      if (!btn) return;
      btn.textContent = label;
      setTimeout(() => { btn.textContent = 'Copy CLI Command'; }, 1800);
    };
    const fallbackCopy = () => {
      try {
        const ta = document.createElement('textarea');
        ta.value = cmd;
        ta.setAttribute('readonly', '');
        ta.style.position = 'fixed';
        ta.style.opacity = '0';
        document.body.appendChild(ta);
        ta.select();
        const ok = document.execCommand('copy');
        document.body.removeChild(ta);
        showStatus(ok ? 'Command Copied' : 'Copy Unavailable');
      } catch (_err) {
        showStatus('Copy Unavailable');
      }
    };
    if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
      navigator.clipboard.writeText(cmd).then(() => showStatus('Command Copied')).catch(fallbackCopy);
    } else {
      fallbackCopy();
    }
  }

  /* Interactive Hover & Click on Profile Chart, Contact Matrix, and Residue Table */
  function setupChartInteractions() {
    const profileCanvas = document.getElementById('profile-canvas');
    const profileReadout = document.getElementById('profileHoverReadout');
    const getProfileResidue = (clientX) => {
      if (!cachedProfileState) return null;
      const rect = profileCanvas.getBoundingClientRect();
      const mx = clientX - rect.left;
      const { residues, padL, plotW, slotW } = cachedProfileState;
      if (mx < padL || mx > padL + plotW) return null;
      const idx = Math.min(residues.length - 1, Math.floor((mx - padL) / slotW));
      return residues[idx] || null;
    };

    profileCanvas.addEventListener('mousemove', (e) => {
      const r = getProfileResidue(e.clientX);
      if (r) {
        profileReadout.textContent =
          `${r.resn} ${r.chain}${r.resLabel ?? r.resi} (${r.ss}) · Mean B: ${r.meanB} Å² · Spatial Contacts (<8Å): ${r.contacts}`;
      }
    });
    profileCanvas.addEventListener('click', (e) => {
      const r = getProfileResidue(e.clientX);
      if (r) selectResidue(r.key);
    });

    const matrixCanvas = document.getElementById('matrix-canvas');
    const matrixReadout = document.getElementById('matrixHoverReadout');
    matrixCanvas.addEventListener('mousemove', (e) => {
      if (!cachedMatrixState) return;
      const rect = matrixCanvas.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const { residues, offsetX, offsetY, size, cellS } = cachedMatrixState;
      if (mx >= offsetX && mx <= offsetX + size && my >= offsetY && my <= offsetY + size) {
        const j = Math.min(residues.length - 1, Math.floor((mx - offsetX) / cellS));
        const i = Math.min(residues.length - 1, Math.floor((my - offsetY) / cellS));
        const r1 = residues[i];
        const r2 = residues[j];
        const dist = Math.hypot(r1.x - r2.x, r1.y - r2.y, r1.z - r2.z);
        matrixReadout.textContent =
          `${r1.resn}${r1.resLabel ?? r1.resi} (${r1.chain}) ↔ ${r2.resn}${r2.resLabel ?? r2.resi} (${r2.chain}) : ${dist.toFixed(2)} Å`;
      }
    });

    document.getElementById('residueTableBody').addEventListener('click', (e) => {
      const row = e.target.closest('tr[data-res-key]');
      if (row) selectResidue(row.dataset.resKey);
    });
  }

  window.addEventListener('DOMContentLoaded', () => {
    applyThemeMode(getSavedThemeMode(), { persist: false, refresh: false });
    document.getElementById('datasetSelect').addEventListener('change', (e) => {
      activeDatasetKey = e.target.value;
      selectedResidueKey = null;
      confidenceFilterTier = null;
      document.getElementById('selectedResidueBadge').textContent = 'All Residues';
      document.getElementById('residueFilterInput').value = '';
      syncConfidenceFilterButtons();
      renderActiveDataset();
    });
    document.getElementById('residueFilterInput').addEventListener('input', () => {
      const ds = SESSION_DATASETS[activeDatasetKey];
      if (ds && ds.residues) populateResidueTable(ds.residues);
    });
    setupChartInteractions();
    renderActiveDataset();
    window.addEventListener('resize', () => {
      if (resizeRaf) return;
      resizeRaf = requestAnimationFrame(() => {
        resizeRaf = null;
        const engine = getActiveEngine();
        if (engine) engine.resize();
        refreshVisualizations();
      });
    });
  });"""


def build_dashboard_html(
    structure_path: str,
    png_path: str,
    pse_path: str,
    recipe: str,
    extra_metrics: dict = None,
) -> str:
    if extra_metrics is not None and not isinstance(extra_metrics, dict):
        raise ValueError("extra_metrics must be a JSON object (dict) or None.")

    val_data, b_dist, geom, coord_content, was_truncated = _analyze_structure_single_pass(structure_path)
    b64_png = get_base64_image(png_path)
    filename = os.path.basename(structure_path)
    safe_pse_display = _to_safe_display_path(pse_path) if pse_path else ""

    metrics = extra_metrics or {}
    rmsd_val = _parse_optional_float(metrics.get("rmsd"), "rmsd")
    distance_val = _parse_optional_float(metrics.get("distance"), "distance")

    datasets = collect_session_datasets(
        structure_path,
        recipe,
        val_data=val_data,
        b_dist=b_dist,
        geom=geom,
        truncated=was_truncated,
    )
    datasets_json = _safe_json_for_script(datasets)
    coords_json = _safe_json_for_script(coord_content)
    dashboard_js = (
        _DASHBOARD_JS
        .replace("__CIF_STOP_PREFIXES__", _safe_json_for_script(list(CIF_STOP_PREFIXES)))
        .replace("__ACTIVE_DATASET_KEY__", _safe_json_for_script(filename))
    )

    esc_filename = html.escape(filename, quote=True)
    esc_recipe = html.escape(str(recipe), quote=True)
    esc_format = html.escape(str(val_data["format"]), quote=True)
    esc_chains = html.escape(", ".join(val_data["chains"]), quote=True)
    esc_ligands = html.escape(", ".join(val_data["detected_ligands"]), quote=True) if val_data["detected_ligands"] else "None"
    esc_pse = html.escape(safe_pse_display, quote=True)

    if b_dist["very_low"] > 0:
        anomaly_banner_html = (
            f'<span class="critical-indicator" id="criticalIndicator">'
            f'{b_dist["very_low"]} Critical Low-Confidence Atoms (&lt;50 pLDDT)'
            f'</span>'
        )
    else:
        anomaly_banner_html = '<span class="critical-indicator hidden" id="criticalIndicator"></span>'

    truncation_banner_html = (
        '<span class="critical-indicator" id="truncationIndicator">'
        'Preview truncated to first 5,000 coordinate lines'
        '</span>'
        if was_truncated
        else ""
    )

    dataset_options_html = "\n".join(
        f'<option value="{html.escape(name, quote=True)}" {"selected" if name == filename else ""}>'
        f'{html.escape(name, quote=True)} ({html.escape(str(ds["validation"]["format"]), quote=True)} · {ds["validation"]["total_atoms"]} atoms)</option>'
        for name, ds in datasets.items()
    )

    raytrace_static_ref_html = (
        f'<img id="raytraceStaticImg" src="{b64_png}" alt="PyMOL Ray-Traced Render" '
        f'style="display:none; position:absolute; inset:0; width:100%; height:100%; object-fit:contain; background:var(--bg-surface);">'
        if b64_png
        else ""
    )

    extra_param_rows = []
    if esc_pse:
        extra_param_rows.append(f'<tr><td>PyMOL Session</td><td class="text-right" id="paramPse">{esc_pse}</td></tr>')
    if rmsd_val is not None:
        extra_param_rows.append(f'<tr><td>Superposition RMSD</td><td class="text-right">{rmsd_val:.3f} &Aring;</td></tr>')
    if distance_val is not None:
        extra_param_rows.append(f'<tr><td>Interatomic Distance</td><td class="text-right">{distance_val:.3f} &Aring;</td></tr>')
    extra_param_rows_html = "\n            ".join(extra_param_rows)

    return f"""<!DOCTYPE html>
<html lang="en" data-theme="dark">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <meta name="description" content="Macromolecular Structural Evaluation Dashboard for {esc_filename}">
  <title>Structural Evaluation Dashboard — {esc_filename}</title>
  <script>
{_HEAD_THEME_SCRIPT}
  </script>
  <link rel="preconnect" href="https://fonts.googleapis.com">
  <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
  <link href="https://fonts.googleapis.com/css2?family=DM+Sans:ital,opsz,wght@0,9..40,400..700;1,9..40,400..700&family=IBM+Plex+Mono:wght@400;500;600&display=swap" rel="stylesheet">
  <style>
{_DASHBOARD_CSS}
  </style>
</head>
<body>

<div class="dashboard-shell">
  <!-- Header Bar -->
  <header class="top-bar">
    <div class="title-group">
      <div class="title-row">
        <h1 id="headerFilename">{esc_filename}</h1>
        {anomaly_banner_html}
        {truncation_banner_html}
      </div>
      <div class="subtitle-meta" id="headerMeta">
        Format: {esc_format} · Recipe: {esc_recipe} · {val_data['total_atoms']} Atoms · Chain {esc_chains}
      </div>
    </div>

    <div class="header-actions">
      <label for="datasetSelect" class="control-caption">Structure</label>
      <select id="datasetSelect" class="structure-select" aria-label="Select coordinate dataset">
        {dataset_options_html}
      </select>
      <div id="themeSelector" class="theme-selector" role="group" aria-label="Color theme">
        <button type="button" id="themeBtnLight" class="theme-selector-btn" data-theme="light" title="Light theme" aria-label="Light theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <circle cx="12" cy="12" r="4"></circle>
            <path d="M12 2v2M12 20v2M4.93 4.93l1.41 1.41M17.66 17.66l1.41 1.41M2 12h2M20 12h2M4.93 19.07l1.41-1.41M17.66 6.34l1.41-1.41"></path>
          </svg>
        </button>
        <button type="button" id="themeBtnDark" class="theme-selector-btn" data-theme="dark" title="Dark theme" aria-label="Dark theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <path d="M21 12.79A9 9 0 1 1 11.21 3 7 7 0 0 0 21 12.79z"></path>
          </svg>
        </button>
        <button type="button" id="themeBtnSystem" class="theme-selector-btn" data-theme="system" title="System theme" aria-label="System theme" aria-pressed="false">
          <svg viewBox="0 0 24 24" aria-hidden="true">
            <rect x="2" y="3" width="20" height="14" rx="2"></rect>
            <path d="M8 21h8M12 17v4"></path>
          </svg>
        </button>
      </div>
    </div>
  </header>

  <!-- Flat KPI Strip -->
  <section class="kpi-bento-row" aria-label="Key Structural Metrics">
    <div class="kpi-cell">
      <div class="kpi-label">Total Atoms</div>
      <div class="kpi-value" id="kpiTotalAtoms">{val_data['total_atoms']}</div>
      <div class="kpi-sub" id="kpiAtomBreakdown">{val_data['polymer_atoms']} polymer / {val_data['hetero_atoms']} hetero</div>
    </div>
    <div class="kpi-cell">
      <div class="kpi-label">Polypeptide Chains</div>
      <div class="kpi-value" id="kpiChainCount">{len(val_data['chains'])}</div>
      <div class="kpi-sub" id="kpiChainList">Chains: {esc_chains}</div>
    </div>
    <div class="kpi-cell">
      <div class="kpi-label">Residue Count</div>
      <div class="kpi-value" id="kpiResidueCount">{val_data['unique_residues']}</div>
      <div class="kpi-sub" id="kpiMeanB">Mean B-Factor: {b_dist['mean_b']} &Aring;&sup2;</div>
    </div>
    <div class="kpi-cell">
      <div class="kpi-label">Radius of Gyration</div>
      <div class="kpi-value" id="kpiRg">{geom['rg']} &Aring;</div>
      <div class="kpi-sub" id="kpiSpan">C&alpha; Span: {geom['span']} &Aring;</div>
    </div>
    <div class="kpi-cell">
      <div class="kpi-label">Detected Ligands</div>
      <div class="kpi-value" id="kpiLigandCount">{len(val_data['detected_ligands'])}</div>
      <div class="kpi-sub" id="kpiLigandNames">{esc_ligands} · Models: {val_data['model_count']}</div>
    </div>
  </section>

  <!-- Primary Bento Workspace -->
  <div class="bento-grid">
    <!-- Left Cell: 3D Structural Data Diagram & Relationship Node Map -->
    <section class="bento-cell" aria-label="Structural Data Diagram">
      <div class="cell-header">
        <div>
          <h2 class="cell-title">Structural Data Diagram</h2>
          <div class="cell-meta" id="viewportSubtitle">Interactive 3D coordinates and spatial residue connectivity</div>
        </div>
        <div class="btn-group" id="viewModeGroup">
          <button type="button" class="ui-btn active" data-view="network" onclick="switchView('network')">Interactive Relationship Node Map</button>
          <button type="button" class="ui-btn" data-view="3d" onclick="switchView('3d')">3D Molecular Surface</button>
          <button type="button" class="ui-btn" data-view="raytrace" onclick="switchView('raytrace')">Ray-Traced Render</button>
        </div>
      </div>

      <div class="viewport-stage">
        <!-- Pane 1: Native Interactive 3D Relationship Node Map Canvas -->
        <div id="viewNetwork" class="viewport-pane active">
          <canvas id="network-canvas"></canvas>
          <div class="viewport-hud" id="networkHud">
            Drag: Rotate 3D · Scroll: Zoom · Double-Click or Reset View: Original Size &amp; Position
          </div>
        </div>

        <!-- Pane 2: Interactive 3D Molecular Surface Viewport -->
        <div id="view3d" class="viewport-pane">
          <div id="mol-container">
            <canvas id="surface-canvas"></canvas>
            <div class="viewport-hud" id="surfaceHud">
              3D Molecular Surface (VDW Envelope) · Drag: Rotate 3D · Scroll: Zoom · Reset View: Original Size &amp; Position
            </div>
          </div>
        </div>

        <!-- Pane 3: Interactive 3D Ray-Traced Shader Viewport -->
        <div id="viewRaytrace" class="viewport-pane">
          <canvas id="raytrace-canvas"></canvas>
          <div class="viewport-hud" id="raytraceHud">
            Ray-Traced 3D Shader · Drag: Rotate 3D · Scroll: Zoom · Reset View: Original Size &amp; Position
          </div>
          {raytrace_static_ref_html}
        </div>
      </div>

      <div class="controls-bar">
        <div class="control-cluster">
          <span class="control-caption">Representation</span>
          <div id="styleGroup" class="btn-group">
            <button type="button" class="ui-btn active" data-style="cartoon" onclick="setStyle('cartoon')">Cartoon</button>
            <button type="button" class="ui-btn" data-style="stick" onclick="setStyle('stick')">Sticks</button>
            <button type="button" class="ui-btn" data-style="sphere" onclick="setStyle('sphere')">Spheres</button>
            <button type="button" class="ui-btn" data-style="surface" onclick="setStyle('surface')">Surface</button>
          </div>
        </div>

        <div class="control-cluster">
          <span class="control-caption">Color Palette</span>
          <div id="colorGroup" class="btn-group">
            <button type="button" class="ui-btn active" data-scheme="plddt" onclick="setColorScheme('plddt')">Confidence Tier</button>
            <button type="button" class="ui-btn" data-scheme="ss" onclick="setColorScheme('ss')">Secondary Structure</button>
            <button type="button" class="ui-btn" data-scheme="chain" onclick="setColorScheme('chain')">Chain Group</button>
            <button type="button" class="ui-btn" data-scheme="spectrum" onclick="setColorScheme('spectrum')">Sequence Gradient</button>
          </div>
        </div>

        <div class="control-cluster">
          <span class="control-caption">Camera</span>
          <div class="btn-group">
            <button type="button" class="ui-btn" onclick="zoomActiveViewport(1.18)" title="Zoom In">Zoom +</button>
            <button type="button" class="ui-btn" onclick="zoomActiveViewport(0.84)" title="Zoom Out">Zoom &minus;</button>
            <button type="button" class="ui-btn" id="turntableBtn" onclick="toggleTurntable()" title="Toggle 3D Auto-Rotation">Auto-Rotate</button>
            <button type="button" class="ui-btn" id="controlBarResetBtn" onclick="resetCamera()" title="Return view to original size and position">&#x21BA; Reset View</button>
          </div>
        </div>
      </div>
    </section>

    <!-- Right Cell: Confidence Distribution, Structural Parameters & Exports -->
    <aside class="bento-cell" aria-label="Confidence Distribution and Structural Parameters">
      <div class="cell-header">
        <h2 class="cell-title">Confidence Distribution (pLDDT)</h2>
        <span class="cell-meta" id="plddtRangeMeta">Range: {b_dist['min_b']} – {b_dist['max_b']} &Aring;&sup2;</span>
      </div>

      <div class="cell-section">
        <div class="plddt-list">
          <button type="button" class="plddt-item" data-tier="vh" aria-pressed="false" onclick="filterByConfidence('vh')" title="Filter Very High Confidence Residues">
            <div class="plddt-row-header">
              <span class="plddt-tier-name"><span class="tier-dot" style="background-color: var(--viz-emerald);"></span>Very High (&ge; 90)</span>
              <span class="plddt-tier-stats" id="plddtStatVh">{b_dist['very_high_pct']}% ({b_dist['very_high']} atoms)</span>
            </div>
            <div class="plddt-track">
              <div class="plddt-fill" id="plddtBarVh" style="background-color: var(--viz-emerald); width: {b_dist['very_high_pct']}%;"></div>
            </div>
          </button>

          <button type="button" class="plddt-item" data-tier="conf" aria-pressed="false" onclick="filterByConfidence('conf')" title="Filter Confident Residues">
            <div class="plddt-row-header">
              <span class="plddt-tier-name"><span class="tier-dot" style="background-color: var(--viz-teal);"></span>Confident (70 – 90)</span>
              <span class="plddt-tier-stats" id="plddtStatConf">{b_dist['confident_pct']}% ({b_dist['confident']} atoms)</span>
            </div>
            <div class="plddt-track">
              <div class="plddt-fill" id="plddtBarConf" style="background-color: var(--viz-teal); width: {b_dist['confident_pct']}%;"></div>
            </div>
          </button>

          <button type="button" class="plddt-item" data-tier="low" aria-pressed="false" onclick="filterByConfidence('low')" title="Filter Low Confidence Residues">
            <div class="plddt-row-header">
              <span class="plddt-tier-name"><span class="tier-dot" style="background-color: var(--viz-amber);"></span>Low (50 – 70)</span>
              <span class="plddt-tier-stats" id="plddtStatLow">{b_dist['low_pct']}% ({b_dist['low']} atoms)</span>
            </div>
            <div class="plddt-track">
              <div class="plddt-fill" id="plddtBarLow" style="background-color: var(--viz-amber); width: {b_dist['low_pct']}%;"></div>
            </div>
          </button>

          <button type="button" class="plddt-item" data-tier="vl" aria-pressed="false" onclick="filterByConfidence('vl')" title="Filter Critical Low-Confidence Anomalies">
            <div class="plddt-row-header">
              <span class="plddt-tier-name"><span class="tier-dot" style="background-color: var(--viz-rose);"></span>Critical Anomaly (&lt; 50)</span>
              <span class="plddt-tier-stats" id="plddtStatVl">{b_dist['very_low_pct']}% ({b_dist['very_low']} atoms)</span>
            </div>
            <div class="plddt-track">
              <div class="plddt-fill" id="plddtBarVl" style="background-color: var(--viz-rose); width: {b_dist['very_low_pct']}%;"></div>
            </div>
          </button>
        </div>
      </div>

      <hr class="cell-divider">

      <div class="cell-header">
        <h2 class="cell-title">Structural Parameters</h2>
        <span class="cell-meta" id="selectedResidueBadge">All Residues</span>
      </div>

      <div class="cell-section" style="padding-top: 8px; padding-bottom: 8px;">
        <table class="mono-table" aria-label="Structural Parameters Table">
          <tbody>
            <tr>
              <th>Parameter</th>
              <th class="text-right">Value</th>
            </tr>
            <tr>
              <td>Applied Recipe</td>
              <td class="text-right" id="paramRecipe">{esc_recipe}</td>
            </tr>
            <tr>
              <td>Coordinate Format</td>
              <td class="text-right" id="paramFormat">{esc_format}{' (.gz)' if val_data['is_compressed'] else ''}</td>
            </tr>
            <tr>
              <td>Intramolecular C&alpha; Contacts (&lt;8&Aring;)</td>
              <td class="text-right" id="paramContacts">{geom['contacts']} pairs</td>
            </tr>
            <tr>
              <td>CONECT Valence Records</td>
              <td class="text-right" id="paramConect">{'Present' if val_data['has_conect'] else 'None'}</td>
            </tr>
            {extra_param_rows_html}
          </tbody>
        </table>
      </div>

      <hr class="cell-divider">

      <div class="cell-section" style="margin-top: auto;">
        <div class="export-row">
          <button type="button" onclick="downloadRenderImage()" class="ui-btn ui-btn-primary">Download PNG Render</button>
          <button type="button" onclick="downloadCoordinates()" class="ui-btn">Export Coordinates</button>
          <button type="button" onclick="copyPyMolScript()" class="ui-btn" id="copyCmdBtn">Copy CLI Command</button>
        </div>
      </div>
    </aside>
  </div>

  <!-- Secondary Visualization Row: Sequence Profile Chart & Pairwise Contact Matrix -->
  <div class="viz-split-grid">
    <!-- Sequence B-Factor & Connectivity Profile -->
    <section class="bento-cell" aria-label="Sequence Confidence Profile">
      <div class="cell-header">
        <div>
          <h2 class="cell-title">Sequence B-Factor &amp; Spatial Density Profile</h2>
          <div class="cell-meta" id="profileHoverReadout">Hover or click bars to inspect individual residue metrics</div>
        </div>
      </div>
      <div class="chart-stage">
        <canvas id="profile-canvas"></canvas>
      </div>
      <div class="legend-strip">
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-emerald);"></span>&ge;90 Very High</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-teal);"></span>70–89 Confident</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-amber);"></span>50–69 Low</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-rose);"></span>&lt;50 Critical</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-indigo);"></span>C&alpha; Neighbor Density</span>
      </div>
    </section>

    <!-- C-alpha Pairwise Distance & Contact Heatmap -->
    <section class="bento-cell" aria-label="Pairwise Residue Distance Matrix">
      <div class="cell-header">
        <div>
          <h2 class="cell-title">Residue C&alpha; Distance Matrix</h2>
          <div class="cell-meta" id="matrixHoverReadout">Pairwise Euclidean distance (&Aring;) across polypeptide chain</div>
        </div>
      </div>
      <div class="chart-stage">
        <canvas id="matrix-canvas"></canvas>
      </div>
      <div class="legend-strip">
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-rose);"></span>&lt;6 &Aring; Tight Contact</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-teal);"></span>6–12 &Aring; Proximal</span>
        <span class="legend-item"><span class="swatch" style="background-color: var(--viz-indigo);"></span>12–22 &Aring; Intermediate</span>
        <span class="legend-item"><span class="swatch" style="border: 1px solid var(--border-color);"></span>&gt;22 &Aring; Distal</span>
      </div>
    </section>
  </div>

  <!-- Bottom Full-Width Bento Cell: Monospaced Residue Coordinates & Metrics Table -->
  <section class="bento-cell bento-span-full" aria-label="Residue Coordinate Table">
    <div class="cell-header">
      <div>
        <h2 class="cell-title">Residue Coordinates &amp; Confidence Metrics</h2>
        <div class="cell-meta" id="tableSummaryMeta">Showing all residues parsed from coordinate records</div>
      </div>
      <div class="control-cluster">
        <input type="text" id="residueFilterInput" class="filter-input" placeholder="Filter resn, chain, or class..." aria-label="Filter residues">
        <button type="button" class="ui-btn" onclick="clearResidueFilter()">Reset Filter</button>
      </div>
    </div>
    <div class="table-scroll">
      <table class="mono-table" id="residueTable">
        <thead>
          <tr>
            <th>Residue</th>
            <th>Chain</th>
            <th>Secondary Class</th>
            <th class="text-right">Atoms</th>
            <th class="text-right">C&alpha; X (&Aring;)</th>
            <th class="text-right">C&alpha; Y (&Aring;)</th>
            <th class="text-right">C&alpha; Z (&Aring;)</th>
            <th class="text-right">Mean B (&Aring;&sup2;)</th>
            <th class="text-right">Contacts (&lt;8&Aring;)</th>
            <th>Status</th>
          </tr>
        </thead>
        <tbody id="residueTableBody"></tbody>
      </table>
    </div>
  </section>
</div>

<!-- Embedded Raw Structure Coordinates (JSON-escaped for XSS safety) -->
<script type="application/json" id="structure-coords">{coords_json}</script>

<!-- Embedded Session Datasets -->
<script type="application/json" id="session-datasets">{datasets_json}</script>

<script>
{dashboard_js}
</script>

</body>
</html>
"""


def _require_nonempty_path(raw_value: str, flag_name: str) -> str:
    if not raw_value or not raw_value.strip():
        raise ValueError(f"{flag_name} path cannot be empty.")
    return os.path.expanduser(raw_value)


def _require_existing_file(raw_value: str, flag_name: str) -> str:
    expanded = _require_nonempty_path(raw_value, flag_name)
    if not os.path.isfile(expanded):
        raise FileNotFoundError(f"{flag_name} file not found: {raw_value!r}")
    return expanded


def main():
    parser = argparse.ArgumentParser(description="Generate interactive dashboard for pymol-visualize skill.")
    parser.add_argument("--structure", required=True, help="Input coordinate structure file")
    parser.add_argument("--png", default=None, help="Optional path to rendered PNG")
    parser.add_argument("--pse", default=None, help="Optional path to saved PSE session")
    parser.add_argument("--recipe", default="secondary_structure", help="Recipe used for visualization")
    parser.add_argument("--metrics", default=None, help="Optional JSON file with extra metrics")
    parser.add_argument("--output", default="ui/dashboard.html", help="Path for output HTML dashboard")
    args = parser.parse_args()

    try:
        out_path = _require_nonempty_path(args.output, "--output")

        extra_metrics = None
        if args.metrics is not None:
            metrics_path = _require_existing_file(args.metrics, "--metrics")
            with open(metrics_path, "r", encoding="utf-8-sig") as f:
                extra_metrics = json.load(f)
            if not isinstance(extra_metrics, dict):
                raise ValueError("--metrics JSON must be an object.")

        png_path = _require_existing_file(args.png, "--png") if args.png is not None else ""
        pse_path = _require_nonempty_path(args.pse, "--pse") if args.pse is not None else ""

        html_content = build_dashboard_html(
            structure_path=args.structure,
            png_path=png_path,
            pse_path=pse_path,
            recipe=args.recipe,
            extra_metrics=extra_metrics,
        )

        write_text_atomic(out_path, html_content)

        print(f"Dashboard successfully generated at: {out_path}")
        sys.exit(0)
    except Exception as exc:
        sys.stderr.write(f"Error: {exc}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
