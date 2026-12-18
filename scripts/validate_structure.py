#!/usr/bin/env python3
"""
validate_structure.py
Pre-flight validator for macromolecular structure files (PDB and mmCIF).
Supports standard and gzip-compressed coordinates (.pdb, .pdb.gz, .cif, .cif.gz, .mmcif, .mmcif.gz).
Performs rapid sanity checks, atom counting, chain discovery, and multi-state detection
prior to heavy rendering or visualization workflows.
"""

import argparse
import contextlib
import gzip
import json
import os
import stat
import sys
import tempfile
from typing import NamedTuple


WATER_RESNS = frozenset({"HOH", "WAT", "H2O", "DOD"})
CIF_STOP_PREFIXES = ("#", "data_", "save_", "global_", "stop_", ";")
CIF_MISSING_VALUES = frozenset({"", ".", "?"})
_CIF_STOP_LEAD_CHARS = frozenset({"#", ";", "_"})


class _CifColumns(NamedTuple):
    group: int
    asym: int
    seq: int
    icode: int
    comp: int
    model: int


def normalize_cwd_relative_path(path_str: str, *, basename_if_outside: bool = False) -> str:
    """Returns a CWD-relative path when inside CWD, otherwise the expanded path or basename."""
    expanded = os.path.abspath(os.path.expanduser(path_str))
    cwd = os.path.abspath(os.getcwd())
    try:
        if os.path.commonpath([expanded, cwd]) == cwd:
            return os.path.relpath(expanded, cwd)
    except ValueError:
        pass
    return os.path.basename(expanded) if basename_if_outside else expanded


def write_text_atomic(path: str, content: str, *, mode: int | None = None) -> None:
    """Atomically writes UTF-8 text via a same-directory temp file (Windows-safe)."""
    parent_dir = os.path.dirname(path) or "."
    os.makedirs(parent_dir, exist_ok=True)
    target_mode = mode
    if target_mode is None:
        try:
            target_mode = stat.S_IMODE(os.stat(path).st_mode)
        except OSError:
            target_mode = 0o644
    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=parent_dir,
            prefix=".tmp_",
            delete=False,
        ) as tmp_file:
            tmp_path = tmp_file.name
            tmp_file.write(content)
        with contextlib.suppress(OSError):
            os.chmod(tmp_path, target_mode)
        os.replace(tmp_path, path)
        tmp_path = None
    finally:
        if tmp_path:
            with contextlib.suppress(OSError):
                os.unlink(tmp_path)


def _open_coordinate_file(file_path: str):
    """
    Opens coordinate file, transparently decompressing gzip and stripping UTF-8 BOM if needed.
    """
    expanded_path = os.path.expanduser(file_path)
    try:
        st = os.stat(expanded_path)
    except FileNotFoundError:
        raise FileNotFoundError(f"Coordinate file not found: {expanded_path}") from None
    if not stat.S_ISREG(st.st_mode):
        raise ValueError(f"Coordinate path is not a file: {expanded_path}")
    if st.st_size == 0:
        raise ValueError(f"Coordinate file is empty: {expanded_path}")

    if expanded_path.lower().endswith(".gz"):
        return gzip.open(expanded_path, "rt", encoding="utf-8-sig", errors="replace")
    return open(expanded_path, "r", encoding="utf-8-sig", errors="replace")


def _build_validation_result(
    file_path: str,
    fmt: str,
    polymer_atoms: int,
    hetero_atoms: int,
    unique_residues: int,
    chains: set[str],
    ligands: set[str],
    raw_model_count: int,
    has_conect: bool,
) -> dict:
    model_count = max(raw_model_count, 1)
    return {
        "file_path": file_path,
        "format": fmt,
        "is_compressed": file_path.lower().endswith(".gz"),
        "valid": True,
        "total_atoms": polymer_atoms + hetero_atoms,
        "polymer_atoms": polymer_atoms,
        "hetero_atoms": hetero_atoms,
        "unique_residues": unique_residues,
        "chains": sorted(chains),
        "detected_ligands": sorted(ligands),
        "model_count": model_count,
        "is_multi_state": model_count > 1,
        "has_conect": has_conect,
    }


def _iter_cif_rows_from_lines(lines):
    """Yields (col_index, tokens) for each data row inside mmCIF _atom_site loops."""
    headers: list[str] = []
    col_index: dict[str, int] | None = None

    for line in lines:
        tokens = line.split()
        if not tokens:
            continue

        first = tokens[0]
        if first == "loop_":
            headers = []
            col_index = None
            continue

        if first.startswith("_atom_site."):
            if col_index is not None:
                headers = []
                col_index = None
            headers.append(first)
            continue

        if not headers:
            continue

        if first[0] in _CIF_STOP_LEAD_CHARS or first.startswith(CIF_STOP_PREFIXES):
            headers = []
            col_index = None
            continue

        if len(tokens) < len(headers):
            continue

        if col_index is None:
            col_index = {h: idx for idx, h in enumerate(headers)}
        yield col_index, tokens


def _iter_cif_atom_site_rows(file_path: str):
    """Yields (col_index, tokens) for each data row inside mmCIF _atom_site loops."""
    with _open_coordinate_file(file_path) as f:
        yield from _iter_cif_rows_from_lines(f)


def _format_from_extension(file_path: str) -> str | None:
    """Returns 'mmCIF' or 'PDB' from filename extension, or None when sniffing is needed."""
    expanded_path = os.path.expanduser(file_path)
    clean_path = expanded_path[:-3] if expanded_path.lower().endswith(".gz") else expanded_path
    ext = os.path.splitext(clean_path)[1].lower()
    if ext in {".cif", ".mmcif"}:
        return "mmCIF"
    if ext in {".pdb", ".ent"}:
        return "PDB"
    return None


def is_coordinate_filename(file_path: str) -> bool:
    """Returns True when file_path has a supported PDB/mmCIF extension (optionally .gz)."""
    return _format_from_extension(file_path) is not None


def _is_cif_file(file_path: str) -> bool:
    by_ext = _format_from_extension(file_path)
    if by_ext is not None:
        return by_ext == "mmCIF"
    # Sniff leading bytes for extensionless or non-standard filenames
    with _open_coordinate_file(file_path) as f:
        first_chunk = f.read(1024)
    return "data_" in first_chunk or "_atom_site" in first_chunk


def inspect_pdb_content(file_path: str) -> dict:
    polymer_atoms = 0
    hetero_atoms = 0
    chains: set[str] = set()
    residues: set[tuple[str, str]] = set()
    ligands: set[str] = set()
    model_count = 0
    has_conect = False
    last_chain = None
    last_res = None

    with _open_coordinate_file(file_path) as f:
        for line in f:
            record = line[:6].strip()
            if record == "MODEL":
                model_count += 1
            elif record == "CONECT":
                has_conect = True
            elif (record == "ATOM" or record == "HETATM") and model_count <= 1:
                chain_id = line[21:22].strip() or "_"
                # Columns 23-27 include the PDB insertion code (col 27) to distinguish residues like 10A/10B.
                resi = line[22:27].strip()
                if chain_id != last_chain:
                    chains.add(chain_id)
                    last_chain = chain_id
                if record == "ATOM":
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

    if polymer_atoms + hetero_atoms == 0:
        raise ValueError(f"No ATOM or HETATM records found in PDB file: {file_path}")

    return _build_validation_result(
        file_path, "PDB", polymer_atoms, hetero_atoms, len(residues), chains, ligands, model_count, has_conect
    )


def _resolve_cif_columns(col: dict[str, int]) -> _CifColumns:
    return _CifColumns(
        group=col.get("_atom_site.group_PDB", -1),
        asym=col.get("_atom_site.auth_asym_id", col.get("_atom_site.label_asym_id", -1)),
        seq=col.get("_atom_site.auth_seq_id", col.get("_atom_site.label_seq_id", -1)),
        icode=col.get("_atom_site.pdbx_PDB_ins_code", -1),
        comp=col.get("_atom_site.auth_comp_id", col.get("_atom_site.label_comp_id", -1)),
        model=col.get("_atom_site.pdbx_PDB_model_num", -1),
    )


def _cif_field(tokens: list[str], idx: int, default: str) -> str:
    return tokens[idx] if idx >= 0 else default


def inspect_cif_content(file_path: str) -> dict:
    polymer_atoms = 0
    hetero_atoms = 0
    chains: set[str] = set()
    residues: set[tuple[str, str]] = set()
    ligands: set[str] = set()
    models: set[str] = set()
    first_model = None
    last_col_index = None
    cols = _CifColumns(-1, -1, -1, -1, -1, -1)
    last_chain = None
    last_res = None

    for col_index, tokens in _iter_cif_atom_site_rows(file_path):
        if col_index is not last_col_index:
            cols = _resolve_cif_columns(col_index)
            last_col_index = col_index

        model_val = _cif_field(tokens, cols.model, "")
        if model_val not in CIF_MISSING_VALUES:
            models.add(model_val)
            if first_model is None:
                first_model = model_val
            elif model_val != first_model:
                continue

        grp_val = _cif_field(tokens, cols.group, "ATOM")
        chain_val = _cif_field(tokens, cols.asym, "A")
        if chain_val in CIF_MISSING_VALUES:
            chain_val = "_"
        seq_val = tokens[cols.seq] if cols.seq >= 0 else str(polymer_atoms + hetero_atoms + 1)
        icode_val = _cif_field(tokens, cols.icode, "")
        if icode_val not in CIF_MISSING_VALUES:
            seq_val = f"{seq_val}{icode_val}"
        comp_val = _cif_field(tokens, cols.comp, "")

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

    if polymer_atoms + hetero_atoms == 0:
        raise ValueError(f"No valid _atom_site records parsed from CIF file: {file_path}")

    return _build_validation_result(
        file_path, "mmCIF", polymer_atoms, hetero_atoms, len(residues), chains, ligands, len(models), False
    )


def validate_structure(file_path: str) -> dict:
    if _is_cif_file(file_path):
        return inspect_cif_content(file_path)
    return inspect_pdb_content(file_path)


def main():
    parser = argparse.ArgumentParser(description="Pre-flight validation for PDB and mmCIF coordinate files.")
    parser.add_argument("structure", help="Path to input coordinate file (supports .pdb, .cif, .gz)")
    parser.add_argument("--json", action="store_true", help="Output results in JSON format")
    args = parser.parse_args()

    try:
        results = validate_structure(args.structure)
        if args.json:
            print(json.dumps(results, indent=2))
        else:
            print(f"Validation successful: {results['file_path']}")
            print(f" - Format: {results['format']} (compressed: {results['is_compressed']})")
            print(f" - Total atoms: {results['total_atoms']}")
            print(f" - Unique residues: {results['unique_residues']}")
            print(f" - Chains: {', '.join(results['chains'])}")
            if results['detected_ligands']:
                print(f" - Ligands: {', '.join(results['detected_ligands'])}")
            print(f" - Multi-state ensemble: {results['is_multi_state']} (models: {results['model_count']})")
        sys.exit(0)
    except Exception as exc:
        sys.stderr.write(f"Validation failed: {exc}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
