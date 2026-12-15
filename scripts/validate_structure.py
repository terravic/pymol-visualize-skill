#!/usr/bin/env python3
"""
validate_structure.py
Pre-flight validator for macromolecular structure files (PDB and mmCIF).
Supports standard and gzip-compressed coordinates (.pdb, .pdb.gz, .cif, .cif.gz, .mmcif, .mmcif.gz).
Performs rapid sanity checks, atom counting, chain discovery, and multi-state detection
prior to heavy rendering or visualization workflows.
"""

import argparse
import gzip
import json
import logging
import os
import stat
import sys

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("validate_structure")


WATER_RESNS = {"HOH", "WAT", "H2O", "DOD"}
CIF_STOP_PREFIXES = ("#", "data_", "save_", "global_", "stop_", ";")
CIF_MISSING_VALUES = frozenset({"", ".", "?"})


def _open_coordinate_file(file_path: str):
    """
    Opens coordinate file, transparently decompressing gzip if needed.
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
        return gzip.open(expanded_path, "rt", encoding="utf-8", errors="replace")
    return open(expanded_path, "r", encoding="utf-8", errors="replace")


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


def _iter_cif_atom_site_rows(file_path: str):
    """Yields (col_index, tokens) for each data row inside mmCIF _atom_site loops."""
    headers: list[str] = []
    col_index: dict[str, int] | None = None

    with _open_coordinate_file(file_path) as f:
        for line in f:
            stripped = line.strip()
            if not stripped:
                continue

            if stripped == "loop_":
                headers = []
                col_index = None
                continue

            if stripped.startswith("_atom_site."):
                if col_index is not None:
                    headers = []
                    col_index = None
                headers.append(stripped)
                continue

            if not headers:
                continue

            if stripped.startswith(CIF_STOP_PREFIXES) or stripped.startswith("_"):
                headers = []
                col_index = None
                continue

            tokens = stripped.split()
            if len(tokens) < len(headers):
                continue

            if col_index is None:
                col_index = {h: idx for idx, h in enumerate(headers)}
            yield col_index, tokens


def _is_cif_file(file_path: str) -> bool:
    expanded_path = os.path.expanduser(file_path)
    clean_path = expanded_path[:-3] if expanded_path.lower().endswith(".gz") else expanded_path
    ext = os.path.splitext(clean_path)[1].lower()
    if ext in {".cif", ".mmcif"}:
        return True
    if ext in {".pdb", ".ent"}:
        return False
    # Sniff leading bytes for extensionless or non-standard filenames
    with _open_coordinate_file(file_path) as f:
        first_chunk = f.read(1024)
    return "data_" in first_chunk or "_atom_site" in first_chunk


def inspect_pdb_content(file_path: str) -> dict:
    polymer_atoms = 0
    hetero_atoms = 0
    chains = set()
    residues = set()
    ligands = set()
    model_count = 0
    has_conect = False

    with _open_coordinate_file(file_path) as f:
        for line in f:
            record = line[:6].strip()
            if record == "MODEL":
                model_count += 1
            elif record == "ATOM" and model_count <= 1:
                polymer_atoms += 1
                chain_id = line[21:22].strip() or "_"
                resi = line[22:27].strip()
                chains.add(chain_id)
                residues.add((chain_id, resi))
            elif record == "HETATM" and model_count <= 1:
                hetero_atoms += 1
                chain_id = line[21:22].strip() or "_"
                resi = line[22:27].strip()
                resn = line[17:20].strip()
                chains.add(chain_id)
                if resn and resn not in WATER_RESNS:
                    ligands.add(resn)
                    residues.add((chain_id, resi))
            elif record == "CONECT":
                has_conect = True

    if polymer_atoms + hetero_atoms == 0:
        raise ValueError(f"No ATOM or HETATM records found in PDB file: {file_path}")

    return _build_validation_result(
        file_path, "PDB", polymer_atoms, hetero_atoms, len(residues), chains, ligands, model_count, has_conect
    )


def _resolve_cif_columns(col: dict[str, int]) -> tuple[int, int, int, int, int, int]:
    return (
        col.get("_atom_site.group_PDB", -1),
        col.get("_atom_site.auth_asym_id", col.get("_atom_site.label_asym_id", -1)),
        col.get("_atom_site.auth_seq_id", col.get("_atom_site.label_seq_id", -1)),
        col.get("_atom_site.pdbx_PDB_ins_code", -1),
        col.get("_atom_site.auth_comp_id", col.get("_atom_site.label_comp_id", -1)),
        col.get("_atom_site.pdbx_PDB_model_num", -1),
    )


def inspect_cif_content(file_path: str) -> dict:
    polymer_atoms = 0
    hetero_atoms = 0
    chains = set()
    residues = set()
    ligands = set()
    models = set()
    first_model = None
    last_col_index = None
    grp_idx = asym_idx = seq_idx = icode_idx = comp_idx = model_idx = -1

    for col_index, tokens in _iter_cif_atom_site_rows(file_path):
        if col_index is not last_col_index:
            grp_idx, asym_idx, seq_idx, icode_idx, comp_idx, model_idx = _resolve_cif_columns(col_index)
            last_col_index = col_index

        model_val = tokens[model_idx] if model_idx >= 0 else ""
        if model_val not in CIF_MISSING_VALUES:
            models.add(model_val)
            if first_model is None:
                first_model = model_val
            if model_val != first_model:
                continue

        grp_val = tokens[grp_idx] if grp_idx >= 0 else "ATOM"
        chain_val = tokens[asym_idx] if asym_idx >= 0 else "A"
        if chain_val in CIF_MISSING_VALUES:
            chain_val = "_"
        seq_val = tokens[seq_idx] if seq_idx >= 0 else str(polymer_atoms + hetero_atoms + 1)
        icode_val = tokens[icode_idx] if icode_idx >= 0 else ""
        if icode_val not in CIF_MISSING_VALUES:
            seq_val = f"{seq_val}{icode_val}"
        comp_val = tokens[comp_idx] if comp_idx >= 0 else ""

        chains.add(chain_val)
        if grp_val == "HETATM":
            hetero_atoms += 1
            if comp_val not in WATER_RESNS and comp_val not in CIF_MISSING_VALUES:
                ligands.add(comp_val)
                residues.add((chain_val, seq_val))
        else:
            polymer_atoms += 1
            residues.add((chain_val, seq_val))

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
        logger.error(f"Validation failed: {exc}")
        sys.exit(1)


if __name__ == "__main__":
    main()
