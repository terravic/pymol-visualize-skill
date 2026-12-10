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
import sys

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("validate_structure")


WATER_RESNS = {"HOH", "WAT", "H2O", "DOD"}
CIF_STOP_PREFIXES = ("#", "data_", "save_", "global_", "stop_", ";")


def _open_coordinate_file(file_path: str):
    """
    Opens coordinate file, transparently decompressing gzip if needed.
    """
    expanded_path = os.path.expanduser(file_path)
    if not os.path.exists(expanded_path):
        raise FileNotFoundError(f"Coordinate file not found: {expanded_path}")
    if not os.path.isfile(expanded_path):
        raise ValueError(f"Coordinate path is not a file: {expanded_path}")
    if os.path.getsize(expanded_path) == 0:
        raise ValueError(f"Coordinate file is empty: {expanded_path}")

    if expanded_path.lower().endswith(".gz"):
        return gzip.open(expanded_path, "rt", encoding="utf-8", errors="replace")
    return open(expanded_path, "r", encoding="utf-8", errors="replace")


def inspect_pdb_content(file_path: str) -> dict:
    atom_count = 0
    hetero_count = 0
    chains = set()
    residues = set()
    ligands = set()
    model_count = 0
    seen_model = False
    in_first_model = True
    has_conect = False

    with _open_coordinate_file(file_path) as f:
        for line in f:
            record = line[:6].strip()
            if record == "MODEL":
                model_count += 1
                if seen_model:
                    in_first_model = False
                seen_model = True
            elif record == "ATOM" and in_first_model:
                atom_count += 1
                chain_id = line[21:22].strip() or "_"
                resi = line[22:27].strip()
                chains.add(chain_id)
                residues.add((chain_id, resi))
            elif record == "HETATM" and in_first_model:
                hetero_count += 1
                chain_id = line[21:22].strip() or "_"
                resi = line[22:27].strip()
                resn = line[17:20].strip()
                chains.add(chain_id)
                if resn and resn not in WATER_RESNS:
                    ligands.add(resn)
                    residues.add((chain_id, resi))
            elif record == "CONECT":
                has_conect = True

    is_nmr = model_count > 1
    total_atoms = atom_count + hetero_count

    if total_atoms == 0:
        raise ValueError(f"No ATOM or HETATM records found in PDB file: {file_path}")

    return {
        "file_path": file_path,
        "format": "PDB",
        "is_compressed": file_path.lower().endswith(".gz"),
        "valid": True,
        "total_atoms": total_atoms,
        "polymer_atoms": atom_count,
        "hetero_atoms": hetero_count,
        "unique_residues": len(residues),
        "chains": sorted(chains),
        "detected_ligands": sorted(ligands),
        "model_count": max(model_count, 1),
        "is_multi_state": is_nmr,
        "has_conect": has_conect,
    }


def _resolve_cif_columns(headers: list) -> dict:
    col = {h: idx for idx, h in enumerate(headers)}
    return {
        "group": col.get("_atom_site.group_PDB", -1),
        "asym": col.get("_atom_site.auth_asym_id", col.get("_atom_site.label_asym_id", -1)),
        "seq": col.get("_atom_site.auth_seq_id", col.get("_atom_site.label_seq_id", -1)),
        "icode": col.get("_atom_site.pdbx_PDB_ins_code", -1),
        "comp": col.get("_atom_site.auth_comp_id", col.get("_atom_site.label_comp_id", -1)),
        "model": col.get("_atom_site.pdbx_PDB_model_num", -1),
    }


def inspect_cif_content(file_path: str) -> dict:
    polymer_atoms = 0
    hetero_atoms = 0
    chains = set()
    residues = set()
    ligands = set()
    models = set()
    first_model = None

    in_atom_site_loop = False
    atom_site_headers = []
    cols = None

    with _open_coordinate_file(file_path) as f:
        for line in f:
            stripped = line.strip()
            if not stripped:
                continue

            if stripped == "loop_":
                in_atom_site_loop = False
                atom_site_headers = []
                cols = None
                continue

            if stripped.startswith("_atom_site."):
                if cols is not None:
                    atom_site_headers = []
                    cols = None
                in_atom_site_loop = True
                atom_site_headers.append(stripped)
                continue

            if in_atom_site_loop and (
                stripped.startswith(CIF_STOP_PREFIXES)
                or (stripped.startswith("_") and not stripped.startswith("_atom_site."))
            ):
                in_atom_site_loop = False
                atom_site_headers = []
                cols = None
                continue

            if not in_atom_site_loop or not atom_site_headers:
                continue

            tokens = stripped.split()
            if len(tokens) < len(atom_site_headers):
                continue

            if cols is None:
                cols = _resolve_cif_columns(atom_site_headers)

            model_idx = cols["model"]
            model_val = tokens[model_idx] if 0 <= model_idx < len(tokens) else ""
            if model_val not in {"", ".", "?"}:
                models.add(model_val)
                if first_model is None:
                    first_model = model_val
                if model_val != first_model:
                    continue

            grp_idx = cols["group"]
            asym_idx = cols["asym"]
            seq_idx = cols["seq"]
            icode_idx = cols["icode"]
            comp_idx = cols["comp"]

            grp_val = tokens[grp_idx] if 0 <= grp_idx < len(tokens) else "ATOM"
            chain_val = tokens[asym_idx] if 0 <= asym_idx < len(tokens) else "A"
            if chain_val in {"", ".", "?"}:
                chain_val = "_"
            seq_val = tokens[seq_idx] if 0 <= seq_idx < len(tokens) else str(polymer_atoms + hetero_atoms + 1)
            icode_val = tokens[icode_idx] if 0 <= icode_idx < len(tokens) else ""
            if icode_val not in {"", ".", "?"}:
                seq_val = f"{seq_val}{icode_val}"
            comp_val = tokens[comp_idx] if 0 <= comp_idx < len(tokens) else ""

            chains.add(chain_val)
            if grp_val == "HETATM":
                hetero_atoms += 1
                if comp_val and comp_val not in WATER_RESNS and comp_val not in {".", "?"}:
                    ligands.add(comp_val)
                    residues.add((chain_val, seq_val))
            else:
                polymer_atoms += 1
                residues.add((chain_val, seq_val))

    total_atoms = polymer_atoms + hetero_atoms
    if total_atoms == 0:
        raise ValueError(f"No valid _atom_site records parsed from CIF file: {file_path}")

    model_count = max(len(models), 1)
    return {
        "file_path": file_path,
        "format": "mmCIF",
        "is_compressed": file_path.lower().endswith(".gz"),
        "valid": True,
        "total_atoms": total_atoms,
        "polymer_atoms": polymer_atoms,
        "hetero_atoms": hetero_atoms,
        "unique_residues": len(residues),
        "chains": sorted(chains),
        "detected_ligands": sorted(ligands),
        "model_count": model_count,
        "is_multi_state": model_count > 1,
        "has_conect": False,
    }


def validate_structure(file_path: str) -> dict:
    expanded_path = os.path.expanduser(file_path)
    clean_path = expanded_path[:-3] if expanded_path.lower().endswith(".gz") else expanded_path
    ext = os.path.splitext(clean_path)[1].lower()

    if ext in {".cif", ".mmcif"}:
        return inspect_cif_content(file_path)
    elif ext in {".pdb", ".ent"}:
        return inspect_pdb_content(file_path)
    else:
        # Fallback inspection by content inspection of first block
        with _open_coordinate_file(file_path) as f:
            first_chunk = f.read(1024)
            if "data_" in first_chunk or "_atom_site" in first_chunk:
                return inspect_cif_content(file_path)
            else:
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
