#!/usr/bin/env python3
"""
fetch_structure.py
Retrieves macromolecular coordinate files from public structural biology repositories
(RCSB Protein Data Bank and AlphaFold DB) when users provide accession identifiers.
"""

import argparse
import os
import re
import socket
import sys
import tempfile
import urllib.error
import urllib.request

try:
    from .validate_structure import validate_structure
except ImportError:
    from validate_structure import validate_structure

PDB_ID_RE = re.compile(r"^[1-9][A-Z0-9]{3}$")
UNIPROT_ID_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)
VALID_FORMATS = {"cif", "pdb"}
MAX_DOWNLOAD_BYTES = 100 * 1024 * 1024
CHUNK_SIZE = 65536


def _validate_format(file_format: str) -> str:
    if not isinstance(file_format, str):
        raise ValueError(f"Unsupported format: {file_format!r}. Use 'cif' or 'pdb'.")
    fmt = file_format.strip().lower()
    if fmt not in VALID_FORMATS:
        raise ValueError(f"Unsupported format: {file_format!r}. Use 'cif' or 'pdb'.")
    return fmt


def _safe_dest_path(output_dir: str, filename: str) -> tuple[str, str]:
    if not isinstance(output_dir, str) or not output_dir.strip():
        raise ValueError("Output directory cannot be empty.")
    expanded_dir = os.path.abspath(os.path.expanduser(output_dir))
    os.makedirs(expanded_dir, exist_ok=True)
    dest_path = os.path.abspath(os.path.join(expanded_dir, filename))
    if os.path.commonpath([expanded_dir, dest_path]) != expanded_dir:
        raise ValueError(f"Destination path escapes output directory: {filename!r}")
    return expanded_dir, dest_path


def _download_and_validate(
    url: str,
    output_dir: str,
    filename: str,
    file_format: str,
    label: str,
    max_bytes: int = MAX_DOWNLOAD_BYTES,
) -> str:
    expanded_dir, dest_path = _safe_dest_path(output_dir, filename)
    print(f"Fetching {label} from {url}...")

    tmp_path = None
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "PyMOL-Visualize-Skill/1.0"})
        with urllib.request.urlopen(req, timeout=30) as response:
            with tempfile.NamedTemporaryFile(
                dir=expanded_dir,
                prefix=".tmp_fetch_",
                suffix=f".{file_format}",
                delete=False,
            ) as tmp_file:
                tmp_path = tmp_file.name
                total_bytes = 0
                while True:
                    chunk = response.read(CHUNK_SIZE)
                    if not chunk:
                        break
                    total_bytes += len(chunk)
                    if total_bytes > max_bytes:
                        raise RuntimeError(
                            f"Download for {label} exceeded maximum allowed size ({max_bytes} bytes)."
                        )
                    tmp_file.write(chunk)

        # Validate staged file before publishing to destination path
        val_results = validate_structure(tmp_path)
        os.replace(tmp_path, dest_path)
        tmp_path = None
    except urllib.error.HTTPError as exc:
        raise RuntimeError(f"HTTP error {exc.code} fetching {label} from {url}: {exc.reason}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Network error fetching {label}: {exc.reason}") from exc
    except (TimeoutError, socket.timeout) as exc:
        raise RuntimeError(f"Timed out fetching {label} from {url}") from exc
    finally:
        if tmp_path and os.path.exists(tmp_path):
            try:
                os.unlink(tmp_path)
            except OSError:
                pass

    print(
        f"Downloaded and validated {dest_path}: "
        f"{val_results['total_atoms']} atoms, {len(val_results['chains'])} chains."
    )
    return dest_path


def fetch_rcsb_pdb(
    pdb_id: str,
    output_dir: str,
    file_format: str = "cif",
    max_bytes: int = MAX_DOWNLOAD_BYTES,
) -> str:
    """
    Downloads coordinate file from RCSB PDB (https://files.rcsb.org/).
    file_format: 'cif' or 'pdb'.
    """
    if not isinstance(pdb_id, str):
        raise ValueError(f"Invalid PDB accession code: {pdb_id!r}. Expected 4-character PDB ID.")
    cleaned = pdb_id.strip().upper()
    if not PDB_ID_RE.fullmatch(cleaned):
        raise ValueError(
            f"Invalid PDB accession code: '{cleaned}'. PDB IDs must match [1-9][A-Z0-9]{{3}}."
        )
    fmt = _validate_format(file_format)
    filename = f"{cleaned.lower()}.{fmt}"
    url = f"https://files.rcsb.org/download/{cleaned}.{fmt}"
    return _download_and_validate(url, output_dir, filename, fmt, cleaned, max_bytes=max_bytes)


def fetch_alphafold_db(
    uniprot_id: str,
    output_dir: str,
    file_format: str = "pdb",
    max_bytes: int = MAX_DOWNLOAD_BYTES,
) -> str:
    """
    Downloads predicted model from AlphaFold Database (EBI).
    uniprot_id: e.g. 'P04637', 'P69905', 'A0A024RBG1'.
    file_format: 'pdb' or 'cif'.
    """
    if not isinstance(uniprot_id, str):
        raise ValueError(f"Invalid UniProt accession code: {uniprot_id!r}.")
    cleaned = uniprot_id.strip().upper()
    if not UNIPROT_ID_RE.fullmatch(cleaned):
        raise ValueError(
            f"Invalid UniProt accession code: '{cleaned}'. Expected a standard UniProt accession."
        )
    fmt = _validate_format(file_format)
    filename = f"AF-{cleaned}-F1-model_v4.{fmt}"
    url = f"https://alphafold.ebi.ac.uk/files/{filename}"
    return _download_and_validate(
        url, output_dir, filename, fmt, f"AlphaFold model for {cleaned}", max_bytes=max_bytes
    )


def main():
    parser = argparse.ArgumentParser(description="Fetch real structure coordinates from RCSB PDB or AlphaFold DB.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--pdb", help="4-character PDB accession ID (e.g. 1UBQ, 4HHB)")
    group.add_argument("--uniprot", help="UniProt accession ID for AlphaFold prediction (e.g. P04637)")

    parser.add_argument("--output-dir", default="data/structures", help="Output directory to save coordinates")
    parser.add_argument("--format", choices=["cif", "pdb"], default="cif", help="Coordinate format (cif or pdb)")

    args = parser.parse_args()

    try:
        if args.pdb is not None:
            dest = fetch_rcsb_pdb(args.pdb, args.output_dir, args.format)
        else:
            dest = fetch_alphafold_db(args.uniprot, args.output_dir, args.format)
        print(f"Target structure ready: {dest}")
        sys.exit(0)
    except Exception as exc:
        sys.stderr.write(f"Error: {exc}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
