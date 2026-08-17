#!/usr/bin/env python3
"""Prepare the published GSE221440 matrix for the scRNA-seq pipeline.

GEO provides this study as one aggregated, Seurat-log-normalized 10x MEX
matrix plus a single-sheet XLSX metadata workbook.  This module deliberately
does not use :func:`scanpy.read_10x_mtx`: the published ``features.tsv`` has
two columns, while Scanpy's modern 10x reader assumes a third feature-type
column.  It also avoids ``openpyxl`` by reading the small subset of workbook
columns needed by the analysis directly from the XLSX XML parts.

The matrix reader is sparse throughout.  A column-sorted Matrix Market file
(the normal 10x layout) is loaded in one pass; an uncommon unsorted file falls
back to a two-pass sparse loader rather than constructing a dense matrix.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import posixpath
import re
import tempfile
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import IO, Iterable, Sequence
from xml.etree import ElementTree as ET

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


ACCESSION = "GSE221440"
NORMALIZATION_TARGET = 10_000.0
RECONSTRUCTION_ATOL = 1e-3
RECONSTRUCTION_FORMULA = "round(expm1(value) * nCount_RNA / 10000)"

MAIN_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
DOC_REL_NS = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG_REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"

DEFAULT_METADATA_COLUMNS = (
    "orig.ident",
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.ribo",
    "Samples",
    "barcode",
    "scANVI_celltype",
    "Type",
    "final_celltype",
    "S.Score",
    "G2M.Score",
    "Phase",
    "Cell_type",
    "Cell type layer 2",
    "Cell type layer 1",
    "Cell.type.layer.2",
    "Cell.type.layer.1",
    "Doublets",
)
REQUIRED_METADATA_COLUMNS = (
    "cell_id",
    "nCount_RNA",
    "nFeature_RNA",
    "Samples",
    "barcode",
)
NUMERIC_METADATA_COLUMNS = (
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.ribo",
    "S.Score",
    "G2M.Score",
)

GROUPS = (
    ("no_tumor", "No tumor", frozenset({"no tumor", "notumor", "nt", "nor", "normal"})),
    (
        "low_grade_glioma",
        "LGG",
        frozenset({"lgg", "low grade glioma", "low grade gliomas"}),
    ),
    (
        "high_grade_glioma",
        "HGG",
        frozenset({"hgg", "high grade glioma", "high grade gliomas"}),
    ),
)


class PreparationError(ValueError):
    """Raised when a published input violates a preparation invariant."""


class _UnsortedMatrixMarket(Exception):
    """Internal signal to switch to the general two-pass Matrix Market loader."""


@dataclass(frozen=True)
class MexPaths:
    """Resolved files belonging to a 10x MEX directory."""

    matrix: Path
    barcodes: Path
    features: Path


@dataclass(frozen=True)
class ReconstructionStats:
    """Validation statistics from integer-count reconstruction."""

    cells: int
    genes: int
    nnz: int
    max_abs_error: float


def _qname(namespace: str, local: str) -> str:
    return f"{{{namespace}}}{local}"


def _xlsx_sheet_path(workbook: zipfile.ZipFile) -> tuple[str, str]:
    """Return ``(sheet_name, archive_path)`` for a one-sheet XLSX workbook."""

    try:
        workbook_root = ET.fromstring(workbook.read("xl/workbook.xml"))
        rels_root = ET.fromstring(workbook.read("xl/_rels/workbook.xml.rels"))
    except (KeyError, ET.ParseError) as exc:
        raise PreparationError("metadata XLSX is missing valid workbook XML") from exc

    sheets = workbook_root.findall(f".//{_qname(MAIN_NS, 'sheet')}")
    if len(sheets) != 1:
        raise PreparationError(
            f"metadata XLSX must contain exactly one sheet; found {len(sheets)}"
        )

    sheet = sheets[0]
    relation_id = sheet.get(_qname(DOC_REL_NS, "id"))
    relation = next(
        (
            item
            for item in rels_root.findall(_qname(PKG_REL_NS, "Relationship"))
            if item.get("Id") == relation_id
        ),
        None,
    )
    if relation is None or not relation.get("Target"):
        raise PreparationError("metadata XLSX sheet relationship is missing")
    if relation.get("TargetMode") == "External":
        raise PreparationError("metadata XLSX may not use an external worksheet")

    target = relation.get("Target", "").replace("\\", "/")
    if target.startswith("/"):
        archive_path = posixpath.normpath(target.lstrip("/"))
    else:
        archive_path = posixpath.normpath(posixpath.join("xl", target))
    if archive_path.startswith("../") or archive_path not in workbook.namelist():
        raise PreparationError("metadata XLSX worksheet target is invalid")
    return sheet.get("name", "Sheet1"), archive_path


def _xlsx_shared_strings(workbook: zipfile.ZipFile) -> list[str]:
    """Read XLSX shared strings, including rich-text strings, with bounded memory."""

    path = "xl/sharedStrings.xml"
    if path not in workbook.namelist():
        return []

    strings: list[str] = []
    try:
        with workbook.open(path) as handle:
            for _event, element in ET.iterparse(handle, events=("end",)):
                if element.tag != _qname(MAIN_NS, "si"):
                    continue
                strings.append(
                    "".join(
                        node.text or ""
                        for node in element.iter(_qname(MAIN_NS, "t"))
                    )
                )
                element.clear()
    except ET.ParseError as exc:
        raise PreparationError("metadata XLSX has invalid shared strings XML") from exc
    return strings


def _column_index(cell_reference: str) -> int:
    """Convert an Excel reference such as ``BC17`` to a zero-based column."""

    match = re.match(r"^([A-Za-z]+)[0-9]+$", cell_reference)
    if not match:
        raise PreparationError(f"invalid XLSX cell reference: {cell_reference!r}")
    result = 0
    for character in match.group(1).upper():
        result = result * 26 + ord(character) - ord("A") + 1
    return result - 1


def _xlsx_cell_value(cell: ET.Element, shared_strings: Sequence[str]) -> str | None:
    """Decode one worksheet cell without applying Excel display formatting."""

    cell_type = cell.get("t")
    if cell_type == "inlineStr":
        return "".join(
            node.text or "" for node in cell.iter(_qname(MAIN_NS, "t"))
        )

    value_node = cell.find(_qname(MAIN_NS, "v"))
    if value_node is None or value_node.text is None:
        return None
    value = value_node.text
    if cell_type == "s":
        try:
            return shared_strings[int(value)]
        except (ValueError, IndexError) as exc:
            raise PreparationError(f"invalid XLSX shared-string index: {value!r}") from exc
    if cell_type == "b":
        return "TRUE" if value == "1" else "FALSE"
    return value


def read_metadata_xlsx(
    path: str | os.PathLike[str],
    selected_columns: Sequence[str] = DEFAULT_METADATA_COLUMNS,
) -> pd.DataFrame:
    """Read selected columns from the single-sheet GEO metadata XLSX.

    The first workbook column is an unnamed Seurat row-name column and is
    exposed as the DataFrame index ``cell_id``.  Required validation columns
    are always read even if a caller requests a smaller optional subset.
    """

    xlsx_path = Path(path)
    if not xlsx_path.is_file():
        raise PreparationError(f"metadata XLSX not found: {xlsx_path}")

    requested = list(dict.fromkeys((*REQUIRED_METADATA_COLUMNS, *selected_columns)))
    try:
        workbook = zipfile.ZipFile(xlsx_path)
    except (OSError, zipfile.BadZipFile) as exc:
        raise PreparationError(f"metadata file is not a valid XLSX: {xlsx_path}") from exc

    with workbook:
        _sheet_name, sheet_path = _xlsx_sheet_path(workbook)
        shared_strings = _xlsx_shared_strings(workbook)
        headers: list[str] | None = None
        selected_positions: dict[str, int] = {}
        values: dict[str, list[str | None]] = {}

        try:
            with workbook.open(sheet_path) as sheet:
                for _event, row in ET.iterparse(sheet, events=("end",)):
                    if row.tag != _qname(MAIN_NS, "row"):
                        continue
                    cells: dict[int, str | None] = {}
                    for cell in row.findall(_qname(MAIN_NS, "c")):
                        reference = cell.get("r")
                        if not reference:
                            raise PreparationError("metadata XLSX cell lacks a reference")
                        cells[_column_index(reference)] = _xlsx_cell_value(
                            cell, shared_strings
                        )

                    if headers is None:
                        if not cells:
                            row.clear()
                            continue
                        last_column = max(cells)
                        headers = []
                        for position in range(last_column + 1):
                            header = (cells.get(position) or "").strip()
                            if position == 0 and not header:
                                header = "cell_id"
                            elif not header:
                                header = f"unnamed_{position + 1}"
                            headers.append(header)
                        if len(headers) != len(set(headers)):
                            raise PreparationError("metadata XLSX contains duplicate headers")
                        missing = [name for name in REQUIRED_METADATA_COLUMNS if name not in headers]
                        if missing:
                            raise PreparationError(
                                "metadata XLSX is missing required columns: "
                                + ", ".join(missing)
                            )
                        selected_positions = {
                            name: headers.index(name) for name in requested if name in headers
                        }
                        values = {name: [] for name in selected_positions}
                    elif cells:
                        for name, position in selected_positions.items():
                            values[name].append(cells.get(position))
                    row.clear()
        except ET.ParseError as exc:
            raise PreparationError("metadata XLSX has invalid worksheet XML") from exc

    if headers is None or not values.get("cell_id"):
        raise PreparationError("metadata XLSX contains no data rows")

    metadata = pd.DataFrame(values)
    for column in ("cell_id", "barcode", "Samples"):
        missing_mask = metadata[column].isna() | metadata[column].astype(str).eq("")
        if missing_mask.any():
            first = int(np.flatnonzero(missing_mask.to_numpy())[0]) + 2
            raise PreparationError(f"metadata XLSX has an empty {column!r} at row {first}")
        metadata[column] = metadata[column].astype(str)

    for column in NUMERIC_METADATA_COLUMNS:
        if column not in metadata:
            continue
        try:
            metadata[column] = pd.to_numeric(metadata[column], errors="raise")
        except (TypeError, ValueError) as exc:
            raise PreparationError(f"metadata column {column!r} is not numeric") from exc
        if not np.isfinite(metadata[column].to_numpy(dtype=np.float64)).all():
            raise PreparationError(f"metadata column {column!r} contains non-finite values")

    for column in ("nCount_RNA", "nFeature_RNA"):
        numeric = metadata[column].to_numpy(dtype=np.float64)
        if (numeric < 0).any() or not np.array_equal(numeric, np.rint(numeric)):
            raise PreparationError(f"metadata column {column!r} must contain integers")
        metadata[column] = numeric.astype(np.int64)

    if metadata["cell_id"].duplicated().any():
        duplicate = metadata.loc[metadata["cell_id"].duplicated(), "cell_id"].iloc[0]
        raise PreparationError(f"metadata XLSX contains duplicate cell ID: {duplicate}")
    metadata = metadata.set_index("cell_id", drop=True)
    metadata.index.name = "cell_id"
    return metadata


def _resolve_one(directory: Path, names: Sequence[str], kind: str) -> Path:
    matches = [directory / name for name in names if (directory / name).is_file()]
    if not matches:
        raise PreparationError(
            f"10x MEX {kind} file not found in {directory}; expected one of {', '.join(names)}"
        )
    if len(matches) > 1:
        raise PreparationError(
            f"ambiguous 10x MEX {kind} files: {', '.join(str(path) for path in matches)}"
        )
    return matches[0]


def resolve_mex_paths(matrix_dir: str | os.PathLike[str]) -> MexPaths:
    """Resolve compressed or uncompressed files in a 10x MEX directory."""

    directory = Path(matrix_dir)
    if not directory.is_dir():
        raise PreparationError(f"10x MEX directory not found: {directory}")
    return MexPaths(
        matrix=_resolve_one(directory, ("matrix.mtx.gz", "matrix.mtx"), "matrix"),
        barcodes=_resolve_one(
            directory, ("barcodes.tsv.gz", "barcodes.tsv"), "barcode"
        ),
        features=_resolve_one(
            directory,
            ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"),
            "feature",
        ),
    )


def _open_text(path: Path) -> IO[str]:
    if path.suffix == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8", newline="")
    return path.open(mode="rt", encoding="utf-8", newline="")


def read_barcodes(path: str | os.PathLike[str]) -> list[str]:
    """Read barcodes without stripping meaningful non-newline characters."""

    barcode_path = Path(path)
    with _open_text(barcode_path) as handle:
        barcodes = [line.rstrip("\r\n") for line in handle]
    if not barcodes or any(not barcode for barcode in barcodes):
        raise PreparationError(f"barcode file is empty or contains blank rows: {barcode_path}")
    if len(barcodes) != len(set(barcodes)):
        raise PreparationError(f"barcode file contains duplicate barcodes: {barcode_path}")
    return barcodes


def _make_index_unique(names: Sequence[str]) -> list[str]:
    """Make gene symbols unique while never colliding with an existing symbol."""

    occupied = set(names)
    seen: dict[str, int] = {}
    unique: list[str] = []
    for name in names:
        count = seen.get(name, 0)
        if count == 0:
            candidate = name
        else:
            candidate = f"{name}-{count}"
            while candidate in occupied:
                count += 1
                candidate = f"{name}-{count}"
            occupied.add(candidate)
        seen[name] = count + 1
        unique.append(candidate)
    return unique


def read_features(path: str | os.PathLike[str]) -> pd.DataFrame:
    """Read a two- or three-column 10x feature table.

    GSE221440 uses the legacy two-column form.  A default ``Gene Expression``
    feature type is supplied so the resulting AnnData has the same useful
    metadata as a modern three-column 10x input.
    """

    feature_path = Path(path)
    gene_ids: list[str] = []
    gene_symbols: list[str] = []
    feature_types: list[str] = []
    with _open_text(feature_path) as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) not in (2, 3):
                raise PreparationError(
                    f"{feature_path}:{line_number} has {len(fields)} columns; expected 2 or 3"
                )
            if not fields[0] or not fields[1]:
                raise PreparationError(
                    f"{feature_path}:{line_number} has an empty gene ID or symbol"
                )
            gene_ids.append(fields[0])
            gene_symbols.append(fields[1])
            feature_types.append(fields[2] if len(fields) == 3 else "Gene Expression")
    if not gene_ids:
        raise PreparationError(f"feature file is empty: {feature_path}")

    return pd.DataFrame(
        {
            "gene_ids": gene_ids,
            "gene_symbols": gene_symbols,
            "feature_types": feature_types,
        },
        index=pd.Index(_make_index_unique(gene_symbols), name="gene_symbol"),
    )


def _read_mtx_preamble(handle: IO[str], path: Path) -> tuple[int, int, int]:
    header = handle.readline().strip().split()
    if len(header) != 5 or [part.lower() for part in header[:3]] != [
        "%%matrixmarket",
        "matrix",
        "coordinate",
    ]:
        raise PreparationError(f"unsupported Matrix Market header in {path}")
    if header[3].lower() not in {"real", "integer"}:
        raise PreparationError(
            f"Matrix Market values in {path} must be real or integer, not {header[3]}"
        )
    if header[4].lower() != "general":
        raise PreparationError(f"Matrix Market matrix in {path} must be general")

    for line in handle:
        stripped = line.strip()
        if not stripped or stripped.startswith("%"):
            continue
        fields = stripped.split()
        if len(fields) != 3:
            break
        try:
            n_rows, n_columns, nnz = (int(value) for value in fields)
        except ValueError as exc:
            raise PreparationError(f"invalid Matrix Market dimensions in {path}") from exc
        if n_rows <= 0 or n_columns <= 0 or nnz < 0:
            raise PreparationError(f"invalid Matrix Market dimensions in {path}")
        return n_rows, n_columns, nnz
    raise PreparationError(f"Matrix Market dimensions are missing from {path}")


def _parse_mtx_entry(line: str, path: Path, line_number: int) -> tuple[int, int, float]:
    fields = line.split()
    if len(fields) != 3:
        raise PreparationError(
            f"{path}:{line_number} has {len(fields)} fields; expected row, column, value"
        )
    try:
        row = int(fields[0])
        column = int(fields[1])
        value = float(fields[2])
    except ValueError as exc:
        raise PreparationError(f"invalid Matrix Market entry at {path}:{line_number}") from exc
    return row, column, value


def _read_column_sorted_mtx(path: Path) -> tuple[sp.csr_matrix, tuple[int, int, int]]:
    """Load a normal column-sorted 10x Matrix Market file in one pass."""

    with _open_text(path) as handle:
        n_rows, n_columns, expected_nnz = _read_mtx_preamble(handle, path)
        indices = np.empty(expected_nnz, dtype=np.int32)
        data = np.empty(expected_nnz, dtype=np.float64)
        indptr = np.zeros(n_columns + 1, dtype=np.int64)
        position = 0
        completed_columns = 0
        last_column = 0
        for line_number, line in enumerate(handle, start=3):
            stripped = line.strip()
            if not stripped or stripped.startswith("%"):
                continue
            row, column, value = _parse_mtx_entry(stripped, path, line_number)
            if not 1 <= row <= n_rows or not 1 <= column <= n_columns:
                raise PreparationError(
                    f"Matrix Market index out of range at {path}:{line_number}"
                )
            if column < last_column:
                raise _UnsortedMatrixMarket
            if position >= expected_nnz:
                raise PreparationError(f"Matrix Market file has more than {expected_nnz} entries")
            while completed_columns < column - 1:
                indptr[completed_columns + 1] = position
                completed_columns += 1
            indices[position] = row - 1
            data[position] = value
            position += 1
            last_column = column

        if position != expected_nnz:
            raise PreparationError(
                f"Matrix Market header declares {expected_nnz} entries but {position} were read"
            )
        while completed_columns < n_columns:
            indptr[completed_columns + 1] = position
            completed_columns += 1

    feature_by_cell = sp.csc_matrix(
        (data, indices, indptr), shape=(n_rows, n_columns), copy=False
    )
    return feature_by_cell.transpose(copy=False), (n_rows, n_columns, expected_nnz)


def _read_unsorted_mtx_two_pass(path: Path) -> tuple[sp.csr_matrix, tuple[int, int, int]]:
    """Load a general coordinate matrix using two sparse, bounded-memory passes."""

    with _open_text(path) as handle:
        n_rows, n_columns, expected_nnz = _read_mtx_preamble(handle, path)
        column_counts = np.zeros(n_columns, dtype=np.int64)
        entries = 0
        for line_number, line in enumerate(handle, start=3):
            stripped = line.strip()
            if not stripped or stripped.startswith("%"):
                continue
            row, column, _value = _parse_mtx_entry(stripped, path, line_number)
            if not 1 <= row <= n_rows or not 1 <= column <= n_columns:
                raise PreparationError(
                    f"Matrix Market index out of range at {path}:{line_number}"
                )
            column_counts[column - 1] += 1
            entries += 1
        if entries != expected_nnz:
            raise PreparationError(
                f"Matrix Market header declares {expected_nnz} entries but {entries} were read"
            )

    indptr = np.empty(n_columns + 1, dtype=np.int64)
    indptr[0] = 0
    np.cumsum(column_counts, out=indptr[1:])
    next_position = indptr[:-1].copy()
    indices = np.empty(expected_nnz, dtype=np.int32)
    data = np.empty(expected_nnz, dtype=np.float64)

    with _open_text(path) as handle:
        second_dims = _read_mtx_preamble(handle, path)
        if second_dims != (n_rows, n_columns, expected_nnz):
            raise PreparationError(f"Matrix Market file changed while it was being read: {path}")
        for line_number, line in enumerate(handle, start=3):
            stripped = line.strip()
            if not stripped or stripped.startswith("%"):
                continue
            row, column, value = _parse_mtx_entry(stripped, path, line_number)
            position = int(next_position[column - 1])
            indices[position] = row - 1
            data[position] = value
            next_position[column - 1] += 1

    feature_by_cell = sp.csc_matrix(
        (data, indices, indptr), shape=(n_rows, n_columns), copy=False
    )
    return feature_by_cell.transpose(copy=False), (n_rows, n_columns, expected_nnz)


def read_mex_matrix(
    matrix_path: str | os.PathLike[str],
    expected_genes: int,
    expected_cells: int,
) -> sp.csr_matrix:
    """Read a sparse gene-by-cell MEX matrix and return cell-by-gene CSR."""

    path = Path(matrix_path)
    try:
        matrix, dimensions = _read_column_sorted_mtx(path)
    except _UnsortedMatrixMarket:
        matrix, dimensions = _read_unsorted_mtx_two_pass(path)

    n_genes, n_cells, _declared_nnz = dimensions
    if (n_genes, n_cells) != (expected_genes, expected_cells):
        raise PreparationError(
            "Matrix Market shape does not match feature/barcode files: "
            f"matrix={n_genes} genes x {n_cells} cells, "
            f"tables={expected_genes} genes x {expected_cells} cells"
        )
    matrix.sort_indices()
    for cell in range(matrix.shape[0]):
        start, stop = matrix.indptr[cell : cell + 2]
        if stop - start > 1 and np.any(np.diff(matrix.indices[start:stop]) == 0):
            raise PreparationError(
                f"Matrix Market contains duplicate gene coordinates for cell {cell}"
            )
    if not np.isfinite(matrix.data).all() or (matrix.data <= 0).any():
        raise PreparationError("normalized MEX matrix contains non-positive or non-finite values")
    return matrix


def validate_barcode_order(barcodes: Sequence[str], metadata: pd.DataFrame) -> None:
    """Require exact, order-preserving identity across all published barcode fields."""

    metadata_ids = metadata.index.astype(str).tolist()
    source_barcodes = metadata["barcode"].astype(str).tolist()
    if metadata_ids != source_barcodes:
        mismatch = next(
            index
            for index, pair in enumerate(zip(metadata_ids, source_barcodes, strict=True))
            if pair[0] != pair[1]
        )
        raise PreparationError(
            "metadata row names and metadata barcode column differ at position "
            f"{mismatch}: {metadata_ids[mismatch]!r} != {source_barcodes[mismatch]!r}"
        )
    if list(barcodes) != metadata_ids:
        if len(barcodes) != len(metadata_ids):
            raise PreparationError(
                "barcode count differs between MEX and metadata: "
                f"{len(barcodes)} != {len(metadata_ids)}"
            )
        mismatch = next(
            index
            for index, pair in enumerate(zip(barcodes, metadata_ids, strict=True))
            if pair[0] != pair[1]
        )
        raise PreparationError(
            "MEX and metadata barcode order differs at position "
            f"{mismatch}: {barcodes[mismatch]!r} != {metadata_ids[mismatch]!r}"
        )


def reconstruct_counts(
    normalized: sp.csr_matrix,
    n_count_rna: Sequence[int],
    n_feature_rna: Sequence[int],
    *,
    atol: float = RECONSTRUCTION_ATOL,
) -> tuple[sp.csr_matrix, ReconstructionStats]:
    """Invert Seurat LogNormalize values and prove the recovered counts are exact."""

    if not sp.isspmatrix_csr(normalized):
        normalized = normalized.tocsr()
    if normalized.shape[0] != len(n_count_rna) or normalized.shape[0] != len(
        n_feature_rna
    ):
        raise PreparationError("matrix row count does not match metadata length")

    expected_counts = np.asarray(n_count_rna, dtype=np.int64)
    expected_features = np.asarray(n_feature_rna, dtype=np.int64)
    recovered_data = np.empty(normalized.nnz, dtype=np.int32)
    max_abs_error = 0.0

    for cell in range(normalized.shape[0]):
        start, stop = normalized.indptr[cell : cell + 2]
        values = normalized.data[start:stop]
        estimates = np.expm1(values) * (float(expected_counts[cell]) / NORMALIZATION_TARGET)
        if not np.isfinite(estimates).all():
            raise PreparationError(f"count reconstruction is non-finite for cell {cell}")
        rounded = np.rint(estimates)
        errors = np.abs(estimates - rounded)
        cell_error = float(errors.max(initial=0.0))
        max_abs_error = max(max_abs_error, cell_error)
        if cell_error > atol:
            bad = int(np.argmax(errors))
            raise PreparationError(
                "normalized value is not recoverable as an integer count for "
                f"cell {cell}, sparse entry {bad}: estimate={estimates[bad]:.12g}, "
                f"nearest={rounded[bad]:.0f}, abs_error={errors[bad]:.6g} > {atol}"
            )
        if (rounded <= 0).any():
            raise PreparationError(
                f"a stored normalized value reconstructs to a non-positive count for cell {cell}"
            )
        if (rounded > np.iinfo(np.int32).max).any():
            raise PreparationError(f"reconstructed count exceeds int32 range for cell {cell}")
        recovered_data[start:stop] = rounded.astype(np.int32, copy=False)

    counts = sp.csr_matrix(
        (recovered_data, normalized.indices, normalized.indptr),
        shape=normalized.shape,
        copy=False,
    )
    row_sums = np.asarray(counts.sum(axis=1, dtype=np.int64)).ravel()
    if not np.array_equal(row_sums, expected_counts):
        bad = np.flatnonzero(row_sums != expected_counts)[:5]
        details = ", ".join(
            f"cell {index}: {row_sums[index]} != {expected_counts[index]}" for index in bad
        )
        raise PreparationError(f"reconstructed row sums do not match nCount_RNA ({details})")

    detected = np.diff(counts.indptr).astype(np.int64, copy=False)
    if not np.array_equal(detected, expected_features):
        bad = np.flatnonzero(detected != expected_features)[:5]
        details = ", ".join(
            f"cell {index}: {detected[index]} != {expected_features[index]}"
            for index in bad
        )
        raise PreparationError(
            f"reconstructed detected-gene counts do not match nFeature_RNA ({details})"
        )

    return counts, ReconstructionStats(
        cells=counts.shape[0],
        genes=counts.shape[1],
        nnz=counts.nnz,
        max_abs_error=max_abs_error,
    )


def _normalize_group(value: object) -> str:
    return re.sub(r"[^a-z0-9]+", " ", str(value).strip().lower()).strip()


def canonical_groups(values: Iterable[object]) -> np.ndarray:
    """Map the source ``Samples`` labels to the three required output groups."""

    aliases = {
        alias: slug for slug, _label, group_aliases in GROUPS for alias in group_aliases
    }
    result: list[str] = []
    unknown: set[str] = set()
    for value in values:
        normalized = _normalize_group(value)
        if normalized not in aliases:
            unknown.add(str(value))
        else:
            result.append(aliases[normalized])
    if unknown:
        raise PreparationError(
            "metadata contains unexpected Samples labels: " + ", ".join(sorted(unknown))
        )
    present = set(result)
    missing = [slug for slug, _label, _aliases in GROUPS if slug not in present]
    if missing:
        raise PreparationError("metadata is missing required groups: " + ", ".join(missing))
    return np.asarray(result, dtype=object)


def sha256_file(path: str | os.PathLike[str], chunk_size: int = 16 * 1024 * 1024) -> str:
    """Return the SHA-256 digest of a file without loading it into memory."""

    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
    )
    temporary = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        os.replace(temporary, path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def _write_h5ad_atomic(adata: ad.AnnData, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.stem}.", suffix=".h5ad", dir=path.parent
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    try:
        adata.write_h5ad(temporary, compression="gzip")
        os.replace(temporary, path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise


def _write_samples_tsv(path: Path, output_files: dict[str, Path]) -> None:
    rows = []
    labels = {slug: label for slug, label, _aliases in GROUPS}
    for slug, _label, _aliases in GROUPS:
        rows.append(
            {
                "sample": slug,
                "path": str(output_files[slug].resolve()),
                "batch": ACCESSION,
                "condition": slug,
                "description": f"{ACCESSION} {labels[slug]} published cells",
                "raw_fastq_r1": "",
                "raw_fastq_r2": "",
            }
        )
    columns = tuple(rows[0])
    lines = ["\t".join(columns)]
    lines.extend("\t".join(row[column] for column in columns) for row in rows)
    _atomic_write_text(path, "\n".join(lines) + "\n")


def prepare_dataset(
    matrix_dir: str | os.PathLike[str],
    metadata_xlsx: str | os.PathLike[str],
    out: str | os.PathLike[str],
    samples_tsv: str | os.PathLike[str],
) -> dict[str, object]:
    """Validate, reconstruct, split, and document the GSE221440 dataset."""

    mex_paths = resolve_mex_paths(matrix_dir)
    metadata_path = Path(metadata_xlsx)
    output_dir = Path(out)
    samples_path = Path(samples_tsv)

    metadata = read_metadata_xlsx(metadata_path)
    barcodes = read_barcodes(mex_paths.barcodes)
    validate_barcode_order(barcodes, metadata)
    features = read_features(mex_paths.features)
    normalized = read_mex_matrix(
        mex_paths.matrix,
        expected_genes=len(features),
        expected_cells=len(barcodes),
    )
    counts, reconstruction = reconstruct_counts(
        normalized,
        metadata["nCount_RNA"].to_numpy(dtype=np.int64),
        metadata["nFeature_RNA"].to_numpy(dtype=np.int64),
    )
    del normalized

    group_values = canonical_groups(metadata["Samples"])
    obs = metadata.copy()
    obs["source_condition"] = obs["Samples"].astype(str)
    obs["source_cell_type"] = obs["final_celltype"].astype(str)
    broad_key = next(
        (
            key
            for key in ("Cell type layer 1", "Cell.type.layer.1", "final_celltype")
            if key in obs.columns
        )
    )
    obs["source_broad_cell_type"] = obs[broad_key].astype(str)
    obs["source_doublet"] = obs["Doublets"].astype(str)
    obs["condition"] = group_values
    obs["sample"] = group_values
    obs["batch"] = ACCESSION
    obs.index = pd.Index(barcodes, name="barcode")

    output_dir.mkdir(parents=True, exist_ok=True)
    output_files = {slug: output_dir / f"{slug}.h5ad" for slug, *_rest in GROUPS}
    reserved = {path.resolve() for path in output_files.values()}
    reserved.update(
        {
            (output_dir / "provenance.json").resolve(),
            (output_dir / "SHA256SUMS").resolve(),
        }
    )
    if samples_path.resolve() in reserved:
        raise PreparationError("--samples-tsv must not overwrite an h5ad or provenance file")

    output_records: dict[str, dict[str, object]] = {}
    labels = {slug: label for slug, label, _aliases in GROUPS}
    source_uns = {
        "accession": ACCESSION,
        "matrix_format": "GEO aggregated 10x MEX, Seurat LogNormalize values",
        "count_reconstruction": RECONSTRUCTION_FORMULA,
        "normalization_target": int(NORMALIZATION_TARGET),
        "barcode_validation": "exact order match: MEX == XLSX row names == XLSX barcode",
        "max_abs_reconstruction_error": reconstruction.max_abs_error,
        "selected_metadata_columns": list(obs.columns),
    }

    for slug, _label, _aliases in GROUPS:
        mask = group_values == slug
        subset = ad.AnnData(
            X=counts[mask].copy(),
            obs=obs.loc[mask].copy(),
            var=features.copy(),
        )
        subset.uns["source"] = source_uns
        subset.uns["source"]["group"] = labels[slug]
        path = output_files[slug]
        _write_h5ad_atomic(subset, path)
        output_records[slug] = {
            "label": labels[slug],
            "cells": int(mask.sum()),
            "path": str(path.resolve()),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        del subset

    _write_samples_tsv(samples_path, output_files)

    input_paths = {
        "matrix": mex_paths.matrix,
        "barcodes": mex_paths.barcodes,
        "features": mex_paths.features,
        "metadata_xlsx": metadata_path,
    }
    input_records = {
        name: {
            "path": str(path.resolve()),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
        }
        for name, path in input_paths.items()
    }
    samples_record = {
        "path": str(samples_path.resolve()),
        "bytes": samples_path.stat().st_size,
        "sha256": sha256_file(samples_path),
    }
    provenance: dict[str, object] = {
        "schema_version": 1,
        "accession": ACCESSION,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "inputs": input_records,
        "validation": {
            "barcode_order_exact": True,
            "cells": reconstruction.cells,
            "genes": reconstruction.genes,
            "nnz": reconstruction.nnz,
            "count_reconstruction": RECONSTRUCTION_FORMULA,
            "reconstruction_atol": RECONSTRUCTION_ATOL,
            "max_abs_reconstruction_error": reconstruction.max_abs_error,
            "row_sums_equal_nCount_RNA": True,
            "detected_genes_equal_nFeature_RNA": True,
        },
        "groups": output_records,
        "samples_tsv": samples_record,
    }
    provenance_path = output_dir / "provenance.json"
    _atomic_write_text(provenance_path, json.dumps(provenance, indent=2, sort_keys=True) + "\n")

    checksum_paths = [*input_paths.values(), *output_files.values(), samples_path, provenance_path]
    checksum_lines = [
        f"{sha256_file(path)}  {path.resolve()}" for path in checksum_paths
    ]
    _atomic_write_text(output_dir / "SHA256SUMS", "\n".join(checksum_lines) + "\n")
    return provenance


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Prepare GSE221440's aggregated normalized MEX matrix as three "
            "validated raw-count h5ad inputs."
        )
    )
    parser.add_argument("--matrix-dir", required=True, help="Extracted 10x MEX directory")
    parser.add_argument("--metadata-xlsx", required=True, help="GSE221440_metadata.xlsx")
    parser.add_argument("--out", required=True, help="Directory for the three h5ad files")
    parser.add_argument(
        "--samples-tsv", required=True, help="Pipeline-compatible sample sheet to write"
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    provenance = prepare_dataset(
        matrix_dir=args.matrix_dir,
        metadata_xlsx=args.metadata_xlsx,
        out=args.out,
        samples_tsv=args.samples_tsv,
    )
    groups = provenance["groups"]
    print(
        f"Prepared {ACCESSION}: "
        + ", ".join(f"{name}={record['cells']} cells" for name, record in groups.items())
    )
    print(f"Provenance: {Path(args.out) / 'provenance.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
