"""Focused synthetic tests for the GSE221440 preparation utility."""

from __future__ import annotations

import gzip
import json
import sys
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import prepare_gse221440 as prep


def _excel_column(position: int) -> str:
    result = ""
    value = position + 1
    while value:
        value, remainder = divmod(value - 1, 26)
        result = chr(ord("A") + remainder) + result
    return result


def _write_single_sheet_xlsx(path: Path, headers: list[str], rows: list[list[object]]) -> None:
    """Write the tiny XLSX subset needed by the tests, without openpyxl."""

    strings: list[str] = []
    string_indices: dict[str, int] = {}

    def shared(value: object) -> int:
        text = str(value)
        if text not in string_indices:
            string_indices[text] = len(strings)
            strings.append(text)
        return string_indices[text]

    for header in headers:
        shared(header)
    for row in rows:
        for value in row:
            if isinstance(value, str):
                shared(value)

    shared_xml = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        (
            '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            f'count="{len(strings)}" uniqueCount="{len(strings)}">'
        ),
    ]
    shared_xml.extend(f"<si><t>{escape(value)}</t></si>" for value in strings)
    shared_xml.append("</sst>")

    sheet_rows: list[str] = []
    all_rows: list[list[object]] = [headers, *rows]
    for row_number, values in enumerate(all_rows, start=1):
        cells: list[str] = []
        for position, value in enumerate(values):
            reference = f"{_excel_column(position)}{row_number}"
            if isinstance(value, str):
                cells.append(f'<c r="{reference}" t="s"><v>{shared(value)}</v></c>')
            else:
                cells.append(f'<c r="{reference}" t="n"><v>{value}</v></c>')
        sheet_rows.append(f'<row r="{row_number}">{"".join(cells)}</row>')

    workbook_xml = """<?xml version="1.0" encoding="UTF-8"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
 xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
 <sheets><sheet name="metadata" sheetId="1" r:id="rId1"/></sheets>
</workbook>"""
    relationships_xml = """<?xml version="1.0" encoding="UTF-8"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
 <Relationship Id="rId1"
  Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet"
  Target="worksheets/sheet1.xml"/>
</Relationships>"""
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
        f'<sheetData>{"".join(sheet_rows)}</sheetData></worksheet>'
    )

    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as workbook:
        workbook.writestr("xl/workbook.xml", workbook_xml)
        workbook.writestr("xl/_rels/workbook.xml.rels", relationships_xml)
        workbook.writestr("xl/sharedStrings.xml", "".join(shared_xml))
        workbook.writestr("xl/worksheets/sheet1.xml", sheet_xml)


@pytest.fixture
def tiny_published_inputs(tmp_path: Path) -> dict[str, object]:
    matrix_dir = tmp_path / "filtered_feature_bc_matrix"
    matrix_dir.mkdir()
    barcodes = ["NOR_cell-1", "LGG_cell-1", "HGG_cell-1"]
    gene_ids = ["ENSMUSG1", "ENSMUSG2", "ENSMUSG3"]
    gene_symbols = ["GeneA", "GeneB", "GeneC"]
    counts = np.asarray(
        [
            [1, 0, 2],
            [0, 3, 1],
            [4, 1, 0],
        ],
        dtype=np.int32,
    )
    totals = counts.sum(axis=1)
    detected = (counts > 0).sum(axis=1)

    with gzip.open(matrix_dir / "barcodes.tsv.gz", "wt", encoding="utf-8") as handle:
        handle.write("\n".join(barcodes) + "\n")
    with gzip.open(matrix_dir / "features.tsv.gz", "wt", encoding="utf-8") as handle:
        for gene_id, symbol in zip(gene_ids, gene_symbols, strict=True):
            handle.write(f"{gene_id}\t{symbol}\n")

    entries: list[tuple[int, int, float]] = []
    # Gene-major order is deliberately not column-sorted.  This exercises the
    # bounded-memory two-pass fallback while retaining a valid MEX matrix.
    for gene in range(counts.shape[1]):
        for cell in range(counts.shape[0]):
            count = int(counts[cell, gene])
            if count:
                value = np.log1p(count * prep.NORMALIZATION_TARGET / totals[cell])
                entries.append((gene + 1, cell + 1, float(value)))
    with gzip.open(matrix_dir / "matrix.mtx.gz", "wt", encoding="utf-8") as handle:
        handle.write("%%MatrixMarket matrix coordinate real general\n")
        handle.write("% tiny synthetic Seurat LogNormalize matrix\n")
        handle.write(f"{counts.shape[1]} {counts.shape[0]} {len(entries)}\n")
        for gene, cell, value in entries:
            handle.write(f"{gene} {cell} {value:.17g}\n")

    metadata_path = tmp_path / "GSE221440_metadata.xlsx"
    headers = [
        "",
        "orig.ident",
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt",
        "percent.ribo",
        "Samples",
        "barcode",
        "final_celltype",
        "Doublets",
    ]
    labels = ["No tumor", "LGG", "HGG"]
    rows = [
        [
            barcode,
            barcode.split("_", 1)[0],
            int(totals[index]),
            int(detected[index]),
            1.0 + index,
            2.0 + index,
            labels[index],
            barcode,
            "Myeloid",
            "Singlet",
        ]
        for index, barcode in enumerate(barcodes)
    ]
    _write_single_sheet_xlsx(metadata_path, headers, rows)
    return {
        "matrix_dir": matrix_dir,
        "metadata": metadata_path,
        "barcodes": barcodes,
        "counts": counts,
    }


def test_prepare_dataset_end_to_end_with_two_column_features(
    tmp_path: Path, tiny_published_inputs: dict[str, object]
) -> None:
    output_dir = tmp_path / "prepared"
    samples_path = tmp_path / "samples.tsv"

    provenance = prep.prepare_dataset(
        matrix_dir=tiny_published_inputs["matrix_dir"],
        metadata_xlsx=tiny_published_inputs["metadata"],
        out=output_dir,
        samples_tsv=samples_path,
    )

    expected_counts = tiny_published_inputs["counts"]
    for index, group in enumerate(
        ("no_tumor", "low_grade_glioma", "high_grade_glioma")
    ):
        path = output_dir / f"{group}.h5ad"
        assert path.is_file()
        result = ad.read_h5ad(path)
        np.testing.assert_array_equal(result.X.toarray(), expected_counts[[index]])
        assert result.X.dtype == np.int32
        assert result.obs_names.tolist() == [tiny_published_inputs["barcodes"][index]]
        assert result.obs["condition"].tolist() == [group]
        assert result.obs["final_celltype"].tolist() == ["Myeloid"]
        assert result.obs["source_cell_type"].tolist() == ["Myeloid"]
        assert result.obs["source_broad_cell_type"].tolist() == ["Myeloid"]
        assert result.obs["source_doublet"].tolist() == ["Singlet"]
        assert result.var["feature_types"].tolist() == ["Gene Expression"] * 3
        assert result.uns["source"]["group"] == provenance["groups"][group]["label"]

    samples = pd.read_csv(samples_path, sep="\t", keep_default_na=False)
    assert samples["sample"].tolist() == [
        "no_tumor",
        "low_grade_glioma",
        "high_grade_glioma",
    ]
    assert all(Path(path).is_absolute() for path in samples["path"])
    assert provenance["validation"]["barcode_order_exact"] is True
    assert provenance["validation"]["row_sums_equal_nCount_RNA"] is True
    assert provenance["validation"]["detected_genes_equal_nFeature_RNA"] is True
    assert json.loads((output_dir / "provenance.json").read_text()) == provenance
    checksum_lines = (output_dir / "SHA256SUMS").read_text().splitlines()
    assert any(str(output_dir.resolve() / "no_tumor.h5ad") in line for line in checksum_lines)
    assert any(str(Path(tiny_published_inputs["metadata"]).resolve()) in line for line in checksum_lines)


def test_metadata_parser_and_barcode_order_are_exact(
    tiny_published_inputs: dict[str, object]
) -> None:
    metadata = prep.read_metadata_xlsx(tiny_published_inputs["metadata"])
    assert metadata.index.tolist() == tiny_published_inputs["barcodes"]
    assert metadata["nCount_RNA"].dtype == np.int64
    assert metadata["Samples"].tolist() == ["No tumor", "LGG", "HGG"]

    reordered = list(reversed(tiny_published_inputs["barcodes"]))
    with pytest.raises(prep.PreparationError, match="barcode order differs"):
        prep.validate_barcode_order(reordered, metadata)


def test_reconstruction_rejects_non_integer_estimate() -> None:
    normalized = sp.csr_matrix([[0.5]], dtype=np.float64)
    with pytest.raises(prep.PreparationError, match="not recoverable as an integer"):
        prep.reconstruct_counts(normalized, [10_000], [1])


def test_reconstruction_rejects_wrong_row_sum() -> None:
    normalized = sp.csr_matrix(
        [[np.log1p(10_000 / 3), np.log1p(10_000 / 3)]], dtype=np.float64
    )
    with pytest.raises(prep.PreparationError, match="row sums do not match nCount_RNA"):
        prep.reconstruct_counts(normalized, [3], [2])


def test_reconstruction_rejects_wrong_detected_gene_count() -> None:
    normalized = sp.csr_matrix(
        [[np.log1p(5_000), np.log1p(5_000)]], dtype=np.float64
    )
    with pytest.raises(prep.PreparationError, match="detected-gene counts"):
        prep.reconstruct_counts(normalized, [2], [1])
