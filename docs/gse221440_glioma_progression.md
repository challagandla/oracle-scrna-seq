# GSE221440 malignant-glioma immune progression

This reproducible example analyzes the public mouse CD45-positive scRNA-seq
cohort [GSE221440](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221440):
no tumor, low-grade glioma, and high-grade glioma. The primary publication is
[Yeo et al., Cell Reports (2023)](https://doi.org/10.1016/j.celrep.2023.112197).

All downloaded and generated artifacts live under the ignored directory
`results/gse221440_glioma_progression_2026-07-13/`. Only the preparation code,
curated markers/modules, project configuration, and this reproducibility note
belong in Git.

## Acquisition and count reconstruction

GEO provides a 10x-style matrix whose values are Seurat `LogNormalize` values,
not integers. The accompanying metadata provides each cell's original
`nCount_RNA` and `nFeature_RNA`. `scripts/prepare_gse221440.py` exactly inverts
the transform:

```text
count_ij = round(expm1(value_ij) * nCount_RNA_i / 10,000)
```

The preparer refuses to continue unless every reconstructed value is integer,
every cell sum equals `nCount_RNA`, every detected-gene count equals
`nFeature_RNA`, and matrix barcodes exactly match the metadata. It then writes
one raw-count `.h5ad` per true stage/library and a run-specific sample sheet.

## Run

```bash
PROJECT=results/gse221440_glioma_progression_2026-07-13

python scripts/prepare_gse221440.py \
  --matrix-dir "$PROJECT/inputs/filtered_feature_bc_matrix" \
  --metadata-xlsx "$PROJECT/downloads/GSE221440_metadata.xlsx" \
  --out "$PROJECT/inputs/prepared" \
  --samples-tsv "$PROJECT/config/samples.tsv"

snakemake --snakefile workflow/Snakefile \
  --configfile config/projects/gse221440_glioma_progression_2026-07-13.yaml \
  --cores 8
```

The default target includes QC, submitter-provided doublet removal,
normalization, HVGs/PCA, UMAP, Leiden clustering, markers, annotation, PAGA,
tertiary progression analysis, the visual report, and a placeholder MultiQC
page (raw FASTQs are intentionally not part of this processed-data run).

## Statistical boundary

Each stage is represented by one pooled 10x library (two animals for no tumor;
three for each tumor stage). Cells are not independent biological replicates.
Accordingly, the tertiary report presents composition, module trends,
expression effect sizes, and cross-sectional pseudo-progression descriptively.
It does not report cell-level p-values as if thousands of cells were thousands
of mice, and formal pseudobulk DE is disabled.
