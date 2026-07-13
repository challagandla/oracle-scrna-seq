# Full Parameter Reference

All parameters are set in `config/config.yaml`.

## Top-level

| Parameter | Default | Description |
|-----------|---------|-------------|
| `samples_tsv` | `config/samples.tsv` | Path to sample sheet |
| `results_dir` | `results` | Run-specific output root; use `results/<project>-<date>/analysis` to isolate projects. |
| `logs_dir` | `logs` | Run-specific log root. |
| `species` | `human` | `human` or `mouse`; auto-sets gene prefixes |
| `mt_prefix` | `""` | Override MT prefix (`""` = auto from species) |
| `ribo_prefix` | `""` | Override ribosomal prefix |
| `hb_pattern` | `""` | Override Hb gene regex |

## qc

| Parameter | Default | Description |
|-----------|---------|-------------|
| `mad_counts` | `5` | MADs for total counts (log-scale). Lower = stricter. |
| `mad_genes` | `5` | MADs for gene counts (log-scale). |
| `mad_mt` | `3` | MADs for MT% (raw). More stringent than counts. |
| `mt_hard` | `8` | Hard MT% ceiling. Raise to 10–15 for neurons. |
| `min_cells` | `20` | Gene must appear in ≥ N cells across the merged dataset. Per-sample QC retains the shared feature universe. |
| `min_counts` | `500` | Hard floor for total counts per cell. |
| `min_genes` | `200` | Hard floor for detected genes per cell. |

## doublets

| Parameter | Default | Description |
|-----------|---------|-------------|
| `method` | `scrublet` | `scrublet`, `scdblfinder`, or trusted submitter `precomputed` calls. |
| `expected_rate` | `0.06` | Expected doublet fraction per lane (10X: ~0.8% per 1k cells). |
| `precomputed_key` | `source_doublet` | `adata.obs` column used when `method: precomputed`. |

## normalization

| Parameter | Default | Description |
|-----------|---------|-------------|
| `method` | `log` | `log` (library-size + log1p) or `scran` (pooling) |
| `target_sum` | `10000` | Target counts/cell for log-norm. |

## hvg_pca

| Parameter | Default | Description |
|-----------|---------|-------------|
| `n_top_genes` | `2000` | HVGs to select. 1500–3000 is typical. |
| `flavor` | `seurat_v3` | HVG method: `seurat_v3`, `seurat`, `cell_ranger`. |
| `n_pcs` | `50` | PCs to compute. |
| `n_pcs_use` | `30` | PCs to use downstream. See elbow plot. |

## batch

| Parameter | Default | Description |
|-----------|---------|-------------|
| `batch_key` | `""` | obs column with batch labels. `""` = skip. |
| `method` | `harmony` | `none`, `harmony`, `scvi`, or `combat` |
| `n_latent` | `30` | scVI latent dimensions. |

## embedding

| Parameter | Default | Description |
|-----------|---------|-------------|
| `n_neighbors` | `15` | kNN graph neighbors. 10–50. |
| `metric` | `euclidean` | Distance metric for kNN. |
| `min_dist` | `0.3` | UMAP: controls cluster tightness. 0.1–0.8. |
| `spread` | `1.0` | UMAP: scale of embedded space. |
| `use_rep` | `""` | Auto-set from batch method. Override if needed. |

## clustering

| Parameter | Default | Description |
|-----------|---------|-------------|
| `resolutions` | `[0.2, 0.4, 0.6, 0.8, 1.0, 1.2]` | Leiden resolutions to test. |
| `default_resolution` | `0.6` | Fallback if silhouette fails. |

## markers

| Parameter | Default | Description |
|-----------|---------|-------------|
| `method` | `wilcoxon` | `wilcoxon`, `t-test`, `logreg` |
| `n_genes` | `50` | Top N marker genes to store per cluster. |
| `logfc_min` | `0.25` | Minimum log2 fold-change for marker filtering. |
| `pct_min` | `0.1` | Minimum fraction of cells expressing gene. |
| `condition_key` | `""` | obs column for condition DE. `""` = skip. |
| `group1` | `""` | Reference group label. |
| `group2` | `""` | Test group label. |

## annotation

| Parameter | Default | Description |
|-----------|---------|-------------|
| `markers_json` | `""` | Path to `{cell_type: [gene1,...]}` JSON. `""` = built-in PBMC. |
| `celltypist` | `false` | Run CellTypist automated classification. |
| `celltypist_model` | `Immune_All_Low.pkl` | CellTypist model name. See [models](https://www.celltypist.org/models). |
| `manual_tsv` | `""` | Path to cluster→cell_type TSV. `""` = skip. |

## trajectory

| Parameter | Default | Description |
|-----------|---------|-------------|
| `run_paga` | `false` | Run PAGA cluster-level trajectory. |
| `loom_file` | `""` | Path to velocyto .loom for scVelo. `""` = skip. |

## tertiary

This optional stage performs replicate-aware descriptive tertiary analysis after
annotation/trajectory: group and cell-type composition, curated gene-module
scores, stage effect sizes, pseudo-progression, and a self-contained HTML visual
report. It deliberately does not manufacture sample-level p-values when a group
has only one pooled library.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enabled` | `false` | Add tertiary outputs to the default target. |
| `group_key` | `condition` | Ordered condition/progression column in `adata.obs`. |
| `group_order` | `[]` | Explicit biological order for plots and effects. |
| `baseline` | `""` | Reference group; defaults to the first ordered group. |
| `cell_type_key` | `""` | Annotation column; auto-selects a suitable key when blank. |
| `modules_json` | `""` | Curated gene modules to score and visualize. |
| `project_title` | `""` | Report title. |
| `accession` | `""` | Public accession shown in provenance. |
| `study_url` | `""` | Primary dataset record URL. |
| `paper_url` | `""` | Publication URL. |
