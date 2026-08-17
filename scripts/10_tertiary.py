#!/usr/bin/env python3
"""Tertiary, group-aware biological analysis and visual reporting.

This stage intentionally separates descriptive single-cell evidence from
sample-level inference. When public data contain only one pooled library per
group, it reports effect sizes and pseudo-progression without cell-level
p-values that would treat cells as independent biological replicates.
"""

from __future__ import annotations

import argparse
import base64
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, os.path.join(os.path.dirname(__file__)))

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import scipy.sparse as sp
from scipy.stats import spearmanr

from utils.io_utils import load_adata, save_adata


CAUTION = (
    "This cohort has one pooled 10x library per biological stage. Cells are "
    "nested observations, not biological replicates. Group effects, composition "
    "and pseudo-progression are descriptive; no cell-level p-values are used for "
    "stage claims."
)


def choose_cell_type_key(adata: ad.AnnData, requested: str) -> str:
    candidates = [
        requested,
        "source_cell_type",
        "cell_type_manual",
        "celltypist_majority",
        "predicted_celltype",
        "leiden",
    ]
    for key in candidates:
        if key and key in adata.obs.columns:
            return key
    raise ValueError("No usable cell-type or cluster annotation found in adata.obs")


def resolve_groups(adata: ad.AnnData, group_key: str, requested: list[str]) -> list[str]:
    if group_key not in adata.obs.columns:
        raise ValueError(f"Group key '{group_key}' is absent from adata.obs")
    observed = [str(value) for value in adata.obs[group_key].dropna().unique()]
    if requested:
        missing = [value for value in requested if value not in observed]
        if missing:
            raise ValueError(f"Configured group_order values are absent: {missing}")
        return requested + sorted(set(observed) - set(requested))
    return sorted(observed)


def load_modules(path: str) -> dict[str, list[str]]:
    if not path:
        return {}
    with open(path, encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict):
        raise ValueError("modules_json must contain {module_name: [genes, ...]}")
    return {str(name): [str(gene) for gene in genes] for name, genes in data.items()}


def add_module_scores(
    adata: ad.AnnData,
    modules: dict[str, list[str]],
) -> tuple[list[str], dict[str, list[str]]]:
    universe = set(adata.raw.var_names if adata.raw is not None else adata.var_names)
    score_keys: list[str] = []
    present_by_module: dict[str, list[str]] = {}
    for name, genes in modules.items():
        present = [gene for gene in genes if gene in universe]
        present_by_module[name] = present
        if len(present) < 2:
            print(f"Skipping module '{name}': only {len(present)} genes present")
            continue
        key = "module_" + "".join(char if char.isalnum() else "_" for char in name).strip("_")
        sc.tl.score_genes(
            adata,
            gene_list=present,
            score_name=key,
            use_raw=adata.raw is not None,
            ctrl_size=min(50, max(10, len(present) * 2)),
            random_state=42,
        )
        score_keys.append(key)
    return score_keys, present_by_module


def composition_tables(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    counts = pd.crosstab(adata.obs[group_key], adata.obs[cell_type_key]).reindex(
        groups, fill_value=0
    )
    proportions = counts.div(counts.sum(axis=1).replace(0, np.nan), axis=0)
    counts.index.name = group_key
    proportions.index.name = group_key
    return counts, proportions


def retention_tables(
    samples_tsv: str,
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare deposited cells with cells retained after QC and doublet removal."""
    if not samples_tsv:
        return pd.DataFrame(), pd.DataFrame()
    samples = pd.read_csv(samples_tsv, sep="\t", dtype=str)
    required = {"sample", "path"}
    if not required.issubset(samples.columns):
        raise ValueError(f"samples_tsv must contain {sorted(required)} for retention auditing")

    input_counts: dict[str, pd.Series] = {}
    for _, row in samples.iterrows():
        group = str(row[group_key]) if group_key in row.index else str(row["sample"])
        if group not in groups:
            continue
        source = ad.read_h5ad(row["path"], backed="r")
        try:
            if cell_type_key not in source.obs.columns:
                raise ValueError(
                    f"Input {row['path']} lacks '{cell_type_key}', required for retention auditing"
                )
            counts = source.obs[cell_type_key].astype(str).value_counts()
            input_counts[group] = input_counts.get(group, pd.Series(dtype=int)).add(
                counts, fill_value=0
            )
        finally:
            if source.isbacked:
                source.file.close()

    retained = pd.crosstab(adata.obs[group_key], adata.obs[cell_type_key]).reindex(
        groups, fill_value=0
    )
    cell_types = sorted(
        set(retained.columns).union(*(set(series.index) for series in input_counts.values()))
    )
    rows: list[dict[str, object]] = []
    for group in groups:
        before = input_counts.get(group, pd.Series(dtype=int))
        for cell_type in cell_types:
            input_cells = int(before.get(cell_type, 0))
            retained_cells = int(retained.loc[group].get(cell_type, 0))
            rows.append(
                {
                    group_key: group,
                    cell_type_key: cell_type,
                    "input_cells": input_cells,
                    "retained_cells": retained_cells,
                    "retention_fraction": (
                        retained_cells / input_cells if input_cells else np.nan
                    ),
                }
            )
    by_cell_type = pd.DataFrame(rows)
    by_group = (
        by_cell_type.groupby(group_key, observed=True)[["input_cells", "retained_cells"]]
        .sum()
        .reindex(groups)
        .reset_index()
    )
    by_group["retention_fraction"] = (
        by_group["retained_cells"] / by_group["input_cells"].replace(0, np.nan)
    )
    return by_group, by_cell_type


def module_summary(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    score_keys: list[str],
    groups: list[str],
) -> pd.DataFrame:
    if not score_keys:
        return pd.DataFrame()
    frame = adata.obs[[group_key, cell_type_key] + score_keys].copy()
    frame[group_key] = pd.Categorical(frame[group_key], categories=groups, ordered=True)
    summary = (
        frame.groupby([group_key, cell_type_key], observed=True)[score_keys]
        .agg(["count", "mean", "median"])
        .reset_index()
    )
    summary.columns = [
        "_".join(str(part) for part in column if str(part))
        if isinstance(column, tuple)
        else str(column)
        for column in summary.columns
    ]
    return summary


def _expression_source(adata: ad.AnnData):
    if adata.raw is not None:
        return adata.raw.X, np.asarray(adata.raw.var_names, dtype=str)
    return adata.X, np.asarray(adata.var_names, dtype=str)


def _mean_and_fraction(matrix, mask: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    subset = matrix[mask]
    if subset.shape[0] == 0:
        raise ValueError("Cannot summarize an empty expression subset")
    means = np.asarray(subset.mean(axis=0)).ravel()
    if sp.issparse(subset):
        fractions = np.asarray((subset > 0).mean(axis=0)).ravel()
    else:
        fractions = np.mean(np.asarray(subset) > 0, axis=0)
    return means, fractions


def descriptive_stage_effects(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    baseline: str,
    min_cells: int = 30,
    top_n: int = 25,
) -> pd.DataFrame:
    """Return top expression effect sizes without pseudoreplicated p-values."""
    matrix, genes = _expression_source(adata)
    group_values = adata.obs[group_key].astype(str).to_numpy()
    cell_values = adata.obs[cell_type_key].astype(str).to_numpy()
    rows: list[dict[str, object]] = []

    for cell_type in sorted(pd.unique(cell_values)):
        reference_mask = (group_values == baseline) & (cell_values == cell_type)
        if reference_mask.sum() < min_cells:
            continue
        ref_mean, ref_pct = _mean_and_fraction(matrix, reference_mask)
        for group in groups:
            if group == baseline:
                continue
            test_mask = (group_values == group) & (cell_values == cell_type)
            if test_mask.sum() < min_cells:
                continue
            test_mean, test_pct = _mean_and_fraction(matrix, test_mask)
            delta = test_mean - ref_mean
            delta_pct = test_pct - ref_pct
            rank_score = np.abs(delta) * np.sqrt(np.maximum(test_pct, ref_pct))
            candidates = np.flatnonzero(np.maximum(test_pct, ref_pct) >= 0.05)
            if candidates.size == 0:
                continue
            selected = candidates[np.argsort(rank_score[candidates])[::-1][:top_n]]
            for rank, index in enumerate(selected, start=1):
                rows.append(
                    {
                        "cell_type": cell_type,
                        "contrast": f"{group}_vs_{baseline}",
                        "group": group,
                        "baseline": baseline,
                        "gene": genes[index],
                        "mean_log_group": float(test_mean[index]),
                        "mean_log_baseline": float(ref_mean[index]),
                        "delta_mean_log": float(delta[index]),
                        "fraction_group": float(test_pct[index]),
                        "fraction_baseline": float(ref_pct[index]),
                        "delta_fraction": float(delta_pct[index]),
                        "descriptive_score": float(rank_score[index]),
                        "n_cells_group": int(test_mask.sum()),
                        "n_cells_baseline": int(reference_mask.sum()),
                        "descriptive_rank": rank,
                    }
                )
    result = pd.DataFrame(rows)
    if result.empty:
        return result
    result = result.sort_values(
        ["descriptive_score", "cell_type", "contrast", "gene"],
        ascending=[False, True, True, True],
    ).reset_index(drop=True)
    result.insert(0, "global_descriptive_rank", np.arange(1, len(result) + 1))
    return result


def compute_pseudo_progression(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    baseline: str,
) -> dict[str, object]:
    cell_type = adata.obs[cell_type_key].astype(str)
    if "source_broad_cell_type" in adata.obs.columns:
        mask = adata.obs["source_broad_cell_type"].astype(str).str.lower().eq("myeloid")
    else:
        mask = cell_type.str.contains("microglia|macroph|monocyte|myeloid", case=False, regex=True)
    if int(mask.sum()) < 100:
        return {"status": "skipped", "reason": "fewer than 100 myeloid cells"}

    subset = adata[mask.to_numpy()].copy()
    representation = "X_pca_corrected" if "X_pca_corrected" in subset.obsm else "X_pca"
    if representation not in subset.obsm:
        return {"status": "skipped", "reason": "no PCA representation"}
    n_pcs = min(30, subset.obsm[representation].shape[1])
    n_neighbors = min(30, max(5, subset.n_obs - 1))
    sc.pp.neighbors(subset, n_neighbors=n_neighbors, n_pcs=n_pcs, use_rep=representation)
    sc.tl.diffmap(subset, n_comps=min(15, subset.n_obs - 1))

    root_mask = subset.obs[group_key].astype(str).eq(baseline)
    microglia = subset.obs[cell_type_key].astype(str).str.contains("microglia", case=False)
    candidates = np.flatnonzero((root_mask & microglia).to_numpy())
    if candidates.size == 0:
        candidates = np.flatnonzero(root_mask.to_numpy())
    if candidates.size == 0:
        return {"status": "skipped", "reason": "no baseline root candidates"}

    # Use the most central baseline microglial cell in diffusion space as the
    # root. This is deterministic and independent of the curated module list.
    root_coordinates = np.asarray(subset.obsm["X_diffmap"])[candidates, 1:]
    root_centroid = np.nanmedian(root_coordinates, axis=0)
    root_distance = np.nansum((root_coordinates - root_centroid) ** 2, axis=1)
    root_index = int(candidates[np.nanargmin(root_distance)])
    subset.uns["iroot"] = root_index
    sc.tl.dpt(subset, n_dcs=min(10, subset.obsm["X_diffmap"].shape[1] - 1))

    adata.obs["myeloid_pseudotime"] = np.nan
    adata.obs.loc[subset.obs_names, "myeloid_pseudotime"] = subset.obs["dpt_pseudotime"].astype(float)
    stage_medians = (
        subset.obs.assign(_pseudotime=subset.obs["dpt_pseudotime"].astype(float))
        .groupby(group_key, observed=True)["_pseudotime"]
        .median()
        .reindex(groups)
        .dropna()
    )
    rho = (
        float(spearmanr(np.arange(len(stage_medians)), stage_medians.to_numpy()).statistic)
        if len(stage_medians) >= 2
        else np.nan
    )
    return {
        "status": "complete",
        "n_myeloid_cells": int(subset.n_obs),
        "root_cell": str(subset.obs_names[root_index]),
        "root_group": baseline,
        "root_rule": "baseline microglial cell nearest the diffusion-space median",
        "stage_median_pseudotime": {
            str(group): float(value) for group, value in stage_medians.items()
        },
        "stage_median_order_spearman_rho": rho,
        "interpretation": (
            "Descriptive cross-sectional stage-median pseudo-progression; "
            "not longitudinal time or replicate-level inference."
        ),
    }


def plot_umaps(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    fig_dir: Path,
) -> None:
    sc.pl.umap(adata, color=group_key, show=False, frameon=False, size=7)
    plt.gcf().savefig(fig_dir / "01_umap_group.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    sc.pl.umap(adata, color=cell_type_key, show=False, frameon=False, size=7)
    plt.gcf().savefig(fig_dir / "02_umap_cell_type.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    coordinates = np.asarray(adata.obsm["X_umap"])
    ncols = min(3, len(groups))
    nrows = int(np.ceil(len(groups) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5 * ncols, 4.5 * nrows), squeeze=False)
    colors = sns.color_palette("colorblind", n_colors=len(groups))
    group_values = adata.obs[group_key].astype(str).to_numpy()
    for ax, group, color in zip(axes.flat, groups, colors, strict=False):
        selected = group_values == group
        ax.scatter(coordinates[:, 0], coordinates[:, 1], s=1.5, c="#d9d9d9", alpha=0.25)
        ax.scatter(coordinates[selected, 0], coordinates[selected, 1], s=3, c=[color], alpha=0.75)
        ax.set_title(f"{group} (n={selected.sum():,})")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_frame_on(False)
    for ax in list(axes.flat)[len(groups):]:
        ax.set_visible(False)
    fig.suptitle("Stage-resolved UMAP", y=1.01, fontsize=14)
    fig.tight_layout()
    fig.savefig(fig_dir / "03_umap_group_facets.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_composition(
    counts: pd.DataFrame,
    proportions: pd.DataFrame,
    baseline: str,
    fig_dir: Path,
) -> None:
    fig, ax = plt.subplots(figsize=(max(9, counts.shape[1] * 0.65), 5.5))
    proportions.plot.bar(stacked=True, ax=ax, colormap="tab20", width=0.8)
    ax.set_ylabel("Fraction of cells")
    ax.set_xlabel("")
    ax.set_title("Cell-type composition across progression stages")
    ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=7)
    fig.tight_layout()
    fig.savefig(fig_dir / "04_cell_type_composition.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

    # Keep true baseline zeros: the pseudocount makes populations that emerge
    # in tumour stages visible instead of silently converting their ratios to
    # NaN and dropping them from the heatmap.
    baseline_values = proportions.loc[baseline]
    log2fc = np.log2((proportions + 1e-4).div(baseline_values + 1e-4, axis=1))
    fig, ax = plt.subplots(
        figsize=(max(9, counts.shape[1] * 0.65), max(3.5, counts.shape[0] * 0.8))
    )
    sns.heatmap(
        log2fc,
        cmap="vlag",
        center=0,
        linewidths=0.3,
        ax=ax,
        cbar_kws={"label": "log2 proportion ratio"},
    )
    ax.set_title(f"Composition shifts relative to {baseline}")
    ax.set_xlabel("Cell type")
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(fig_dir / "05_composition_log2_ratio_heatmap.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_retention(
    retention: pd.DataFrame,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    fig_dir: Path,
) -> None:
    if retention.empty:
        return
    matrix = retention.pivot(
        index=group_key, columns=cell_type_key, values="retention_fraction"
    ).reindex(groups)
    fig, ax = plt.subplots(
        figsize=(max(9, matrix.shape[1] * 0.65), max(3.5, matrix.shape[0] * 0.8))
    )
    sns.heatmap(
        matrix,
        cmap="crest",
        vmin=0,
        vmax=1,
        linewidths=0.3,
        ax=ax,
        cbar_kws={"label": "Fraction retained"},
    )
    ax.set_title("Cell retention after QC and doublet removal")
    ax.set_xlabel("Cell type")
    ax.set_ylabel("")
    fig.tight_layout()
    fig.savefig(fig_dir / "11_cell_retention_heatmap.png", dpi=180, bbox_inches="tight")
    plt.close(fig)

def plot_modules(
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    score_keys: list[str],
    fig_dir: Path,
) -> None:
    if not score_keys:
        return
    long = adata.obs[[group_key, cell_type_key] + score_keys].melt(
        id_vars=[group_key, cell_type_key],
        value_vars=score_keys,
        var_name="module",
        value_name="score",
    )
    long["module"] = long["module"].str.replace("module_", "", regex=False).str.replace("_", " ")
    long[group_key] = pd.Categorical(long[group_key], categories=groups, ordered=True)

    g = sns.catplot(
        data=long,
        x=group_key,
        y="score",
        col="module",
        col_wrap=2,
        kind="box",
        showfliers=False,
        sharey=False,
        height=3.3,
        aspect=1.2,
        palette="colorblind",
    )
    g.set_xticklabels(rotation=25, ha="right")
    g.set_axis_labels("", "Module score")
    g.fig.suptitle("Progression-associated gene programs", y=1.02)
    g.savefig(fig_dir / "06_module_scores_by_group.png", dpi=180, bbox_inches="tight")
    plt.close(g.fig)

    means = long.groupby([cell_type_key, group_key, "module"], observed=True)["score"].mean().reset_index()
    means["cell_stage"] = means[cell_type_key].astype(str) + " | " + means[group_key].astype(str)
    heat = means.pivot(index="cell_stage", columns="module", values="score")
    keep = heat.notna().sum(axis=1).gt(0)
    heat = heat.loc[keep]
    if not heat.empty:
        fig, ax = plt.subplots(figsize=(max(7, heat.shape[1] * 1.2), max(6, heat.shape[0] * 0.28)))
        sns.heatmap(heat, cmap="vlag", center=0, ax=ax, linewidths=0.2)
        ax.set_title("Mean module score by cell type and stage")
        ax.set_xlabel("")
        ax.set_ylabel("")
        fig.tight_layout()
        fig.savefig(fig_dir / "07_module_cell_type_heatmap.png", dpi=180, bbox_inches="tight")
        plt.close(fig)


def plot_pseudotime(
    adata: ad.AnnData,
    group_key: str,
    groups: list[str],
    fig_dir: Path,
) -> None:
    if "myeloid_pseudotime" not in adata.obs.columns or adata.obs["myeloid_pseudotime"].notna().sum() == 0:
        return
    sc.pl.umap(
        adata,
        color="myeloid_pseudotime",
        show=False,
        frameon=False,
        cmap="viridis",
        size=7,
        na_color="#e3e3e3",
    )
    plt.gcf().savefig(fig_dir / "08_myeloid_pseudotime_umap.png", dpi=180, bbox_inches="tight")
    plt.close("all")

    frame = adata.obs.loc[adata.obs["myeloid_pseudotime"].notna(), [group_key, "myeloid_pseudotime"]].copy()
    frame[group_key] = pd.Categorical(frame[group_key], categories=groups, ordered=True)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    sns.kdeplot(
        data=frame,
        x="myeloid_pseudotime",
        hue=group_key,
        hue_order=groups,
        common_norm=False,
        fill=False,
        linewidth=2,
        ax=ax,
    )
    ax.set_title("Myeloid pseudo-progression by stage")
    ax.set_xlabel("Diffusion pseudotime")
    fig.tight_layout()
    fig.savefig(fig_dir / "09_myeloid_pseudotime_density.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_annotation_concordance(
    adata: ad.AnnData,
    source_key: str,
    fig_dir: Path,
) -> None:
    if source_key == "predicted_celltype" or "predicted_celltype" not in adata.obs.columns:
        return
    table = pd.crosstab(
        adata.obs[source_key],
        adata.obs["predicted_celltype"],
        normalize="index",
    )
    fig, ax = plt.subplots(figsize=(max(7, table.shape[1] * 0.8), max(5, table.shape[0] * 0.5)))
    sns.heatmap(table, cmap="Blues", vmin=0, vmax=1, linewidths=0.2, ax=ax)
    ax.set_title("Pipeline marker annotation vs source annotation")
    ax.set_xlabel("Pipeline-predicted cell type")
    ax.set_ylabel("Source cell type")
    fig.tight_layout()
    fig.savefig(fig_dir / "10_annotation_concordance.png", dpi=180, bbox_inches="tight")
    plt.close(fig)


def _image_card(path: Path, root: Path) -> str:
    payload = base64.b64encode(path.read_bytes()).decode("ascii")
    caption = path.stem.replace("_", " ")
    relative = path.relative_to(root)
    return (
        '<figure><img loading="lazy" src="data:image/png;base64,'
        + payload
        + f'" alt="{caption}"><figcaption>{relative}</figcaption></figure>'
    )


def render_report(
    out_path: Path,
    title: str,
    accession: str,
    study_url: str,
    paper_url: str,
    adata: ad.AnnData,
    group_key: str,
    cell_type_key: str,
    groups: list[str],
    counts: pd.DataFrame,
    retention_by_group: pd.DataFrame,
    retention_by_cell_type: pd.DataFrame,
    effects: pd.DataFrame,
    module_table: pd.DataFrame,
    pseudo_summary: dict[str, object],
    present_modules: dict[str, list[str]],
    fig_dir: Path,
) -> None:
    links = []
    if accession:
        links.append(f"<strong>Accession:</strong> {accession}")
    if study_url:
        links.append(f'<a href="{study_url}">GEO record</a>')
    if paper_url:
        links.append(f'<a href="{paper_url}">Primary paper</a>')
    stats = {
        "Input cells": (
            f"{int(retention_by_group['input_cells'].sum()):,}"
            if not retention_by_group.empty
            else "not audited"
        ),
        "Cells retained": f"{adata.n_obs:,}",
        "Genes": f"{adata.n_vars:,}",
        "Groups": len(groups),
        "Cell types": int(adata.obs[cell_type_key].nunique()),
    }
    stat_html = "".join(
        f'<div class="stat"><span>{value}</span><small>{label}</small></div>'
        for label, value in stats.items()
    )
    figures = "".join(_image_card(path, out_path.parent) for path in sorted(fig_dir.glob("*.png")))
    effects_preview = (
        effects.head(40).to_html(index=False, border=0, classes="table")
        if not effects.empty
        else "<p>No stage effects met minimum cell thresholds.</p>"
    )
    module_preview = (
        module_table.head(40).to_html(index=False, border=0, classes="table")
        if not module_table.empty
        else "<p>No gene modules were scored.</p>"
    )
    modules_html = "".join(
        f"<li><strong>{name}</strong>: {', '.join(genes)}</li>"
        for name, genes in present_modules.items()
    )
    retention_group_html = (
        retention_by_group.to_html(index=False, border=0, classes="table", float_format=lambda x: f"{x:.3f}")
        if not retention_by_group.empty
        else "<p>Input sample paths were not supplied, so retention could not be audited.</p>"
    )
    retention_cell_html = (
        retention_by_cell_type.to_html(index=False, border=0, classes="table", float_format=lambda x: f"{x:.3f}")
        if not retention_by_cell_type.empty
        else ""
    )
    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title}</title><style>
:root{{--ink:#17212b;--muted:#5d6b78;--accent:#087e8b;--panel:#fff;--bg:#eef3f5;--warn:#fff4d6}}
*{{box-sizing:border-box}}body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.55 system-ui,sans-serif}}
header{{padding:38px max(5vw,24px);color:white;background:linear-gradient(125deg,#12324a,#087e8b)}}
header h1{{margin:0 0 8px;font-size:clamp(1.8rem,4vw,3rem)}}header p{{margin:4px 0;opacity:.9}}
main{{max-width:1450px;margin:auto;padding:28px}}section{{background:var(--panel);padding:24px;margin:0 0 24px;border-radius:14px;box-shadow:0 3px 15px #17314214}}
h2{{margin-top:0;color:#12324a}}.warning{{background:var(--warn);border-left:6px solid #d69e00}}
.stats{{display:flex;gap:14px;flex-wrap:wrap}}.stat{{min-width:160px;padding:15px;border-radius:10px;background:#e7f4f5}}
.stat span{{display:block;font-size:1.65rem;font-weight:750}}.stat small{{color:var(--muted)}}
.gallery{{display:grid;grid-template-columns:repeat(auto-fit,minmax(380px,1fr));gap:18px}}figure{{margin:0;border:1px solid #dce5e8;border-radius:10px;overflow:hidden;background:white}}
figure img{{display:block;width:100%;height:auto}}figcaption{{padding:8px 12px;color:var(--muted);font-size:.82rem}}
.scroll{{overflow:auto;max-height:640px}}table{{border-collapse:collapse;width:100%;font-size:.82rem}}th{{position:sticky;top:0;background:#12324a;color:white}}th,td{{padding:7px 9px;border-bottom:1px solid #e5eaec;text-align:left}}
a{{color:#9ee8ee}}code{{background:#edf1f2;padding:2px 5px;border-radius:4px}}
</style></head><body>
<header><h1>{title}</h1><p>{' &nbsp; | &nbsp; '.join(links)}</p><p>Group axis: <code>{group_key}</code> · Annotation: <code>{cell_type_key}</code></p></header>
<main>
<section><h2>Analysis overview</h2><div class="stats">{stat_html}</div><p>Ordered groups: {' → '.join(groups)}</p></section>
<section class="warning"><h2>Statistical interpretation</h2><p>{CAUTION}</p><p>Observed cell-type proportions may combine biology with stage- and cell-type-specific retention after QC/doublet removal. Interpret composition together with the retention audit below.</p><p>Pseudo-progression: {pseudo_summary.get('interpretation', pseudo_summary.get('reason', pseudo_summary.get('status')))}</p></section>
<section><h2>Best visualizations</h2><div class="gallery">{figures}</div></section>
<section><h2>Preprocessing retention audit</h2><p>Deposited cells versus final retained singlets. Unequal retention is a descriptive sensitivity warning, not a correction or significance test.</p><div class="scroll">{retention_group_html}</div><div class="scroll">{retention_cell_html}</div></section>
<section><h2>Cell counts by group and cell type</h2><div class="scroll">{counts.to_html(border=0, classes='table')}</div></section>
<section><h2>Curated gene programs</h2><ul>{modules_html}</ul><div class="scroll">{module_preview}</div></section>
<section><h2>Top descriptive stage effects</h2><p>Ranked by absolute mean-log-expression shift weighted by expressing-cell fraction; no inferential p-values.</p><div class="scroll">{effects_preview}</div></section>
<section><h2>Reproducibility</h2><p>Machine-readable tables, <code>summary.json</code>, the analysis-ready <code>tertiary.h5ad</code>, and all figures are beside this report.</p></section>
</main></body></html>"""
    out_path.write_text(html, encoding="utf-8")


def run_tertiary_analysis(args: argparse.Namespace) -> dict[str, object]:
    out_dir = Path(args.out)
    fig_dir = out_dir / "figures"
    table_dir = out_dir / "tables"
    fig_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)

    adata = load_adata(args.input)
    cell_type_key = choose_cell_type_key(adata, args.cell_type_key)
    groups = resolve_groups(adata, args.group_key, args.group_order)
    if len(groups) < 2:
        raise ValueError("Tertiary analysis requires at least two groups")
    baseline = args.baseline or groups[0]
    if baseline not in groups:
        raise ValueError(f"Baseline '{baseline}' is not in group order {groups}")
    adata.obs[args.group_key] = pd.Categorical(
        adata.obs[args.group_key].astype(str), categories=groups, ordered=True
    )

    modules = load_modules(args.modules_json)
    score_keys, present_modules = add_module_scores(adata, modules)
    counts, proportions = composition_tables(
        adata, args.group_key, cell_type_key, groups
    )
    retention_by_group, retention_by_cell_type = retention_tables(
        args.samples_tsv, adata, args.group_key, cell_type_key, groups
    )
    module_table = module_summary(
        adata, args.group_key, cell_type_key, score_keys, groups
    )
    effects = descriptive_stage_effects(
        adata,
        args.group_key,
        cell_type_key,
        groups,
        baseline,
        min_cells=args.min_cells,
        top_n=args.top_effects,
    )
    pseudo_summary = compute_pseudo_progression(
        adata,
        args.group_key,
        cell_type_key,
        groups,
        baseline,
    )

    counts.to_csv(table_dir / "cell_counts_by_group_cell_type.csv")
    proportions.to_csv(table_dir / "cell_proportions_by_group_cell_type.csv")
    retention_by_group.to_csv(table_dir / "cell_retention_by_group.csv", index=False)
    retention_by_cell_type.to_csv(
        table_dir / "cell_retention_by_group_cell_type.csv", index=False
    )
    effects.to_csv(table_dir / "descriptive_stage_effects.csv", index=False)
    module_table.to_csv(table_dir / "module_scores_by_group_cell_type.csv", index=False)
    if "myeloid_pseudotime" in adata.obs.columns:
        adata.obs[[args.group_key, cell_type_key, "myeloid_pseudotime"]].to_csv(
            table_dir / "myeloid_pseudotime.csv"
        )

    plot_umaps(adata, args.group_key, cell_type_key, groups, fig_dir)
    plot_composition(counts, proportions, baseline, fig_dir)
    plot_retention(retention_by_cell_type, args.group_key, cell_type_key, groups, fig_dir)
    plot_modules(adata, args.group_key, cell_type_key, groups, score_keys, fig_dir)
    plot_pseudotime(adata, args.group_key, groups, fig_dir)
    plot_annotation_concordance(adata, cell_type_key, fig_dir)

    save_adata(adata, str(out_dir / "tertiary.h5ad"))
    summary = {
        "project_title": args.project_title or "scRNA-seq tertiary analysis",
        "accession": args.accession,
        "input": os.path.abspath(args.input),
        "group_key": args.group_key,
        "group_order": groups,
        "baseline": baseline,
        "cell_type_key": cell_type_key,
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "groups": {group: int((adata.obs[args.group_key].astype(str) == group).sum()) for group in groups},
        "n_cell_types": int(adata.obs[cell_type_key].nunique()),
        "retention_by_group": retention_by_group.to_dict(orient="records"),
        "retention_caution": (
            "Cell-type composition may be influenced by differential QC and doublet retention."
        ),
        "modules_present": present_modules,
        "pseudo_progression": pseudo_summary,
        "statistical_caution": CAUTION,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    render_report(
        out_dir / "report.html",
        summary["project_title"],
        args.accession,
        args.study_url,
        args.paper_url,
        adata,
        args.group_key,
        cell_type_key,
        groups,
        counts,
        retention_by_group,
        retention_by_cell_type,
        effects,
        module_table,
        pseudo_summary,
        present_modules,
        fig_dir,
    )
    print(f"Tertiary report saved: {out_dir / 'report.html'}")
    return summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input")
    parser.add_argument("--out", required=True)
    parser.add_argument("--group-key", default="condition")
    parser.add_argument("--group-order", nargs="*", default=[])
    parser.add_argument("--baseline", default="")
    parser.add_argument("--cell-type-key", default="")
    parser.add_argument("--modules-json", default="")
    parser.add_argument("--samples-tsv", default="")
    parser.add_argument("--project-title", default="")
    parser.add_argument("--accession", default="")
    parser.add_argument("--study-url", default="")
    parser.add_argument("--paper-url", default="")
    parser.add_argument("--min-cells", type=int, default=30)
    parser.add_argument("--top-effects", type=int, default=25)
    return parser.parse_args()


if __name__ == "__main__":
    run_tertiary_analysis(parse_args())
