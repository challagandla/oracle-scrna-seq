import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def _load_marker_module():
    path = Path(__file__).parents[1] / "scripts" / "07_markers_de.py"
    spec = importlib.util.spec_from_file_location("markers_de", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_filtered_markers_export_without_unwritable_uns(tmp_path):
    rng = np.random.default_rng(42)
    matrix = rng.poisson(0.3, size=(80, 40)).astype(np.float32)
    matrix[:40, :4] += rng.poisson(4, size=(40, 4))
    matrix[40:, 4:8] += rng.poisson(4, size=(40, 4))
    adata = ad.AnnData(
        X=sparse.csr_matrix(matrix),
        obs=pd.DataFrame(
            {"leiden": pd.Categorical(["0"] * 40 + ["1"] * 40)},
            index=[f"cell_{index}" for index in range(80)],
        ),
        var=pd.DataFrame(index=[f"gene_{index}" for index in range(40)]),
    )
    sc.pp.normalize_total(adata, target_sum=10_000)
    sc.pp.log1p(adata)
    adata.raw = adata

    marker_module = _load_marker_module()
    marker_module.find_markers(
        adata,
        cluster_key="leiden",
        method="wilcoxon",
        n_genes=15,
        logfc_min=0.25,
        pct_min=0.1,
    )
    table = marker_module.markers_to_df(
        adata, n_genes=15, key="rank_genes_groups_filtered"
    )
    assert not table.empty
    assert table["gene"].notna().all()

    adata.uns.pop("rank_genes_groups_filtered")
    output = tmp_path / "markers.h5ad"
    adata.write_h5ad(output)
    restored = ad.read_h5ad(output)
    assert "rank_genes_groups" in restored.uns
    assert restored.uns["marker_filter"]["min_log2_fold_change"] == 0.25
