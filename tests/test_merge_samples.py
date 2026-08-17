import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


def test_gene_filter_is_applied_globally_after_merge(tmp_path):
    input_dir = tmp_path / "analysis"
    genes = ["cross_sample", "singleton", "common"]
    matrices = {
        "sample_a": np.array([[1, 1, 1], [0, 0, 1]], dtype=np.int32),
        "sample_b": np.array([[1, 0, 1], [0, 0, 1]], dtype=np.int32),
    }

    rows = []
    for sample, matrix in matrices.items():
        stage_dir = input_dir / sample / "01_doublets"
        stage_dir.mkdir(parents=True)
        adata = ad.AnnData(
            X=sparse.csr_matrix(matrix),
            obs=pd.DataFrame(index=[f"{sample}_cell_1", f"{sample}_cell_2"]),
            var=pd.DataFrame(index=genes),
        )
        adata.write_h5ad(stage_dir / "no_doublets.h5ad")
        rows.append({"sample": sample, "batch": sample, "condition": sample})

    samples_tsv = tmp_path / "samples.tsv"
    pd.DataFrame(rows).to_csv(samples_tsv, sep="\t", index=False)
    output_dir = tmp_path / "merged"

    subprocess.run(
        [
            sys.executable,
            str(Path(__file__).parents[1] / "scripts" / "merge_samples.py"),
            "--samples-tsv",
            str(samples_tsv),
            "--input-dir",
            str(input_dir),
            "--min-cells",
            "2",
            "--out",
            str(output_dir),
        ],
        check=True,
    )

    merged = ad.read_h5ad(output_dir / "merged.h5ad")
    assert list(merged.var_names) == ["cross_sample", "common"]
    assert merged.n_obs == 4
