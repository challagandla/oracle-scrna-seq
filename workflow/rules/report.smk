"""
Rule: HTML summary report
"""

rule report:
    input:
        annotated = result_path("merged/08_annotate/annotated.h5ad"),
        qc_figs   = expand(result_path("{sample}/00_qc/figures"), sample=SAMPLES),
        clust_csv = result_path("merged/06_cluster/clustering_summary.csv"),
        markers   = result_path("merged/07_markers/cluster_markers.csv"),
        downstream = TRAJECTORY_TARGETS + TERTIARY_TARGETS,
    output:
        html = result_path("report.html")
    params:
        samples_tsv = config["samples_tsv"],
        results_dir = RESULTS_DIR,
    log:
        log_path("report.log")
    conda:
        "../../envs/scrna.yaml"
    shell:
        """
        python scripts/make_report.py \
            --annotated {input.annotated} \
            --markers   {input.markers} \
            --clust-csv {input.clust_csv} \
            --samples-tsv {params.samples_tsv} \
            --results-dir {params.results_dir} \
            --out {output.html} \
        > {log} 2>&1
        """
