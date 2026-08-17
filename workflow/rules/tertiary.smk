"""Rule: group-aware tertiary biological analysis and visual report."""


rule tertiary:
    input:
        h5ad=TERTIARY_INPUT,
        samples_tsv=config["samples_tsv"]
    output:
        report=TERTIARY_REPORT,
        summary=TERTIARY_SUMMARY,
        h5ad=result_path("merged/10_tertiary/tertiary.h5ad"),
        figures=directory(result_path("merged/10_tertiary/figures")),
        tables=directory(result_path("merged/10_tertiary/tables"))
    params:
        group_key=config.get("tertiary", {}).get("group_key", "condition"),
        group_order=" ".join(config.get("tertiary", {}).get("group_order", [])),
        baseline=config.get("tertiary", {}).get("baseline", ""),
        cell_type_key=config.get("tertiary", {}).get("cell_type_key", ""),
        modules_json=config.get("tertiary", {}).get("modules_json", ""),
        project_title=config.get("tertiary", {}).get("project_title", ""),
        accession=config.get("tertiary", {}).get("accession", ""),
        study_url=config.get("tertiary", {}).get("study_url", ""),
        paper_url=config.get("tertiary", {}).get("paper_url", ""),
    log:
        log_path("merged/10_tertiary.log")
    threads: resource_value("tertiary", "threads")
    resources:
        mem_mb=resource_value("tertiary", "mem_mb")
    conda:
        "../../envs/scrna.yaml"
    shell:
        """
        python scripts/10_tertiary.py {input.h5ad} \
            --out $(dirname {output.report}) \
            --group-key "{params.group_key}" \
            --group-order {params.group_order} \
            --baseline "{params.baseline}" \
            --cell-type-key "{params.cell_type_key}" \
            --modules-json "{params.modules_json}" \
            --samples-tsv "{input.samples_tsv}" \
            --project-title "{params.project_title}" \
            --accession "{params.accession}" \
            --study-url "{params.study_url}" \
            --paper-url "{params.paper_url}" \
        > {log} 2>&1
        """
