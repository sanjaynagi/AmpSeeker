rule jupyterbook:
    input:
        toc="docs/ampseeker-results/_toc.yml",
        pages="docs/ampseeker-results",
        run_info="docs/ampseeker-results/notebooks/run-information.ipynb",
        run_statistics=(
            "docs/ampseeker-results/notebooks/run-statistics.ipynb"
            if config["from-bcl"] and config["platform"] == "illumina"
            else []
        ),
        process_notebooks="results/.notebooks.processed",
        snp_df="docs/ampseeker-results/notebooks/snp-dataframe.ipynb",
        sample_quality_control="docs/ampseeker-results/notebooks/sample-quality-control.ipynb",
        coverage=(
            "docs/ampseeker-results/notebooks/coverage.ipynb"
            if config["quality-control"]["coverage"]
            else []
        ),
        pop_structure=(
            "docs/ampseeker-results/notebooks/population-structure.ipynb"
            if config["analysis"]["population-structure"]
            else []
        ),
        genetic_diversity=(
            "docs/ampseeker-results/notebooks/genetic-diversity.ipynb"
            if config["analysis"]["genetic-diversity"]
            else []
        ),
        af=(
            "docs/ampseeker-results/notebooks/allele-frequencies.ipynb"
            if config["analysis"]["allele-frequencies"]
            else []
        ),
        sample_map=(
            "docs/ampseeker-results/notebooks/sample-map.ipynb"
            if config["analysis"]["sample-map"]
            else []
        ),
        read_quality="docs/ampseeker-results/notebooks/read-quality.ipynb",
        reads_per_well=(
            "docs/ampseeker-results/notebooks/reads-per-well.ipynb"
            if plate_info
            else []
        ),
        species_id=(
            "docs/ampseeker-results/notebooks/ag-vampir/species-id.ipynb"
            if panel == "ag-vampir"
            else []
        ),
        kdr_analysis=(
            "docs/ampseeker-results/notebooks/ag-vampir/kdr-analysis.ipynb"
            if panel == "ag-vampir"
            else []
        ),
    output:
        directory("results/ampseeker-results/_build/html/"),
        home_page="results/ampseeker-results/_build/html/index.html",
    log:
        "logs/jupyterbook/jupyterbook.log",
    conda:
        "../envs/AmpSeeker-jupyterbook.yaml"
    shell:
        """
        jupyter-book build {input.pages} --path-output results/ampseeker-results 2> {log} &&
        ln -sf results/ampseeker-results/_build/html/index.html AmpSeeker-results.html
        """


rule process_toc:
    output:
        toc="docs/ampseeker-results/_toc.yml",
    params:
        from_bcl=bool(config["from-bcl"] and config["platform"] == "illumina"),
        plate_info=bool(plate_info),
        coverage=bool(config["quality-control"]["coverage"]),
        sample_map=bool(config["analysis"]["sample-map"]),
        pop_structure=bool(config["analysis"]["population-structure"]),
        genetic_diversity=bool(config["analysis"]["genetic-diversity"]),
        allele_frequencies=bool(config["analysis"]["allele-frequencies"]),
        panel=config["panel"],
    run:
        import os
        import yaml

        seq_chapters = [{"file": "notebooks/run-information"}]
        if params.from_bcl:
            seq_chapters.append({"file": "notebooks/run-statistics"})

        qc_chapters = [{"file": "notebooks/read-quality"}]
        if params.plate_info:
            qc_chapters.append({"file": "notebooks/reads-per-well"})
        qc_chapters.append({"file": "notebooks/sample-quality-control"})

        result_chapters = []
        if params.sample_map:
            result_chapters.append({"file": "notebooks/sample-map"})
        if params.coverage:
            result_chapters.append({"file": "notebooks/coverage"})
        if params.pop_structure:
            result_chapters.append({"file": "notebooks/population-structure"})
        result_chapters.append({"file": "notebooks/snp-dataframe"})
        if params.genetic_diversity:
            result_chapters.append({"file": "notebooks/genetic-diversity"})
        if params.allele_frequencies:
            result_chapters.append({"file": "notebooks/allele-frequencies"})

        parts = [
            {"caption": "Sequencing and workflow", "chapters": seq_chapters},
            {"caption": "Quality control", "chapters": qc_chapters},
            {"caption": "Results", "chapters": result_chapters},
        ]

        if params.panel == "ag-vampir":
            parts.append(
                {
                    "caption": "Ag-vampIR",
                    "chapters": [
                        {"file": "notebooks/ag-vampir/species-id"},
                        {"file": "notebooks/ag-vampir/kdr-analysis"},
                    ],
                }
            )

        toc_yml = {"format": "jb-book", "root": "intro", "parts": parts}
        os.makedirs(os.path.dirname(output.toc), exist_ok=True)
        with open(output.toc, "w", encoding="utf-8") as fh:
            yaml.safe_dump(toc_yml, fh, sort_keys=False)


rule process_notebooks:
    input:
        run_info="docs/ampseeker-results/notebooks/run-information.ipynb",
        run_statistics=(
            "docs/ampseeker-results/notebooks/run-statistics.ipynb"
            if config["from-bcl"] and config["platform"] == "illumina"
            else []
        ),
        snp_df="docs/ampseeker-results/notebooks/snp-dataframe.ipynb",
        sample_quality_control="docs/ampseeker-results/notebooks/sample-quality-control.ipynb",
        coverage=(
            "docs/ampseeker-results/notebooks/coverage.ipynb"
            if config["quality-control"]["coverage"]
            else []
        ),
        pop_structure=(
            "docs/ampseeker-results/notebooks/population-structure.ipynb"
            if config["analysis"]["population-structure"]
            else []
        ),
        genetic_diversity=(
            "docs/ampseeker-results/notebooks/genetic-diversity.ipynb"
            if config["analysis"]["genetic-diversity"]
            else []
        ),
        af=(
            "docs/ampseeker-results/notebooks/allele-frequencies.ipynb"
            if config["analysis"]["allele-frequencies"]
            else []
        ),
        sample_map=(
            "docs/ampseeker-results/notebooks/sample-map.ipynb"
            if config["analysis"]["sample-map"]
            else []
        ),
        read_quality="docs/ampseeker-results/notebooks/read-quality.ipynb",
        reads_per_well=(
            "docs/ampseeker-results/notebooks/reads-per-well.ipynb"
            if plate_info
            else []
        ),
        species_id=(
            "docs/ampseeker-results/notebooks/ag-vampir/species-id.ipynb"
            if panel == "ag-vampir"
            else []
        ),
        kdr_analysis=(
            "docs/ampseeker-results/notebooks/ag-vampir/kdr-analysis.ipynb"
            if panel == "ag-vampir"
            else []
        ),
    output:
        sentinel=touch("results/.notebooks.processed"),
    run:
        import json

        for nb_path in input:
            with open(nb_path, "r", encoding="utf-8") as fh:
                nb = json.load(fh)

            modified = False
            for cell in nb.get("cells", []):
                if cell.get("cell_type") != "code":
                    continue
                meta = cell.setdefault("metadata", {})
                tags = list(meta.get("tags", []))
                if "injected-parameters" in tags:
                    if "remove-input" not in tags:
                        tags.append("remove-input")
                        meta["tags"] = tags
                        modified = True
                elif "remove-input" not in tags and "hide-input" not in tags:
                    tags.append("hide-input")
                    meta["tags"] = tags
                    modified = True

            if modified:
                with open(nb_path, "w", encoding="utf-8") as fh:
                    json.dump(nb, fh)
