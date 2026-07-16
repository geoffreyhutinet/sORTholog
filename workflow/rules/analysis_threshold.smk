# Rule for pluggin threshold

##########################################################################
##########################################################################


rule blast2threshold_table:
    input:
        aln = os.path.join(
            OUTPUT_FOLDER, 
            "results", 
            SEARCH_ENGINE, 
            "alignment.m8"
        ),
        fnodes = os.path.join(
            OUTPUT_FOLDER, 
            "processing_files", 
            "silix", 
            "fnodes_files", 
            "filtered_blast--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.fnodes"
        ),
        seed_file = os.path.join(
            OUTPUT_FOLDER, 
            "databases", 
            "seeds", 
            "verified_seeds.tsv"
        ),
        protein_table = os.path.join(
            OUTPUT_FOLDER, 
            "databases", 
            "all_taxid", 
            "protein_table.ipc"
        ),
    output:
        os.path.join(
            OUTPUT_FOLDER,
            "analysis_thresholds",
            "tables",
            "table_hits_family--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.tsv",
        ),
    params:
        option_cov=cov_min,
        option_pid=pid_min,
        minimum_length=length_min,
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "analysis_thresholds",
            "blast2threshold_table--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.log",
        ),
    resources:
        mem_mb=10000,
        time=720,
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/blast2threshold_table.py"


##########################################################################
##########################################################################


rule report_threshold:
    input:
        expand(
            os.path.join(
                OUTPUT_FOLDER,
                "analysis_thresholds",
                "tables",
                "table_hits_family--{gene_constrains}.tsv",
            ),
            gene_constrains=gene_constrains,
        ),
    output:
        os.path.join(
            OUTPUT_FOLDER,
            "analysis_thresholds",
            "report_figure_thresholds.html",
        ),
    params:
        css=workflow.source_path("../report/threshold_report.css"),
        round_value=round_value,
        min_lines=min_lines,
    log:
        os.path.join(
            OUTPUT_FOLDER, "logs", "analysis_thresholds", "analysis_thresholds_fig.log"
        ),
    conda:
        "../envs/plotly.yaml"
    script:
        "../scripts/blast2threshold_fig.py"


##########################################################################
##########################################################################
