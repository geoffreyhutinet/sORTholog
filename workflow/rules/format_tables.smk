# Rule for formating tables

##########################################################################
##########################################################################


rule read_psiblast:
    input:
        psiblast=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "psiblast",
            f"psiblast--eval_{e_val_psiblast:.0e}_raw.out",
        ),
    output:
        list_all_prot=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "psiblast",
            f"list_all_proteins_psiblast--eval_{e_val_psiblast:.0e}.tsv",
        ),
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "format_table", "read_psiblast.log"),
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/format_psiblast.py"


##########################################################################
##########################################################################


rule read_hmmsearch:
    input:
        hmm_out=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "hmmsearch",
            f"hmmsearch--eval_{e_val_HMM:.0e}.out",
        ),
    output:
        list_all_prot=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "hmmsearch",
            f"list_all_proteins_hmmsearch--eval_{e_val_HMM:.0e}.tsv",
        ),
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "hmmer",
            "format_hmmsearch.log",
        ),
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/format_hmmsearch.py"


##########################################################################
##########################################################################


rule merge_hmmsearch_psiblast:
    input:
        list_hmmsearch=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "hmmsearch",
            f"list_all_proteins_hmmsearch--eval_{e_val_HMM:.0e}.tsv",
        ),
        list_psiblast=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "psiblast",
            f"list_all_proteins_psiblast--eval_{e_val_psiblast:.0e}.tsv",
        ),
    output:
        list_all_prot=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "reduce_taxid",
            f"list_all_proteins.tsv",
        ),
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "fetch_proteins",
            "merge_hmmsearch_psiblast.log",
        ),
    shell:
        """cat '{input.list_psiblast}' '{input.list_hmmsearch}' > '{output.list_all_prot}' 2> {log}"""


##########################################################################
##########################################################################


rule prepare_for_silix:
    input:
        seed_file=os.path.join(OUTPUT_FOLDER, "databases", "seeds", "new_seeds.tsv"),
        blast_out=os.path.join(
            OUTPUT_FOLDER, "processing_files", SEARCH_ENGINE, "alignment.m8"
        ),
    output:
        expand(
            os.path.join(
                OUTPUT_FOLDER,
                "processing_files",
                SEARCH_ENGINE,
                "split_alignments",
                "filtered_alignment--{gene_constrains}.m8",
            ),
            gene_constrains=gene_constrains,
        ),
    params:
        minimum_length=length_min,
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "format_table",
            "prepare_for_silix.log",
        ),
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/prepare_silix.py"


##########################################################################
##########################################################################


rule silix_find_family:
    input:
        fnodes=os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "silix",
            "fnodes_files",
            "filtered_alignment--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.fnodes",
        ),
        seed_file=os.path.join(OUTPUT_FOLDER, "databases", "seeds", "new_seeds.tsv"),
    output:
        os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "silix",
            "clusters_per_seed",
            "filtered_alignment--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.fnodes.flushed",
        ),
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "format_table",
            "find_family",
            "{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.find_family.log",
        ),
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/silix_find_family.py"


##########################################################################
##########################################################################


rule mmseqs2_find_family:
    """
    Extracts the specific clusters containing our seeds from the massive all-vs-all MMseqs2 network.
    Outputs individual .fnodes.flushed files directly to the unified folder so make_patab can ingest them seamlessly.
    """
    input:
        clusters = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs2", "clusters.tsv"),
        seeds = os.path.join(OUTPUT_FOLDER, "databases", "seeds", "new_seeds.tsv")
    output:
        expand(
          os.path.join(
            OUTPUT_FOLDER, 
            "processing_files",
            "mmseqs2", 
            "clusters_per_seed", 
            "filtered_alignment--{gene_constrains}.fnodes.flushed"
          ),
          gene_constrains=gene_constrains,
        ),

    params:
        out_dir = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs2", "clusters_per_seed"),
        e_val = config["default_blast_options"]["e_val"],
        cov = config["default_blast_options"]["cov"],
        pid = config["default_blast_options"]["pid"]
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "format_table", "mmseqs_find_family.log")
    conda:
        "../envs/pandas_plots.yaml"  # Reusing your environment with Polars
    script:
        "../scripts/mmseqs2_find_family.py"
        
        
##########################################################################
##########################################################################



rule make_PA_table:
    input:
        seed_file=os.path.join(OUTPUT_FOLDER, "databases", "seeds", "new_seeds.tsv"),
        #protein_table=proteinTable,
        protein_table = os.path.join(OUTPUT_FOLDER, "databases", "all_taxid", "protein_table.ipc"),
        fnodes= expand(
            os.path.join(
                OUTPUT_FOLDER,
                "processing_files",
                "mmseqs2" if SEARCH_ENGINE=="mmseqs2" else "silix",
                "clusters_per_seed",
                "filtered_alignment--{gene_constrains}.fnodes.flushed",
            ),
            gene_constrains=gene_constrains,
        ),
    output:
        final_table=report(
            os.path.join(OUTPUT_FOLDER, "results", "patab_melt.tsv"),
            caption="../report/PA_melt.rst",
            category="Tables",
        ),
        final_table_2=report(
            os.path.join(OUTPUT_FOLDER, "results", "patab_table.tsv"),
            caption="../report/PA_table.rst",
            category="Tables",
        ),
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "format_table", "make_table.log"),
    conda:
        "../envs/pandas_plots.yaml"
    script:
        "../scripts/PA-table.py"


##########################################################################
##########################################################################
