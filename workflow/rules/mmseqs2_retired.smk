rule mmseqs_create_targetdb:
    """
    Converts target proteomes into an MMseqs2 highly optimized database.
    """
    input:
        fasta = os.path.join(
            OUTPUT_FOLDER,
            "databases",
            "reduce_taxid",
            f"all_proteins_reduced.fasta",
        )
    output:
        db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "targetDB")
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "mmseqs_createdb.log")
    threads: 8
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mmseqs createdb {input.fasta} {output.db} --threads {threads} > {log} 2>&1
        """

rule mmseqs_create_querydb:
    """
    Converts the seed sequences into an MMseqs2 highly optimized database.
    Required for both searching and clustering steps.
    """
    input:
        fasta = os.path.join(OUTPUT_FOLDER, "databases", "seeds", "seeds.fasta")
    output:
        db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "queryDB")
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "mmseqs_create_querydb.log")
    threads: 2
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mmseqs createdb {input.fasta} {output.db} --threads {threads} > {log} 2>&1
        """

rule mmseqs_search:
    """
    Natively enforces E-value, percent identity, and coverage without external Python parsing.
    """
    input:
        query_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "queryDB"),
        target_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "targetDB")
    output:
        aln_db = temp(os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "alignmentDB")),
        aln_tsv = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs2", "alignment.m8")
    params:
        tmp_dir = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs", "tmp"),
        e_val = config["default_blast_options"]["e_val"],
        pid = config["default_blast_options"]["pid"],
        cov = config["default_blast_options"]["cov"],
        cov_mode = 0  # 0: alignment length covers X% of query AND target (matches Silix 'mean')
    threads: 16
    resources:
        mem_mb = 16000
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "mmseqs_search.log")
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mkdir -p {params.tmp_dir}
        
        # 1. High-speed search with native coverage/identity filtering
        mmseqs search {input.query_db} {input.target_db} {output.aln_db} {params.tmp_dir} \
            -e {params.e_val} \
            --min-seq-id {params.pid} \
            -c {params.cov} \
            --cov-mode {params.cov_mode} \
            --threads {threads} > {log} 2>&1
            
        # 2. Convert raw MMseqs DB to standard TSV format for downstream Polars steps
        mmseqs createtsv {input.query_db} {input.target_db} {output.aln_db} {output.aln_tsv} \
            --threads {threads} >> {log} 2>&1
            
        rm -rf {params.tmp_dir}
        """

rule mmseqs_cluster:
    """ 
    Uses connected-component clustering directly on the filtered MMseqs2 alignment graph.
    """
    input:
        aln_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "alignmentDB"),
        query_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "queryDB"),
        target_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "targetDB")
    output:
        cluster_db = os.path.join(OUTPUT_FOLDER, "databases", "mmseqs", "clusterDB"),
        cluster_tsv = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs", "clusters.tsv") 
    params:
        tmp_dir = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs", "tmp_cluster")
    threads: 16
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        mkdir -p {params.tmp_dir}
        
        # 1. Cluster based on the pre-filtered alignments
        mmseqs clust {input.query_db} {input.aln_db} {output.cluster_db} {params.tmp_dir} \
            --cluster-mode 1 \
            --threads {threads}
            
        # 2. Convert to raw TSV format
        mmseqs createtsv {input.query_db} {input.query_db} {output.cluster_db} {output.cluster_tsv}.tmp \
            --threads {threads}
            
        # 3. Flip columns to match Silix format (Member_ID \t Representative_ID)
        awk -F'\\t' '{{print $2"\\t"$1}}' {output.cluster_tsv}.tmp > {output.cluster_tsv}
        rm {output.cluster_tsv}.tmp
            
        rm -rf {params.tmp_dir}
        """