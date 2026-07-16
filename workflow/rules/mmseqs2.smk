"""
Executes the entire MMseqs2 pipeline (DB creation, search, and clustering) 
in a single fused rule to eliminate intermediate file bloat and chunking issues.
"""

rule mmseqs2:
    """
    Unified rule that handles everything from raw FASTA to final TSVs.
    Natively enforces E-value, percent identity, and coverage.
    """
    input:
        fasta = os.path.join(OUTPUT_FOLDER, "databases", "merge_fasta", "all_protein_with_seeds.fasta")
    output:
        aln_tsv = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs2", "alignment.m8"),
        cluster_tsv = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs2", "clusters.tsv")
    params:
        tmp_dir = os.path.join(OUTPUT_FOLDER, "processing_files", "mmseqs", "pipeline_tmp"),
        e_val = config["default_blast_options"]["e_val"],
        pid = config["default_blast_options"]["pid"],
        cov = config["default_blast_options"]["cov"],
        cov_mode = 0  # 0: alignment length covers X% of query AND target
    threads: 16
    resources:
        mem_mb = 16000
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "mmseqs2", "mmseqs_pipeline.log")
    conda:
        "../envs/mmseqs2.yaml"
    shell:
        """
        # 1. Setup a clean sandbox
        rm -rf {params.tmp_dir}
        mkdir -p {params.tmp_dir}/workspace
        
        # 2. Create a unified database containing both Seeds and Target Proteomes
        mmseqs createdb {input.fasta} {params.tmp_dir}/unifiedDB --threads {threads} > {log} 2>&1
        
        # 3. Perform True All-vs-All Search
        mmseqs search {params.tmp_dir}/unifiedDB {params.tmp_dir}/unifiedDB {params.tmp_dir}/alnDB {params.tmp_dir}/workspace \
            -e {params.e_val} \
            --min-seq-id {params.pid} \
            -c {params.cov} \
            --cov-mode {params.cov_mode} \
            --threads {threads} >> {log} 2>&1
            
        # 4. Export the complete Target-to-Target alignment network for downstream SSN Python scripts
        mmseqs createtsv {params.tmp_dir}/unifiedDB {params.tmp_dir}/unifiedDB {params.tmp_dir}/alnDB {output.aln_tsv} \
            --threads {threads} >> {log} 2>&1
            
        # 5. Cluster the true all-vs-all graph
        mmseqs clust {params.tmp_dir}/unifiedDB {params.tmp_dir}/alnDB {params.tmp_dir}/clusterDB \
            --cluster-mode 1 \
            --threads {threads} >> {log} 2>&1
            
        # 6. Convert Clusters to raw TSV format and flip columns for downstream scripts (Member \t Representative)
        mmseqs createtsv {params.tmp_dir}/unifiedDB {params.tmp_dir}/unifiedDB {params.tmp_dir}/clusterDB {output.cluster_tsv}.tmp \
            --threads {threads} >> {log} 2>&1
            
        awk -F'\\t' '{{print $2"\\t"$1}}' {output.cluster_tsv}.tmp > {output.cluster_tsv}
        
        # 7. Cleanup
        rm -rf {params.tmp_dir}
        """