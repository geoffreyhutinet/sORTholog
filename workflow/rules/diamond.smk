import os

rule diamond_makedb:
    """
    Formats the concatenated proteome FASTA into a DIAMOND database.
    """
    input:
        fasta = os.path.join(OUTPUT_FOLDER, "databases", "merge_fasta", "all_protein_with_seeds.fasta")
    output:
        db = os.path.join(OUTPUT_FOLDER, "databases", "merge_fasta", "target_proteomes.dmnd")
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "diamond", "makedb.log")
    threads: 4
    conda:
        "../envs/diamond.yaml"
    shell:
        """
        diamond makedb --in {input.fasta} --db {output.db} --threads {threads} > {log} 2>&1
        """

rule diamond_blastp:
    """
    Executes the accelerated protein search. 
    Can be configured for ultra-sensitive mode in the config file.
    """
    input:
        query = os.path.join(OUTPUT_FOLDER, "databases", "seeds", "seeds.fasta"),
        db = os.path.join(OUTPUT_FOLDER, "databases", "merge_fasta", "target_proteomes.dmnd")
    output:
        # Output format 6 identically matches BLAST so it seamlessly feeds into Silix
        aln_tsv = os.path.join(OUTPUT_FOLDER, "processing_files", "diamond", "alignment.m8")
    params:
        evalue = config["default_blast_options"]["e_val"],
        # DIAMOND has different sensitivity modes (fast, sensitive, more-sensitive, ultra-sensitive)
        # Defaulting to sensitive for ortholog detection accuracy
        sensitivity = "--sensitive" 
    threads: 16
    log:
        os.path.join(OUTPUT_FOLDER, "logs", "diamond", "blastp.log")
    conda:
        "../envs/diamond.yaml"
    shell:
        """
        diamond blastp \
            --query {input.query} \
            --db {input.db} \
            --out {output.aln_tsv} \
            --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
            --evalue {params.evalue} \
            {params.sensitivity} \
            --threads {threads} > {log} 2>&1
        """