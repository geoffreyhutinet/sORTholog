# Rule for silix

##########################################################################
##########################################################################


rule silix:
    input:
        fasta=os.path.join(
            OUTPUT_FOLDER, "databases", "merge_fasta", "all_protein_with_seeds.fasta"
        ),
        # Dynamically accepts the alignment from the chosen search engine
        aln = os.path.join(
            OUTPUT_FOLDER, "processing_files", SEARCH_ENGINE, "alignment.m8"
        ),
    output:
        os.path.join(
            OUTPUT_FOLDER,
            "processing_files",
            "silix",
            "fnodes_files",
            "filtered_blast--{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.fnodes",
        ),
    params:
        minimum_overlap=silix_dict[cov_min],
        minimum_percId=silix_dict[pid_min],
        minimum_length=length_min,
    log:
        os.path.join(
            OUTPUT_FOLDER,
            "logs",
            "silix",
            "{seed}_evalue_{eval}_cov_{coverage}_pid_{pid}.silix.log",
        ),
    conda:
        "../envs/silix.yaml"
    shell:
        """
        # 1. Ultra-fast POSIX stream filter: 
        # Instantly extracts rows matching the exact seed ($1) and strict E-value ($11)
        awk -F'\\t' '$1 == "{wildcards.seed}" && $11 <= {wildcards.eval} {{print $0}}' {input.aln} > {output}.tmp.m8

        # 2. Run Silix directly on the filtered tabular data
        # Silix natively enforces the Identity (-i) and Coverage (-r) thresholds
        if [ -s {output}.tmp.m8 ]; then   
            silix "{input.fasta}" "{output}.tmp.m8" -f "{wildcards.seed}" \
               -i "{wildcards.pid}" -r "{wildcards.coverage}" -q "{params.minimum_overlap}" \
               -s "{params.minimum_percId}" -l "{params.minimum_length}" > "{output}" 2> {log}
        else
            # Create an empty file if no hits met the E-value threshold
            touch "{output}"
        fi

        # 3. Clean up the temporary slice
        rm -f {output}.tmp.m8
        """


##########################################################################
##########################################################################
