"""
Fetches reference proteomes from the NCBI database based on user-provided 
taxonomic IDs. It expands input taxids to include all descendant taxa, 
batches the downloads to accommodate NCBI API limits, and retrieves the 
corresponding protein FASTA files and assembly metadata. Finally, it 
concatenates all retrieved sequences into a single FASTA file while 
modifying sequence headers to map uniquely to their respective genome assemblies.

*Optimization Note:* Tabular outputs (taxid lists, metadata, and protein tables)
are serialized using Arrow IPC (the Polars zero-copy equivalent of Pickling) 
to drastically reduce disk I/O and memory overhead for downstream rules.
"""
import shlex
import os
import sys
import gzip
import subprocess
import polars as pl
import numpy as np
from ete3 import NCBITaxa
from Bio import SeqIO
import ncbi_genome_download as ngd
from typing import List

##########################################################################

def get_cmdline_ndg(
    section: str, 
    flat_output: bool, 
    file_formats: str, 
    assembly_levels: str, 
    output: str, 
    metadata_table: str, 
    taxids: List[str], 
    groups: str, 
    refseq_categories: str, 
    parallel: int
) -> None:
    """
    Launch ncbi-genome-download software via command line subprocess.
    
    Args:
        section (str): NCBI section (e.g., 'refseq' or 'genbank').
        flat_output (bool): If True, downloads files without creating taxonomic directories.
        file_formats (str): Formats to download (e.g., 'protein-fasta').
        assembly_levels (str): Desired assembly levels (e.g., 'all', 'complete').
        output (str): Output directory path.
        metadata_table (str): Path to write the assembly summary output.
        taxids (List[str]): List of taxonomic IDs to download.
        groups (str): Taxonomic groups (e.g., 'bacteria', 'viral').
        refseq_categories (str): Reference sequence categories.
        parallel (int): Number of parallel processes to use.
    """
    python_version = sys.version.split(".")[0]
    ncbi_genome_download = ngd.__file__.replace("init", "main")

    cmd_line = f"python{python_version} {ncbi_genome_download} -s {section} -F {file_formats} -l {assembly_levels} -o {output} -p {parallel} -m {metadata_table} -R {refseq_categories} --uri https://ftp.ncbi.nlm.nih.gov/genomes -t {','.join(taxids)} {groups}"
    if flat_output:
        cmd_line = cmd_line.replace(f"-l {assembly_levels}", f"-l {assembly_levels} --flat-output")

    print(f"INFO:: Cmdline used = {cmd_line}")
    subprocess.run(shlex.split(cmd_line), check=True)

##########################################################################

def find_NCBIgroups(taxid: int, ncbi: NCBITaxa) -> str:
    """
    Infer broad taxonomic groups based on a specific taxid's lineage.
    
    Args:
        taxid (int): NCBI Taxonomic ID.
        ncbi (NCBITaxa): Instantiated ete3 NCBITaxa database object.
        
    Returns:
        str: The inferred generic NCBI group (e.g., 'bacteria', 'fungi').
    """
    lineage = ncbi.get_lineage(taxid)
    names = ncbi.get_taxid_translator(lineage)
    names = [names[taxid] for taxid in lineage]

    protozoa = {"Cryptophyceae", "Apusozoa", "Amoebozoa", "Haptista", "Metamonada", "Discoba", "Sar"}

    if "metagenomes" in names: return "metagenomes"
    elif "Archaea" in names: return "archaea"
    elif "Bacteria" in names: return "bacteria"
    elif "Fungi" in names: return "fungi"
    elif "Viruses" in names: return "viral"
    elif "Viridiplantae" in names or "Rhodophyta" in names: return "plant"
    elif protozoa.intersection(set(names)): return "protozoa"
    elif "Opisthokonta" in names:
        if "Vertebrata" in names:
            return "vertebrate_mammalian" if "Mammalia" in names else "vertebrate_other"
        return "invertebrate"
    return "all"

##########################################################################

def infer_ngs_groups(df_taxid: pl.DataFrame, ncbi: NCBITaxa) -> pl.DataFrame:
    """
    Infer the correct NCBI genome downloading groups for the provided taxonomies.
    
    Args:
        df_taxid (pl.DataFrame): Polars DataFrame containing input TaxIds.
        ncbi (NCBITaxa): Instantiated ete3 NCBITaxa database object.
        
    Returns:
        pl.DataFrame: The annotated DataFrame with an 'NCBIGroups' column.
    """
    config_groups = snakemake.config["ndg_options"]["groups"]
    
    if config_groups != "all":
        df_taxid = df_taxid.with_columns(pl.lit(config_groups).alias("NCBIGroups"))
    else:
        if "NCBIGroups" not in df_taxid.columns:
            # Vectorized mapping of taxonomy groups
            groups = [find_NCBIgroups(tid, ncbi) for tid in df_taxid.get_column("TaxId")]
            df_taxid = df_taxid.with_columns(pl.Series("NCBIGroups", groups))
        else:
            # Fill missing groups conditionally
            df_taxid = df_taxid.with_columns(
                pl.when(pl.col("NCBIGroups").is_null() | (pl.col("NCBIGroups") == ""))
                .then(pl.Series([find_NCBIgroups(tid, ncbi) for tid in df_taxid.get_column("TaxId")]))
                .otherwise(pl.col("NCBIGroups"))
                .alias("NCBIGroups")
            )
    return df_taxid

##########################################################################

def main() -> None:
    """
    Main execution function for the NCBI proteome fetching script.
    Utilizes Polars for memory-efficient batch processing.
    """
    hard_limit = 131072
    ncbi = NCBITaxa()
    if snakemake.params.update_db:
        ncbi.update_taxonomy_database()
    if os.path.isfile("taxdump.tar.gz"):
        os.remove("taxdump.tar.gz")

    taxid_df = pl.read_csv(snakemake.input[0], separator="\t")
    taxid_df = infer_ngs_groups(taxid_df, ncbi)

    # 1. Expand taxonomies using native python lists (prevents O(N^2) memory reallocation)
    taxid_records = []
    for row in taxid_df.iter_rows(named=True):
        try:
            descendants = ncbi.get_descendant_taxa(row["TaxId"])
            taxid_records.extend([{"TaxId": d, "NCBIGroups": row["NCBIGroups"]} for d in descendants])
        except ValueError:
            pass

    # Build unique DataFrame strictly ONCE at the end
    new_taxid_df = pl.DataFrame(taxid_records).unique(subset=["TaxId"])
    # BINARY SERIALIZATION: Write as IPC instead of TSV
    new_taxid_df.write_ipc(snakemake.output.new_taxid_file)

    # Temporary TSV required by ncbi-genome-download (it cannot write IPC natively)
    temp_metadata_tsv = f"{snakemake.output.assembly_output}.tmp.tsv"

    keyargs = {
        "section": snakemake.params.section,
        "file_formats": "protein-fasta",
        "flat_output": True,
        "output": snakemake.params.output_database_folder,
        "parallel": snakemake.threads,
        "metadata_table": temp_metadata_tsv,
        "assembly_levels": snakemake.params.assembly_levels,
        "refseq_categories": snakemake.params.refseq_categories,
    }

    # 2. Batch download sequence assemblies
    metadata_dfs = []
    for NCBIgroup_key, group_df in new_taxid_df.group_by("NCBIGroups"):
        # Fix for Polars 1.0+ returning group keys as tuples
        NCBIgroup = NCBIgroup_key[0] if isinstance(NCBIgroup_key, tuple) else NCBIgroup_key
        keyargs["groups"] = NCBIgroup
        
        # Calculate maximum string buffer required (Updated pl.Utf8 to pl.String)
        taxid_strings = group_df.get_column("TaxId").cast(pl.String)
        all_len = taxid_strings.str.len_bytes()
        len_max = all_len.sum() + group_df.height

        if hard_limit < len_max:
            number_of_file = (hard_limit - 1000) / (all_len.max() + 1)
            batch_size = int(group_df.height // number_of_file) + 1
            
            for i in range(0, group_df.height, batch_size):
                batch_df = group_df.slice(i, batch_size)
                # Updated pl.Utf8 to pl.String
                keyargs["taxids"] = batch_df.get_column("TaxId").cast(pl.String).to_list()
                get_cmdline_ndg(**keyargs)
                if os.path.isfile(temp_metadata_tsv):
                    metadata_dfs.append(pl.read_csv(temp_metadata_tsv, separator="\t"))
                    os.remove(temp_metadata_tsv)
        else:
            keyargs["taxids"] = taxid_strings.to_list()
            get_cmdline_ndg(**keyargs)
            if os.path.isfile(temp_metadata_tsv):
                metadata_dfs.append(pl.read_csv(temp_metadata_tsv, separator="\t"))
                os.remove(temp_metadata_tsv)

    # Compile all downloaded assembly metadata into one dataframe
    if metadata_dfs:
        assembly_final_df = pl.concat(metadata_dfs)
        
        # Safely drop dummy columns (from trailing tabs) without deleting valid data like 'local_filename'
        cols_to_drop = [col for col in assembly_final_df.columns if col == "" or col.startswith("Unnamed")]
        if cols_to_drop:
            assembly_final_df = assembly_final_df.drop(cols_to_drop)
            
        # Hard safety check to catch if NCBI metadata formats change again
        if "local_filename" not in assembly_final_df.columns:
            sys.exit(f"ERROR: 'local_filename' column missing from NCBI metadata. Columns found: {assembly_final_df.columns}")
            
        # BINARY SERIALIZATION: Write as IPC instead of TSV
        assembly_final_df.write_ipc(snakemake.output.assembly_output)
    else:
        sys.exit("ERROR: No assemblies downloaded. Please check NCBI Taxonomy groups and IDs.")

    # 3. Concatenate FASTAs and generate tabular protein mapping
    protein_records = []
    with open(snakemake.output.fasta_final, "w") as fasta_file:
        for row in assembly_final_df.iter_rows(named=True):
            local_file = row["local_filename"]
            if os.path.isfile(local_file):
                with gzip.open(local_file, "rt") as handle:
                    for protein in SeqIO.parse(handle, "fasta"):
                        desc_split = protein.description.split(" [")[0].split(" ")[1:]
                        protein.id = f"{protein.id}--{row['assembly_accession']}"
                        
                        protein_records.append({
                            "protein_id": protein.id,
                            "protein_description": " ".join(desc_split),
                            "genome_name": row["organism_name"],
                            "genome_id": row["assembly_accession"],
                            "length": len(protein.seq)
                        })
                        SeqIO.write(protein, fasta_file, "fasta")
                os.remove(local_file)

    # BINARY SERIALIZATION: Write mapped protein table via IPC for max I/O speed
    pl.DataFrame(protein_records).write_ipc(snakemake.output.output_table_protein)

##########################################################################

if __name__ == "__main__":
    sys.stderr = sys.stdout = open(snakemake.log[0], "w")
    main()