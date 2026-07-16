"""
Optimized FASTA Reducer.
Filters a massive target proteome FASTA down to a subset of sequences 
based on a tabular list of prior hits. If no list is provided (speed_up is off),
it automatically bypasses reduction and copies the database.
"""
import sys
import shutil
import polars as pl
from Bio import SeqIO

# Redirect standard out and errors to the Snakemake log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    # Safely extract the input FASTA file path
    in_fasta = snakemake.input.protein_fasta
    input_fasta = in_fasta if isinstance(in_fasta, str) else in_fasta[0]
    output_fasta = snakemake.output.fasta

    # 1. BYPASS LOGIC: If no filter list was provided, just copy the file
    if not hasattr(snakemake.input, "list_all_prot") or not snakemake.input.list_all_prot:
        print("INFO: No prior filter list provided (speed_up is off).")
        print(f"INFO: Bypassing reduction and copying {input_fasta} directly to output...")
        shutil.copyfile(input_fasta, output_fasta)
        print("SUCCESS: Database bypass complete.")
        return

    # 2. REDUCTION LOGIC: Load the required IDs
    in_list = snakemake.input.list_all_prot
    filter_file = in_list if isinstance(in_list, str) else in_list[0]
    
    print(f"INFO: Loading allowed protein IDs from {filter_file}...")
    
    # Read the TSV (infer_schema_length=0 treats all columns as strings safely)
    df = pl.read_csv(filter_file, separator="\t", infer_schema_length=0)
    
    # Intelligently find the column containing the sequence IDs
    if "sseqid" in df.columns:
        target_ids = set(df.get_column("sseqid").to_list())
    elif "protein_id" in df.columns:
        target_ids = set(df.get_column("protein_id").to_list())
    else:
        # Fallback: Assume the very first column contains the IDs
        target_ids = set(df.to_series(0).to_list())
        
    print(f"INFO: Found {len(target_ids)} unique valid IDs.")
    
    # 3. FAST FILTERING: Stream and filter the FASTA
    print(f"INFO: Filtering {input_fasta}...")
    written_count = 0
    
    with open(output_fasta, "w") as out_handle:
        for record in SeqIO.parse(input_fasta, "fasta"):
            # Check if the sequence ID exists in our allowed set
            if record.id in target_ids:
                SeqIO.write(record, out_handle, "fasta")
                written_count += 1
                
    print(f"SUCCESS: Wrote {written_count} sequences to {output_fasta}")

if __name__ == "__main__":
    main()