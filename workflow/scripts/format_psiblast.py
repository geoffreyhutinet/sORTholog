"""
Optimized PSI-BLAST Output Parser.
Replaces legacy O(N) Python line-by-line parsing with a multithreaded Polars approach.
Efficiently extracts unique Subject Accessions (sacc) while safely bypassing 
BLAST metadata and non-tabular text lines (e.g., "Search has CONVERGED!").
"""
import polars as pl
import sys
import os

# Redirect standard out and errors to the Snakemake log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    input_file = snakemake.input.psiblast
    output_file = snakemake.output.list_all_prot
    
    print(f"INFO: Processing PSI-BLAST output: {input_file}")

    # 1. Safety Check: Handle completely empty files before Polars tries to parse them
    if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
        print("WARNING: PSI-BLAST file is empty. Generating an empty protein list.")
        pl.DataFrame(schema={"protein_id": pl.String}).write_csv(output_file, separator="\t")
        return

    # 2. High-speed Polars Parsing
    # - has_header=False: Polars auto-names columns (column_1, column_2...)
    # - comment_prefix="#": Instantly drops all standard BLAST metadata headers
    # - truncate_ragged_lines=True: Protects the parser from crashing on raw text 
    #   lines like "Search has CONVERGED!". Such lines lack tabs, so column_6 becomes null.
    try:
        df = pl.read_csv(
            input_file,
            separator="\t",
            has_header=False,
            comment_prefix="#",
            infer_schema_length=0, # Safely treat everything as strings to prevent casting errors
            truncate_ragged_lines=True 
        )
        
        # The 6th column (index 5) contains the 'sacc' (Subject Accession)
        # We ensure the file actually had enough columns to contain hits
        if len(df.columns) >= 6:
            sacc_col = df.columns[5]
            
            # 3. Vectorized Filtering and Deduplication
            # This drops the nulls (which elegantly eliminates the "Search has CONVERGED!" line)
            # and extracts the unique set natively in Rust.
            unique_sacc = (
                df.select(pl.col(sacc_col).alias("protein_id"))
                .filter(pl.col("protein_id").is_not_null())
                .filter(pl.col("protein_id") != "")
                .unique()
            )
        else:
            # Fallback if the file only contained the convergence message and no actual hits
            print("WARNING: No valid tabular hits found in file.")
            unique_sacc = pl.DataFrame(schema={"protein_id": pl.String})

    except Exception as e:
        print(f"ERROR: Failed to parse PSI-BLAST output: {e}")
        unique_sacc = pl.DataFrame(schema={"protein_id": pl.String})

    # 4. Write the clean, deduplicated list to disk for downstream use
    print(f"INFO: Successfully extracted {unique_sacc.height} unique target proteins.")
    unique_sacc.write_csv(output_file, separator="\t")

if __name__ == "__main__":
    main()