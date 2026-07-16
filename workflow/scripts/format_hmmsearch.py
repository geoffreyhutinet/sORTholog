"""
Optimized HMMER Output Parser.
Replaces legacy O(N) Python line-by-line parsing with a multithreaded Polars approach.
Efficiently extracts unique protein IDs while safely bypassing 
metadata and handling HMMER's variable space-aligned formatting.
"""
import polars as pl
import sys
import os

# Redirect standard out and errors to the Snakemake log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    input_file = snakemake.input.hmm_out
    output_file = snakemake.output.list_all_prot
    
    print(f"INFO: Processing HMMER output: {input_file}")

    # 1. Safety Check: Handle completely empty files before Polars tries to parse them
    if not os.path.exists(input_file) or os.path.getsize(input_file) == 0:
        print("WARNING: HMMER file is empty. Generating an empty protein list.")
        pl.DataFrame(schema={"protein_id": pl.String}).write_csv(output_file, separator="\t")
        return

    # 2. High-speed Polars Parsing
    # HMMER output is space-aligned (variable number of spaces). By using separator=" ", 
    # the very first column will accurately capture the protein_id since HMMER does not 
    # use leading spaces for the target sequences. truncate_ragged_lines=True prevents 
    # crashes from the variable column counts in downstream fields.
    try:
        df = pl.read_csv(
            input_file,
            separator=" ",
            has_header=False,
            comment_prefix="#",
            infer_schema_length=0, # Safely treat everything as strings
            truncate_ragged_lines=True 
        )
        
        # Ensure the file actually had data columns
        if len(df.columns) > 0:
            prot_col = df.columns[0]
            
            # 3. Vectorized Filtering and Deduplication
            unique_ids = (
                df.select(pl.col(prot_col).alias("protein_id"))
                .filter(pl.col("protein_id").is_not_null())
                .filter(pl.col("protein_id") != "")
                .unique()
            )
        else:
            # Fallback if the file only contained headers (which were skipped)
            print("WARNING: No valid hits found in file.")
            unique_ids = pl.DataFrame(schema={"protein_id": pl.String})

    except Exception as e:
        print(f"ERROR: Failed to parse HMMER output: {e}")
        unique_ids = pl.DataFrame(schema={"protein_id": pl.String})

    # 4. Write the clean, deduplicated list to disk for downstream use
    print(f"INFO: Successfully extracted {unique_ids.height} unique target proteins.")
    unique_ids.write_csv(output_file, separator="\t")

if __name__ == "__main__":
    main()