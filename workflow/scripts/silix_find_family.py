"""
Modernized Silix Family Extractor.
Uses Polars to find the exact Silix cluster containing the seed protein
and normalizes the output format to perfectly match MMseqs2, allowing
the downstream PA-table generator to ingest both seamlessly.
"""
import polars as pl
import sys
import os

# Redirect standard out and errors to the Snakemake log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    seed_name = snakemake.wildcards.seed
    in_fnodes = snakemake.input.fnodes
    out_flushed = snakemake.output[0]  # Using index 0 in case it wasn't named 'flushed'
    seed_file = snakemake.input.seed_file

    print(f"INFO: Processing Silix families for seed '{seed_name}'...")

    # 1. Load the seeds to get the exact NCBI protein_id of the seed
    seed_df = pl.read_csv(seed_file, separator="\t")
    seed_row = seed_df.filter(pl.col("seed") == seed_name)
    
    if seed_row.height == 0:
        print(f"[{seed_name}] ERROR: Seed not found in seed table. Writing empty file.")
        open(out_flushed, 'w').close()
        return
        
    seed_protein_id = seed_row.get_column("protein_id")[0]

    # 2. Safely handle completely empty fnodes (if no hits met the threshold)
    if not os.path.exists(in_fnodes) or os.path.getsize(in_fnodes) == 0:
        print(f"[{seed_name}] No alignments met thresholds (empty fnodes). Writing empty file.")
        open(out_flushed, 'w').close()
        return

    # 3. Read raw Silix fnodes (Native Format: Family_ID \t Sequence_ID)
    fnodes = pl.read_csv(
        in_fnodes,
        separator="\t",
        has_header=False,
        new_columns=["family_id", "protein_id"]
    )

    # 4. Find which Family ID the seed protein fell into
    seed_match = fnodes.filter(pl.col("protein_id") == seed_protein_id)
    
    if seed_match.height > 0:
        target_family = seed_match.get_column("family_id")[0]
        
        # 5. Extract all proteins in that exact family
        family_members = fnodes.filter(pl.col("family_id") == target_family)
        
        # 6. Normalize format to match MMseqs: protein_id \t seed_name (Drop Family ID)
        out_df = family_members.select([
            pl.col("protein_id"),
            pl.lit(seed_name).alias("seed")
        ])
        
        out_df.write_csv(out_flushed, separator="\t", include_header=False)
        print(f"[{seed_name}] Found {out_df.height} members in Silix family '{target_family}'.")
    else:
        # The seed had hits in the blast, but was excluded by Silix strict coverage/pid bounds
        print(f"[{seed_name}] Seed sequence not found in any valid Silix family. Writing empty file.")
        open(out_flushed, 'w').close()

if __name__ == "__main__":
    main()