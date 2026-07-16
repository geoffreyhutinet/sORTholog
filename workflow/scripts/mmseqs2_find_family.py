import polars as pl
import sys
import os

# Redirect output to log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main():
    print("INFO: Loading MMseqs2 clusters...")
    # clusters.tsv has format: Member \t Representative
    clusters = pl.read_csv(
        snakemake.input.clusters, 
        separator="\t", 
        has_header=False, 
        new_columns=["protein_id", "cluster_id"]
    )
    
    print("INFO: Loading verified seeds...")
    seed_table = pl.read_csv(
        snakemake.input.seeds, 
        separator="\t", 
        encoding="latin-1",
        truncate_ragged_lines=True
    )
    
    # 1. MAP SNAKEMAKE OUTPUTS DIRECTLY
    # Instead of reinventing the wheel and guessing the filename structure,
    # we use the exact paths Snakemake demands to satisfy the DAG.
    seed_to_outpath = {}
    for path in snakemake.output:
        filename = os.path.basename(path)
        # Extract the seed name from the known Snakemake pattern: "filtered_alignment--{seed}_evalue_..."
        seed_name = filename.split("--")[1].split("_evalue")[0]
        seed_to_outpath[seed_name] = path

    # Ensure the parent directory exists
    if snakemake.output:
        os.makedirs(os.path.dirname(snakemake.output[0]), exist_ok=True)
    
    for row in seed_table.iter_rows(named=True):
        seed_name = row["seed"]
        seed_prot = row["protein_id"]
        
        # 2. Grab the exact output path Snakemake generated for this specific seed
        out_file = seed_to_outpath.get(seed_name)
        
        if not out_file:
            print(f"[{seed_name}] WARNING: Seed not found in expected Snakemake outputs. Skipping.")
            continue
        
        # 3. Find the cluster ID that contains the seed protein
        seed_match = clusters.filter(pl.col("protein_id") == seed_prot)
        
        if seed_match.height > 0:
            # Extract the representative ID for the seed's cluster
            c_id = seed_match.get_column("cluster_id")[0]
            
            # Pull ALL proteins sharing this cluster ID
            family_df = clusters.filter(pl.col("cluster_id") == c_id)
            
            # Format for downstream PA table: protein_id \t seed_name (no header)
            out_df = family_df.select([
                pl.col("protein_id"),
                pl.lit(seed_name).alias("seed")
            ])
            
            out_df.write_csv(out_file, separator="\t", include_header=False)
            print(f"[{seed_name}] Found {out_df.height} members in cluster '{c_id}'.")
        else:
            # Seed found no hits/clusters
            print(f"[{seed_name}] No cluster found. Writing empty file.")
            open(out_file, 'w').close()
            
    print("SUCCESS: MMseqs2 family extraction complete.")

if __name__ == "__main__":
    main()