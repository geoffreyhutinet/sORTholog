"""
Optimized Presence/Absence (PA) Table generation using Polars.
Updated to handle seed color mapping correctly.
"""

import sys
import os
import traceback
import polars as pl
from typing import List

# Redirect errors and standard out to the Snakemake log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    print("INFO: Loading seeds and building color map...")
    # 1. Load seeds and build the color dictionary
    seed_df: pl.DataFrame = pl.read_csv(snakemake.input.seed_file, separator="\t")
    # Convert dictionary to lists for Polars replace/map
    seed_names = seed_df.get_column("seed").to_list()
    seed_colors = seed_df.get_column("color").to_list()
    
    # 2. Safely load ALL fnodes
    print("INFO: Scanning fnodes...")
    valid_fnodes = [f for f in snakemake.input.fnodes if os.path.getsize(f) > 0]
    
    if valid_fnodes:
        fam_id_lazy: pl.LazyFrame = pl.scan_csv(
            valid_fnodes, 
            separator="\t", 
            has_header=False, 
            new_columns=["protein_id", "seed"]
        )
    else:
        fam_id_lazy = pl.LazyFrame(schema={"protein_id": pl.String, "seed": pl.String})

    # 3. Load reference protein table
    print("INFO: Loading reference protein table...")
    all_proteins_lazy: pl.LazyFrame = pl.scan_ipc(snakemake.input.protein_table).fill_null("")

    # 4. Join and collect hits
    fam_df: pl.DataFrame = fam_id_lazy.join(
        all_proteins_lazy, 
        on="protein_id", 
        how="inner"
    ).collect()

    # 5. Build Grid
    unique_genomes = all_proteins_lazy.select(["genome_id", "genome_name"]).unique().collect()
    all_combinations = unique_genomes.join(seed_df.select("seed"), how="cross")

    # 6. Aggregate Presence/Absence
    print("INFO: Calculating Presence/Absence matrix...")
    if fam_df.height > 0:
        presence = fam_df.group_by(["genome_id", "seed"]).agg(
            pl.len().alias("count"),
            pl.col("protein_id").str.join(",").alias("protein_id_list")
        )
    else:
        presence = pl.DataFrame(schema={"genome_id": pl.String, "seed": pl.String, "count": pl.UInt32, "protein_id_list": pl.String})

    full_pa = all_combinations.join(
        presence, on=["genome_id", "seed"], how="left"
    ).with_columns(
        pl.col("count").fill_null(0),
        pl.col("protein_id_list").fill_null("")
    ).with_columns(
        pl.when(pl.col("count") >= 1).then(1).otherwise(0).alias("PA")
    )

    # 7. Sorting
    print("INFO: Formatting and sorting tables...")
    totals: pl.DataFrame = full_pa.group_by("genome_id").agg(pl.col("PA").sum().alias("total"))
    
    wide_pa: pl.DataFrame = full_pa.pivot(
        values="PA",
        index=["genome_id", "genome_name"],
        on="seed"
    ).join(totals, on="genome_id")
    
    seed_list: List[str] = seed_df.get_column("seed").to_list()
    sort_cols = ["total"] + [s for s in seed_list if s in wide_pa.columns] + ["genome_name"]
    sort_desc = [True] * (len(sort_cols) - 1) + [False]
    
    wide_pa = wide_pa.sort(by=sort_cols, descending=sort_desc)
    sorted_assembly_ids: List[str] = wide_pa.get_column("genome_id").to_list()
    order_df: pl.DataFrame = pl.DataFrame({
        "assembly_id": sorted_assembly_ids, 
        "order": range(len(sorted_assembly_ids))
    })

    # 8. Output Long Table with colors
    final_long = full_pa.rename({"genome_id": "assembly_id"}).join(order_df, on="assembly_id")
    
    final_long = final_long.with_columns(
        pl.when(pl.col("PA") >= 1)
        .then(pl.col("seed").replace(seed_names, seed_colors))
        .otherwise(pl.lit("#FFFFFF"))
        .alias("color")
    )
    
    final_long = final_long.sort(["order", "seed"]).select(
        ["assembly_id", "genome_name", "seed", "PA", "protein_id_list", "color"]
    )
    
    final_long.write_csv(snakemake.output.final_table, separator="\t")

    # 9. Output Wide Table
    wide_prot = full_pa.rename({"genome_id": "assembly_id"}).pivot(
        values="protein_id_list",
        index=["assembly_id", "genome_name"],
        on="seed"
    ).join(order_df, on="assembly_id").sort("order").drop("order", "assembly_id", "genome_name")
    
    wide_prot = pl.concat([
        wide_pa.select(["genome_id", "genome_name"]), 
        wide_prot
    ], how="horizontal")
    
    wide_prot.write_csv(snakemake.output.final_table_2, separator="\t")
    print("SUCCESS: PA Table generation complete.")

if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("FATAL ERROR in PA-table.py:", file=sys.stderr)
        traceback.print_exc(file=sys.stderr)
        sys.exit(1)