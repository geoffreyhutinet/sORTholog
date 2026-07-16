import sys
import polars as pl
from typing import List

# Redirect errors and standard out to the Snakemake log
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    """
    Main execution function to generate the final Presence/Absence (PA) matrices.
    
    This script aggregates the Silix connected-component clusters across all 
    genomes, maps them to their respective seed protein, and generates both 
    long-format (for Plotly/HTML visualization) and wide-format (for standard 
    data science workflows) tables. It enforces a strict hierarchical topological 
    sort on the final matrices.
    """
    # 1. Load seeds and expected output order
    seed_df: pl.DataFrame = pl.read_csv(snakemake.input.seed_file, separator="\t")
    seed_list: List[str] = seed_df.get_column("seed").to_list()
    
    # 2. Lazy stream and concatenate all fnodes using multithreading
    # Bypasses O(N^2) memory reallocation from iterative pandas.concat
    lazy_fnodes: List[pl.LazyFrame] = [pl.scan_csv(f, separator="\t") for f in snakemake.input.fnodes]
    fam_id_lazy: pl.LazyFrame = pl.concat(lazy_fnodes)

    # 3. Lazy load the comprehensive protein table (NOW USING IPC/PICKLE)
    all_proteins_lazy: pl.LazyFrame = pl.scan_ipc(
        snakemake.input.protein_table
    ).fill_null("")

    # 4. Multithreaded Join & Vectorized String Transformation
    # Replaces the highly inefficient .iterrows() string split loop
    fam_df: pl.DataFrame = fam_id_lazy.join(
    unique_genomes = fam_df.select(["genome_id", "genome_name"]).unique()
    all_combinations = unique_genomes.join(
        seed_df.select("seed"), how="cross"
    )

    # 6. Aggregate Presence/Absence counts and concatenate protein IDs
    presence = fam_df.group_by(["genome_id", "seed"]).agg(
        pl.len().alias("count"),
        pl.col("protein_id").str.join(",").alias("protein_id_list")
    )

    # 7. Join grid with presence data and apply biological logic (PA > 0 -> 1)
    full_pa = all_combinations.join(
        presence, on=["genome_id", "seed"], how="left"
    ).with_columns(
        pl.col("count").fill_null(0)
    ).with_columns(
        pl.when(pl.col("count") >= 1).then(1).otherwise(0).alias("PA")
    )

    # 8. Sorting Algorithm (Matching original hierarchical topological sort)
    # Total count (descending) -> individual seeds (descending) -> genome_name (ascending)
    totals: pl.DataFrame = full_pa.group_by("genome_id").agg(pl.col("PA").sum().alias("total"))
    
    wide_pa: pl.DataFrame = full_pa.pivot(
        values="PA",
        index=["genome_id", "genome_name"],
        columns="seed"
    ).join(totals, on="genome_id")
    
    # Construct strictly ordered expression list
    sort_exprs: List[pl.Expr] = [pl.col("total").sort(descending=True)] + \
                 [pl.col(s).sort(descending=True) for s in seed_list] + \
                 [pl.col("genome_name").sort(descending=False)]
                 
    wide_pa = wide_pa.sort(sort_exprs)
    sorted_assembly_ids: List[str] = wide_pa.get_column("genome_id").to_list()

    # Create an ordering dataframe to maintain strict structure downstream
    order_df: pl.DataFrame = pl.DataFrame({
        "assembly_id": sorted_assembly_ids, 
        "order": range(len(sorted_assembly_ids))
    })

    # 9. Format Long Table Output (final_table)
    # Vectorized conditional color assignment (bypasses .iterrows())
    final_long = full_pa.join(
        seed_df.select(["seed", "color"]), on="seed", how="left"
    ).with_columns(
        pl.when(pl.col("PA") == 1)
        .then(pl.col("color"))
        .otherwise(pl.lit("#FFFFFF"))
        .alias("color")
    ).rename({
        "genome_id": "assembly_id", 
        "protein_id_list": "protein_id"
    })

    # Apply strict sorting and output formatting
    final_long = final_long.join(order_df, on="assembly_id").sort(["order", "seed"]).drop("order")
    final_long = final_long.select([
        "assembly_id", "genome_name", "seed", "PA", "color", "protein_id"
    ]).fill_null("")

    final_long.write_csv(snakemake.output.final_table, separator="\t")

    # 10. Format Wide Table Output (final_table_2)
    wide_prot = full_pa.rename({"genome_id": "assembly_id"}).pivot(
        values="protein_id_list",
        index=["assembly_id", "genome_name"],
        columns="seed"
    ).fill_null("")

    wide_prot = wide_prot.join(order_df, on="assembly_id").sort("order").drop("order")
    
    # Enforce correct column schema
    wide_cols: List[str] = ["assembly_id", "genome_name"] + seed_list
    wide_prot = wide_prot.select(wide_cols)

    wide_prot.write_csv(snakemake.output.final_table_2, separator="\t")

if __name__ == "__main__":
    main()