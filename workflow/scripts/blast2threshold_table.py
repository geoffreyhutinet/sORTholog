import sys
import polars as pl
from typing import List

# Redirect errors and out to the log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

def main() -> None:
    """
    Main execution function for generating the interactive threshold table.

    This function utilizes Polars' lazy evaluation to process massive 
    alignment files without loading them fully into memory. It joins the 
    alignments with sequence lengths to calculate exact coverage thresholds 
    and annotates whether the aligned pairs belong to the same Silix family.
    """
    # 1. Fetch parameters and wildcards
    seed_name: str = snakemake.wildcards.seed
    cov_option: str = snakemake.params.get("option_cov", "mean")

    # 2. Read the Silix fnodes to determine which proteins made it into the family
    # (No header, so we explicitly name the columns)
    fnodes: pl.DataFrame = pl.read_csv(
        snakemake.input.fnodes, 
        separator="\t", 
        has_header=False, 
        new_columns=["protein_id", "seed"]
    )
    fam_proteins: List[str] = fnodes.get_column("protein_id").to_list()

    # 3. Lazily stream the massive unified alignment table (DIAMOND/MMseqs2 format)
    m8_cols: List[str] = [

    # Instantly isolate hits belonging only to the current seed
    aln_lazy = aln_lazy.filter(pl.col("qseqid") == seed_name)

    # 4. Fetch sequence lengths to compute precise coverage natively
    # Stream the IPC protein table and the seed file
    prot_lazy: pl.LazyFrame = pl.scan_ipc(snakemake.input.protein_table).select(["protein_id", "length"])
    seed_lazy: pl.LazyFrame = pl.scan_csv(snakemake.input.seed_file, separator="\t").select([
        pl.col("protein_id").cast(pl.String), 
        pl.col("length").cast(pl.Int64)
    ])
    all_lengths: pl.LazyFrame = pl.concat([prot_lazy, seed_lazy]).unique(subset=["protein_id"])

    # 5. Join alignments with lengths
    df: pl.LazyFrame = aln_lazy.join(all_lengths, left_on="qseqid", right_on="protein_id", how="left").rename({"length": "qlen"}) \
                 .join(all_lengths, left_on="sseqid", right_on="protein_id", how="left").rename({"length": "slen"})

    # 6. Simplify fragmented HSPs by keeping only the best hit per protein pair
    df = df.sort(["sseqid", "bitscore"], descending=True).unique(subset=["sseqid"], keep="first")

    # 7. Vectorized Coverage Math (Replicates the legacy Numba functions instantly)
    cov_expr: pl.Expr
    if cov_option == "mean":
        cov_expr = pl.col("aln_length") / ((pl.col("qlen") + pl.col("slen")) / 2.0)
    elif cov_option == "subject":
        cov_expr = pl.col("aln_length") / pl.col("slen")
    elif cov_option == "query":
        cov_expr = pl.col("aln_length") / pl.col("qlen")
    elif cov_option == "shortest":
        cov_expr = pl.col("aln_length") / pl.min_horizontal("qlen", "slen")
    elif cov_option == "longest":
        cov_expr = pl.col("aln_length") / pl.max_horizontal("qlen", "slen")
    else:
        cov_expr = pl.col("aln_length") / ((pl.col("qlen") + pl.col("slen")) / 2.0)

    # 8. Annotate family membership and execute the lazy graph
    final_df: pl.DataFrame = df.with_columns([
        (cov_expr * 100).alias("coverage"),
        pl.when(pl.col("sseqid").is_in(fam_proteins))
          .then(pl.lit(f"in_family_{seed_name}"))
          .otherwise(pl.lit(f"out_family_{seed_name}"))
          .alias("fam")
    ]).select([
        pl.col("qseqid").alias("protein1"),
        pl.col("sseqid").alias("protein2"),
        pl.col("pident").round(1),
        pl.col("evalue"),
        pl.col("coverage").round(1),
        pl.col("fam")
    ]).collect()

    # Write final output for the figure script
    final_df.write_csv(snakemake.output[0], separator="\t")

if __name__ == "__main__":
    main()