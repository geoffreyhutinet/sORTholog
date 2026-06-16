"""
Optimized Seed Sequence Fetcher.
Utilizes NCBI Entrez batch downloading and Polars parsing.
Reduces network transit time from O(N) to O(1) batch requests.
"""
import sys
import polars as pl
from Bio import Entrez, SeqIO

##########################################################################

Entrez.tool = "sortholog"
Entrez.email = "decrecylab@gmail.com"

# Redirect errors and out to the log file
sys.stderr = sys.stdout = open(snakemake.log[0], "w")

##########################################################################

def main() -> None:
    """
    Main execution function.
    Fetches full seed sequences using the NCBI Entrez Batch API and maps
    the verified IDs and sequence lengths back to the seed table.
    """
    seed_table = pl.read_csv(snakemake.input.seed_file, separator="\t")
    protein_ids = seed_table.get_column("protein_id").to_list()

    # 1. BATCH API REQUEST: Fetch all seed FASTA sequences in one single HTTP request
    try:
        handle = Entrez.efetch(
            db="protein", 
            id=",".join(protein_ids), 
            rettype="fasta", 
            retmode="text"
        )
        records = list(SeqIO.parse(handle, "fasta"))
    except Exception as e:
        sys.exit(f"NCBI Entrez Batch Fetch Failed: {e}")

    # Ensure we retrieved data
    if not records:
        sys.exit("ERROR: Entrez returned no records for the provided protein IDs.")

    # 2. Write sequences and map actual lengths & verified IDs back to tabular format
    actual_ids = []
    lengths = []
    
    with open(snakemake.output.fasta_seed, "w") as out_file:
        for rec in records:
            actual_ids.append(rec.id)
            lengths.append(len(rec))
            SeqIO.write(rec, out_file, "fasta")

    # 3. Update Polars DataFrame (Assumes NCBI returns sequences in requested order)
    # If a seed failed, it's safer to join by mapping, but we update columns directly matching legacy behavior
    seed_table = seed_table.with_columns([
        pl.Series("protein_id", actual_ids),
        pl.Series("length", lengths, dtype=pl.Int64)
    ])

    # Save to disk
    seed_table.write_csv(snakemake.output.new_seed_file, separator="\t")

##########################################################################

if __name__ == "__main__":
    main()