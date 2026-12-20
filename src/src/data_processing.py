from pathlib import Path
from Bio import SeqIO
import pandas as pd

VALID_BASES = set("ATGCN")


def load_and_validate_fasta(fasta_path: str | Path, min_len: int = 200, max_len: int = 2000) -> pd.DataFrame:
    """Read sequences from a FASTA file, validate bases and lengths, and remove exact duplicates."""
    records_data = []
    seen_seqs = set()

    for record in SeqIO.parse(str(fasta_path), "fasta"):
        seq_str = str(record.seq).upper().strip()
        seq_len = len(seq_str)

        if not seq_str or seq_len == 0:
            continue

        invalid_chars = set(seq_str) - VALID_BASES
        is_valid_alphabet = len(invalid_chars) == 0
        is_valid_length = min_len <= seq_len <= max_len

        parts = record.id.split("_")
        species = " ".join(parts[1:3]) if len(parts) >= 3 else record.description

        records_data.append({
            "record_id": record.id,
            "accession": parts[0] if parts else record.id,
            "species": species,
            "description": record.description,
            "length": seq_len,
            "ambiguous_count": seq_str.count("N"),
            "is_valid_alphabet": is_valid_alphabet,
            "is_valid_length": is_valid_length,
            "sequence": seq_str,
        })

    df = pd.DataFrame(records_data)
    if df.empty:
        return df

    df = df[df["is_valid_alphabet"] & df["is_valid_length"]].copy()
    df = df.drop_duplicates(subset=["sequence"]).reset_index(drop=True)

    for idx, row in df.iterrows():
        seq_key = (row["species"], row["sequence"])
        if seq_key in seen_seqs:
            df.drop(index=idx, inplace=True)
        else:
            seen_seqs.add(seq_key)

    return df.reset_index(drop=True)
