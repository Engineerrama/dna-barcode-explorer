import pandas as pd


def compute_sequence_stats(df: pd.DataFrame) -> pd.DataFrame:
    """Calculate sequence length, GC content %, nucleotide counts, and ambiguous base counts."""
    rows = []
    for _, row in df.iterrows():
        seq = row["sequence"]
        length = len(seq)
        a_cnt = seq.count("A")
        t_cnt = seq.count("T")
        g_cnt = seq.count("G")
        c_cnt = seq.count("C")
        n_cnt = seq.count("N")

        gc_pct = ((g_cnt + c_cnt) / length) * 100 if length > 0 else 0.0

        rows.append({
            "record_id": row["record_id"],
            "accession": row["accession"],
            "species": row["species"],
            "length": length,
            "gc_percent": round(gc_pct, 2),
            "count_A": a_cnt,
            "count_T": t_cnt,
            "count_G": g_cnt,
            "count_C": c_cnt,
            "ambiguous_N": n_cnt,
        })

    return pd.DataFrame(rows)


def summarize_by_species(stats_df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate sequence statistics by species."""
    return (
        stats_df.groupby("species", as_index=False)
        .agg(
            num_sequences=("record_id", "count"),
            mean_length=("length", "mean"),
            min_length=("length", "min"),
            max_length=("length", "max"),
            mean_gc_percent=("gc_percent", "mean"),
            total_ambiguous_N=("ambiguous_N", "sum"),
        )
        .round(2)
    )
