from pathlib import Path
import numpy as np
import pandas as pd

from src.data_processing import load_and_validate_fasta
from src.sequence_analysis import compute_sequence_stats, summarize_by_species
from src.sequence_alignment import create_global_aligner, build_identity_matrix
from src.visualization import (
    plot_gc_by_species,
    plot_similarity_heatmap,
    plot_species_similarity,
)


def compute_species_mean_similarity(stats_df: pd.DataFrame, matrix_df: pd.DataFrame) -> pd.DataFrame:
    """Compute average pairwise similarity within each species."""
    rows = []
    for species, group in stats_df.groupby("species"):
        ids = [rid for rid in group["record_id"] if rid in matrix_df.index]
        if len(ids) > 1:
            sub = matrix_df.loc[ids, ids].to_numpy()
            vals = sub[np.triu_indices(len(ids), k=1)]
            mean_sim = float(np.mean(vals)) if len(vals) > 0 else 100.0
        else:
            mean_sim = 100.0
        rows.append({"species": species, "mean_similarity_pct": round(mean_sim, 2)})
    return pd.DataFrame(rows)


def main() -> None:
    fasta_path = Path("data/raw/coi_sequences.fasta")
    out_dir = Path("results")
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    df = load_and_validate_fasta(fasta_path)
    if df.empty:
        raise ValueError("No valid sequences found. Check data/raw/coi_sequences.fasta.")

    stats_df = compute_sequence_stats(df)
    species_stats = summarize_by_species(stats_df)

    aligner = create_global_aligner()
    matrix_df = build_identity_matrix(df, aligner)
    sim_df = compute_species_mean_similarity(stats_df, matrix_df)

    species_summary = pd.merge(species_stats, sim_df, on="species", how="left")
    species_summary.to_csv(out_dir / "analysis_summary.csv", index=False)
    matrix_df.to_csv(out_dir / "pairwise_identity_matrix.csv")

    plot_gc_by_species(stats_df, fig_dir / "gc_content_by_species.png")
    plot_similarity_heatmap(matrix_df, fig_dir / "sequence_similarity_heatmap.png")
    plot_species_similarity(species_summary, fig_dir / "species_similarity_summary.png")

    print("Done! Results saved in:", out_dir.resolve())


if __name__ == "__main__":
    main()
