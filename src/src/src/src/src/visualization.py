from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def plot_gc_by_species(stats_df: pd.DataFrame, output_path: str | Path) -> None:
    """1. Compare GC content percentage across selected species."""
    plt.figure(figsize=(9, 5))
    sns.boxplot(data=stats_df, x="species", y="gc_percent")
    sns.stripplot(data=stats_df, x="species", y="gc_percent", color="black", alpha=0.6)
    plt.title("GC Content (%) Across Selected Species (COI Gene)")
    plt.xlabel("Species")
    plt.ylabel("GC Content (%)")
    plt.xticks(rotation=25, ha="right")
    plt.tight_layout()
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300)
    plt.close()


def plot_similarity_heatmap(matrix_df: pd.DataFrame, output_path: str | Path) -> None:
    """2. Display pairwise sequence similarity (%) heatmap."""
    plt.figure(figsize=(10, 8))
    sns.heatmap(matrix_df, cmap="YlGnBu", vmin=0, vmax=100, annot=False)
    plt.title("Pairwise Sequence Identity (%) Heatmap")
    plt.xlabel("Sequences")
    plt.ylabel("Sequences")
    plt.tight_layout()
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300)
    plt.close()


def plot_species_similarity(species_summary_df: pd.DataFrame, output_path: str | Path) -> None:
    """3. Summarize average sequence similarity per species."""
    plt.figure(figsize=(9, 5))
    sns.barplot(data=species_summary_df, x="species", y="mean_similarity_pct")
    plt.title("Mean Within-Species Sequence Similarity (%)")
    plt.xlabel("Species")
    plt.ylabel("Mean Similarity (%)")
    plt.ylim(0, 105)
    plt.xticks(rotation=25, ha="right")
    plt.tight_layout()
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_path, dpi=300)
    plt.close()
