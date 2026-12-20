import numpy as np
import pandas as pd
from Bio import Align


def create_global_aligner(
    match_score: float = 2.0,
    mismatch_score: float = -1.0,
    open_gap_score: float = -5.0,
    extend_gap_score: float = -0.5,
) -> Align.PairwiseAligner:
    """Configure a global pairwise nucleotide aligner."""
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = match_score
    aligner.mismatch_score = mismatch_score
    aligner.open_gap_score = open_gap_score
    aligner.extend_gap_score = extend_gap_score
    return aligner


def pairwise_identity(seq1: str, seq2: str, aligner: Align.PairwiseAligner) -> float:
    """Compute percentage identity over aligned columns (excluding gaps '-' and ambiguous 'N')."""
    alignment = aligner.align(seq1, seq2)[0]
    aligned_seq1, aligned_seq2 = alignment[0], alignment[1]

    matches = 0
    compared_positions = 0

    for b1, b2 in zip(aligned_seq1, aligned_seq2):
        if b1 in ("-", "N") or b2 in ("-", "N"):
            continue
        compared_positions += 1
        if b1 == b2:
            matches += 1

    if compared_positions == 0:
        return 0.0
    return (matches / compared_positions) * 100.0


def build_identity_matrix(df: pd.DataFrame, aligner: Align.PairwiseAligner) -> pd.DataFrame:
    """Build an N x N pairwise sequence identity matrix."""
    ids = df["record_id"].tolist()
    seqs = df["sequence"].tolist()
    n = len(seqs)
    matrix = np.zeros((n, n), dtype=float)

    for i in range(n):
        for j in range(n):
            if i == j:
                matrix[i, j] = 100.0
            elif j > i:
                pct = pairwise_identity(seqs[i], seqs[j], aligner)
                matrix[i, j] = pct
                matrix[j, i] = pct

    return pd.DataFrame(matrix, index=ids, columns=ids).round(2)
