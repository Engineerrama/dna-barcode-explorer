# Methodology

## 1. Data Validation & Filtering
- Sequences are read from FASTA files using `Bio.SeqIO`.
- Empty records, sequences with characters outside `{A, T, G, C, N}`, or lengths outside `[min_len, max_len]` are excluded, and exact duplicate sequences are removed.

## 2. Sequence Statistics
- **Length:** Total nucleotide count per sequence.
- **GC Content (%):** `((G + C) / length) * 100`.
- **Nucleotide & Ambiguous Counts:** Counts of `A`, `T`, `G`, `C`, and `N`.

## 3. Pairwise Alignment & Percentage Identity
- Global pairwise alignment (`mode="global"`) is run with `match_score=2.0`, `mismatch_score=-1.0`, `open_gap_score=-5.0`, and `extend_gap_score=-0.5`.
- **Percentage Identity:** `(number of exact matches / number of aligned columns excluding gaps '-' and ambiguous 'N') * 100`.
- **Effect of Gaps & Ambiguous Bases:** Excluding columns with `-` or `N` prevents unsequenced bases or alignment gaps from artificially depressing identity, while differences in sequence length or overlapping regions can still influence comparisons.
