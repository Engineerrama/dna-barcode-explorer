# DNA Barcode Explorer: Comparative DNA Sequence Analysis

A Python-based bioinformatics pipeline to validate, analyze, and compare mitochondrial Cytochrome c oxidase subunit I (*COI* / *COX1*) sequences across related animal species using sequence data from NCBI GenBank.

## Project Overview
Raw DNA sequence records require structured validation, statistical summarization, and sequence alignment before they can be compared reliably. **DNA Barcode Explorer** provides an organized workflow to inspect *COI* sequences across related species, compute sequence statistics, calculate pairwise sequence identity, and generate visual summaries.

## Problem Statement
How can we systematically validate, align, and compare *COI* DNA barcode sequences across closely related animal species to examine sequence similarity while accurately accounting for sequence quality and analytical limitations?

## Objectives
- Collect and organize *COI* (*COX1*) sequences across approximately 5 related animal species (3 sequences per species, 15 sequences in the dataset).
- Validate sequence data (alphabet check, length check, and exact duplicate removal).
- Calculate per-sequence and per-species statistics: sequence length, GC content percentage, nucleotide counts (`A`, `T`, `G`, `C`), and ambiguous bases (`N`).
- Perform global pairwise sequence alignment, compute percentage identity, and build a pairwise similarity matrix.
- Generate three visualizations: GC content comparison across species, sequence similarity heatmap, and species similarity summary.
- Document findings alongside biological and technical limitations.

## Dataset Description & Data Sources
- **Primary Source:** NCBI GenBank Nucleotide Database (`https://www.ncbi.nlm.nih.gov/nucleotide/`)
- **Target Gene:** Cytochrome c oxidase subunit I (*COI* / *COX1*)
- **Dataset Summary:** FASTA dataset in `data/raw/coi_sequences.fasta` covering 5 species in the family *Felidae* (*Panthera leo*, *Panthera tigris*, *Panthera pardus*, *Acinonyx jubatus*, and *Felis catus*).

## Technologies Used
- **Python** — Core programming language
- **Biopython** (`Bio.SeqIO`, `Bio.Align.PairwiseAligner`) — FASTA parsing and sequence alignment
- **Pandas & NumPy** — Tabular data handling and matrix computations
- **Matplotlib & Seaborn** — Data visualization
- **Git & GitHub** — Version control and project documentation

## Installation & How to Run
```bash
pip install -r requirements.txt
python run_pipeline.py
