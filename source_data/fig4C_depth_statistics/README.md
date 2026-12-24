# Fig. 4C – Per-index read depth and perfect-match statistics

`fig4c_depth_statistics.py` assigns sequencing reads of the printed artworks (*Game Changer* and *Girl with Balloon*) to their reference oligonucleotides and computes the values shown in Fig. 4C.

## Method
- Reads are oriented by the 20-nt forward primer (≤3 mismatches, either strand).
- Reads of 150 nt or 149 nt are assigned by their 110-nt payload (nt 21–130).
- A read is a perfect match if it equals the reference oligonucleotide (the first 149 nt for 149-nt reads).
- Outputs:
  - a per-index table (`Index, Depth_reads, Perfect_reads`)
  - mean depth over all indices
  - read-level perfect-match rate
  - Spearman's ρ between per-index depth and per-index perfect-match rate (covered indices; two-sided P from `scipy.stats.spearmanr`)
  - pooled perfect-match rates in depth bins 1–10, 11–50, 51–200 and >200

## Input
- **FASTQ:** iSeq 100 runs deposited in the NCBI Sequence Read Archive (BioProject PRJNA1522504). By default, only reads whose header starts with the run prefix (`@FS1000`) and carries ` 1:N:` or ` 2:N:` are used, as in the original analysis. For FASTQ files downloaded with rewritten headers, run with `--header-prefix ''`.
- **Reference:** the encoded oligonucleotides of each artwork (one 150-nt sequence per line), as produced by the encoder in `encoding/` (Hash condition). This file is not included in this repository.

## Usage
```
python fig4c_depth_statistics.py --name game --reference gamechanger.txt \
    --primer TCCTCAGCCGATGAAATTCC --fastq game_R1.fastq game_R2.fastq --out game_per_index.csv
python fig4c_depth_statistics.py --name girl --reference girlwithballoon.txt \
    --primer TGTATTTCCTTCGGTGCTCC --fastq girl_R1.fastq girl_R2.fastq --out girl_per_index.csv
```

## Environment
Python 3.13 (standard library). SciPy is used for the Spearman P value when it is installed; otherwise a normal approximation is printed.
