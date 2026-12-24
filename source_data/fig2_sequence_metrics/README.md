# Fig. 2 sequence metrics

Scripts used to compute the sequence-level metrics shown in Fig. 2 (homopolymers,
GC content, minimum free energy and matrix chaos game representation, mCGR) for
the three encoding conditions: Hash, No seed and Without SHA-256.

The encoded sequence files are not included in this repository.

## Scripts

| Script | Computes | Fig. 2 panel |
|---|---|---|
| `homopolymer_analysis.py` | Homopolymer runs (length >= 2) per length, maximum homopolymer length per oligo and per file, GC content per oligo | B (run-length counts, `homopolymer_distribution.csv`), C (maximum homopolymer, column `max_homo_max` of `summary.csv`), D (see below) |
| `free_energy_analysis.py` | Minimum free energy (MFE) per oligo with ViennaRNA (`RNA.fold`, after T -> U); per-file mean, population s.d. (ddof = 0), min and max | E (`free_energy_summary.csv`) |
| `mCGR_analysis.py` | mCGR count matrices (2^k x 2^k) for k = 3-10 per file, and their Shannon entropy (bits) and Gini coefficient | F (`statistics.csv`, columns `entropy` and `gini`), G (`CGR_K8.csv`) |
| `run_all_analysis.py` | Runs `mCGR_analysis.py` and `homopolymer_analysis.py` with the same arguments | - |

Panel D (GC content per oligo): none of the scripts writes the per-oligo GC
values to a file. They are given by `gc_content()` in `homopolymer_analysis.py`
applied to each full 150-nt oligo (including primers) and multiplied by 100.

Output labels: the condition folders are written as `Original` (= Hash),
`NoSeed` (= No seed) and `WithoutSHA256` (= Without SHA-256).

## Input

Each input file is a plain-text file with one 150-nt encoded oligo per line
(A/C/G/T). For panels B, C, E, F and G the analysis uses the 110-nt payload
after trimming the 20-nt primer at each end. Every `.txt` file in an input
folder is analysed, so each folder must contain only the ten payload files of
that condition.

## Usage

```
python run_all_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR
python free_energy_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR
```

The individual scripts `homopolymer_analysis.py` and `mCGR_analysis.py` take the
same arguments. Results are written to `<out>/{Original,NoSeed,WithoutSHA256}/{Homopolymer,FreeEnergy,mCGR}/`
and `<out>/Comparison/`.

## From per-file outputs to panel values

The scripts write one result per payload file. The plotted values are
aggregated over the ten payloads of each condition:

- B: sum of the run counts per length.
- C: maximum of `max_homo_max`.
- D: per-oligo GC content (no aggregation; histogram of all oligos).
- E: per-payload values as written (Hash condition).
- F: mean of the per-file `entropy` and `gini` for each k.
- G: sum of the per-file k = 8 matrices (equal to `mCGR/_AGGREGATED/CGR_K8.csv`).

## Dependencies

Verified to reproduce the published values with:

- Python 3.14.6
- numpy 2.5.4
- matplotlib 3.11.2
- ViennaRNA 2.8.0 (Python module `RNA`)
