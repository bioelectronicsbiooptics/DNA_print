#!/usr/bin/env python3
"""
mCGR (Matrix Chaos Game Representation) Analysis Tool

Usage:
    python mCGR_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR
"""

import argparse
import os
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from typing import List, Tuple, Optional


def load_sequences(file_path: str) -> List[str]:
    """
    Load DNA sequences from a file (one sequence per line).
    """
    sequences = []
    with open(file_path, 'r') as f:
        for line in f:
            seq = line.strip().upper()
            if seq and all(c in 'ACGT' for c in seq):
                sequences.append(seq)
    return sequences


def trim_primers(sequence: str, primer_len: int = 20) -> str:
    """
    Remove the 5' and 3' primers from a sequence.
    Default: remove 20 bp at each end.
    """
    if len(sequence) > primer_len * 2:
        return sequence[primer_len:-primer_len]
    return sequence


def compute_mCGR(sequence: str, k: int) -> np.ndarray:
    """
    Compute the mCGR matrix of a DNA sequence at resolution k.

    Args:
        sequence: DNA sequence (A, C, G, T)
        k: resolution (matrix size 2^k x 2^k)

    Returns:
        2^k x 2^k numpy matrix
    """
    matrix_size = 2 ** k
    matrix = np.zeros((matrix_size, matrix_size), dtype=np.int32)

    x, y = 0.0, 0.0

    for nucleotide in sequence:
        x = x / 2
        y = y / 2

        if nucleotide == 'A':
            # top left - no change
            pass
        elif nucleotide == 'C':
            # bottom left
            y = y + 0.5
        elif nucleotide == 'G':
            # top right
            x = x + 0.5
        elif nucleotide == 'T':
            # bottom right
            x = x + 0.5
            y = y + 0.5

        # Convert coordinates to matrix indices
        adjusted_x = min(int(round(x * matrix_size)), matrix_size - 1)
        adjusted_y = min(int(round(y * matrix_size)), matrix_size - 1)

        matrix[adjusted_y, adjusted_x] += 1

    return matrix


def compute_aggregated_mCGR(sequences: List[str], k: int,
                            trim_primer: bool = True,
                            primer_len: int = 20) -> np.ndarray:
    """
    Compute the mCGR of several sequences and sum them.

    Args:
        sequences: list of DNA sequences
        k: resolution
        trim_primer: whether to trim primers
        primer_len: primer length

    Returns:
        Summed mCGR matrix
    """
    matrix_size = 2 ** k
    aggregated = np.zeros((matrix_size, matrix_size), dtype=np.int32)

    for seq in sequences:
        if trim_primer:
            seq = trim_primers(seq, primer_len)

        if len(seq) > 0:
            matrix = compute_mCGR(seq, k)
            aggregated += matrix

    return aggregated


def save_matrix_csv(matrix: np.ndarray, output_path: str):
    """Save a matrix as a CSV file."""
    np.savetxt(output_path, matrix, delimiter=',', fmt='%d')


def save_flat_csv(matrix: np.ndarray, output_path: str):
    """Flatten a matrix to a 1-D vector and save it as CSV (for DataGraph)."""
    flat = matrix.flatten()
    np.savetxt(output_path, flat, delimiter=',', fmt='%d')


def save_plot(matrix: np.ndarray, output_path: str, k: int, title_prefix: str = ""):
    """Save an mCGR matrix as an image."""
    plt.figure(figsize=(8, 8))
    plt.imshow(matrix, cmap='gray_r', origin='lower')
    plt.colorbar(label='Frequency')
    plt.title(f'{title_prefix}Matrix CGR (K = {k})')
    plt.axis('equal')
    plt.tight_layout()
    plt.savefig(output_path, dpi=150, bbox_inches='tight')
    plt.close()


def calculate_entropy(matrix: np.ndarray) -> float:
    """Compute the Shannon entropy."""
    total = np.sum(matrix)
    if total == 0:
        return 0.0

    p = matrix / total
    p_nonzero = p[p > 0]
    entropy = -np.sum(p_nonzero * np.log2(p_nonzero))
    return entropy


def calculate_gini(matrix: np.ndarray) -> float:
    """Compute the Gini coefficient."""
    f = matrix.flatten()
    f = f[f > 0]
    if len(f) == 0:
        return 0.0

    n = len(f)
    fs = np.sort(f)
    cumulative = np.cumsum(fs)
    gini = (n + 1 - 2 * np.sum(cumulative) / np.sum(fs)) / n
    return gini


def calculate_cv(matrix: np.ndarray) -> float:
    """Compute the coefficient of variation."""
    avg = np.mean(matrix)
    if avg == 0:
        return 0.0
    stdev = np.std(matrix)
    return stdev / avg


def process_file(file_path: str, output_dir: str, k_range: Tuple[int, int] = (3, 10),
                 trim_primer: bool = True, primer_len: int = 20) -> dict:
    """
    Process a single file and generate mCGR results.

    Args:
        file_path: input file path
        output_dir: output directory
        k_range: (min k, max k) tuple
        trim_primer: whether to trim primers
        primer_len: primer length

    Returns:
        Dictionary of statistics for each k
    """
    sequences = load_sequences(file_path)
    if not sequences:
        print(f"Warning: No valid sequences in {file_path}")
        return {}

    file_name = Path(file_path).stem
    file_output_dir = os.path.join(output_dir, file_name)
    os.makedirs(file_output_dir, exist_ok=True)

    stats = {}

    for k in range(k_range[0], k_range[1] + 1):
        matrix = compute_aggregated_mCGR(sequences, k, trim_primer, primer_len)

        # Save files
        save_matrix_csv(matrix, os.path.join(file_output_dir, f'CGR_K{k}.csv'))
        save_flat_csv(matrix, os.path.join(file_output_dir, f'CGR_K_datagraph{k}_flat.csv'))
        save_plot(matrix, os.path.join(file_output_dir, f'CGR_K{k}.png'), k, f"{file_name} - ")

        # Statistics
        stats[k] = {
            'entropy': calculate_entropy(matrix),
            'gini': calculate_gini(matrix),
            'cv': calculate_cv(matrix),
            'total_count': int(np.sum(matrix)),
            'max_freq': int(np.max(matrix)),
            'non_zero_cells': int(np.sum(matrix > 0))
        }

    # Save statistics
    stats_path = os.path.join(file_output_dir, 'statistics.csv')
    with open(stats_path, 'w') as f:
        f.write('k,entropy,gini,cv,total_count,max_freq,non_zero_cells\n')
        for k, s in stats.items():
            f.write(f"{k},{s['entropy']:.6f},{s['gini']:.6f},{s['cv']:.6f},"
                    f"{s['total_count']},{s['max_freq']},{s['non_zero_cells']}\n")

    return stats


def batch_process_folder(input_folder: str, output_dir: str,
                         k_range: Tuple[int, int] = (3, 10),
                         trim_primer: bool = True, primer_len: int = 20) -> dict:
    """
    Batch-process all .txt files in a folder.

    Args:
        input_folder: input folder path
        output_dir: output directory
        k_range: (min k, max k) tuple
        trim_primer: whether to trim primers
        primer_len: primer length

    Returns:
        Dictionary of statistics per file
    """
    os.makedirs(output_dir, exist_ok=True)

    all_stats = {}
    txt_files = list(Path(input_folder).glob('*.txt'))

    print(f"Processing {len(txt_files)} files in {input_folder}")

    for file_path in txt_files:
        print(f"  Processing: {file_path.name}")
        stats = process_file(str(file_path), output_dir, k_range, trim_primer, primer_len)
        all_stats[file_path.stem] = stats

    # Aggregated mCGR for the whole folder
    print("  Creating aggregated mCGR for entire folder...")
    all_sequences = []
    for file_path in txt_files:
        sequences = load_sequences(str(file_path))
        all_sequences.extend(sequences)

    if all_sequences:
        aggregated_dir = os.path.join(output_dir, '_AGGREGATED')
        os.makedirs(aggregated_dir, exist_ok=True)

        for k in range(k_range[0], k_range[1] + 1):
            matrix = compute_aggregated_mCGR(all_sequences, k, trim_primer, primer_len)
            save_matrix_csv(matrix, os.path.join(aggregated_dir, f'CGR_K{k}.csv'))
            save_flat_csv(matrix, os.path.join(aggregated_dir, f'CGR_K_datagraph{k}_flat.csv'))
            save_plot(matrix, os.path.join(aggregated_dir, f'CGR_K{k}.png'), k, "Aggregated - ")

    return all_stats


def parse_args(argv=None):
    """Parse the input folders (one per condition) and the output folder."""
    parser = argparse.ArgumentParser(description='mCGR analysis')
    parser.add_argument('--hash', required=True, help='folder with the Hash-condition .txt files')
    parser.add_argument('--noseed', required=True, help='folder with the No-seed .txt files')
    parser.add_argument('--withoutsha256', required=True, help='folder with the Without-SHA-256 .txt files')
    parser.add_argument('--out', required=True, help='output folder')
    return parser.parse_args(argv)


def main(argv=None):
    """Main: process the three condition folders (Original, NoSeed, WithoutSHA256)."""

    args = parse_args(argv)

    folders = {
        'Original': Path(args.hash),
        'NoSeed': Path(args.noseed),
        'WithoutSHA256': Path(args.withoutsha256)
    }

    output_base = Path(args.out)

    print("=" * 60)
    print("mCGR Analysis Tool")
    print("=" * 60)

    for name, folder in folders.items():
        if folder.exists():
            print(f"\nProcessing {name}...")
            output_dir = output_base / name / 'mCGR'
            batch_process_folder(str(folder), str(output_dir), k_range=(3, 10))
        else:
            print(f"Warning: Folder not found: {folder}")

    print("\n" + "=" * 60)
    print("mCGR Analysis Complete!")
    print(f"Results saved to: {output_base}")
    print("=" * 60)


if __name__ == '__main__':
    main()
