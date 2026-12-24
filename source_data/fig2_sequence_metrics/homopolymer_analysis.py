#!/usr/bin/env python3
"""
Homopolymer and GC Content Analysis Tool

Usage:
    python homopolymer_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR
"""

import argparse
import os
import re
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from typing import List, Dict, Tuple
from collections import defaultdict


def load_sequences(file_path: str) -> List[str]:
    """
    Load DNA sequences from a file.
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
    """
    if len(sequence) > primer_len * 2:
        return sequence[primer_len:-primer_len]
    return sequence


def find_homopolymers(sequence: str) -> List[Tuple[str, int, int]]:
    """
    Find all homopolymers (runs of identical bases) in a sequence.

    Returns:
        List of (nucleotide, start_position, length) tuples
    """
    homopolymers = []
    if not sequence:
        return homopolymers

    current_base = sequence[0]
    current_start = 0
    current_length = 1

    for i in range(1, len(sequence)):
        if sequence[i] == current_base:
            current_length += 1
        else:
            if current_length >= 2:  # record runs of length >= 2 only
                homopolymers.append((current_base, current_start, current_length))
            current_base = sequence[i]
            current_start = i
            current_length = 1

    # handle the final run
    if current_length >= 2:
        homopolymers.append((current_base, current_start, current_length))

    return homopolymers


def max_homopolymer_length(sequence: str) -> int:
    """
    Return the maximum homopolymer length in a sequence.
    """
    if not sequence:
        return 0

    max_len = 1
    current_len = 1

    for i in range(1, len(sequence)):
        if sequence[i] == sequence[i - 1]:
            current_len += 1
            max_len = max(max_len, current_len)
        else:
            current_len = 1

    return max_len


def count_homopolymers_by_length(sequence: str) -> Dict[int, int]:
    """
    Return the number of homopolymer runs per length.
    """
    counts = defaultdict(int)
    homopolymers = find_homopolymers(sequence)

    for _, _, length in homopolymers:
        counts[length] += 1

    return dict(counts)


def gc_content(sequence: str) -> float:
    """
    Compute the GC fraction (0.0 to 1.0).
    """
    if not sequence:
        return 0.0

    gc_count = sequence.count('G') + sequence.count('C')
    return gc_count / len(sequence)


def check_gc_constraint(gc_ratio: float, min_gc: float = 0.4, max_gc: float = 0.6) -> bool:
    """
    Check whether the GC fraction satisfies the constraint.
    """
    return min_gc <= gc_ratio <= max_gc


def check_homopolymer_constraint(sequence: str, max_allowed: int = 3) -> bool:
    """
    Check whether the homopolymer length satisfies the constraint.
    """
    return max_homopolymer_length(sequence) <= max_allowed


def analyze_sequence(sequence: str, trim_primer: bool = True,
                     primer_len: int = 20) -> Dict:
    """
    Analyse a single sequence.

    Returns:
        Dictionary of analysis results
    """
    if trim_primer:
        seq = trim_primers(sequence, primer_len)
    else:
        seq = sequence

    gc = gc_content(seq)
    max_homo = max_homopolymer_length(seq)
    homo_counts = count_homopolymers_by_length(seq)

    return {
        'length': len(seq),
        'gc_content': gc,
        'gc_percent': gc * 100,
        'gc_valid': check_gc_constraint(gc),
        'max_homopolymer': max_homo,
        'homopolymer_valid': check_homopolymer_constraint(seq),
        'homopolymer_counts': homo_counts,
        'total_homopolymers': sum(homo_counts.values())
    }


def analyze_file(file_path: str, trim_primer: bool = True,
                 primer_len: int = 20) -> Dict:
    """
    Analyse all sequences in a file.

    Returns:
        Per-file analysis results
    """
    sequences = load_sequences(file_path)
    if not sequences:
        return {'error': 'No valid sequences found'}

    results = []
    for seq in sequences:
        result = analyze_sequence(seq, trim_primer, primer_len)
        results.append(result)

    # Statistics
    gc_values = [r['gc_content'] for r in results]
    max_homo_values = [r['max_homopolymer'] for r in results]

    # Aggregate the homopolymer length distribution
    total_homo_distribution = defaultdict(int)
    for r in results:
        for length, count in r['homopolymer_counts'].items():
            total_homo_distribution[length] += count

    return {
        'file': Path(file_path).name,
        'total_sequences': len(sequences),
        'gc_mean': np.mean(gc_values),
        'gc_std': np.std(gc_values),
        'gc_min': np.min(gc_values),
        'gc_max': np.max(gc_values),
        'gc_valid_count': sum(1 for r in results if r['gc_valid']),
        'gc_valid_percent': sum(1 for r in results if r['gc_valid']) / len(results) * 100,
        'max_homopolymer_mean': np.mean(max_homo_values),
        'max_homopolymer_max': np.max(max_homo_values),
        'homopolymer_valid_count': sum(1 for r in results if r['homopolymer_valid']),
        'homopolymer_valid_percent': sum(1 for r in results if r['homopolymer_valid']) / len(results) * 100,
        'homopolymer_distribution': dict(total_homo_distribution),
        'individual_results': results
    }


def batch_process_folder(input_folder: str, output_dir: str,
                         trim_primer: bool = True, primer_len: int = 20) -> List[Dict]:
    """
    Batch-process all .txt files in a folder.
    """
    os.makedirs(output_dir, exist_ok=True)

    all_results = []
    txt_files = list(Path(input_folder).glob('*.txt'))

    print(f"Processing {len(txt_files)} files in {input_folder}")

    for file_path in txt_files:
        print(f"  Analyzing: {file_path.name}")
        result = analyze_file(str(file_path), trim_primer, primer_len)
        all_results.append(result)

    # Save results
    save_results(all_results, output_dir)

    return all_results


def save_results(results: List[Dict], output_dir: str):
    """
    Save the analysis results as CSV files and plots.
    """
    # Summary CSV
    summary_path = os.path.join(output_dir, 'summary.csv')
    with open(summary_path, 'w') as f:
        f.write('file,total_sequences,gc_mean,gc_std,gc_min,gc_max,'
                'gc_valid_percent,max_homo_mean,max_homo_max,homo_valid_percent\n')
        for r in results:
            if 'error' in r:
                continue
            f.write(f"{r['file']},{r['total_sequences']},"
                    f"{r['gc_mean']:.4f},{r['gc_std']:.4f},"
                    f"{r['gc_min']:.4f},{r['gc_max']:.4f},"
                    f"{r['gc_valid_percent']:.2f},"
                    f"{r['max_homopolymer_mean']:.2f},{r['max_homopolymer_max']},"
                    f"{r['homopolymer_valid_percent']:.2f}\n")

    # Homopolymer distribution CSV
    homo_dist_path = os.path.join(output_dir, 'homopolymer_distribution.csv')
    all_lengths = set()
    for r in results:
        if 'error' not in r:
            all_lengths.update(r['homopolymer_distribution'].keys())

    if all_lengths:
        max_length = max(all_lengths)
        with open(homo_dist_path, 'w') as f:
            header = 'file,' + ','.join([f'homo_{i}' for i in range(2, max_length + 1)])
            f.write(header + '\n')
            for r in results:
                if 'error' in r:
                    continue
                row = [r['file']]
                for i in range(2, max_length + 1):
                    row.append(str(r['homopolymer_distribution'].get(i, 0)))
                f.write(','.join(row) + '\n')

    # Flat CSV for DataGraph (homopolymer distribution)
    flat_homo_path = os.path.join(output_dir, 'homopolymer_distribution_flat.csv')
    with open(flat_homo_path, 'w') as f:
        for r in results:
            if 'error' in r:
                continue
            # File name and counts per length on one line
            row_data = []
            for i in range(2, 21):  # lengths 2 to 20
                row_data.append(str(r['homopolymer_distribution'].get(i, 0)))
            f.write(r['file'] + ',' + ','.join(row_data) + '\n')

    # GC distribution plot
    if results and 'individual_results' in results[0]:
        save_gc_plot(results, output_dir)
        save_homopolymer_plot(results, output_dir)


def save_gc_plot(results: List[Dict], output_dir: str):
    """Save the GC content distribution plot."""
    plt.figure(figsize=(12, 6))

    for i, r in enumerate(results):
        if 'error' in r or 'individual_results' not in r:
            continue
        gc_values = [ir['gc_content'] * 100 for ir in r['individual_results']]
        plt.subplot(1, len(results), i + 1)
        plt.hist(gc_values, bins=30, edgecolor='black', alpha=0.7)
        plt.axvline(x=40, color='r', linestyle='--', label='Min (40%)')
        plt.axvline(x=60, color='r', linestyle='--', label='Max (60%)')
        plt.xlabel('GC Content (%)')
        plt.ylabel('Frequency')
        plt.title(f'{Path(r["file"]).stem}\nMean: {r["gc_mean"]*100:.1f}%')
        if i == 0:
            plt.legend()

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'gc_distribution.png'), dpi=150)
    plt.close()


def save_homopolymer_plot(results: List[Dict], output_dir: str):
    """Save the homopolymer distribution plot."""
    plt.figure(figsize=(12, 6))

    colors = plt.cm.tab10.colors

    for i, r in enumerate(results):
        if 'error' in r:
            continue
        dist = r['homopolymer_distribution']
        if dist:
            lengths = sorted(dist.keys())
            counts = [dist[l] for l in lengths]
            plt.bar([l + i * 0.2 for l in lengths], counts,
                    width=0.2, label=Path(r['file']).stem,
                    color=colors[i % len(colors)], alpha=0.7)

    plt.axvline(x=3.5, color='r', linestyle='--', linewidth=2, label='Threshold (3)')
    plt.xlabel('Homopolymer Length')
    plt.ylabel('Count')
    plt.title('Homopolymer Length Distribution')
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'homopolymer_distribution.png'), dpi=150)
    plt.close()


def compare_folders(results_dict: Dict[str, List[Dict]], output_dir: str):
    """
    Compare the results of several folders.
    """
    os.makedirs(output_dir, exist_ok=True)

    # Comparison summary CSV
    comparison_path = os.path.join(output_dir, 'comparison_summary.csv')
    with open(comparison_path, 'w') as f:
        f.write('source,avg_gc_mean,avg_gc_valid_percent,avg_max_homo,avg_homo_valid_percent\n')
        for source, results in results_dict.items():
            if not results:
                continue
            valid_results = [r for r in results if 'error' not in r]
            if not valid_results:
                continue
            avg_gc = np.mean([r['gc_mean'] for r in valid_results])
            avg_gc_valid = np.mean([r['gc_valid_percent'] for r in valid_results])
            avg_homo = np.mean([r['max_homopolymer_mean'] for r in valid_results])
            avg_homo_valid = np.mean([r['homopolymer_valid_percent'] for r in valid_results])
            f.write(f"{source},{avg_gc:.4f},{avg_gc_valid:.2f},{avg_homo:.2f},{avg_homo_valid:.2f}\n")

    # Comparison plot
    save_comparison_plot(results_dict, output_dir)


def save_comparison_plot(results_dict: Dict[str, List[Dict]], output_dir: str):
    """Save the comparison plot."""
    sources = list(results_dict.keys())
    gc_means = []
    gc_valid_percents = []
    homo_valids = []
    max_homos = []

    for source in sources:
        results = results_dict[source]
        valid_results = [r for r in results if 'error' not in r]
        if valid_results:
            gc_means.append(np.mean([r['gc_mean'] * 100 for r in valid_results]))
            gc_valid_percents.append(np.mean([r['gc_valid_percent'] for r in valid_results]))
            homo_valids.append(np.mean([r['homopolymer_valid_percent'] for r in valid_results]))
            max_homos.append(np.mean([r['max_homopolymer_max'] for r in valid_results]))
        else:
            gc_means.append(0)
            gc_valid_percents.append(0)
            homo_valids.append(0)
            max_homos.append(0)

    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # GC Mean
    axes[0, 0].bar(sources, gc_means, color=['green', 'orange', 'red'])
    axes[0, 0].axhline(y=50, color='blue', linestyle='--', label='Ideal (50%)')
    axes[0, 0].set_ylabel('GC Content (%)')
    axes[0, 0].set_title('Average GC Content')
    axes[0, 0].legend()

    # GC Valid Percent
    axes[0, 1].bar(sources, gc_valid_percents, color=['green', 'orange', 'red'])
    axes[0, 1].set_ylabel('Valid Sequences (%)')
    axes[0, 1].set_title('GC Constraint Compliance (40-60%)')

    # Homopolymer Valid Percent
    axes[1, 0].bar(sources, homo_valids, color=['green', 'orange', 'red'])
    axes[1, 0].set_ylabel('Valid Sequences (%)')
    axes[1, 0].set_title('Homopolymer Constraint Compliance (<=3)')

    # Max Homopolymer
    axes[1, 1].bar(sources, max_homos, color=['green', 'orange', 'red'])
    axes[1, 1].axhline(y=3, color='red', linestyle='--', label='Threshold (3)')
    axes[1, 1].set_ylabel('Max Homopolymer Length')
    axes[1, 1].set_title('Average Max Homopolymer Length')
    axes[1, 1].legend()

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'comparison_plot.png'), dpi=150)
    plt.close()


def parse_args(argv=None):
    """Parse the input folders (one per condition) and the output folder."""
    parser = argparse.ArgumentParser(description='Homopolymer & GC content analysis')
    parser.add_argument('--hash', required=True, help='folder with the Hash-condition .txt files')
    parser.add_argument('--noseed', required=True, help='folder with the No-seed .txt files')
    parser.add_argument('--withoutsha256', required=True, help='folder with the Without-SHA-256 .txt files')
    parser.add_argument('--out', required=True, help='output folder')
    return parser.parse_args(argv)


def main(argv=None):
    """Main: analyse the three condition folders and compare them."""

    args = parse_args(argv)

    folders = {
        'Original': Path(args.hash),
        'NoSeed': Path(args.noseed),
        'WithoutSHA256': Path(args.withoutsha256)
    }

    output_base = Path(args.out)

    print("=" * 60)
    print("Homopolymer & GC Content Analysis Tool")
    print("=" * 60)

    all_results = {}

    for name, folder in folders.items():
        if folder.exists():
            print(f"\nAnalyzing {name}...")
            output_dir = output_base / name / 'Homopolymer'
            results = batch_process_folder(str(folder), str(output_dir))
            all_results[name] = results
        else:
            print(f"Warning: Folder not found: {folder}")

    # Comparison
    if len(all_results) > 1:
        print("\nGenerating comparison analysis...")
        comparison_dir = output_base / 'Comparison'
        compare_folders(all_results, str(comparison_dir))

    print("\n" + "=" * 60)
    print("Homopolymer & GC Content Analysis Complete!")
    print(f"Results saved to: {output_base}")
    print("=" * 60)


if __name__ == '__main__':
    main()
