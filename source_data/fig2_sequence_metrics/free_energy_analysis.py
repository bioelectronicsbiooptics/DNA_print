#!/usr/bin/env python3
"""
Free Energy (ΔG) Analysis Tool

Usage:
    python free_energy_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR

Requirements:
    - ViennaRNA package (Python module RNA)
    Install: pip install ViennaRNA or conda install -c bioconda viennarna

Note:
    If ViennaRNA is not installed, a fallback method (seqfold) is used.
"""

import argparse
import os
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from typing import List, Dict, Tuple, Optional
from collections import defaultdict

# Try to import ViennaRNA
try:
    import RNA
    VIENNARNA_AVAILABLE = True
except ImportError:
    VIENNARNA_AVAILABLE = False
    print("Warning: ViennaRNA not installed. Using approximate MFE calculation.")

# Try to import seqfold (fallback)
try:
    from seqfold import dg
    SEQFOLD_AVAILABLE = True
except ImportError:
    SEQFOLD_AVAILABLE = False


def load_sequences(file_path: str) -> List[str]:
    """Load DNA sequences from a file."""
    sequences = []
    with open(file_path, 'r') as f:
        for line in f:
            seq = line.strip().upper()
            if seq and all(c in 'ACGT' for c in seq):
                sequences.append(seq)
    return sequences


def trim_primers(sequence: str, primer_len: int = 20) -> str:
    """Remove the 5' and 3' primers from a sequence."""
    if len(sequence) > primer_len * 2:
        return sequence[primer_len:-primer_len]
    return sequence


def dna_to_rna(dna_seq: str) -> str:
    """Convert a DNA sequence to RNA (T -> U)."""
    return dna_seq.replace('T', 'U')


def calculate_mfe_viennarna(rna_seq: str) -> float:
    """Compute the MFE with ViennaRNA."""
    if not VIENNARNA_AVAILABLE:
        return None
    try:
        structure, mfe = RNA.fold(rna_seq)
        return mfe
    except Exception as e:
        print(f"ViennaRNA error: {e}")
        return None


def calculate_mfe_seqfold(dna_seq: str, temperature: float = 37.0) -> float:
    """Compute the MFE with seqfold."""
    if not SEQFOLD_AVAILABLE:
        return None
    try:
        return dg(dna_seq, temp=temperature)
    except Exception as e:
        print(f"seqfold error: {e}")
        return None


def calculate_mfe_approximate(dna_seq: str) -> float:
    """
    Approximate MFE (used when neither ViennaRNA nor seqfold is available).
    Estimate based on GC content and sequence length.

    Note: this is not accurate and only indicates trends.
    """
    if not dna_seq:
        return 0.0

    gc_count = dna_seq.count('G') + dna_seq.count('C')
    gc_ratio = gc_count / len(dna_seq)

    # Rough MFE estimate (kcal/mol)
    # Higher GC content tends to form more stable structures
    # Longer sequences are more likely to form secondary structure
    base_energy = -0.5 * len(dna_seq)  # base energy
    gc_contribution = -2.0 * gc_ratio * len(dna_seq) / 10  # GC contribution

    # Homopolymers reduce stability (less negative)
    max_homo = max_homopolymer_length(dna_seq)
    homo_penalty = max_homo * 0.5 if max_homo > 3 else 0

    mfe = base_energy + gc_contribution + homo_penalty
    return max(mfe, -50.0)  # lower bound


def max_homopolymer_length(sequence: str) -> int:
    """Return the maximum homopolymer length in a sequence."""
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


def calculate_mfe(dna_seq: str) -> Tuple[float, str]:
    """
    Compute the MFE with the best available method.

    Returns:
        (mfe_value, method_used)
    """
    if VIENNARNA_AVAILABLE:
        rna_seq = dna_to_rna(dna_seq)
        mfe = calculate_mfe_viennarna(rna_seq)
        if mfe is not None:
            return mfe, "ViennaRNA"

    if SEQFOLD_AVAILABLE:
        mfe = calculate_mfe_seqfold(dna_seq)
        if mfe is not None:
            return mfe, "seqfold"

    # Fallback method
    mfe = calculate_mfe_approximate(dna_seq)
    return mfe, "approximate"


def analyze_file(file_path: str, trim_primer: bool = True,
                 primer_len: int = 20) -> Dict:
    """Analyse the MFE of all sequences in a file."""
    sequences = load_sequences(file_path)
    if not sequences:
        return {'error': 'No valid sequences found'}

    results = []
    methods_used = set()

    for seq in sequences:
        if trim_primer:
            seq = trim_primers(seq, primer_len)

        if len(seq) < 10:  # skip sequences that are too short
            continue

        mfe, method = calculate_mfe(seq)
        methods_used.add(method)

        results.append({
            'sequence_length': len(seq),
            'mfe': mfe,
            'mfe_valid': mfe > -30 if mfe is not None else None
        })

    if not results:
        return {'error': 'No valid sequences after processing'}

    mfe_values = [r['mfe'] for r in results if r['mfe'] is not None]
    valid_results = [r for r in results if r['mfe'] is not None]

    return {
        'file': Path(file_path).name,
        'total_sequences': len(results),
        'mfe_mean': np.mean(mfe_values) if mfe_values else None,
        'mfe_std': np.std(mfe_values) if mfe_values else None,
        'mfe_min': np.min(mfe_values) if mfe_values else None,
        'mfe_max': np.max(mfe_values) if mfe_values else None,
        'mfe_valid_count': sum(1 for r in valid_results if r['mfe_valid']),
        'mfe_valid_percent': sum(1 for r in valid_results if r['mfe_valid']) / len(valid_results) * 100 if valid_results else 0,
        'methods_used': list(methods_used),
        'individual_results': results
    }


def batch_process_folder(input_folder: str, output_dir: str,
                         trim_primer: bool = True, primer_len: int = 20) -> List[Dict]:
    """Batch-process all .txt files in a folder."""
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
    """Save the analysis results."""
    # Summary CSV
    summary_path = os.path.join(output_dir, 'free_energy_summary.csv')
    with open(summary_path, 'w') as f:
        f.write('file,total_sequences,mfe_mean,mfe_std,mfe_min,mfe_max,'
                'mfe_valid_percent,methods\n')
        for r in results:
            if 'error' in r:
                continue
            methods = '|'.join(r.get('methods_used', ['unknown']))
            f.write(f"{r['file']},{r['total_sequences']},"
                    f"{r['mfe_mean']:.4f},{r['mfe_std']:.4f},"
                    f"{r['mfe_min']:.4f},{r['mfe_max']:.4f},"
                    f"{r['mfe_valid_percent']:.2f},{methods}\n")

    # MFE distribution plot
    if results and 'individual_results' in results[0]:
        save_mfe_plot(results, output_dir)


def save_mfe_plot(results: List[Dict], output_dir: str):
    """Save the MFE distribution plot."""
    plt.figure(figsize=(12, 6))

    all_mfe_values = []
    for r in results:
        if 'error' in r or 'individual_results' not in r:
            continue
        mfe_values = [ir['mfe'] for ir in r['individual_results'] if ir['mfe'] is not None]
        all_mfe_values.extend(mfe_values)

    if all_mfe_values:
        plt.hist(all_mfe_values, bins=50, edgecolor='black', alpha=0.7)
        plt.axvline(x=-30, color='r', linestyle='--', linewidth=2, label='Threshold (ΔG = -30)')
        plt.xlabel('Minimum Free Energy (ΔG, kcal/mol)')
        plt.ylabel('Frequency')
        plt.title(f'MFE Distribution (n={len(all_mfe_values)})\nMean: {np.mean(all_mfe_values):.2f} kcal/mol')
        plt.legend()
        plt.tight_layout()
        plt.savefig(os.path.join(output_dir, 'mfe_distribution.png'), dpi=150)
        plt.close()


def compare_folders(results_dict: Dict[str, List[Dict]], output_dir: str):
    """Compare the results of several folders."""
    os.makedirs(output_dir, exist_ok=True)

    # Comparison summary CSV
    comparison_path = os.path.join(output_dir, 'free_energy_comparison.csv')
    with open(comparison_path, 'w') as f:
        f.write('source,avg_mfe_mean,avg_mfe_valid_percent\n')
        for source, results in results_dict.items():
            if not results:
                continue
            valid_results = [r for r in results if 'error' not in r and r.get('mfe_mean') is not None]
            if not valid_results:
                continue
            avg_mfe = np.mean([r['mfe_mean'] for r in valid_results])
            avg_valid = np.mean([r['mfe_valid_percent'] for r in valid_results])
            f.write(f"{source},{avg_mfe:.4f},{avg_valid:.2f}\n")

    # Comparison plot
    save_comparison_plot(results_dict, output_dir)


def save_comparison_plot(results_dict: Dict[str, List[Dict]], output_dir: str):
    """Save the comparison plot."""
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    sources = list(results_dict.keys())
    colors = ['green', 'orange', 'red']

    # MFE distribution comparison
    ax1 = axes[0]
    for i, (source, results) in enumerate(results_dict.items()):
        all_mfe = []
        for r in results:
            if 'error' not in r and 'individual_results' in r:
                mfe_values = [ir['mfe'] for ir in r['individual_results'] if ir['mfe'] is not None]
                all_mfe.extend(mfe_values)
        if all_mfe:
            ax1.hist(all_mfe, bins=30, alpha=0.5, label=f'{source} (n={len(all_mfe)})',
                     color=colors[i % len(colors)])

    ax1.axvline(x=-30, color='red', linestyle='--', linewidth=2, label='Threshold (-30)')
    ax1.set_xlabel('Minimum Free Energy (ΔG, kcal/mol)')
    ax1.set_ylabel('Frequency')
    ax1.set_title('MFE Distribution Comparison')
    ax1.legend()

    # Valid rate comparison
    ax2 = axes[1]
    valid_rates = []
    for source in sources:
        results = results_dict[source]
        valid_results = [r for r in results if 'error' not in r and r.get('mfe_valid_percent') is not None]
        if valid_results:
            valid_rates.append(np.mean([r['mfe_valid_percent'] for r in valid_results]))
        else:
            valid_rates.append(0)

    bars = ax2.bar(sources, valid_rates, color=colors[:len(sources)])
    ax2.set_ylabel('Valid Rate (%)')
    ax2.set_title('MFE Constraint Compliance (ΔG > -30 kcal/mol)')
    ax2.set_ylim(0, 105)

    # Value labels above the bars
    for bar, rate in zip(bars, valid_rates):
        ax2.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                 f'{rate:.1f}%', ha='center', va='bottom')

    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, 'free_energy_comparison.png'), dpi=150)
    plt.close()


def parse_args(argv=None):
    """Parse the input folders (one per condition) and the output folder."""
    parser = argparse.ArgumentParser(description='Free energy (MFE) analysis')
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
    print("Free Energy (ΔG) Analysis Tool")
    print("=" * 60)

    if VIENNARNA_AVAILABLE:
        print("Using: ViennaRNA")
    elif SEQFOLD_AVAILABLE:
        print("Using: seqfold")
    else:
        print("Warning: Using approximate MFE calculation")
        print("For accurate results, install ViennaRNA:")
        print("  pip install ViennaRNA")
        print("  or: conda install -c bioconda viennarna")

    print("=" * 60)

    all_results = {}

    for name, folder in folders.items():
        if folder.exists():
            print(f"\nAnalyzing {name}...")
            output_dir = output_base / name / 'FreeEnergy'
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
    print("Free Energy Analysis Complete!")
    print(f"Results saved to: {output_base}")
    print("=" * 60)

    # Print a summary
    print("\n--- Summary ---")
    for name, results in all_results.items():
        valid_results = [r for r in results if 'error' not in r and r.get('mfe_mean') is not None]
        if valid_results:
            avg_mfe = np.mean([r['mfe_mean'] for r in valid_results])
            avg_valid = np.mean([r['mfe_valid_percent'] for r in valid_results])
            print(f"{name}: Mean ΔG = {avg_mfe:.2f} kcal/mol, Valid Rate = {avg_valid:.1f}%")


if __name__ == '__main__':
    main()
