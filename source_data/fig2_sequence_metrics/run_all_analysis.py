#!/usr/bin/env python3
"""
DNA Sequence Analysis - Integrated Runner
Runs the mCGR and homopolymer analyses in one go.

Usage:
    python run_all_analysis.py --hash DIR --noseed DIR --withoutsha256 DIR --out DIR

Output:
    <out>/
    ├── Original/
    │   ├── mCGR/
    │   │   ├── {file_name}/
    │   │   │   ├── CGR_K3.csv ~ CGR_K10.csv
    │   │   │   ├── CGR_K_datagraph3_flat.csv ~ CGR_K_datagraph10_flat.csv
    │   │   │   └── CGR_K3.png ~ CGR_K10.png
    │   │   └── _AGGREGATED/
    │   └── Homopolymer/
    │       ├── summary.csv
    │       ├── homopolymer_distribution.csv
    │       └── *.png
    ├── NoSeed/
    │   └── ...
    ├── WithoutSHA256/
    │   └── ...
    └── Comparison/
        ├── comparison_summary.csv
        └── comparison_plot.png
"""

import argparse
import sys
from pathlib import Path
from datetime import datetime


def check_dependencies():
    """Check that the required packages are installed."""
    required = ['numpy', 'matplotlib']
    missing = []

    for package in required:
        try:
            __import__(package)
        except ImportError:
            missing.append(package)

    if missing:
        print("Missing required packages:")
        for pkg in missing:
            print(f"  - {pkg}")
        print("\nInstall with: pip install " + " ".join(missing))
        return False
    return True


def run_mCGR_analysis(argv):
    """Run the mCGR analysis."""
    print("\n" + "=" * 60)
    print("Step 1: Running mCGR Analysis")
    print("=" * 60)

    from mCGR_analysis import main as mCGR_main
    mCGR_main(argv)


def run_homopolymer_analysis(argv):
    """Run the homopolymer analysis."""
    print("\n" + "=" * 60)
    print("Step 2: Running Homopolymer & GC Content Analysis")
    print("=" * 60)

    from homopolymer_analysis import main as homo_main
    homo_main(argv)


def print_summary(output_base: Path):
    """Print a summary of the results."""

    print("\n" + "=" * 60)
    print("ANALYSIS COMPLETE - SUMMARY")
    print("=" * 60)

    print(f"\nResults saved to: {output_base}")
    print("\nFolder Structure:")

    if output_base.exists():
        for item in sorted(output_base.rglob('*')):
            if item.is_file():
                rel_path = item.relative_to(output_base)
                depth = len(rel_path.parts) - 1
                indent = "  " * depth
                print(f"  {indent}├── {item.name}")

    print("\n" + "-" * 60)
    print("Quick Guide:")
    print("-" * 60)
    print("\n[mCGR Results]")
    print("  - CGR_K{k}.csv: mCGR data as a 2^k x 2^k matrix")
    print("  - CGR_K_datagraph{k}_flat.csv: 1-D vector for DataGraph")
    print("  - CGR_K{k}.png: visualisation image")
    print("  - statistics.csv: entropy, Gini coefficient and coefficient of variation")

    print("\n[Homopolymer Results]")
    print("  - summary.csv: per-file GC/homopolymer summary statistics")
    print("  - homopolymer_distribution.csv: homopolymer length distribution")
    print("  - homopolymer_distribution_flat.csv: homopolymer distribution for DataGraph")
    print("  - gc_distribution.png: GC content distribution plot")
    print("  - homopolymer_distribution.png: homopolymer distribution plot")

    print("\n[Comparison Results]")
    print("  - comparison_summary.csv: Original/NoSeed/WithoutSHA256 comparison")
    print("  - comparison_plot.png: comparison plot")


def main():
    """Main function"""
    parser = argparse.ArgumentParser(description='Run the mCGR and homopolymer analyses')
    parser.add_argument('--hash', required=True, help='folder with the Hash-condition .txt files')
    parser.add_argument('--noseed', required=True, help='folder with the No-seed .txt files')
    parser.add_argument('--withoutsha256', required=True, help='folder with the Without-SHA-256 .txt files')
    parser.add_argument('--out', required=True, help='output folder')
    args = parser.parse_args()
    argv = ['--hash', args.hash, '--noseed', args.noseed,
            '--withoutsha256', args.withoutsha256, '--out', args.out]

    start_time = datetime.now()

    print("=" * 60)
    print("DNA Sequence Analysis - Integrated Runner")
    print(f"Started at: {start_time.strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 60)

    # Check dependencies
    if not check_dependencies():
        sys.exit(1)

    # Check the data folders
    folders = {
        args.hash: 'Hash-encoded DNA (optimised)',
        args.noseed: 'Encoded without seed sweep',
        args.withoutsha256: 'Encoded without SHA-256 hash'
    }

    print("\nData Folders:")
    for folder, desc in folders.items():
        path = Path(folder)
        status = "OK" if path.exists() else "NOT FOUND"
        file_count = len(list(path.glob('*.txt'))) if path.exists() else 0
        print(f"  [{status}] {folder}")
        print(f"         {desc}")
        if path.exists():
            print(f"         Files: {file_count} .txt files")

    # Run the analyses
    try:
        run_mCGR_analysis(argv)
        run_homopolymer_analysis(argv)
    except Exception as e:
        print(f"\nError during analysis: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)

    # Summary of results
    print_summary(Path(args.out))

    # Done
    end_time = datetime.now()
    elapsed = end_time - start_time

    print("\n" + "=" * 60)
    print(f"Completed at: {end_time.strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Total time: {elapsed}")
    print("=" * 60)


if __name__ == '__main__':
    main()
