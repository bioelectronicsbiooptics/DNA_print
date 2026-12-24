#!/usr/bin/env python3
"""Per-index read depth, perfect-match rate and Spearman correlation for Fig. 4C.

Reads paired FASTQ files of a printed artwork sample, assigns each read to its
reference oligonucleotide by the 110-nt payload (nt 21-130), and counts reads
that match the reference exactly. Writes a per-index table and prints the
summary values reported in Fig. 4C (mean depth, read-level perfect-match rate,
Spearman's rho between per-index depth and per-index perfect-match rate with a
two-sided P value, and pooled perfect-match rates per depth bin).

Usage:
    python fig4c_depth_statistics.py --name game \
        --reference gamechanger.txt --primer TCCTCAGCCGATGAAATTCC \
        --fastq game_R1.fastq game_R2.fastq --out game_per_index.csv

Forward primers used in the paper:
    Game Changer       TCCTCAGCCGATGAAATTCC
    Girl with Balloon  TGTATTTCCTTCGGTGCTCC
"""
import argparse, math
from collections import defaultdict

comp = str.maketrans('ACGTN', 'TGCAN')
rc = lambda s: s.translate(comp)[::-1]
mm = lambda a, b: sum(x != y for x, y in zip(a, b))

def ranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r

def pearson(a, b):
    n = len(a); ma = sum(a) / n; mb = sum(b) / n
    sab = sum((x - ma) * (y - mb) for x, y in zip(a, b)); sa = math.sqrt(sum((x - ma) ** 2 for x in a)); sb = math.sqrt(sum((y - mb) ** 2 for y in b))
    return sab / (sa * sb)

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--name', required=True, help='sample label used in the printed summary')
    ap.add_argument('--reference', required=True, help='reference oligonucleotides, one 150-nt sequence per line')
    ap.add_argument('--primer', required=True, help='20-nt forward primer of this payload')
    ap.add_argument('--fastq', nargs='+', required=True, help='FASTQ files (R1 and R2)')
    ap.add_argument('--out', required=True, help='output CSV of per-index counts')
    ap.add_argument('--header-prefix', default='@FS1000',
                    help="read-header prefix of the sequencer run (iSeq 100 run: '@FS1000'); "
                         "only reads whose header has this prefix and ' 1:N:' or ' 2:N:' are used. "
                         "Pass '' to disable this filter for FASTQ files with rewritten headers.")
    a = ap.parse_args()

    seqs = {}; p2i = {}
    for idx, line in enumerate(open(a.reference)):
        q = line.strip()
        if q and len(q) == 150: seqs[idx] = q; p2i[q[20:130]] = idx
    fp = a.primer; fprc = rc(fp)
    d = defaultdict(int); pf = defaultdict(int); m150 = m149 = 0
    for fn in a.fastq:
        with open(fn) as f:
            prev = ''
            for line in f:
                q = line.strip(); hdr = prev; prev = q
                if a.header_prefix:
                    if not (hdr.startswith(a.header_prefix) and (' 1:N:' in hdr or ' 2:N:' in hdr)): continue
                elif not hdr.startswith('@'): continue
                if set(q) - set('ACGTN'): continue
                if len(q) < 140 or 'N' in q: continue
                if mm(q[:20], fp) <= 3: o = q
                elif mm(q[:20], fprc) <= 3: o = rc(q)
                else: continue
                if len(o) == 150:
                    k = p2i.get(o[20:130])
                    if k is None: continue
                    m150 += 1; d[k] += 1; pf[k] += (o == seqs[k])
                elif len(o) == 149:
                    k = p2i.get(o[20:130])
                    if k is None: continue
                    m149 += 1; d[k] += 1; pf[k] += (o == seqs[k][:149])
    with open(a.out, 'w') as fo:
        fo.write('Index,Depth_reads,Perfect_reads\n')
        for k in sorted(seqs): fo.write(f'{k},{d[k]},{pf[k]}\n')

    s = a.name
    N = len(seqs); cov = [k for k in seqs if d[k] > 0]
    tot = sum(d.values()); per = sum(pf.values())
    print(f'== {s}: indices {N}, covered {len(cov)} ({100*len(cov)/N:.2f}%), zero {N-len(cov)}')
    print(f'   matched_150 {m150}, matched_149 {m149}, total reads {tot}, mean depth incl zero {tot/N:.2f}')
    print(f'   read-level perfect {per}/{tot} = {100*per/tot:.2f}%')
    dep = [d[k] for k in cov]; fr = [pf[k] / d[k] for k in cov]
    rho = pearson(ranks(dep), ranks(fr)); n = len(dep); t = rho * math.sqrt((n - 2) / (1 - rho * rho))
    try:
        from scipy import stats; r2 = stats.spearmanr(dep, fr); p = r2.pvalue; extra = f' scipy rho {r2.statistic:.6f}'
    except Exception: p = math.erfc(abs(t) / math.sqrt(2)); extra = ' (normal approx p)'
    print(f'   Spearman rho {rho:.6f}, n {n}, two-sided P {p:.3g}{extra}')
    print(f'   mean of per-index fraction {100*sum(fr)/n:.2f}%')
    for lo, hi in [(1, 10), (11, 50), (51, 200), (201, 10**9)]:
        ks = [k for k in cov if lo <= d[k] <= hi]; x = sum(pf[k] for k in ks); y = sum(d[k] for k in ks)
        print(f'   bin {lo}-{hi if hi < 10**9 else "inf"}: {len(ks)} idx, pooled perfect {100*x/y if y else float("nan"):.2f}%')

if __name__ == '__main__':
    main()
