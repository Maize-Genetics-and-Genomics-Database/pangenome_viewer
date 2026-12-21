#!/usr/bin/env python3
"""
cds_coverage.py -- per-genome CDS coverage of B73 genes, from untangle tables.

For every genome, reports the percentage of a B73 gene's CDS bases that are covered by
that genome's path segments. Segments are runs of nodes the genome shares with the B73
path, so this is identical shared sequence: a diverged allele scores LOW. Treat the value
as a lower bound on gene content, not as a presence/absence call.

USAGE
  python3 cds_coverage.py --bed Zm-B73-...merged_CDS_suffix.bed \
      --untangle Zm00001eb334980_sorted_untangled.tsv [more.tsv ...] \
      [--offsets NAM_contig_offsets.tsv | --genomes genomes.txt] \
      [--all-genes | --gene Zm00001eb334980] --out cds_coverage.tsv

  --untangle   *_sorted_untangled.tsv files (columns: query, qstart, qend, ref_path,
               ref_start, ref_end, ...). Without --all-genes the gene ID is taken from the
               file name (text before "_sorted"), or from --gene when one file is given.
  --all-genes  report every B73 gene whose CDS overlaps the B73 window of the table
               (used by the viewer, where a request may be coordinates).
  --offsets / --genomes
               Source of the full genome list, so genomes with no segment in the window
               are reported as 0% instead of being left out.

OUTPUT (TSV)
  gene  genome  cds_bp  covered_bp  pct_cds_covered  pct_window_covered
  b73_start  b73_end  gene_in_window
  pct_cds_covered     % of the gene's full CDS covered by this genome
  pct_window_covered  % of the B73 window shared with this genome. 0% CDS with a high
                      window value = flanks present, gene not shared; 0% on both = the
                      genome has no path in this window
  gene_in_window      "full" or "partial": a partial gene is cut by the window edge, so its
                      CDS percentage is understated
BED names must look like CDS_<GENE>_<start>_<end>; coordinates are B73 v5 (0-based BED).
"""
import argparse, os, re, sys
from collections import defaultdict


def merge(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def overlap_bp(a, b):
    """total bp shared by two lists of merged, sorted intervals"""
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi > lo: tot += hi - lo
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return tot


def read_cds(bed):
    """gene -> (chromosome name as in the BED, merged CDS intervals)"""
    raw = defaultdict(list); chrom = {}
    pat = re.compile(r"^CDS_(Zm\d{5}[a-z]{2}\d{6})_")
    for line in open(bed):
        f = line.rstrip("\n").split("\t")
        if len(f) < 4: continue
        m = pat.match(f[3])
        if m:
            raw[m.group(1)].append((int(f[1]), int(f[2]))); chrom[m.group(1)] = f[0]
    return {g: (chrom[g], merge(v)) for g, v in raw.items()}


def genome_list(offsets, genomes):
    names = []
    if genomes:
        names = [l.strip() for l in open(genomes) if l.strip()]
    elif offsets:
        for l in open(offsets):
            f = l.rstrip("\n").split("\t")
            if f and f[0] != "genome" and f[0] not in names: names.append(f[0])
    return names


def read_untangle(path):
    """-> (segments per genome, B73 window (chrom, start, end) or None)"""
    segs = defaultdict(list); b73 = []; ref_name = None
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) < 6: continue
        q = f[0]
        if q.startswith(("CDS", "UTR")): continue            # annotation paths, not haplotypes
        genome = q.split("#")[0]
        try: s, e = int(f[4]), int(f[5])
        except ValueError: continue
        segs[genome].append((s, e)); ref_name = ref_name or f[3]
        if genome == "B73": b73.append((s, e))
    if not b73 or not ref_name: return segs, None
    chrom = ref_name.split(":")[0]                            # e.g. B73#0#chr8
    return segs, (chrom, min(s for s, _ in b73), max(e for _, e in b73), merge(b73))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True)
    ap.add_argument("--untangle", nargs="+", required=True)
    ap.add_argument("--offsets"); ap.add_argument("--genomes")
    ap.add_argument("--gene"); ap.add_argument("--all-genes", action="store_true")
    ap.add_argument("--out", default="-")
    a = ap.parse_args()

    cds = read_cds(a.bed)
    allg = genome_list(a.offsets, a.genomes)
    out = sys.stdout if a.out == "-" else open(a.out, "w")
    out.write("gene\tgenome\tcds_bp\tcovered_bp\tpct_cds_covered\tpct_window_covered\t"
              "b73_start\tb73_end\tgene_in_window\n")

    for p in a.untangle:
        segs, win = read_untangle(p)
        if win is None:
            sys.stderr.write(f"warning: no B73 rows in {p}; skipped\n"); continue
        chrom, ws, we, wmerged = win
        wtot = sum(e - s for s, e in wmerged)
        if a.all_genes:
            genes = sorted((g for g, (c, iv) in cds.items()
                            if c == chrom and iv[0][0] < we and iv[-1][1] > ws),
                           key=lambda g: cds[g][1][0][0])
        else:
            genes = [a.gene if (a.gene and len(a.untangle) == 1) else os.path.basename(p).split("_sorted")[0]]
        if not genes:
            sys.stderr.write(f"note: no CDS in the B73 window of {p}\n")
        names = allg + [g for g in segs if g not in allg]
        for gene in genes:
            if gene not in cds:
                sys.stderr.write(f"warning: no CDS in BED for {gene}; skipped\n"); continue
            iv = cds[gene][1]
            total = sum(e - s for s, e in iv)
            inwin = "full" if iv[0][0] >= ws and iv[-1][1] <= we else "partial"
            for g in names:
                m = merge(segs.get(g, []))
                cov = overlap_bp(m, iv)
                wc = overlap_bp(m, wmerged)
                out.write(f"{gene}\t{g}\t{total}\t{cov}\t{100.0 * cov / total:.1f}\t"
                          f"{100.0 * wc / wtot if wtot else 0:.1f}\t{iv[0][0]}\t{iv[-1][1]}\t{inwin}\n")
    if out is not sys.stdout: out.close()


if __name__ == "__main__":
    main()
