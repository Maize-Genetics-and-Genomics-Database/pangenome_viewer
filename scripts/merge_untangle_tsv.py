#!/usr/bin/env python3
"""
merge_untangle_tsv.py
---------------------
Merges consecutive rows in an odgi untangle TSV where both query and ref
coordinates are sequential (gap <= MAX_GAP bp in both).

Usage:
    python3 merge_untangle_tsv.py <input.tsv> <output.tsv> [max_gap]

Arguments:
    input.tsv   — odgi untangle TSV (tab-delimited, no header)
    output.tsv  — merged output TSV
    max_gap     — maximum gap in bp to merge across (default: 1)

TSV columns (odgi untangle format):
    0: query_path
    1: query_start
    2: query_end
    3: ref_path
    4: ref_start
    5: ref_end
    6: jaccard
    7: strand
    (8, 9: optional extra columns)
"""

import sys
import os

def merge_tsv(input_file, output_file, max_gap=1):
    orig_count   = 0
    merged_count = 0

    with open(input_file, 'r') as fin, open(output_file, 'w') as fout:
        current = None

        for line in fin:
            line = line.rstrip('\n')
            if not line:
                continue

            fields = line.split('\t')
            orig_count += 1

            # Parse key fields
            try:
                query_path  = fields[0]
                query_start = int(fields[1])
                query_end   = int(fields[2])
                ref_path    = fields[3]
                ref_start   = int(fields[4])
                ref_end     = int(fields[5])
                jaccard     = float(fields[6])
                strand      = fields[7] if len(fields) > 7 else '+'
                extra       = fields[8:] if len(fields) > 8 else []
            except (ValueError, IndexError):
                # Can't parse — write as-is
                if current is not None:
                    fout.write(_format_row(current) + '\n')
                    merged_count += 1
                    current = None
                fout.write(line + '\n')
                merged_count += 1
                continue

            if current is None:
                # First row
                current = {
                    'query_path':  query_path,
                    'query_start': query_start,
                    'query_end':   query_end,
                    'ref_path':    ref_path,
                    'ref_start':   ref_start,
                    'ref_end':     ref_end,
                    'jaccard_sum': jaccard,
                    'jaccard_n':   1,
                    'strand':      strand,
                    'extra':       extra,
                }
                continue

            # Check if this row can be merged with current
            same_query = query_path == current['query_path']
            same_ref   = ref_path   == current['ref_path']
            same_strand = strand    == current['strand']

            # Both query and ref must be sequential (gap <= max_gap)
            query_gap = query_start - current['query_end']
            ref_gap   = ref_start   - current['ref_end']

            can_merge = (
                same_query  and
                same_ref    and
                same_strand and
                0 <= query_gap <= max_gap and
                0 <= ref_gap   <= max_gap
            )

            if can_merge:
                # Extend the current segment
                current['query_end']   = query_end
                current['ref_end']     = ref_end
                current['jaccard_sum'] += jaccard
                current['jaccard_n']   += 1
            else:
                # Write current and start a new one
                fout.write(_format_row(current) + '\n')
                merged_count += 1
                current = {
                    'query_path':  query_path,
                    'query_start': query_start,
                    'query_end':   query_end,
                    'ref_path':    ref_path,
                    'ref_start':   ref_start,
                    'ref_end':     ref_end,
                    'jaccard_sum': jaccard,
                    'jaccard_n':   1,
                    'strand':      strand,
                    'extra':       extra,
                }

        # Write the last segment
        if current is not None:
            fout.write(_format_row(current) + '\n')
            merged_count += 1

    reduction = 100 * (1 - merged_count / orig_count) if orig_count > 0 else 0
    print(f"Merged {orig_count} rows → {merged_count} rows "
          f"({reduction:.0f}% reduction)", file=sys.stderr)


def _format_row(seg):
    jaccard_avg = seg['jaccard_sum'] / seg['jaccard_n']
    fields = [
        seg['query_path'],
        str(seg['query_start']),
        str(seg['query_end']),
        seg['ref_path'],
        str(seg['ref_start']),
        str(seg['ref_end']),
        f"{jaccard_avg:.6f}",
        seg['strand'],
    ] + seg['extra']
    return '\t'.join(fields)


if __name__ == '__main__':
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)

    input_file  = sys.argv[1]
    output_file = sys.argv[2]
    max_gap     = int(sys.argv[3]) if len(sys.argv) > 3 else 1

    if not os.path.exists(input_file):
        print(f"Error: input file not found: {input_file}", file=sys.stderr)
        sys.exit(1)

    merge_tsv(input_file, output_file, max_gap)
