#!/usr/bin/env python3
"""
normalize_pnames.py: Normalize GFA P-line path names to simple PanSN format
(sample#haplotype#contig) for vg gbwt compatibility.

Handles odgi-derived path names like:
  B73#0#chr8:1014231-1016615             -> B73#0#chr8
  B97#0#chr8#145994[265318-268505]       -> B97#0#chr8
  CML103#0#chr8#684[281579-284767]       -> CML103#0#chr8
  CML322#0#chr8:260326-263513            -> CML322#0#chr8

Prints the name mapping to stderr, and the normalized GFA to stdout.
"""

import sys
import re

def normalize_path_name(name):
    """Extract sample#haplotype#contig, stripping coordinates and extra fields."""
    parts = name.split('#')
    if len(parts) < 3:
        return name  # can't parse, leave as-is
    sample = parts[0]
    haplotype = parts[1]
    # contig is parts[2]; strip trailing :coords
    contig = re.sub(r':[\d\-]+$', '', parts[2])
    # if there are 4+ fields, parts[3] onward are offset/coords — discard them
    # (e.g. sample#haplotype#contig#offset[coords])
    return f"{sample}#{haplotype}#{contig}"

name_map = {}  # original -> normalized

for line in sys.stdin:
    if line.startswith('P\t'):
        fields = line.rstrip('\n').split('\t')
        orig_name = fields[1]
        norm_name = normalize_path_name(orig_name)
        name_map[orig_name] = norm_name
        fields[1] = norm_name
        print('\t'.join(fields))
    else:
        print(line, end='')

# Print mapping to stderr for logging
for orig, norm in name_map.items():
    print(f"  {orig} -> {norm}", file=sys.stderr)
