
# sort_paths_by_haplotype.py
# Sorts path names by sample name (the part before the first #)
# Optionally, provide a preferred ordering list
import sys
import os

if len(sys.argv) < 2:
    print("Usage: python sort_paths_by_haplotype.py <paths_file>")
    sys.exit(1)

PATHS_FILE = sys.argv[1]

# Derive output filename from input: e.g. gene001_paths.txt → gene001_ordered.txt
base, ext = os.path.splitext(PATHS_FILE)
OUT_FILE  = f"{base}_ordered{ext}"

# Optional: define a priority order for sample names
# Paths whose sample name appears here will be sorted first, in this order
# Anything not listed will follow alphabetically
PRIORITY = [
    "Tzi8",
    "NC358",
    "NC350",
    "Ki11",
    "Ki3",
    "CML69",
    "CML52",
    "CML333",
    "CML322",
    "CML277",
    "CML247",
    "CML228",
    "CML103",
    "Tx303",
    "Mo18W",
    "M37W",
    "P39",
    "Il14H",
    "HP301",
    "Oh7B",
    "Oh43",
    "Ms71",
    "M162W",
    "Ky21",
    "B97",
    "B73",
    # add more as needed...
]

with open(PATHS_FILE) as f:
    paths = [l.strip() for l in f if l.strip()]

def sort_key(path):
    sample = path.split("#")[0]
    try:
        return (0, PRIORITY.index(sample), path)
    except ValueError:
        return (1, sample, path)

paths.sort(key=sort_key)

with open(OUT_FILE, "w") as f:
    f.write("\n".join(paths))

print(f"Written {len(paths)} paths to {OUT_FILE}")
