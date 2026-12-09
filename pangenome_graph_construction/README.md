# NAM pangenome graph construction

Commands used to build the NAM pangenome graph used by the MaizeGDB Pangenome Viewer: 26 NAM founder assemblies, with B73 (Zm-B73-REFERENCE-NAM-5.0) as the reference. Graphs are built one chromosome at a time with Minigraph-Cactus.

## Software

| Tool | Version |
| --- | --- |
| Cactus (Minigraph-Cactus) | 3.1.4, run with Toil 9.1.2 (container `quay.io/comparative-genomics-toolkit/cactus:v3.1.4`) |
| samtools | [version] |
| Apptainer | [version] |

## Inputs

The assemblies listed in `genomes.tsv`, downloaded from MaizeGDB ([download URL]). File names must be `<assembly>.fa`, for example `Zm-B97-REFERENCE-NAM-1.0.fa`. Accessions and checksums are in the manifest ([link]).

## Steps

```bash
# 1. One FASTA per chromosome (chr1-chr10) for every assembly; scaffolds are left out
bash 01_split_chromosomes.sh /path/to/fastas /path/to/chr_dir

# 2. One Cactus sequence file per chromosome (chr_dir/chrN/chrN.txt)
bash 02_make_seqfiles.sh /path/to/chr_dir

# 3. Build the graph for each chromosome (SLURM array, 10 tasks)
CHR_DIR=/path/to/chr_dir OUT_DIR=/path/to/graphs CACTUS_SIF=/path/to/cactus_v3.1.4.sif \
    sbatch 03_cactus_pangenome.sbatch
```

Each chromosome took about 49 hours on [node type, CPUs, memory].

## Settings and outputs

- Reference: B73 (`--reference B73`).
- Clipping: Cactus default. Stretches of 10 kb or more that do not align to the rest of the pangenome are removed from non-reference haplotypes; B73 is not clipped. No allele-frequency filter is applied.
- Outputs per chromosome in `OUT_DIR/NAM_chrN/`: the clipped graph (`.gfa.gz`, `.gbz`, `.xg`), the odgi graph, a VCF, and the unclipped alignment (`NAM_chrN.full.hal`). The Pangenome Viewer uses the clipped `.xg` and the odgi graph; the `.full.hal` was used to check whether sequence missing from the graph had been removed by clipping.
- `versions.txt` in each output folder records the Cactus and Toil versions used.
