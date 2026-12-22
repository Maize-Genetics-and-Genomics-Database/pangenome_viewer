# MaizeGDB Pangenome Viewer

An interactive web-based browser for exploring structural and sequence variation across the maize NAM founder genomes. Query by gene model ID or genomic coordinates to generate pangenome visualizations, genome browser views, and subgraph statistics.

**Live tool:** https://pangenome-viewer.maizegdb.org/

![MaizeGDB Pangenome Viewer screenshot](images/schema.png)

---

## Features

- **Interactive pangenome visualization** — explore haplotype alignments across all 25 NAM founder genomes relative to B73 RefGen_v5, rendered as an interactive Plotly figure with zoom, pan, and hover details
- **Coordinate liftover panel** — a dynamic scale showing the correspondence between pangenome-local coordinates and the B73 reference
- **JBrowse integration** — zoom-linked genome browser view; click any haplotype alignment bar to navigate directly to that region in the genome's native MaizeGDB JBrowse instance
- **CDS/UTR annotation** — gene model features are overlaid on the pangenome view
- **Subgraph statistics** — four-panel summary including node degree, path depth, and a variant heatmap relative to B73
- **Variant calling** — SNPs, insertions, and deletions called via `vg deconstruct -a` relative to B73, including variants nested inside larger structural variants; positions are reported in B73 v5 chromosome coordinates
- **Downloadable outputs** — pangenome image (PNG), interactive visualization (self-contained HTML), GFA graph, and statistics files
- **Missing paths shown, not hidden** — a genome with no path in the extracted subgraph is shown in orange in the interactive view, the untangle plot and the VCF panel, so it cannot be mistaken for a deletion
- **Adaptive padding** — if a window contains only part of the genomes, the query is retried with 5 kb of flanking sequence on each side, and the padding used is reported
- **B73-only regions reported** — when no other NAM genome has a path through the window, the tool says so ("Only B73 has a path at this locus") and links to JBrowse 2 and the gene's pan-gene page

---

## Usage

Navigate to **https://pangenome-viewer.maizegdb.org/** in any modern web browser. No login required.

### Query by gene model ID
Enter a B73 v5 gene model identifier (e.g. `Zm00001eb332160`) in the **Gene Model** tab and click **Run**. Gene models of any length can be queried. The gene's B73 coordinates are filled into the **Coordinates** tab, so you can widen the window and rerun without retyping them.

### Query by genomic coordinates
Enter a chromosome and coordinate range (e.g. `chr8 363449 365187`) in the **Coordinates** tab. Coordinate spans are limited to 50 kb. Coordinates are B73 v5 (Zm-B73-REFERENCE-NAM-5.0), 1-based and inclusive, as in the v5 GFF3.

### Navigating the results

| Panel | Description |
|-------|-------------|
| **Pangenome graph image** | Static odgi visualization of the subgraph |
| **Interactive view** | Plotly figure with haplotype alignment bars; zoom by dragging, double-click to reset |
| **Coordinate scale** | Trapezoid panel showing pangenome ↔ B73 coordinate correspondence |
| **JBrowse** | Embedded genome browser, zoom-linked to the Plotly view |
| **Statistics** | Node degree, path depth, and variant heatmap panels |

**Clicking an alignment bar** in the interactive view opens that genome's region in its native MaizeGDB JBrowse instance in a new tab.

### Reading the results

| What you see | What it means |
|-------|-------------|
| Orange "No path data" bar (interactive view), orange band (untangle plot), orange column (VCF panel) | The genome has no path in the extracted subgraph. Its sequence may be absent, or present but not aligned to B73 when the graph was built. This is not a deletion. |
| Lighter orange tile in the VCF panel ("No call (.) at this site") | The genome is in the subgraph, but its path skips this variant site |
| Gap within a covered genome track | A deletion relative to the other genomes |
| "Only B73 has a path at this locus" | No other NAM genome has a path through the window; try a wider window, or check the locus in JBrowse 2 |
| Padding note | The window was widened by 5 kb on each side to include more genomes |

A typical query completes in 13–18 s (median; under 1 minute for every gene in our 160-locus benchmark) and uses up to about 6 GB of memory. Very long gene models take longer: the longest B73 v5 model, Zm00001eb334630 (751 kb), takes up to about 10 minutes, and the page waits up to 15 minutes for a result.

---

## Data

The MaizeGDB Pangenome Viewer is built on the **NAM pangenome**: the 26 NAM founder genomes, including the B73 reference (Zm-B73-REFERENCE-NAM-5.0) (Hufford et al. 2021, https://doi.org/10.1126/science.abg5289). Assemblies and annotations are available from [MaizeGDB](https://download.maizegdb.org/); names, accessions, annotation versions and checksums are listed in the [manifest](manifest/).

### Graph construction

The graph was built one chromosome at a time with [Minigraph-Cactus](https://github.com/ComparativeGenomicsToolkit/cactus) (Cactus v3.1.4, run with Toil 9.1.2), with B73 as the reference. Default clipping was used: stretches of 10 kb or more that do not align to the rest of the pangenome are removed from non-reference genomes, and B73 is not clipped. No allele-frequency filter was applied, so variation found in a single genome is kept. The viewer uses the clipped graph (`.xg` for `vg find`, `.og` for odgi); the unclipped alignment (`.full.hal`) is kept for checking whether sequence missing from the graph was removed by clipping.

The commands are in [`pangenome_graph_construction/`](pangenome_graph_construction/):

```bash
bash 01_split_chromosomes.sh /path/to/fastas /path/to/chr_dir      # chr1-chr10 per assembly
bash 02_make_seqfiles.sh /path/to/chr_dir                           # Cactus input list per chromosome
CHR_DIR=/path/to/chr_dir OUT_DIR=/path/to/graphs CACTUS_SIF=/path/to/cactus_v3.1.4.sif \
    sbatch 03_cactus_pangenome.sbatch                               # one SLURM task per chromosome (~49 h each)
```

Whole-genome alignments and synteny tracks for the MaizeGDB JBrowse 2 browsers are documented separately in the [MaizeGDB JBrowse 2 repository](https://github.com/Maize-Genetics-and-Genomics-Database/mgdb_jbrowse2).

---

## Deployment

The tool is distributed as a Docker image and can be deployed on your own infrastructure to work with other pangenome datasets.

### Requirements

- Docker
- A Linux server (recommended: 16–32 GB RAM, 4+ CPU cores; each query uses up to about 6 GB)
- Pre-built pangenome graph indexes (`.xg` and `.og` files per chromosome)
- Reference BED files for gene model annotations

### Quick start

**1. Get the code and build the image**

Download the latest release from the [Releases page](https://github.com/Maize-Genetics-and-Genomics-Database/pangenome_viewer/releases)
(or `git clone` the repository), then build, tagging the image with the release version:

```bash
cd pangenome_viewer
docker build --platform linux/amd64 -t pangenome-browser:<version> .   # e.g. pangenome-browser:v1.0.0
```

The version used in the paper is v1.0.0 ([Zenodo DOI]). Each release's notes list its changes and the image digest.

**2. Prepare your data directory**

Your data directory (`/path/to/data`) should contain the following. For the NAM pangenome, the `.xg` files and BED files are available as described in [NAM graph files](#nam-graph-files), and the `.og` files are built from the `.xg` files.

```
data/
├── NAM_xg/
│   ├── NAM_chr1.xg
│   ├── NAM_chr2.xg
│   └── ...
├── NAM_og/
│   ├── NAM_chr1.full.og
│   ├── NAM_chr2.full.og
│   └── ...
├── NAM_contig_offsets.tsv        # built by scripts/build_contig_offsets.sh
├── Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_odgi.bed
├── Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed
└── Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_UTR_suffix.bed
```

**3. Build the contig offset table** (one time only)

```bash
docker run --rm \
  -v /path/to/data:/data/work \
  pangenome-browser \
  bash /app/scripts/build_contig_offsets.sh /data/work/NAM_xg/ /data/work/NAM_contig_offsets.tsv
```

**4. Run the tool**

```bash
docker run -d \
  -p 5000:5000 \
  -v /path/to/data:/data/work \
  -v /path/to/output:/data/output \
  --name pangenome-browser \
  pangenome-browser
```

The tool will be available at `http://localhost:5000`.

### Test dataset

The [`test_data/`](test_data/) folder holds a small version of the NAM pangenome (B73 chr8:0–500,000 with all 26 genomes) for checking a deployment without downloading the full graph. Point the data mount at it (`-v $PWD/test_data:/data/work`) and run the three test genes, `Zm00001eb332150`, `Zm00001eb332160` and `Zm00001eb332170`; expected outputs are in `test_data/expected/`. See [`test_data/README.md`](test_data/README.md). The test data were cut from the full graph with `scripts/make_test_data.sh`.

### NAM graph files

The NAM pangenome `.xg` indexes (one per chromosome, all 26 genomes, B73 as reference) are available from [MaizeGDB's Box](https://iastate.app.box.com/v/maizegdb-public/folder/446052661278). Place them in `data/NAM_xg/`. The three B73 v5 BED files (gene, CDS and UTR) are in this repository under [`data/work/`](data/work/); copy them into your data directory.

The `.og` files, used for the odgi fallback and the subgraph statistics, are not hosted because of their size. Build them from the `.xg` files with the tools in the image, so vg and odgi do not need to be installed:

```bash
docker run --rm -v /path/to/data:/data/work pangenome-browser bash -c '
mkdir -p /data/work/NAM_og
for n in $(seq 1 10); do
    "${VG_FIND:-vg}" convert -f /data/work/NAM_xg/NAM_chr$n.xg > /data/work/NAM_chr$n.gfa
    odgi build -g /data/work/NAM_chr$n.gfa -o /data/work/NAM_og/NAM_chr$n.full.og -O
    rm /data/work/NAM_chr$n.gfa
done'
```

This only needs to be done once; larger chromosomes take longer. Then build the contig offset table (step 3 above).

### Environment variables

| Variable | Default | Description |
|----------|---------|-------------|
| `WORK_DIR` | `/data/work` | Path to data files (XG/OG indexes, BED files) |
| `OUTPUT_DIR` | `/data/output` | Path for job output files |
| `SCRIPT_DIR` | `/app/scripts` | Path to pipeline scripts (baked into image) |

### Adapting to other pangenomes

The tool expects pangenome graph indexes in the naming convention `NAM_chrN.xg` and `NAM_chrN.full.og`. To adapt to a different pangenome:

1. Build chromosomal graphs (for example with Minigraph-Cactus, as in [`pangenome_graph_construction/`](pangenome_graph_construction/)) and index them with [vg](https://github.com/vgteam/vg) (`.xg`) and [odgi](https://github.com/pangenome/odgi) (`.og`)
2. Prepare matching BED files for gene model, CDS, and UTR annotations
3. Update path naming conventions in `scripts/odgi_visualization_plotly.sh` as needed
4. Rebuild the contig offset table with `scripts/build_contig_offsets.sh`
5. Links to a JBrowse instance of the reference genome, and JBrowse instances of query genomes if available. 

### Software versions

The Docker image pins its dependencies so that rebuilds are reproducible:

| Component | Version |
|-------|-------------|
| vg | 1.62.0 |
| odgi | 0.9.4 |
| R | 4.1.2 (Ubuntu 22.04 system R) |
| R packages | Posit Package Manager CRAN snapshot of 2026-11-18 |
| Python | 3.14.10 |

To list the exact R package versions in your image:

```bash
docker run --rm pangenome-browser Rscript -e 'ip <- installed.packages()[, c("Package","Version")]; write.table(ip[ip[,1] %in% c("ggplot2","dplyr","plotly","htmlwidgets","scales","forcats","stringr","jsonlite","tidyr","cowplot"),], quote=FALSE, row.names=FALSE)'
```

---

## Architecture

```
Flask (Python)
├── app.py                          # Web server, job orchestration
├── templates/index.html            # Single-page application frontend
└── scripts/
    ├── odgi_visualization_plotly.sh  # Main pipeline script
    ├── odgi_untangle_viz.R           # Interactive Plotly HTML generation
    ├── stats.sh                      # Statistics and VCF pipeline
    ├── stats_viz.R                   # Statistics visualization
    ├── gfa_to_untangle_tsv.sh        # GFA path → untangle TSV
    ├── build_contig_offsets.sh       # Contig offset table builder
    ├── make_test_data.sh             # Cuts the test dataset from the full graph
    ├── normalize_pnames.py           # GFA path name normalization
    ├── invert_sort_paths_by_haplotype.py
    └── addcolors.sh
```

**Per-query pipeline:**

1. `vg find` extracts a subgraph from the chromosomal XG. A result with fewer than two paths is treated as incomplete: the window is retried with 5 kb of padding, and if that adds no genome, `odgi extract` is run on the chromosome `.og`. If only the B73 path remains, the tool reports "Only B73 has a path at this locus."
2. CDS/UTR annotation paths are injected via `odgi inject`
3. Graph is sorted with `odgi sort -p Ygs` and visualized with `odgi viz`
4. `gfa_to_untangle_tsv.sh` maps haplotype paths to pangenome coordinates
5. `odgi_untangle_viz.R` renders the interactive Plotly HTML
6. `stats.sh` + `stats_viz.R` generate subgraph statistics (odgi, on a graph rebuilt with compacted node IDs; injected CDS/UTR paths are excluded) and variant calls (`vg deconstruct -a`, converted to B73 chromosome coordinates; genomes without a path are written as missing, never as reference)

---

## Citation

If you use the MaizeGDB Pangenome Viewer in your research, please cite:

> John L. Portwood II, Ethalinda K. Cannon,  Olivia C. Haley, Laura E. Tibbs-Cortes, Carson M. Andorf, and Margaret R. Woodhouse. Visualizing and integrating linear and graph pangenomes at the Maize Genetics and Genomics Database. *bioRxiv* (2026). https://www.biorxiv.org/content/10.64898/2026.08.31.748368v1.full (preprint; the published version will replace this)
>
> Software archive: 10.5281/zenodo.25536468

The following tools underpin this resource:

- **odgi** — Guarracino A et al. (2022) *Bioinformatics* https://doi.org/10.1093/bioinformatics/btac308
- **vg** — Garrison E et al. (2018) *Nature Biotechnology* https://doi.org/10.1038/nbt.4227
- **Minigraph-Cactus** — Hickey G et al. (2024) *Nature Biotechnology* https://doi.org/10.1038/s41587-023-01793-w
- **JBrowse 2** — Diesh C et al. (2023) *Genome Biology* https://doi.org/10.1186/s13059-023-02914-z
- **R/ggplot2** — Wickham H (2016) *ggplot2: Elegant Graphics for Data Analysis*
- **Plotly for R** — Sievert C (2020) *Interactive Web-Based Data Visualization with R, plotly, and shiny*

---

## Contributing

Issues and pull requests are welcome at [https://github.com/Maize-Genetics-and-Genomics-Database/pangenome_viewer](https://github.com/Maize-Genetics-and-Genomics-Database/pangenome_viewer).

---

## License

This software was developed by employees of the U.S. Department of Agriculture, Agricultural Research Service (USDA-ARS) as part of their official duties. It is a work of the U.S. Government and is not subject to copyright protection in the United States (17 U.S.C. § 105); it is in the public domain. Outside the United States, the work is dedicated to the public domain worldwide under the [CC0 1.0 Universal public domain dedication](https://creativecommons.org/publicdomain/zero/1.0/). It is provided "as is", without warranty of any kind. If you use it, please cite it (see Citation).

---

## Acknowledgements

The MaizeGDB Pangenome Viewer was developed at [MaizeGDB](https://www.maizegdb.org) — the Maize Genetics and Genomics Database. Development was assisted by [Claude](https://www.anthropic.com) (Anthropic; claude-sonnet-4-6, claude-sonnet-5-5, claude-opus-5-5). This work was supported by USDA.
