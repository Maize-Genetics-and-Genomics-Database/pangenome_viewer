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
- **Variant calling** — SNPs, insertions, and deletions called via `vg deconstruct` relative to B73
- **Downloadable outputs** — pangenome image (PNG), interactive visualization (self-contained HTML), GFA graph, and statistics files
- **Complex region detection** — regions where the pangenome graph contains only the B73 path are automatically detected and reported

---

## Usage

Navigate to **https://pangenome-viewer.maizegdb.org/** in any modern web browser. No login required.

### Query by gene model ID
Enter a B73 v5 gene model identifier (e.g. `Zm00001eb332160`) in the **Gene Model** tab and click **Run**.

### Query by genomic coordinates
Enter a chromosome and coordinate range (e.g. `chr8 363449 365187`) in the **Coordinates** tab. Coordinate spans are limited to 10kb.

### Navigating the results

| Panel | Description |
|-------|-------------|
| **Pangenome graph image** | Static odgi visualization of the subgraph |
| **Interactive view** | Plotly figure with haplotype alignment bars; zoom by dragging, double-click to reset |
| **Coordinate scale** | Trapezoid panel showing pangenome ↔ B73 coordinate correspondence |
| **JBrowse** | Embedded genome browser, zoom-linked to the Plotly view |
| **Statistics** | Node degree, path depth, and variant heatmap panels |

**Clicking an alignment bar** in the interactive view opens that genome's region in its native MaizeGDB JBrowse instance in a new tab.

---

## Data

The MaizeGDB Pangenome Viewer is built on the **NAM pangenome** comprising the 26 NAM founder genomes plus B73 RefGen_v5 (https://doi.org/10.1126/science.abg5289). Pangenome graphs are pre-built as chromosomal variation graph indexes (`.xg` and `.og` files) using [odgi](https://github.com/pangenome/odgi) and [vg](https://github.com/vgteam/vg).

---

## Deployment

The tool is distributed as a Docker image and can be deployed on your own infrastructure to work with other pangenome datasets.

### Requirements

- Docker
- A Linux server (recommended: 16–32GB RAM, 4+ CPU cores)
- Pre-built pangenome graph indexes (`.xg` and `.og` files per chromosome)
- Reference BED files for gene model annotations

### Quick start

**1. Pull or build the image**

```bash
# Build from source
git clone https://github.com/YOUR_GITHUB/pangenome-viewer.git
cd pangenome-viewer
docker build --platform linux/amd64 -t pangenome-browser .
```

**2. Prepare your data directory**

Your data directory (`/path/to/data`) should contain:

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

### Environment variables

| Variable | Default | Description |
|----------|---------|-------------|
| `WORK_DIR` | `/data/work` | Path to data files (XG/OG indexes, BED files) |
| `OUTPUT_DIR` | `/data/output` | Path for job output files |
| `SCRIPT_DIR` | `/app/scripts` | Path to pipeline scripts (baked into image) |

### Adapting to other pangenomes

The tool expects pangenome graph indexes in the naming convention `NAM_chrN.xg` and `NAM_chrN.full.og`. To adapt to a different pangenome:

1. Build chromosomal variation graphs using [vg](https://github.com/vgteam/vg) and [odgi](https://github.com/pangenome/odgi)
2. Prepare matching BED files for gene model, CDS, and UTR annotations
3. Update path naming conventions in `scripts/odgi_visualization_plotly.sh` as needed
4. Rebuild the contig offset table with `scripts/build_contig_offsets.sh`
5. Links to a JBrowse instance of the reference genome, and JBrowse instances of query genomes if available. 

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
    ├── normalize_pnames.py           # GFA path name normalization
    ├── invert_sort_paths_by_haplotype.py
    └── addcolors.sh
```

**Per-query pipeline:**

1. `vg find` extracts a subgraph from the chromosomal XG (with `odgi extract` fallback)
2. CDS/UTR annotation paths are injected via `odgi inject`
3. Graph is sorted with `odgi sort -p Ygs` and visualized with `odgi viz`
4. `gfa_to_untangle_tsv.sh` maps haplotype paths to pangenome coordinates
5. `odgi_untangle_viz.R` renders the interactive Plotly HTML
6. `stats.sh` + `stats_viz.R` generate subgraph statistics and variant calls

---

## Citation

If you use the MaizeGDB Pangenome Viewer in your research, please cite:

> [Citation placeholder — add paper reference when available]

The following tools underpin this resource:

- **odgi** — Guarracino A et al. (2022) *Bioinformatics* https://doi.org/10.1093/bioinformatics/btac308
- **vg** — Garrison E et al. (2018) *Nature Biotechnology* https://doi.org/10.1038/nbt.4227
- **JBrowse** — Skinner M et al. (2009) *Genome Biology* https://doi.org/10.1101/gr.094607.109
- **R/ggplot2** — Wickham H (2016) *ggplot2: Elegant Graphics for Data Analysis*
- **Plotly for R** — Sievert C (2020) *Interactive Web-Based Data Visualization with R, plotly, and shiny*

---

## Contributing

Issues and pull requests are welcome at [https://github.com/Maize-Genetics-and-Genomics-Database/pangenome_viewer](https://github.com/Maize-Genetics-and-Genomics-Database/pangenome_viewer).

---

## License

[License placeholder]

---

## Acknowledgements

The MaizeGDB Pangenome Viewer was developed at [MaizeGDB](https://www.maizegdb.org) — the Maize Genetics and Genomics Database. Development was assisted by [Claude](https://www.anthropic.com) (Anthropic). This work was supported by USDA.
