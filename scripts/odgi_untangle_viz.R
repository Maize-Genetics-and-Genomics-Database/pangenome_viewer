#!/usr/bin/env Rscript
# =============================================================================
# odgi untangle 1D Visualization — ggplot2 / plotly
#
# Produces two outputs:
#   1) PANGENOME VIEW  — haplotype tracks colored by genome, pangenome x-axis,
#                        with trapezoid insertion track below
#   2) INVERSION VIEW  — same pangenome x-axis, colored by strand (+/-)
#                        with trapezoid insertion track below

#
# Usage:
#   Rscript odgi_untangle_viz.R <untangle.tsv> [gene_id]
#
# Example:
#   Rscript odgi_untangle_viz.R Zm00001eb364620_untangled.tsv Zm00001eb364620
#
# Output files:
#   <prefix>_pangenome_view.html
#   <prefix>_inversion_view.html

#
# Dependencies:
#   install.packages(c("ggplot2","dplyr","plotly","htmlwidgets",
#                      "scales","forcats","stringr"))
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(plotly)
  library(htmlwidgets)
  library(scales)
  library(forcats)
  library(stringr)
  library(jsonlite)
})

# ── 0. Command-line arguments ─────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript odgi_untangle_viz.R <untangle.tsv> [gene_id] [--src_tsv <tsv>] [--pan_xmin <n>] [--pan_xmax <n>] [--ref_start <n>] [--ref_end <n>]")
}
INPUT_FILE    <- args[1]
GENE_ID       <- if (length(args) >= 2 && !startsWith(args[2], "--")) args[2] else ""

# Parse optional named args: --src_tsv, --pan_xmin, --pan_xmax, --ref_start, --ref_end
SRC_TSV            <- NULL
PAN_XMIN_FILTER    <- NULL
PAN_XMAX_FILTER    <- NULL
REF_START_OVERRIDE <- NULL   # exact gene/query start in B73 genomic coords
OFFSET_TABLE_PATH  <- NULL   # path to NAM_contig_offsets.tsv for JBrowse coords
REF_END_OVERRIDE   <- NULL   # exact gene/query end in B73 genomic coords
i <- 1
while (i <= length(args)) {
  if      (args[i] == "--src_tsv"   && i < length(args)) { SRC_TSV            <- args[i+1];            i <- i+2 }
  else if (args[i] == "--pan_xmin"  && i < length(args)) { PAN_XMIN_FILTER    <- as.numeric(args[i+1]); i <- i+2 }
  else if (args[i] == "--pan_xmax"  && i < length(args)) { PAN_XMAX_FILTER    <- as.numeric(args[i+1]); i <- i+2 }
  else if (args[i] == "--ref_start"     && i < length(args)) { REF_START_OVERRIDE <- as.integer(args[i+1]); i <- i+2 }
  else if (args[i] == "--ref_end"       && i < length(args)) { REF_END_OVERRIDE   <- as.integer(args[i+1]); i <- i+2 }
  else if (args[i] == "--offset_table"  && i < length(args)) { OFFSET_TABLE_PATH  <- args[i+1];             i <- i+2 }
  else { i <- i+1 }
}

# If a source TSV is provided and the normal INPUT_FILE doesn't exist,
# use the source TSV instead (zoom-drill from existing data)
if (!file.exists(INPUT_FILE) && !is.null(SRC_TSV) && file.exists(SRC_TSV)) {
  message(sprintf("  Using source TSV for zoom-drill: %s", SRC_TSV))
  INPUT_FILE <- SRC_TSV
}

OUTPUT_PREFIX <- tools::file_path_sans_ext(basename(INPUT_FILE))
OUTDIR        <- dirname(normalizePath(INPUT_FILE, mustWork = FALSE))
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# ── CDS coverage per genome (from cds_coverage.py), shown in row labels, hover and subtitle ─
# Percentage of the B73 gene's CDS shared with each genome's path. Not a presence/absence call.
fmt_pct <- function(p) ifelse(is.na(p), "", ifelse(p >= 99.95, "100%", ifelse(p <= 0, "0%", sprintf("%.1f%%", p))))
load_cds_cov <- function() {
  cands <- unique(c(
    file.path(OUTDIR, paste0(GENE_ID, "_cds_coverage.tsv")),
    sub("_sorted_untangled\\.tsv$", "_cds_coverage.tsv", normalizePath(INPUT_FILE, mustWork = FALSE))
  ))
  f <- cands[file.exists(cands)]
  if (length(f) == 0) return(NULL)
  cc <- tryCatch(read.delim(f[1], stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(cc) || nrow(cc) == 0 || !"pct_cds_covered" %in% names(cc)) return(NULL)
  if (GENE_ID %in% cc$gene) {
    pick <- GENE_ID
  } else {                      # coordinate request: the gene overlapping the requested window most
    one <- cc[!duplicated(cc$gene), c("gene", "b73_start", "b73_end")]
    ws <- if (!is.null(REF_START_OVERRIDE) && !is.na(REF_START_OVERRIDE)) REF_START_OVERRIDE else -Inf
    we <- if (!is.null(REF_END_OVERRIDE)   && !is.na(REF_END_OVERRIDE))   REF_END_OVERRIDE   else  Inf
    ov <- pmax(0, pmin(one$b73_end, we) - pmax(one$b73_start, ws))
    if (all(ov <= 0)) return(NULL)
    pick <- one$gene[which.max(ov)]
  }
  cc <- cc[cc$gene == pick, ]
  list(gene = pick, pct = setNames(cc$pct_cds_covered, cc$genome))
}
cds_cov <- tryCatch(load_cds_cov(), error = function(e) { message("CDS coverage not loaded: ", conditionMessage(e)); NULL })
if (!is.null(cds_cov)) message(sprintf("  CDS coverage loaded for %s (%d genomes)", cds_cov$gene, length(cds_cov$pct)))

message(sprintf("Input : %s", INPUT_FILE))
message(sprintf("Gene  : %s", if (GENE_ID != "") GENE_ID else "(not specified)"))

# ── 1. Parameters — EDIT THESE ────────────────────────────────────────────────
MIN_JACCARD          <- 0.0    # minimum jaccard score to display a segment
TRACK_HEIGHT         <- 0.8   # y-axis height of each haplotype lane
TRACK_GAP            <- 0.2   # gap between lanes
FIG_WIDTH            <- 18    # inches (width of all output figures)
FIG_HEIGHT_PER_TRACK <- 0.5   # inches per haplotype track
TRAP_HEIGHT          <- 5.0   # doubled for dual-axis inside labels
INSERTION_MIN_BP     <- 10    # minimum insertion bp to highlight/label in the graph

# Separate threshold for the TRAPEZOID liftover panel.
# This should be set high enough to only create gaps for *visually significant*
# structural insertions — i.e. ones large enough to be seen as a yellow block
# in the haplotype graph above. Small indels (< ~50 bp) that technically exceed
# INSERTION_MIN_BP would otherwise create misleading gaps in the liftover panel.
# Tip: run the script once and check the stdout "Insertion blocks" table to see
# all insertion sizes, then set this just above the noise floor.
TRAP_INSERTION_MIN_BP <- 50   # bp — only insertions larger than this create
                               # gaps in the trapezoid liftover panel

# Trapezoid panel colors (matching pangenome_insertion_viz_trap_scale.R style)
WEDGE_COLOR    <- "#8baacc"   # blue fill for non-insertion (B73-shared) wedges
WEDGE_BORDER   <- "#6b839c"   # border of wedges
REF_LINE_COLOR <- "#6b839c"   # B73 reference baseline
INS_BLOCK_BG   <- "#fff3cd"   # pale yellow background for insertion blocks

# Strand colors (inversion view)
FORWARD_COLOR  <- "#4393c3"   # blue  = forward (+)
INVERSE_COLOR  <- "#d6604d"   # red   = inverted (-)
UNKNOWN_COLOR  <- "#cccccc"   # grey  = unknown (*)

# ── Genome color palette — edit hex codes as needed ──────────────────────────
GENOME_COLORS <- c(
  "B73"    = "#e4b012",
  "B97"    = "#417af0",
  "Ky21"   = "#417af0",
  "M162W"  = "#417af0",
  "Ms71"   = "#417af0",
  "Oh43"   = "#417af0",
  "Oh7B"   = "#417af0",
  "HP301"  = "#cd67b7",
  "Il14H"  = "#d85f39",
  "P39"    = "#d85f39",
  "M37W"   = "#767474",
  "Mo18W"  = "#767474",
  "Tx303"  = "#767474",
  "CML103" = "#5DAA3C",
  "CML228" = "#5DAA3C",
  "CML247" = "#5DAA3C",
  "CML277" = "#5DAA3C",
  "CML322" = "#5DAA3C",
  "CML333" = "#5DAA3C",
  "CML52" = "#5DAA3C",
  "CML69" = "#5DAA3C",
  "Ki3"    = "#5DAA3C",
  "Ki11"   = "#5DAA3C",
  "NC350"  = "#5DAA3C",
  "NC358"  = "#5DAA3C",
  "Tzi8"   = "#5DAA3C",
  "CDS"    = "#bf9000",
  "UTR"    = "#0b5394"
)

# ── JBrowse URL builder ───────────────────────────────────────────────────────
# Parses query_path to extract genome, chr, and genomic coords, then builds
# a MaizeGDB JBrowse URL. Handles two odgi path name formats:
#   sample#haplotype#contig#offset[start-end]  e.g. Ky21#0#chr8#17786[391439-393177]
#   sample#haplotype#contig:start-end          e.g. CML322#0#chr8:1085393-1087085
# B73 path format: B73#0#chr8:start-end (same as second format)
build_jbrowse_url <- function(query_path, subgraph_abs_start, display_offset) {
  genome <- sub("#.*", "", query_path)
  # Extract chr: third #-field, strip trailing coords
  chr <- sub("^[^#]+#[^#]+#([^#:\\[]+).*", "\\1", query_path)

  # Extract start-end coords from path name
  # Format 1: ...#offset[start-end]
  coords1 <- regmatches(query_path, regexpr("\\[(\\d+)-(\\d+)\\]", query_path))
  # Format 2: ...:start-end
  coords2 <- regmatches(query_path, regexpr(":(\\d+)-(\\d+)$", query_path))

  if (length(coords1) > 0 && nchar(coords1) > 0) {
    nums <- as.integer(unlist(regmatches(coords1, gregexpr("\\d+", coords1))))
    abs_start <- nums[1]; abs_end <- nums[2]
  } else if (length(coords2) > 0 && nchar(coords2) > 0) {
    nums <- as.integer(unlist(regmatches(coords2, gregexpr("\\d+", coords2))))
    abs_start <- nums[1]; abs_end <- nums[2]
  } else {
    # Fallback: no coords in path name, use subgraph coords
    abs_start <- subgraph_abs_start
    abs_end   <- subgraph_abs_start + display_offset
  }

  # Standard tracks + genome-specific alignment track
  tracks <- paste0(
    "gene_models_official%2CB73_gms%2Cknob_cent_tel%2CTEs%2C",
    genome, "_ref-", genome
  )
  sprintf(
    "https://jbrowse.maizegdb.org/?data=%s&loc=%s%%3A%d..%d&tracks=%s&highlight=",
    genome, chr, abs_start, abs_end, tracks
  )
}

# ── 2. Load and parse untangle TSV ────────────────────────────────────────────
message("Loading untangle data...")

raw <- read.table(INPUT_FILE, header = FALSE, sep = "\t",
                  stringsAsFactors = FALSE, quote = "", comment.char = "")

colnames(raw)[1:min(ncol(raw), 10)] <- c(
  "query_path", "query_start", "query_end",
  "ref_path",   "ref_start",   "ref_end",
  "jaccard",    "strand", "col9", "col10"
)[1:min(ncol(raw), 10)]

raw$jaccard     <- as.numeric(raw$jaccard)
raw$query_start <- as.integer(raw$query_start)
raw$query_end   <- as.integer(raw$query_end)
raw$ref_start   <- as.integer(raw$ref_start)
raw$ref_end     <- as.integer(raw$ref_end)

extract_genome <- function(path_name) {
  ifelse(grepl("#", path_name),
         sub("#.*", "", path_name),
         sub("_.*", "", path_name))
}

raw <- raw %>% mutate(genome = extract_genome(query_path))
df  <- raw %>% filter(jaccard >= MIN_JACCARD)

orig_nrow <- nrow(df)
message(sprintf("  %d segments across %d paths",
                orig_nrow, length(unique(df$query_path))))

# ── 2b. Merge adjacent segments ───────────────────────────────────────────────
# For complex regions, the TSV can contain thousands of tiny adjacent segments
# per haplotype that are visually indistinguishable as separate rectangles.
# Merging contiguous same-strand segments dramatically reduces the number of
# Plotly shapes, speeding up both figure building and HTML serialization.
MERGE_GAP <- 1L  # merge segments separated by <= this many bp

# ── 2b. Performance: filter out invisibly small segments ─────────────────────
# Segments smaller than MIN_SEG_BP bp contribute negligible visual information
# but add significantly to Plotly rendering time for complex regions.
# We remove them only when the dataset is large enough to warrant it.
LARGE_TSV_THRESHOLD <- 5000L   # row count above which filtering kicks in
MIN_SEG_BP          <- 2L      # segments smaller than this are invisible at scale

if (nrow(df) > LARGE_TSV_THRESHOLD) {
  seg_size <- df$ref_end - df$ref_start
  df <- df[seg_size >= MIN_SEG_BP, ]
  message(sprintf("  After filtering sub-%dbp segments: %d rows (was %d)",
                  MIN_SEG_BP, nrow(df), orig_nrow))
}

message(sprintf("  After merging adjacent segments: %d rows (%.0f%% reduction)",
                nrow(df), 100 * (1 - nrow(df) / orig_nrow)))

# ── 3. Track layout (y axis) ──────────────────────────────────────────────────
# Order tracks by the sequence of genome names in GENOME_COLORS (user-defined).
# Genomes not in GENOME_COLORS appear after listed ones, alphabetically.
# CDS/UTR annotation tracks always last.

genome_order <- names(GENOME_COLORS)

# Build the FULL track list from GENOME_COLORS order, regardless of what is
# present in the data. Genomes absent from the TSV get an empty lane.
# CDS/UTR annotation paths are appended after, derived from the data as before.

# Haplotype-only genome names present in data (for CDS/UTR path extraction)
genomes_in_data <- unique(df$genome[!grepl("^(CDS|UTR)", df$genome)])

# All haplotype tracks: every genome in GENOME_COLORS (excluding CDS/UTR keys),
# plus any genomes found in data that aren't in GENOME_COLORS
hap_genome_keys <- genome_order[!genome_order %in% c("CDS", "UTR")]
extra_genomes   <- setdiff(genomes_in_data, hap_genome_keys)
all_hap_genomes <- c(hap_genome_keys, sort(extra_genomes))

# CDS/UTR annotation paths from data only
annot_paths <- df %>%
  filter(grepl("^(CDS|UTR)", query_path)) %>%
  distinct(query_path, genome)

# Build full path_order: one row per haplotype genome (present or absent),
# then annotation paths
hap_rows <- data.frame(
  query_path  = all_hap_genomes,   # genome name used as path placeholder
  genome      = all_hap_genomes,
  is_annot    = FALSE,
  stringsAsFactors = FALSE
)

annot_rows <- annot_paths %>%
  mutate(is_annot = TRUE) %>%
  select(query_path, genome, is_annot)

path_order <- bind_rows(hap_rows, annot_rows) %>%
  mutate(
    track_index = row_number(),
    y_mid = track_index * (TRACK_HEIGHT + TRACK_GAP),
    y_min = y_mid - TRACK_HEIGHT / 2,
    y_max = y_mid + TRACK_HEIGHT / 2
  )

# Join y positions onto data using genome as the key for haplotype paths
# (each genome maps to its placeholder row), and query_path for CDS/UTR
df <- df %>%
  mutate(join_key = ifelse(grepl("^(CDS|UTR)", query_path),
                           query_path, genome)) %>%
  left_join(
    path_order %>%
      mutate(join_key = ifelse(is_annot, query_path, genome)) %>%
      select(join_key, track_index, y_mid, y_min, y_max),
    by = "join_key"
  ) %>%
  select(-join_key)

n_tracks <- nrow(path_order)

# Apply pan-space zoom filter if provided (zoom-drill from plotly).
# PAN_XMIN_FILTER / PAN_XMAX_FILTER are in pangenome x-axis units,
# which map directly to ref_start / ref_end in the untangle TSV.
# Filtering here clips the data to the zoomed window so all downstream
# panels (pangenome view, trap panel) are drawn at the zoomed scale.
if (!is.null(PAN_XMIN_FILTER) && !is.null(PAN_XMAX_FILTER)) {
  message(sprintf("  Applying pan-space zoom filter: %.1f - %.1f",
                  PAN_XMIN_FILTER, PAN_XMAX_FILTER))
  df <- df %>% filter(ref_end >= PAN_XMIN_FILTER & ref_start <= PAN_XMAX_FILTER)
  if (nrow(df) == 0) {
    stop("No rows remain after pan-space filter — zoom window may be outside data range.")
  }
  message(sprintf("  Rows after filter: %d", nrow(df)))
  # Unique output prefix so zoomed files don't overwrite the full-region files
  zoom_suffix   <- paste0("_zoom", round(PAN_XMIN_FILTER), "_", round(PAN_XMAX_FILTER))
  OUTPUT_PREFIX <- paste0(OUTPUT_PREFIX, zoom_suffix)
}

REF_XMIN <- min(df$ref_start)
REF_XMAX <- max(df$ref_end)

# Capture absolute B73 genomic start/end before normalization
B73_ABS_START  <- as.integer(REF_XMIN)
REF_XMAX_ABS   <- as.integer(REF_XMAX)   # absolute end before normalization

# Override B73_ABS_START/END for display purposes only — NO df trimming.
# DISPLAY_OFFSET = gene start - subgraph start (e.g. 263678 - 263230 = 448)
# Used to show correct absolute genomic coords on bottom axis and JBrowse.
DISPLAY_OFFSET <- 0L   # always an integer — never NA
if (!is.null(REF_START_OVERRIDE) && length(REF_START_OVERRIDE) > 0 &&
    !is.na(REF_START_OVERRIDE)) {
  DISPLAY_OFFSET <- as.integer(REF_START_OVERRIDE) - as.integer(REF_XMIN)
  B73_ABS_START  <- as.integer(REF_START_OVERRIDE)
  message(sprintf("  B73_ABS_START override: %d (subgraph start: %d, offset: %d)",
                  B73_ABS_START, as.integer(REF_XMIN), DISPLAY_OFFSET))
} else {
  message(sprintf("  No REF_START_OVERRIDE — using subgraph start: %d",
                  as.integer(REF_XMIN)))
}
if (!is.null(REF_END_OVERRIDE) && length(REF_END_OVERRIDE) > 0 &&
    !is.na(REF_END_OVERRIDE)) {
  B73_ABS_END <- as.integer(REF_END_OVERRIDE)
} else {
  B73_ABS_END <- as.integer(REF_XMAX_ABS)
}
message(sprintf("  DISPLAY_OFFSET=%d B73_ABS_START=%d B73_ABS_END=%d",
                DISPLAY_OFFSET, B73_ABS_START, B73_ABS_END))

# Write corrected B73 coords to sidecar file so app.py can update job metadata
# for the initial JBrowse URL
# Write coords sidecar file:
# Line 1: gene/query start (B73_ABS_START) — for B73_OFFSET in zoom-sync JS
# Line 2: gene/query end   (B73_ABS_END)
# Line 3: subgraph start   (subgraph_abs_start) — for JBrowse iframe URL
# Line 4: subgraph end     (subgraph_abs_start + REF_XMAX before normalization)
subgraph_abs_start_val <- B73_ABS_START - DISPLAY_OFFSET
subgraph_abs_end_val   <- subgraph_abs_start_val + (max(df$ref_end) - min(df$ref_start))

# ── Load contig offset table for JBrowse coordinate correction ────────────────
# Maps genome#hap#chr#contig_idx -> chr_offset so that subgraph-local
# query_start/query_end can be converted to true absolute chromosome coords
contig_offsets_df <- NULL
if (!is.null(OFFSET_TABLE_PATH) && file.exists(OFFSET_TABLE_PATH)) {
  contig_offsets_df <- tryCatch(
    read.table(OFFSET_TABLE_PATH, header=TRUE, sep="\t", stringsAsFactors=FALSE),
    error = function(e) { message("Warning: could not load offset table: ", e$message); NULL }
  )
  if (!is.null(contig_offsets_df)) {
    contig_offsets_df <- contig_offsets_df %>%
      mutate(lookup_key = paste(genome, haplotype, chr, contig_idx, sep="#"))
    message(sprintf("  Loaded %d contig offsets for JBrowse navigation", nrow(contig_offsets_df)))
  }
}
coords_file <- file.path(OUTDIR, paste0(OUTPUT_PREFIX, "_b73coords.txt"))
writeLines(c(as.character(B73_ABS_START),
             as.character(B73_ABS_END),
             as.character(subgraph_abs_start_val),
             as.character(subgraph_abs_end_val)), coords_file)
message(sprintf("  Coords file: gene=%d-%d subgraph=%d-%d",
                B73_ABS_START, B73_ABS_END,
                subgraph_abs_start_val, subgraph_abs_end_val))



# Normalize ref coordinates to 0-based relative to REF_XMIN.
# The untangle TSV may use absolute genomic coordinates (e.g. 263230-266417)
# rather than path-local 0-based coordinates. All downstream calculations
# (trapezoid scaling, pan_block cumulative positions) expect ref coords to
# start at 0, so we subtract REF_XMIN here once and reset REF_XMAX accordingly.
if (REF_XMIN > 0) {
  df$ref_start <- df$ref_start - REF_XMIN
  df$ref_end   <- df$ref_end   - REF_XMIN
  REF_XMAX     <- REF_XMAX - REF_XMIN
  REF_XMIN     <- 0L
}

CDS_COLOR <- "#DAA520"   # goldenrod — matches odgi viz
UTR_COLOR <- "#4682B4"   # steel blue — matches odgi viz

# ── 4. Genome color setup ─────────────────────────────────────────────────────
# genomes_found = all haplotype genomes that will appear as tracks (present or absent)
genomes_found <- all_hap_genomes

message("\n── Genome color assignments ──────────────────────────────────────")
for (g in genomes_found) {
  col <- if (g %in% names(GENOME_COLORS)) GENOME_COLORS[g] else "#888888"
  in_data <- if (g %in% genomes_in_data) "" else "  [no data in TSV]"
  message(sprintf("  %-20s  %s%s", g, col, in_data))
}
message("──────────────────────────────────────────────────────────────────\n")

missing_genomes <- setdiff(genomes_found, names(GENOME_COLORS))
if (length(missing_genomes) > 0) {
  auto_cols <- hue_pal()(length(missing_genomes))
  names(auto_cols) <- missing_genomes
  GENOME_COLORS <- c(GENOME_COLORS, auto_cols)
}
genome_color_vec <- GENOME_COLORS[genomes_found]
genome_color_vec[is.na(genome_color_vec)] <- "#888888"

# ── 5. Pangenome coordinate system ────────────────────────────────────────────
#
# Each (ref_start, ref_end) block is given a width = max query span across
# all haplotype paths. Insertions inflate block width; genomes without the
# insertion leave a white gap within their lane.

pan_df <- df %>% filter(!grepl("^(CDS|UTR)", query_path))

# ── Within-row insertions ──────────────────────────────────────────────────────
# Detected when query_span > ref_span + threshold within a single row.
ref_blocks <- pan_df %>%
  distinct(ref_start, ref_end) %>%
  arrange(ref_start) %>%
  mutate(ref_span = ref_end - ref_start) %>%
  left_join(
    pan_df %>%
      mutate(query_span = query_end - query_start) %>%
      group_by(ref_start, ref_end) %>%
      summarise(max_query_span = max(query_span), .groups = "drop"),
    by = c("ref_start", "ref_end")
  ) %>%
  mutate(
    max_query_span  = coalesce(max_query_span, ref_span),
    pan_block_start = cumsum(lag(max_query_span, default = 0)),
    pan_block_end   = pan_block_start + max_query_span
  )

# ── Between-row gap insertions ─────────────────────────────────────────────────
# These occur when consecutive rows for the same query_path show a jump in
# query coordinates (query_start[i+1] >> query_end[i]) while ref coordinates
# are continuous. The gap bp = query_start[i+1] - query_end[i] and represents
# sequence present in that haplotype but absent in B73.
#
# Strategy: for each query_path, find consecutive row pairs where:
#   query_gap = query_start[i+1] - query_end[i]  >  ref_gap + INSERTION_MIN_BP
#   ref_gap   = ref_start[i+1]   - ref_end[i]
# Then find which ref_block the insertion falls at (between ref_end[i] and
# ref_start[i+1]) and inflate max_query_span for that boundary block.

gap_insertions <- pan_df %>%
  arrange(query_path, ref_start) %>%
  group_by(query_path) %>%
  mutate(
    next_query_start = lead(query_start),
    next_ref_start   = lead(ref_start),
    query_gap        = next_query_start - query_end,
    ref_gap          = next_ref_start   - ref_end
  ) %>%
  filter(!is.na(query_gap),
         query_gap > ref_gap + INSERTION_MIN_BP) %>%
  mutate(gap_ins_size = query_gap - pmax(ref_gap, 0L)) %>%
  ungroup()

if (nrow(gap_insertions) > 0) {
  message(sprintf("  %d between-row gap insertion(s) detected", nrow(gap_insertions)))

  # Compute the required max_query_span for each anchor block:
  # needed = (ref_end - ref_start) of anchor block + gap_ins_size
  # Use a vectorised join rather than a for loop to avoid length-zero index errors.
  inflation <- gap_insertions %>%
    mutate(anchor_ref_end   = ref_end,
           anchor_ref_start = ref_start,
           needed           = (ref_end - ref_start) + gap_ins_size) %>%
    group_by(anchor_ref_start, anchor_ref_end) %>%
    summarise(needed = max(needed), .groups = "drop")

  ref_blocks <- ref_blocks %>%
    left_join(inflation,
              by = c("ref_start" = "anchor_ref_start",
                     "ref_end"   = "anchor_ref_end")) %>%
    mutate(
      max_query_span = as.integer(pmax(max_query_span,
                                       coalesce(needed, max_query_span)))
    ) %>%
    select(-needed) %>%
    # Recompute cumulative pangenome positions after inflation
    mutate(
      pan_block_start = cumsum(lag(max_query_span, default = 0)),
      pan_block_end   = pan_block_start + max_query_span
    )
}

PAN_XMIN <- 0
PAN_XMAX <- max(ref_blocks$pan_block_end)

message(sprintf("  Pangenome span: %d bp  (ref: %d bp,  +%d bp insertion space)",
                PAN_XMAX, REF_XMAX, PAN_XMAX - REF_XMAX))

# Map all segments to pangenome coordinates
pan_segs <- df %>%
  mutate(query_span = query_end - query_start) %>%
  left_join(
    ref_blocks %>% select(ref_start, ref_end,
                           pan_block_start, pan_block_end, max_query_span),
    by = c("ref_start", "ref_end")
  ) %>%
  mutate(
    pan_xmin      = pan_block_start,
    pan_xmax      = pan_block_start + query_span,
    has_insertion = query_span > (ref_end - ref_start) + INSERTION_MIN_BP
  )

# ── Collapse contiguous pan_segs segments ─────────────────────────────────────
# Many loci have thousands of tiny segments (1-10bp nodes) that are contiguous
# in pan-coordinate space — i.e. one row's pan_xmax == the next row's pan_xmin
# for the same genome/path/strand/has_insertion. Collapsing these into single
# rows dramatically reduces the number of rectangles ggplotly() must serialize,
# speeding up HTML generation 10-50x for indel-dense regions.
message(sprintf("  pan_segs rows: %d", nrow(pan_segs)))

# Add synthetic segments for between-row gap insertions so they appear
# as coloured blocks in the haplotype track rather than invisible gaps.
# Each gap insertion sits at the END of its anchor ref_block (pan_block_end
# of that block minus the gap size) and is flagged has_insertion=TRUE.
if (nrow(gap_insertions) > 0) {
  gap_segs <- gap_insertions %>%
    left_join(
      ref_blocks %>% select(ref_start, ref_end, pan_block_start, pan_block_end, max_query_span),
      by = c("ref_end", "ref_start")
    ) %>%
    mutate(
      query_span    = gap_ins_size,
      pan_xmin      = pan_block_end - gap_ins_size,
      pan_xmax      = pan_block_end,
      has_insertion = TRUE
    ) %>%
    select(any_of(names(pan_segs)))

  pan_segs <- bind_rows(pan_segs, gap_segs)
}

# Insertion blocks (for shading and trapezoid panel)
insertion_blocks <- ref_blocks %>%
  filter(max_query_span > ref_span + INSERTION_MIN_BP) %>%
  mutate(ins_size = max_query_span - ref_span,
         label    = paste0("+", ins_size, " bp"))

message(sprintf("  %d insertion block(s) detected", nrow(insertion_blocks)))

# X-axis breaks: B73 ref coords at block boundaries, thinned for readability
pan_xbreaks <- ref_blocks$pan_block_start
pan_xlabels <- as.character(ref_blocks$ref_start)
label_gap   <- max(1, floor(length(pan_xbreaks) / 15))
show_idx    <- seq(1, length(pan_xbreaks), by = label_gap)
pan_xbreaks_show <- pan_xbreaks[show_idx]
pan_xlabels_show <- pan_xlabels[show_idx]

# ── 5b. CDS/UTR annotation segments ──────────────────────────────────────────
# Extract from pan_segs, merge adjacent segments within each feature (preserving
# gaps between exons so indels/PAV show as white space in the annotation row).
annot_raw <- pan_segs %>%
  filter(grepl("^(CDS|UTR)", query_path)) %>%
  mutate(feature = sub("_.*$", "", query_path)) %>%
  arrange(query_path, pan_xmin)

if (nrow(annot_raw) > 0) {
  annot_segs <- annot_raw %>%
    group_by(query_path, feature) %>%
    mutate(
      gap     = pan_xmin - lag(pan_xmax, default = first(pan_xmin)),
      new_run = row_number() == 1 | gap > 1
    ) %>%
    mutate(run_id = cumsum(new_run)) %>%
    group_by(query_path, feature, run_id) %>%
    summarise(
      pan_xmin  = min(pan_xmin,  na.rm = TRUE),
      pan_xmax  = max(pan_xmax,  na.rm = TRUE),
      ref_start = min(ref_start, na.rm = TRUE),
      ref_end   = max(ref_end,   na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    mutate(
      fill_color = ifelse(feature == "CDS", CDS_COLOR, UTR_COLOR),
      hover_text = paste0(feature, "\nPan: ", round(pan_xmin),
                          "-", round(pan_xmax),
                          "\nRef: ", ref_start, "-", ref_end)
    )
} else {
  annot_segs <- data.frame(query_path=character(), feature=character(),
                           run_id=integer(), pan_xmin=numeric(),
                           pan_xmax=numeric(), ref_start=integer(),
                           ref_end=integer(), fill_color=character(),
                           hover_text=character(), stringsAsFactors=FALSE)
}
has_annot <- nrow(annot_segs) > 0
message(sprintf("  Annotation segments: %d CDS, %d UTR",
                sum(annot_segs$feature == "CDS"),
                sum(annot_segs$feature == "UTR")))

# ── 6. Trapezoid coordinate liftover panel ────────────────────────────────────
#
# PURPOSE: Visual bridge between pangenome x-axis (top) and B73 ref (bottom).
#
# The x axis of the plot is in PANGENOME space (0 to PAN_XMAX).
# Top edges of trapezoids sit at pangenome positions (pan_block_start/end).
# Bottom edges sit at B73 ref positions — but rescaled so that REF_XMAX maps
# to the same physical x position as the last non-insertion block's pan_block_end.
# This means the bottom axis is physically shorter than the top (it ends before
# the right edge of the plot), and the insertion gap regions have no bottom edge.
#
# Trapezoid vertices:
#   top-left  = pan_block_start   (pangenome x)
#   top-right = pan_block_end     (pangenome x)
#   bot-left  = ref_start  scaled into pangenome x via linear map
#   bot-right = ref_end    scaled into pangenome x via linear map
#
# The linear map for the bottom axis:
#   pan_x = ref_x * (PAN_REF_END / REF_XMAX)
# where PAN_REF_END is the pangenome x position of the last B73 ref base,
# i.e. the pan_block_end of the rightmost non-insertion block.
# This stretches B73 ref coords proportionally so REF_XMAX aligns with
# the end of the last conserved block in pangenome space.

# PAN_REF_END: pangenome x position where B73 sequence ends.
# For conserved blocks: pan_block_end (ref_span ≈ max_query_span)
# For mixed blocks: pan_block_start + ref_span (B73 ends here; insertion hangs beyond)
# We take the max across all blocks that have ref sequence.
trap_non_ins <- ref_blocks %>%
  mutate(pan_ref_end = pan_block_start + ref_span) %>%
  filter(ref_span > 0)

PAN_REF_END <- if (nrow(trap_non_ins) > 0) max(trap_non_ins$pan_ref_end) else PAN_XMAX

# Scale a B73 ref coordinate into pangenome x space
ref_to_pan_linear <- function(x) x * (PAN_REF_END / REF_XMAX)

build_trap_df <- function() {
  # All blocks ordered by ref_start
  all_blocks <- ref_blocks %>% arrange(ref_start)
  n          <- nrow(all_blocks)

  # Classify each block:
  #   "conserved"  — max_query_span <= ref_span + TRAP_INSERTION_MIN_BP
  #   "mixed"      — has a significant insertion BUT also has a ref_span > 0
  #                  (partial alignment + novel sequence in one block)
  #   "insertion"  — (pure insertion, no meaningful ref alignment; rare)
  #
  # For BOTH conserved and mixed blocks we draw a trapezoid covering the
  # ref_span portion. For mixed blocks the trapezoid top-right edge sits at
  # pan_block_start + ref_span (not pan_block_end), because the excess
  # query span beyond ref_span is the insertion — it hangs off the right
  # of the trapezoid top edge and creates the gap for the next neighbour.
  #
  # The "insertion point" used for flanking bottom edges is:
  #   - For a pure insertion block:  midpoint of its ref span (as before)
  #   - For a mixed block:           ref_end of the block (= where B73 ends
  #                                  and the insertion begins within the block)

  is_ins <- all_blocks$max_query_span > all_blocks$ref_span + TRAP_INSERTION_MIN_BP

  # Indices of blocks that get a trapezoid (conserved + mixed)
  trap_idx <- which(all_blocks$ref_span > 0)   # all blocks with ref sequence

  if (length(trap_idx) == 0) return(NULL)

  bind_rows(lapply(trap_idx, function(i) {
    blk <- all_blocks[i, ]

    # Top edge: pan_block_start to pan_block_start + ref_span
    # (for conserved blocks ref_span ≈ max_query_span so this ≈ pan_block_end;
    #  for mixed blocks this stops at the end of the B73-alignable portion)
    top_left  <- blk$pan_block_start
    top_right <- blk$pan_block_start + blk$ref_span

    # Bottom-left: meet at the insertion point of the block to the left
    bot_left_ref <- if (i > 1 && is_ins[i-1]) {
      # Left neighbour is an insertion block — meet at its ref_end
      # (the point where its B73 sequence ends and its insertion begins)
      all_blocks$ref_end[i-1]
    } else {
      blk$ref_start
    }

    # Bottom-right: meet at the insertion point of the block to the right
    bot_right_ref <- if (i < n && is_ins[i+1]) {
      # Right neighbour is an insertion block — meet at its ref_start
      # (for a mixed block, the insertion hangs off the end of its ref span,
      #  so the meeting point is ref_start of the next conserved block = ref_end
      #  of the insertion block, but we want to meet at the START of the gap
      #  which is the ref_end of the current block = blk$ref_end)
      blk$ref_end
    } else if (i < n && is_ins[i] && !is_ins[i+1]) {
      # Current block is itself mixed — bottom-right is its own ref_end
      blk$ref_end
    } else {
      blk$ref_end
    }

    data.frame(
      x     = c(ref_to_pan_linear(bot_left_ref),   # bot-left
                ref_to_pan_linear(bot_right_ref),   # bot-right
                top_right,                          # top-right (pan space)
                top_left),                          # top-left  (pan space)
      y     = c(0, 0, 1, 1),
      group = i
    )
  }))
}

trap_df <- build_trap_df()

# ── Convert trap polygons to Plotly layout shapes ─────────────────────────────
# Plotly shapes with xref="x2"/yref="y2" zoom dynamically with the axis,
# unlike geom_polygon which is static SVG.
trap_to_plotly_shapes <- function(trap_df, ins_x,
                                  wedge_color, wedge_border,
                                  ins_color, pan_xmin, pan_xmax) {
  shapes <- list()

  # Trapezoid polygons — Plotly path format: "M x0,y0 L x1,y1 ... Z"
  # xsizemode/ysizemode not needed — xref/yref="x2"/"y2" puts in data coords
  if (!is.null(trap_df) && nrow(trap_df) > 0) {
    for (grp in unique(trap_df$group)) {
      pts <- trap_df[trap_df$group == grp, ]
      coords <- paste(pts$x, pts$y, sep=",")
      path_str <- paste0("M ", coords[1], " ",
                         paste0("L ", coords[-1], collapse=" "),
                         " Z")
      message(sprintf("  Shape group %d path: %s", grp, path_str))
      shapes[[length(shapes)+1]] <- list(
        type      = "path",
        path      = path_str,
        fillcolor = wedge_color,
        opacity   = 0.6,
        line      = list(color = wedge_border, width = 0.5),
        xref      = "x2",
        yref      = "y2"
      )
    }
  }

  # Insertion vertical lines as shapes
  if (length(ins_x) > 0) {
    for (ix in ins_x) {
      shapes[[length(shapes)+1]] <- list(
        type = "line",
        x0 = ix, x1 = ix,
        y0 = 0,  y1 = 1,
        xref = "x2", yref = "y2",
        line = list(color = ins_color, width = 0.8)
      )
    }
  }

  # B73 baseline as thin rect
  shapes[[length(shapes)+1]] <- list(
    type      = "rect",
    x0        = pan_xmin, x1 = pan_xmax,
    y0        = -0.01,    y1 = 0.01,
    xref      = "x2",     yref      = "y2",
    fillcolor = REF_LINE_COLOR,
    line      = list(width = 0)
  )

  # Pangenome top line
  shapes[[length(shapes)+1]] <- list(
    type = "line",
    x0   = pan_xmin, x1 = pan_xmax,
    y0   = 1,        y1 = 1,
    xref = "x2",     yref = "y2",
    line = list(color = "grey70", width = 1)
  )

  shapes
}

# ── Axis tick values for trap panel ──────────────────────────────────────────
# Fixed number of ticks (~8) that stay constant regardless of zoom level.
# Top axis: pangenome coords (local, 0-based)
# Bottom axis: B73 absolute genomic coords

N_TICKS <- 8L

# Axis ticks: top (pangenome coords) and bottom (B73 absolute genomic coords)
# Both use same x positions so ticks are vertically aligned.
# After normalization, subgraph starts at ref=0, gene starts at ref=DISPLAY_OFFSET.
# subgraph_abs_start = original subgraph start in absolute B73 coords
#                    = B73_ABS_START - DISPLAY_OFFSET

subgraph_abs_start <- B73_ABS_START - DISPLAY_OFFSET

# Top: evenly spaced across full pangenome x range
top_break_vals <- pretty(c(PAN_XMIN, PAN_XMAX), n = N_TICKS)
top_break_vals <- top_break_vals[top_break_vals >= PAN_XMIN &
                                  top_break_vals <= PAN_XMAX]
top_breaks_pan <- top_break_vals
top_labels     <- as.character(round(top_break_vals))

# Bottom: same x positions as top, labels = normalized_ref + subgraph_abs_start
bot_breaks_pan <- top_breaks_pan
bot_labels     <- as.character(round(top_breaks_pan + subgraph_abs_start))

message(sprintf("  subgraph_abs_start=%d DISPLAY_OFFSET=%d", subgraph_abs_start, DISPLAY_OFFSET))
message(sprintf("  Top ticks (pan): %s", paste(round(top_breaks_pan), collapse=",")))
message(sprintf("  Bot labels (abs): %s", paste(bot_labels, collapse=",")))


# Insertion blocks (dark red)
ins_blocks <- ref_blocks %>%
  filter(max_query_span > ref_span + TRAP_INSERTION_MIN_BP) %>%
  mutate(ins_size = max_query_span - ref_span,
         x_mid    = (pan_block_start + pan_block_end) / 2,
         label    = paste0("+", ins_size, " bp"))

ins_x      <- ins_blocks$x_mid
TICK_COLOR <- "black"
INS_COLOR  <- "#8B0000"   # dark red

build_trap_panel <- function() {

  # y positions: 0 = B73 baseline, 1 = pangenome top line
  # Labels sit just inside the panel edges
  Y_TOP_LABEL <- 0.88   # slightly lower to avoid overlap with top line
  Y_BOT_LABEL <- 0.12   # slightly higher to avoid overlap with baseline
  TICK_LEN    <- 0.06

  # Regular tick segments — top and bottom
  reg_top_df <- data.frame(x = top_breaks_pan,
                           ymin = 1 - TICK_LEN, ymax = 1)
  # reg_bot_df removed — bottom ticks handled by Plotly xaxis2

  # Insertion tick segments — top and bottom
  ins_top_df <- if (length(ins_x) > 0)
    data.frame(x = ins_x, ymin = 1 - TICK_LEN, ymax = 1) else NULL
  ins_bot_df <- NULL  # bottom insertion ticks removed — handled by Plotly xaxis2

  # Label data frames (colored)
  # For start labels (x near PAN_XMIN), shift slightly left so they
  # bleed into whitespace rather than being clipped. clip="off" allows this.
  NUDGE_THRESH <- (PAN_XMAX - PAN_XMIN) * 0.02  # within 2% of left edge
  top_nudge <- ifelse(top_breaks_pan <= PAN_XMIN + NUDGE_THRESH,
                      -abs(PAN_XMAX - PAN_XMIN) * 0.005, 0)
  bot_nudge <- ifelse(bot_breaks_pan <= PAN_XMIN + NUDGE_THRESH,
                      -abs(PAN_XMAX - PAN_XMIN) * 0.005, 0)

  top_label_df <- data.frame(x = top_breaks_pan + top_nudge, y = Y_TOP_LABEL,
                              label = top_labels,  col = TICK_COLOR)
  # bot_label_df removed — B73 bottom ticks handled by Plotly xaxis2
  message(sprintf("  build_trap_panel: top_label_df rows=%d", nrow(top_label_df)))
  message(sprintf("  bot x positions: %s", paste(round(bot_breaks_pan,1), collapse=",")))
  message(sprintf("  bot labels: %s", paste(bot_labels, collapse=",")))

  if (length(ins_x) > 0) {
    top_label_df <- bind_rows(top_label_df,
      data.frame(x = ins_x, y = Y_TOP_LABEL,
                 label = as.character(round(ins_x)), col = INS_COLOR))
    # bottom insertion labels removed — handled by Plotly xaxis2
  }

  # Axis title labels — placed just outside top and bottom of trap panel
  # y > 1 = above top line; y < 0 = below baseline
  pan_mid <- (PAN_XMIN + PAN_XMAX) / 2
  axis_title_df <- data.frame(
    x     = c(pan_mid, pan_mid),
    y     = c(1.18, -0.18),
    label = c("Pangenome coordinates (bp)", "B73 reference"),
    vjust = c(0, 1),
    hjust = c(0.5, 0.5)
  )

  # B73 baseline
  baseline_df <- data.frame(xmin = PAN_XMIN, xmax = PAN_XMAX,
                             ymin = -0.01,    ymax = 0.01)

  p <- ggplot() +
    geom_rect(data = baseline_df,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = REF_LINE_COLOR, color = NA) +
    geom_hline(yintercept = 1, color = "grey70", linewidth = 0.4) +
    scale_color_identity() +
    scale_x_continuous(limits = c(PAN_XMIN, PAN_XMAX), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.3, 1.3), expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_void() +
    theme(
      plot.margin      = margin(12, 0, 0, 0),  # top margin creates gap from hap panel
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA)
    ) +
    coord_cartesian(clip = "off")  # allow labels to render outside panel bounds

  # ── Layer order: insertion lines first, then tick marks, then labels ─────────
  # NOTE: trapezoid polygons are now drawn as Plotly layout shapes (see below)
  # so they zoom dynamically with the axis instead of being static SVG.

  # Insertion vertical lines (drawn before labels)
  if (length(ins_x) > 0) {
    p <- p +
      geom_vline(data = data.frame(x = ins_x),
                 aes(xintercept = x),
                 color = INS_COLOR, linewidth = 0.4)
  }

  # Tick marks (on top of polygons)
  p <- p +
    geom_segment(data = reg_top_df,
                 aes(x = x, xend = x, y = ymin, yend = ymax),
                 color = TICK_COLOR, linewidth = 0.3)

  if (length(ins_x) > 0) {
    p <- p +
      geom_segment(data = ins_top_df,
                   aes(x = x, xend = x, y = ymin, yend = ymax),
                   color = INS_COLOR, linewidth = 0.5)
    # ins_bot segments removed — Plotly xaxis2 handles bottom ticks
  }

  # Labels last — always on top of everything
  p <- p +
    # Top labels (pangenome coords)
    geom_text(data = top_label_df,
              aes(x = x, y = Y_TOP_LABEL, label = label, color = col),
              angle = 90, size = 2.5, vjust = 0.5, hjust = 0.5,
              show.legend = FALSE)
    # Bottom labels removed — Plotly xaxis2 handles bottom ticks


  # Axis title annotations — above and below panel (clip="off" allows bleed)
  p <- p +
    geom_text(data = axis_title_df,
              aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
              size = 2.5, color = "grey40", fontface = "italic",
              show.legend = FALSE)


  # Insertion size labels (centered in trap, on top)
  if (length(ins_x) > 0) {
    p <- p +
      geom_text(data = ins_blocks,
                aes(x = x_mid, y = 0.5, label = label),
                size = 2.5, color = INS_COLOR, fontface = "bold")
  }
  p
}


p_trap <- build_trap_panel()

# ── Helper: save HTML (subplot) ──────────────────────────────────────────────
save_views <- function(hap_plot, prefix_str) {
  html_path <- file.path(OUTDIR, paste0(prefix_str, ".html"))

  # HTML: hap + trap as plotly subplots.
  # Wrapped in tryCatch so a plotly conversion failure never blocks output.
  tryCatch({
    pl_hap <- ggplotly(hap_plot, tooltip = "text")

    # Always attempt trap panel conversion — valid even with zero insertions
    pl_trap <- tryCatch(
      ggplotly(p_trap, tooltip = "none"),
      error = function(e) {
        message(sprintf("  Note: trap panel skipped (%s)", e$message))
        NULL
      }
    )

    if (!is.null(pl_trap)) {
      total_h   <- fig_height + TRAP_HEIGHT
      hap_frac  <- fig_height  / total_h
      trap_frac <- TRAP_HEIGHT / total_h
      # Build Plotly shapes for trap polygons (zoom-responsive)
      # Debug: find correct axis refs for trap panel shapes
      pl_debug <- subplot(pl_hap, pl_trap,
                    nrows=2, heights=c(hap_frac, trap_frac),
                    shareX=FALSE, titleX=TRUE, titleY=FALSE)
      all_axes   <- names(pl_debug$x$layout)[grep("xaxis|yaxis", names(pl_debug$x$layout))]
      message("Subplot axes: ", paste(all_axes, collapse=", "))
      # Print domains to identify which axis belongs to trap panel
      for (ax in all_axes) {
        dom   <- pl_debug$x$layout[[ax]]$domain
        rng   <- pl_debug$x$layout[[ax]]$range
        if (!is.null(dom)) message(sprintf("  %s domain: [%.2f, %.2f]", ax, dom[1], dom[2]))
        if (!is.null(rng)) message(sprintf("  %s range:  [%.4f, %.4f]", ax, rng[[1]], rng[[2]]))
      }

      trap_shapes <- trap_to_plotly_shapes(
        trap_df      = trap_df,
        ins_x        = ins_x,
        wedge_color  = WEDGE_COLOR,
        wedge_border = WEDGE_BORDER,
        ins_color    = INS_COLOR,
        pan_xmin     = PAN_XMIN,
        pan_xmax     = PAN_XMAX
      )
      message(sprintf("  trap_shapes count: %d", length(trap_shapes)))
      if (length(trap_shapes) > 0) {
        s <- trap_shapes[[1]]
        message(sprintf("  First shape: type=%s xref=%s yref=%s",
                        s$type, s$xref, s$yref))
        if (!is.null(s$path)) message(sprintf("  path: %s", s$path))
      }

      pl <- subplot(pl_hap, pl_trap,
                    nrows   = 2, heights = c(hap_frac, trap_frac),
                    shareX  = FALSE, titleX = TRUE, titleY = FALSE) %>%
        layout(
          legend = list(orientation = "v"),
          margin = list(b = 5, t = 40, l = 120, r = 30),
          # Single shared x-axis — hide Plotly axis labels since
          # both top and bottom labels are drawn as geom_text inside trap panel
          xaxis  = list(
            tickangle      = -90,
            title          = "",
            showticklabels = FALSE,
            ticks          = ""
          ),
          xaxis2 = list(
            matches        = 'x',
            showticklabels = FALSE,
            ticks          = '',
            title          = ''
          )
        )
    } else {
      pl <- pl_hap %>%
        layout(legend = list(orientation = "v"), margin = list(b = 60, t = 40))
    }

    # layout(shapes=...) gets overwritten by ggplotly subplot conversion.
    # Directly inject shapes into the plotly object after conversion.
    existing_shapes <- pl$x$layout$shapes
    if (is.null(existing_shapes)) existing_shapes <- list()
    pl$x$layout$shapes <- c(existing_shapes, trap_shapes)
    message(sprintf("  Shapes injected: %d (total: %d)",
                    length(trap_shapes),
                    length(pl$x$layout$shapes)))

    saveWidget(pl, html_path, selfcontained = TRUE)

    # Brief pause to ensure saveWidget has fully flushed to disk before we read
    Sys.sleep(0.5)

    # Verify the file was actually written before attempting injection
    if (!file.exists(html_path)) {
      warning(sprintf("saveWidget did not produce file: %s -- skipping zoom-sync injection", html_path))
    } else {
      message(sprintf("  HTML file size: %d bytes", file.info(html_path)$size))
      all_axes <- names(pl$x$layout)[grep("xaxis", names(pl$x$layout))]
      message("Final axis names: ", paste(all_axes, collapse=", "))
    }

  # Inject zoom-sync postMessage script into the saved HTML.
  # Read entire file as a single string (robust against minified single-line HTML).
  html_txt <- readLines(html_path, warn = FALSE, encoding = "UTF-8")

  # Build the block lookup table as a JS array for pan->B73 conversion
  block_js <- paste0(
    "var PAN_BLOCKS = [",
    paste(apply(ref_blocks, 1, function(r) {
      sprintf("{ps:%d,pe:%d,rs:%d,re:%d}",
              as.integer(r["pan_block_start"]), as.integer(r["pan_block_end"]),
              as.integer(r["ref_start"]),       as.integer(r["ref_end"]))
    }), collapse = ","),
    "];"
  )

  # Extract chr name and absolute genomic start from the ref_path.
  # ref_path looks like: B73#0#chr8:168235388-168241085
  # chr_name  = "chr8"
  # B73_OFFSET uses B73_ABS_START which is already correctly overridden
  # by --ref_start if provided, fixing the ~150bp subgraph context offset.
  ref_path_val  <- as.character(df$ref_path[1])
  chr_name      <- sub(".*#([^#:\\[]+)[:\\[].*", "\\1", ref_path_val)
  if (is.na(chr_name) || nchar(chr_name) == 0) {
    chr_name <- sub(".*#([^#]+)$", "\\1", ref_path_val)
  }

  chr_js      <- sprintf('var B73_CHR = "%s";', chr_name)
  off_js      <- sprintf('var B73_OFFSET = %d;', B73_ABS_START)        # gene start for zoom-sync coord conversion
  end_js      <- sprintf('var B73_END = %d;', B73_ABS_END)              # gene end
  substart_js <- sprintf('var SUBGRAPH_START = %d;', B73_ABS_START - DISPLAY_OFFSET)  # subgraph abs start
  subend_js   <- sprintf('var SUBGRAPH_END = %d;',   REF_XMAX_ABS)  # absolute subgraph end before normalization

  # Serialize trap_df as JSON for dynamic shape redrawing on zoom
  trap_data_js <- if (!is.null(trap_df) && nrow(trap_df) > 0) {
    grps <- unique(trap_df$group)
    polys <- lapply(grps, function(g) {
      pts <- trap_df[trap_df$group == g, ]
      list(x = pts$x, y = pts$y)
    })
    paste0("var TRAP_POLYS = ", jsonlite::toJSON(polys, auto_unbox = TRUE), ";\n",
           "var TRAP_FILL = \"", WEDGE_COLOR, "\";\n",
           "var TRAP_BORDER = \"", WEDGE_BORDER, "\";\n")
  } else {
    "var TRAP_POLYS = [];\nvar TRAP_FILL = \"#cce5ff\";\nvar TRAP_BORDER = \"#4a90d9\";\n"
  }

  ins_data_js <- if (length(ins_x) > 0) {
    paste0("var INS_X = ", jsonlite::toJSON(ins_x, auto_unbox = TRUE), ";\n",
           "var INS_COLOR = \"", INS_COLOR, "\";\n")
  } else {
    "var INS_X = [];\nvar INS_COLOR = \"#8B0000\";\n"
  }

  # Serialize ref_blocks for JS recomputation of trap on zoom
  # Each block: ps=pan_block_start, pe=pan_block_end, rs=ref_start, re=ref_end, ins=is_insertion
  ref_blocks_js_data <- ref_blocks %>%
    mutate(ins = max_query_span > ref_span + TRAP_INSERTION_MIN_BP) %>%
    select(ps = pan_block_start, pe = pan_block_end,
           rs = ref_start,       re = ref_end, ins)
  ref_blocks_js <- paste0("var REF_BLOCKS = ",
                           jsonlite::toJSON(ref_blocks_js_data, auto_unbox = TRUE),
                           ";\n")

  pan_bounds_js <- paste0(
    "var PAN_XMIN = ", PAN_XMIN, ";\n",
    "var PAN_XMAX = ", PAN_XMAX, ";\n",
    "var PAN_REF_END = ", PAN_REF_END, ";\n",
    "var REF_LINE_COLOR = \"", REF_LINE_COLOR, "\";\n"
  )

  zoom_script <- paste0(
    '<script id="pangenome-zoom-sync">\n',
    block_js, '\n',
    chr_js, '\n',
    off_js, '\n',
    end_js, '\n',
    substart_js, '\n',
    subend_js, '\n',
    trap_data_js, '\n',
    ins_data_js, '\n',
    pan_bounds_js, '\n',
    ref_blocks_js, '\n',
    'function panToRef(panX) {\n',
    '  for (var i = 0; i < REF_BLOCKS.length; i++) {\n',
    '    var b = REF_BLOCKS[i];\n',
    '    if (panX >= b.ps && panX <= b.pe) {\n',
    '      var frac = (b.pe > b.ps) ? (panX - b.ps) / (b.pe - b.ps) : 0;\n',
    '      return b.rs + frac * (b.re - b.rs);\n',
    '    }\n',
    '  }\n',
    '  return panX;\n',
    '}\n',
    'function refToPan(refX) {\n',
    '  for (var i = 0; i < REF_BLOCKS.length; i++) {\n',
    '    var b = REF_BLOCKS[i];\n',
    '    if (refX >= b.rs && refX <= b.re) {\n',
    '      var frac = (b.re > b.rs) ? (refX - b.rs) / (b.re - b.rs) : 0;\n',
    '      return b.ps + frac * (b.pe - b.ps);\n',
    '    }\n',
    '  }\n',
    '  for (var i = REF_BLOCKS.length-1; i >= 0; i--) {\n',
    '    if (!REF_BLOCKS[i].ins) {\n',
    '      var b = REF_BLOCKS[i];\n',
    '      return b.pe + (refX - b.re);\n',
    '    }\n',
    '  }\n',
    '  return refX;\n',
    '}\n',
    'function niceTicksBetween(lo, hi, n) {\n',
    '  var range = hi - lo;\n',
    '  var step = Math.pow(10, Math.floor(Math.log10(range / n)));\n',
    '  var candidates = [1, 2, 2.5, 5, 10];\n',
    '  var best = step;\n',
    '  for (var i = 0; i < candidates.length; i++) {\n',
    '    var s = step * candidates[i];\n',
    '    if (Math.abs(Math.round(range / s) - n) < Math.abs(Math.round(range / best) - n)) best = s;\n',
    '  }\n',
    '  var ticks = [];\n',
    '  var start = Math.ceil(lo / best) * best;\n',
    '  for (var t = start; t <= hi; t += best) ticks.push(Math.round(t));\n',
    '  return ticks;\n',
    '}\n',
    'function redrawTrapShapes(gd, x0, x1) {\n',
    '  if (!gd || !Plotly) return;\n',
    '  var shapes = [];\n',
    '  shapes.push({ type:"rect", x0:PAN_XMIN, x1:PAN_XMAX, y0:-0.01, y1:0.01,\n',
    '    xref:"x2", yref:"y2", fillcolor:REF_LINE_COLOR, line:{width:0} });\n',
    '  shapes.push({ type:"line", x0:PAN_XMIN, x1:PAN_XMAX, y0:1, y1:1,\n',
    '    xref:"x2", yref:"y2", line:{color:"#b0b0b0",width:1} });\n',
    '  var kept = 0;\n',
    '  for (var i = 0; i < REF_BLOCKS.length; i++) {\n',
    '    var b = REF_BLOCKS[i];\n',
    '    if (b.pe < x0 || b.ps > x1) continue;\n',
    '    var tl = Math.max(x0, b.ps);\n',
    '    var tr = Math.min(x1, b.pe);\n',
    '    var path;\n',
    '    if (b.ins) {\n',
    '      // Insertion: draw two small gray triangles below the diagonal lines\n',
    '      var bLeft  = refToPan(b.rs);\n',
    '      var bRight = refToPan(b.re);\n',
    '      var bm = (bLeft + bRight) / 2;\n',
    '      var itl = Math.max(x0, tl);\n',
    '      var itr = Math.min(x1, tr);\n',
    '      var bmClip = Math.max(x0, Math.min(x1, bm));\n',
    '      // Left sub-triangle: only draw if midpoint is to the right of left edge\n',
    '      if (bm > itl) {\n',
    '        var blClip = Math.max(x0, bLeft);\n',
    '        var leftPath = "M "+itl+",1 L "+bmClip+",0 L "+blClip+",0 Z";\n',
    '        shapes.push({ type:"path", path:leftPath, fillcolor:TRAP_FILL, opacity:0.6,\n',
    '          line:{color:TRAP_BORDER,width:0.5}, xref:"x2", yref:"y2" });\n',
    '      }\n',
    '      // Right sub-triangle: only draw if right edge is to the right of midpoint\n',
    '      if (itr > bm) {\n',
    '        var brClip = Math.min(x1, bRight);\n',
    '        var rightPath = "M "+bmClip+",0 L "+itr+",1 L "+brClip+",0 Z";\n',
    '        shapes.push({ type:"path", path:rightPath, fillcolor:TRAP_FILL, opacity:0.6,\n',
    '          line:{color:TRAP_BORDER,width:0.5}, xref:"x2", yref:"y2" });\n',
    '      }\n',
    '      kept++;\n',
    '    } else {\n',
    '      // Normal block: quadrilateral mapping pan top to ref bottom\n',
    '      var bl = refToPan(b.rs);\n',
    '      var br = refToPan(b.re);\n',
    '      var panSpan = b.pe - b.ps;\n',
    '      if (panSpan > 0) {\n',
    '        if (b.ps < x0) {\n',
    '          var frac = (x0 - b.ps) / panSpan;\n',
    '          bl = bl + frac * (br - bl);\n',
    '        }\n',
    '        if (b.pe > x1) {\n',
    '          var frac = (x1 - b.ps) / panSpan;\n',
    '          br = refToPan(b.rs) + frac * (refToPan(b.re) - refToPan(b.rs));\n',
    '        }\n',
    '      }\n',
    '      path = "M "+tl+",1 L "+tr+",1 L "+br+",0 L "+bl+",0 Z";\n',
    '      shapes.push({ type:"path", path:path, fillcolor:TRAP_FILL, opacity:0.6,\n',
    '        line:{color:TRAP_BORDER,width:0.5}, xref:"x2", yref:"y2" });\n',
    '    }\n',
    '    kept++;\n',
    '  }\n',
    '  for (var k = 0; k < INS_X.length; k++) {\n',
    '    var ix = INS_X[k];\n',
    '    if (ix >= x0 && ix <= x1) {\n',
    '      shapes.push({ type:"line", x0:ix, x1:ix, y0:0, y1:1,\n',
    '        xref:"x2", yref:"y2", line:{color:INS_COLOR,width:0.8} });\n',
    '    }\n',
    '  }\n',
    '  Plotly.relayout(gd, { shapes: shapes });\n',
    '}\n',
    'function panToB73(panX) {\n',
    '  for (var i = 0; i < PAN_BLOCKS.length; i++) {\n',
    '    var b = PAN_BLOCKS[i];\n',
    '    if (panX >= b.ps && panX <= b.pe) {\n',
    '      var frac = (b.pe > b.ps) ? (panX - b.ps) / (b.pe - b.ps) : 0;\n',
    '      return Math.round(SUBGRAPH_START + b.rs + frac * (b.re - b.rs));\n',
    '    }\n',
    '  }\n',
    '  return Math.round(SUBGRAPH_START + panX);\n',
    '}\n',
    'function sendZoom(x0, x1) {\n',
    '  var b0 = panToB73(x0); var b1 = panToB73(x1);\n',
    '  var msg = { type: "plotly_relayout",\n',
    '    b73_start: b0, b73_end: b1, chr: B73_CHR };\n',
    '  try { window.parent.postMessage(msg, "*"); } catch(e) {}\n',
    '  try { if (window.top !== window.parent) window.top.postMessage(msg, "*"); } catch(e) {}\n',
    '}\n',
    'document.addEventListener("plotly_relayout", function(e) {\n',
    '  var d = e.detail || {};\n',
    '  var x0 = d["xaxis.range[0]"]; var x1 = d["xaxis.range[1]"];\n',
    '  if (x0 == null) { x0 = d["xaxis2.range[0]"]; x1 = d["xaxis2.range[1]"]; }\n',
    '  if (x0 != null && x1 != null) sendZoom(x0, x1);\n',
    '});\n',
    '(function tryBind() {\n',
    '  var divs = document.querySelectorAll(".plotly-graph-div, .js-plotly-plot, [id^=htmlwidget]");\n',
    '  var anyBound = false;\n',
    '  divs.forEach(function(gd) {\n',
    '    if (gd._zsb) { anyBound = true; return; }\n',
    '    if (!gd.on) return;\n',
    '    gd._zsb = true; anyBound = true;\n',
    '    var _origShapes = gd.layout && gd.layout.shapes ? JSON.parse(JSON.stringify(gd.layout.shapes)) : [];\n',
    '    var _resetting = false;\n',
    '    gd.on("plotly_doubleclick", function() {\n',
    '      _resetting = true;\n',
    '      Plotly.relayout(gd, { shapes: _origShapes });\n',
    '      var msg = { type: "plotly_relayout",\n',
    '        b73_start: SUBGRAPH_START, b73_end: SUBGRAPH_END, chr: B73_CHR };\n',
    '      window.parent.postMessage(msg, "*");\n',
    '      setTimeout(function() { _resetting = false; }, 300);\n',
    '    });\n',
    '    gd.on("plotly_click", function(data) {\n',
    '      if (!data || !data.points || data.points.length === 0) return;\n',
    '      var pt = data.points[0];\n',
    '      var idx = pt.pointIndex;\n',
    '      var text = (pt.data && pt.data.text) ? (Array.isArray(pt.data.text) ? pt.data.text[idx] : pt.data.text) : "";\n',
    '      var match = text.match(/JB:([^|]+)\\|([^|]+)\\|(\\d+)\\|(\\d+)/);\n',
    '      if (!match) return;\n',
    '      var genome = match[1], chr = match[2];\n',
    '      var start  = match[3], end = match[4];\n',
    '      var tracks = "gene_models_official%2CB73_gms%2Cknob_cent_tel%2CTEs%2C"\n',
    '                 + genome + "_ref-" + genome;\n',
    '      var mid = Math.round((parseInt(match[3]) + parseInt(match[4])) / 2);\n',
    '      var url = "https://jbrowse.maizegdb.org/?data=" + genome\n',
    '              + "&loc=" + chr + "%3A" + start + ".." + end\n',
    '              + "&tracks=" + tracks\n',
    '              + "&highlight=" + chr + "%3A" + (mid - 50) + ".." + (mid + 50);\n',
    '      var msg = { type: "jbrowse_navigate", url: url };\n',
    '      try { window.parent.postMessage(msg, "*"); } catch(e) {}\n',
    '      try { if (window.top !== window.parent) window.top.postMessage(msg, "*"); } catch(e) {}\n',
    '    });\n',
    '    gd.on("plotly_relayout", function(ed) {\n',
    '      if (_resetting) return;\n',
    '      var x0 = ed["xaxis.range[0]"]; var x1 = ed["xaxis.range[1]"];\n',
    '      if (x0 == null) { x0 = ed["xaxis2.range[0]"]; x1 = ed["xaxis2.range[1]"]; }\n',
    '      if (x0 != null && x1 != null) {\n',
    '        sendZoom(x0, x1);\n',
    '        redrawTrapShapes(gd, x0, x1);\n',
    '      }\n',
    '    });\n',
    '  });\n',
    '  if (!anyBound) setTimeout(tryBind, 300);\n',
    '})();\n',
    '</script>\n'
  )

  # Inject by reading the entire file as a single string (not line by line),
  # then doing a plain string replacement. This is robust against minified
  # selfcontained HTML where </body> may appear mid-line.
  html_single <- paste(html_txt, collapse = "\n")

  if (grepl("</body>", html_single, fixed = TRUE)) {
    html_single <- sub("</body>", paste0(zoom_script, "</body>"),
                       html_single, fixed = TRUE)
    con <- file(html_path, open = "w", encoding = "UTF-8")
    writeLines(html_single, con = con)
    close(con)
    message("  Zoom-sync script injected successfully")
    message(sprintf("  Verify: file contains zoom script: %s",
                    grepl("pangenome-zoom-sync",
                          paste(readLines(html_path, warn=FALSE), collapse=" "),
                          fixed = TRUE)))
  } else {
    # Fallback: append script before </html> or just at the end
    if (grepl("</html>", html_single, fixed = TRUE)) {
      html_single <- sub("</html>", paste0(zoom_script, "</html>"),
                         html_single, fixed = TRUE)
    } else {
      html_single <- paste0(html_single, "\n", zoom_script)
    }
    con <- file(html_path, open = "w", encoding = "UTF-8")
    writeLines(html_single, con = con)
    close(con)
    message("  WARNING: </body> not found -- zoom-sync appended before </html>")
  }

  message(sprintf("  Saved: %s", html_path))

  }, error = function(e) {
    message(sprintf("  WARNING: HTML generation failed (%s) -- HTML output skipped", e$message))
  }) # end tryCatch for HTML generation
}

# ── 7. Haplotype track builder ────────────────────────────────────────────────
# hap_path_order includes ALL haplotype genomes (present or absent in data)
hap_path_order <- path_order %>% filter(!is_annot)
hap_n_tracks   <- nrow(hap_path_order)

# Y axis data range — set explicitly so ggplot2 never rescales it
Y_MIN <- min(hap_path_order$y_min) - TRACK_GAP * 0.5
Y_MAX <- max(hap_path_order$y_max) + TRACK_GAP * 1.5

# Figure height scales with data: each track = FIG_HEIGHT_PER_TRACK inches.
# CHROME_INCHES covers title + subtitle + x-axis labels + margins.
# No minimum height is imposed — 3 tracks gives a short figure.
INCHES_PER_Y_UNIT <- FIG_HEIGHT_PER_TRACK / (TRACK_HEIGHT + TRACK_GAP)
CHROME_INCHES     <- 1.6   # title + subtitle + axis labels + margins
fig_height        <- (Y_MAX - Y_MIN) * INCHES_PER_Y_UNIT + CHROME_INCHES

y_top_max  <- max(hap_path_order$y_max) + TRACK_GAP * 0.5

# Annotation row: just below the lowest haplotype track
ANNOT_ROW_HEIGHT <- TRACK_HEIGHT * 0.6
ANNOT_GAP        <- TRACK_GAP * 1.5
annot_y_mid <- min(hap_path_order$y_mid) - (TRACK_HEIGHT + TRACK_GAP) - ANNOT_GAP
annot_y_min <- annot_y_mid - ANNOT_ROW_HEIGHT / 2
annot_y_max <- annot_y_mid + ANNOT_ROW_HEIGHT / 2

if (has_annot) {
  annot_segs <- annot_segs %>%
    mutate(y_min = annot_y_min, y_max = annot_y_max, y_mid = annot_y_mid)
  Y_MIN      <- annot_y_min - TRACK_GAP * 0.5
  fig_height <- (Y_MAX - Y_MIN) * INCHES_PER_Y_UNIT + CHROME_INCHES
}

build_hap_plot <- function(fill_col, color_scale, title_str) {

  hap_segs <- pan_segs %>% filter(!grepl("^(CDS|UTR)", query_path))
  # (CDS/UTR filtered by path name since pan_segs derives from df)

  # ── jb_start/jb_end: query coords + contig chr_offset for JBrowse nav ───
  get_chr_offset <- function(qpath, offsets_df) {
    if (is.null(offsets_df)) return(0L)
    parts <- strsplit(qpath, "#")[[1]]
    if (length(parts) < 4) return(0L)
    cidx <- gsub("[\\[:].*", "", parts[4], perl=TRUE)
    key  <- paste(parts[1], parts[2], parts[3], cidx, sep="#")
    off  <- offsets_df$chr_offset[match(key, offsets_df$lookup_key)]
    ifelse(is.na(off), 0L, as.integer(off))
  }

  hap_segs <- hap_segs %>%
    mutate(
      chr_off  = sapply(query_path, get_chr_offset, offsets_df=contig_offsets_df),
      jb_start = query_start + chr_off,
      jb_end   = query_end   + chr_off
    ) %>%
    select(-chr_off)

  message("DEBUG jb_start sample: ", paste(head(hap_segs$jb_start, 3), collapse=", "))
  message("DEBUG query_start sample: ", paste(head(hap_segs$query_start, 3), collapse=", "))
  message("DEBUG contig_offsets_df null: ", is.null(contig_offsets_df))
  if (!is.null(contig_offsets_df)) message("DEBUG offset table rows: ", nrow(contig_offsets_df))

  # ── Collapse contiguous segments locally for plotting speed ──────────────
  # This only affects the local hap_segs used for geom_rect — the global
  # pan_segs and ref_blocks remain untouched so zoom/insertion logic is correct.
  n_before <- nrow(hap_segs)
  hap_segs <- hap_segs %>%
    arrange(query_path, pan_xmin) %>%
    group_by(query_path) %>%
    mutate(
      new_block = row_number() == 1 |
                  pan_xmin != lag(pan_xmax) |
                  has_insertion != lag(has_insertion),
      block_id  = cumsum(new_block)
    ) %>%
    group_by(query_path, block_id) %>%
    summarise(
      genome        = first(genome),
      strand        = first(strand),
      query_start   = first(query_start),
      query_end     = last(query_end),
      ref_start     = first(ref_start),
      ref_end       = last(ref_end),
      pan_xmin      = first(pan_xmin),
      pan_xmax      = last(pan_xmax),
      query_span    = pan_xmax - pan_xmin,
      has_insertion = first(has_insertion),
      jaccard       = mean(jaccard),
      y_min         = first(y_min),
      y_max         = first(y_max),
      jb_start      = first(jb_start),
      jb_end        = last(jb_end),
      .groups       = "drop"
    ) %>%
    select(-block_id)
  message(sprintf("  hap_segs collapsed: %d -> %d rows", n_before, nrow(hap_segs)))

  # ── No-path-data background ──────────────────────────────────────────────
  # A genome has path data where one of its paths spans the position. Outside every path's
  # span (path ends, gaps between fragments, or no path at all) the row is orange = no path
  # data (unresolved), whereas a gap inside a single continuous path stays white = supported deletion.
  NOPATH_COLOR <- "#FDAE6B"
  x_lo <- if (is.null(PAN_XMIN_FILTER)) 0 else PAN_XMIN_FILTER
  x_hi <- if (is.null(PAN_XMAX_FILTER)) PAN_XMAX else PAN_XMAX_FILTER
  path_spans <- hap_segs %>%
    group_by(genome, query_path) %>%
    summarise(s = min(pan_xmin), e = max(pan_xmax), .groups = "drop")
  nopath_list <- lapply(seq_len(nrow(hap_path_order)), function(i) {
    g <- as.character(hap_path_order$genome[i])
    sp <- path_spans[path_spans$genome == g, ]
    sp <- sp[order(sp$s), ]
    cur <- x_lo; out <- list()
    for (k in seq_len(nrow(sp))) {          # walk the spans left to right, record uncovered stretches
      if (sp$s[k] > cur) out[[length(out) + 1]] <- c(cur, sp$s[k])
      cur <- max(cur, sp$e[k])
    }
    if (cur < x_hi) out[[length(out) + 1]] <- c(cur, x_hi)
    if (length(out) == 0) return(NULL)
    data.frame(xmin = sapply(out, `[`, 1), xmax = sapply(out, `[`, 2),
               ymin = hap_path_order$y_min[i], ymax = hap_path_order$y_max[i],
               genome = g, stringsAsFactors = FALSE)
  })
  nopath_bg <- do.call(rbind, nopath_list)
  if (is.null(nopath_bg)) {
    # Every genome has path data across the whole window: nothing to shade
    nopath_bg <- data.frame(xmin=numeric(), xmax=numeric(), ymin=numeric(),
                            ymax=numeric(), genome=character(), tip=character())
  } else {
    nopath_bg$tip <- paste0("Genome: ", nopath_bg$genome,
                            "\nNo path data here (unresolved: not a supported deletion)")
  }

  # ── Filter tiny segments for full view only ───────────────────────────────
  MIN_SEG_WIDTH <- 10L
  if (is.null(PAN_XMIN_FILTER)) {
    n_before2 <- nrow(hap_segs)
    hap_segs <- hap_segs %>% filter((pan_xmax - pan_xmin) >= MIN_SEG_WIDTH)
    message("Full view: filtered segments < ", MIN_SEG_WIDTH,
            " pan units: ", n_before2, " -> ", nrow(hap_segs), " segments")
  }
  y_labels <- hap_path_order %>%
    mutate(lbl = ifelse(genome %in% genomes_in_data,
                        genome,
                        paste0(genome))) %>%
    pull(lbl)

  # Row label gets the CDS coverage of the gene, e.g. "CML103  98.2%"
  if (!is.null(cds_cov)) {
    pc <- cds_cov$pct[as.character(hap_path_order$genome)]
    y_labels <- ifelse(is.na(pc), y_labels, paste0(y_labels, "  ", fmt_pct(pc)))
    nb <- cds_cov$pct[names(cds_cov$pct) != "B73"]
    cov_line <- if (length(nb) > 0)
      sprintf("\nRow labels: %% of %s CDS shared with B73 (identical sequence; a diverged allele scores low)  |  other genomes: median %s, range %s-%s",
              cds_cov$gene, fmt_pct(median(nb)), fmt_pct(min(nb)), fmt_pct(max(nb))) else ""
    hap_segs <- hap_segs %>%
      mutate(cds_cov_txt = {
        pc2 <- cds_cov$pct[as.character(genome)]
        ifelse(is.na(pc2), "", paste0("CDS coverage (", cds_cov$gene, "): ", fmt_pct(pc2), "\n"))
      })
  } else {
    cov_line <- ""
    hap_segs$cds_cov_txt <- ""
  }

  full_title <- ifelse(GENE_ID != "",
    paste0(title_str, " -- ", GENE_ID),
    title_str)

  p_hap <- ggplot()

  # Yellow insertion block backgrounds — only add layer when blocks exist
  # (empty data with ymin=-Inf causes ggplotly to fail)
  if (nrow(insertion_blocks) > 0) {
    p_hap <- p_hap +
      geom_rect(data = insertion_blocks,
                aes(xmin = pan_block_start, xmax = pan_block_end,
                    ymin = -Inf, ymax = Inf),
                fill = INS_BLOCK_BG, color = NA, alpha = 0.6)
  }

  # Orange background where a genome has no path data (drawn under the alignment bars)
  if (nrow(nopath_bg) > 0) {
    p_hap <- p_hap +
      geom_rect(data = nopath_bg,
                aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, text = tip),
                fill = NOPATH_COLOR, color = NA, alpha = 0.45)
  }

  p_hap +

    # Haplotype segments
    geom_rect(data = hap_segs,
              aes(xmin  = pan_xmin,
                  xmax  = pan_xmax,
                  ymin  = y_min,
                  ymax  = y_max,
                  fill  = .data[[fill_col]],
                  text  = paste0(
                    "Path: ",       query_path,          "\n",
                    "Genome: ",     genome,              "\n",
                    cds_cov_txt,
                    "Pan x: ",      pan_xmin, "-",  pan_xmax,    "\n",
                    "Ref pos: ",    ref_start, "-", ref_end,     "\n",
                    "Query span: ", query_span, " bp  |  Ref span: ",
                                    ref_end - ref_start, " bp\n",
                    "Insertion: ",  ifelse(has_insertion,
                                      paste0("+", query_span -
                                               (ref_end - ref_start), " bp"),
                                      "none"),             "\n",
                    "Jaccard: ",    round(jaccard, 3),   "\n",
                    "Strand: ",     strand,              "\n",
                    "\U0001F517 Click bar to open in JBrowse\n",
                    "JB:", genome, "|",
                    sub("^[^#]+#[^#]+#([^#:\\[]+).*", "\\1", query_path), "|",
                    pmax(0L, jb_start - 2000L), "|",
                    jb_end + 2000L
                  )),
              color = NA) +

    # Inversion overlay: inverted segments get a dark border.
    # Diagonal stripes are omitted here as geom_segment breaks ggplotly;
    # (diagonal stripes omitted as geom_segment breaks ggplotly)
    {
      inv_segs <- hap_segs %>% filter(strand == "-")
      if (nrow(inv_segs) > 0) {
        geom_rect(data = inv_segs,
                  aes(xmin = pan_xmin, xmax = pan_xmax,
                      ymin = y_min,    ymax = y_max),
                  fill = NA, color = "black", linewidth = 0.5)
      }
    } +

    color_scale +

    # CDS/UTR annotation row — gap-preserving, goldenrod/blue, below B73
    { if (has_annot)
        geom_rect(data = annot_segs,
                  aes(xmin = pan_xmin, xmax = pan_xmax,
                      ymin = y_min,    ymax = y_max,
                      text = hover_text),
                  fill  = annot_segs$fill_color,
                  color = NA)
    } +

    # Insertion size labels — only when blocks exist
    { if (nrow(insertion_blocks) > 0)
        geom_text(data = insertion_blocks,
                  aes(x = (pan_block_start + pan_block_end) / 2,
                      y = y_top_max,
                      label = label),
                  size = 2.8, color = "#856404", fontface = "bold", vjust = 0)
    } +

    scale_x_continuous(limits = c(PAN_XMIN, PAN_XMAX), expand = c(0, 0),
                       breaks = pan_xbreaks_show, labels = pan_xlabels_show) +

    scale_y_continuous(
      limits = c(Y_MIN, Y_MAX),
      breaks = if (has_annot) c(hap_path_order$y_mid, annot_y_mid)
               else hap_path_order$y_mid,
      labels = if (has_annot) c(y_labels, "Gene model")
               else y_labels,
      expand = c(0, 0)
    ) +

    labs(
      title    = full_title,
      subtitle = sprintf(
        paste0("X axis = pangenome coordinates  |  Ref: %d-%d bp  ",
               "|  Pangenome span: %d bp  |  Yellow = insertion blocks\n",
               "Orange = no path data (unresolved)  |  White gap inside a path = sequence absent (deletion)  ",
               "|  Click any alignment bar to open that genome in JBrowse%s"),
        REF_XMIN, REF_XMAX, PAN_XMAX, cov_line),
      x = "Pangenome coordinate (B73 ref bp at block boundaries)",
      y = NULL
    ) +

    theme_classic(base_size = 11) +
    theme(
      axis.text.y        = element_text(size = 8, hjust = 1),
      axis.text.x        = element_text(size = 7, angle = 90, vjust = 0.5, hjust = 1),
      axis.ticks.y       = element_blank(),
      panel.grid.major.x = element_line(color = "grey88", linewidth = 0.3),
      panel.grid.minor.x = element_blank(),
      legend.position    = "none",   # legend off — genome names are y-axis labels
      legend.key.size    = unit(0.4, "cm"),
      legend.text        = element_text(size = 8),
      plot.title         = element_text(face = "bold", size = 12),
      plot.subtitle      = element_text(size = 8, color = "grey40",
                                        lineheight = 1.4),
      plot.margin        = margin(10, 0, 0, 0)
    )
}

# ── 8. View 1: Pangenome view — colored by genome ─────────────────────────────
message("Building View 1: pangenome genome view...")

p_pan <- build_hap_plot(
  fill_col    = "genome",
  color_scale = scale_fill_manual(name = "Genome", values = genome_color_vec),
  title_str   = "Pangenome 1D view  --  untangled"
)
save_views(p_pan, paste0(OUTPUT_PREFIX, "_pangenome_view"))


# ── 11. Stdout summary ────────────────────────────────────────────────────────
message("\n── Insertion blocks ──────────────────────────────────────────────")
if (nrow(insertion_blocks) > 0) {
  insertion_blocks %>%
    select(ref_start, ref_end, ref_span, max_query_span, ins_size,
           pan_block_start, pan_block_end) %>%
    arrange(desc(ins_size)) %>%
    { print(as.data.frame(.), row.names = FALSE) }
} else {
  message("  (none above threshold of ", INSERTION_MIN_BP, " bp)")
}

message("\n── Genome color table ────────────────────────────────────────────")
message("GENOME_COLORS <- c(")
for (g in genomes_found) {
  message(sprintf('  %-20s = "%s",', paste0('"', g, '"'), genome_color_vec[[g]]))
}
message(")")

message(sprintf("\nDone Done. Outputs in: %s", OUTDIR))
