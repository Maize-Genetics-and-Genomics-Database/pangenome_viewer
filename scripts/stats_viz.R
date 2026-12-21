#!/usr/bin/env Rscript
# stats_viz.R — Pangenome subgraph statistics visualization
# Usage: Rscript stats_viz.R <prefix> [gene_id]
# Outputs: <prefix>_stats_panel.png

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(cowplot)
  library(scales)
  library(stringr)
})

# ── Genome color palette (matches odgi_untangle_viz.R) ────────────────────────
# Full NAM founder palette (26 genomes including B73 reference)
GENOME_COLORS <- c(
  "B73"    = "#e4b012",
  "B97"    = "#417af0", "Ky21"   = "#417af0", "M162W"  = "#417af0",
  "Ms71"   = "#417af0", "Oh43"   = "#417af0", "Oh7B"   = "#417af0",
  "HP301"  = "#cd67b7",
  "Il14H"  = "#d85f39", "P39"    = "#d85f39",
  "M37W"   = "#767474", "Mo18W"  = "#767474", "Tx303"  = "#767474",
  "CML103" = "#5DAA3C", "CML228" = "#5DAA3C", "CML247" = "#5DAA3C",
  "CML277" = "#5DAA3C", "CML322" = "#5DAA3C", "CML333" = "#5DAA3C",
  "CML52"  = "#5DAA3C", "CML69"  = "#5DAA3C", "Ki3"    = "#5DAA3C",
  "Ki11"   = "#5DAA3C", "NC350"  = "#5DAA3C", "NC358"  = "#5DAA3C",
  "Tzi8"   = "#5DAA3C"
)

# Genome display order: for coord_flip() plots, factor levels go
# bottom-to-top, so we want B73 at top = last in levels = first in names
genome_levels <- names(GENOME_COLORS)   # B73 first = top of flipped bar chart


# ── Args ───────────────────────────────────────────────────────────────────────
args    <- commandArgs(trailingOnly = TRUE)
PREFIX  <- if (length(args) >= 1) args[1] else stop("Usage: Rscript stats_viz.R <prefix>")
GENE_ID <- if (length(args) >= 2) args[2] else basename(PREFIX)
OUT_PNG <- paste0(PREFIX, "_stats_panel.png")
message("stats_viz.R: prefix=", PREFIX, " gene=", GENE_ID)

# ── Helper ─────────────────────────────────────────────────────────────────────
clean_genome <- function(x) sub("#.*", "", x)

read_odgi_tsv <- function(f) {
  if (!file.exists(f)) { message("read_odgi_tsv: file not found: ", f); return(NULL) }
  lines <- readLines(f)
  message(sprintf("read_odgi_tsv: %s has %d lines, first: %s",
                  basename(f), length(lines),
                  substr(lines[1], 1, 60)))
  if (length(lines) < 2) return(NULL)
  # Handle # header lines:
  # If first # line has tabs -> it IS the header, strip the #
  # If first # line has no tabs -> it's a comment, remove it entirely
  comment_idxs <- which(startsWith(lines, "#"))
  for (idx in rev(comment_idxs)) {
    if (grepl("\t", lines[idx])) {
      # Tab-separated -> real header with # prefix, strip the #
      lines[idx] <- sub("^#", "", lines[idx])
    } else {
      # No tabs -> pure comment line, remove entirely
      lines <- lines[-idx]
    }
  }
  message(sprintf("  after processing: %d lines, header: %s",
                  length(lines), lines[1]))
  if (length(lines) < 2) return(NULL)
  read.table(text=paste(lines, collapse="\n"), header=TRUE, sep="\t",
             stringsAsFactors=FALSE, check.names=FALSE,
             quote="", comment.char="")
}

# ── Read files ─────────────────────────────────────────────────────────────────
# Graph summary
stats_df <- tryCatch({
  lines <- readLines(paste0(PREFIX, "_stats.tsv"))
  # First # line is header, strip the #
  hdr_idx <- grep("^#", lines)[1]
  hdr     <- sub("^#", "", lines[hdr_idx])
  # First non-# line is data
  dat     <- lines[!startsWith(lines, "#")][1]
  read.table(text=paste(hdr, dat, sep="\n"), header=TRUE,
             sep="\t", stringsAsFactors=FALSE)
}, error=function(e) { message("stats_df error: ", e$message); NULL })

# Presence
presence_df <- tryCatch({
  d <- read_odgi_tsv(paste0(PREFIX, "_presence.tsv"))
  d
}, error=function(e) NULL)

# Node degree
degree_df <- tryCatch({
  d <- read_odgi_tsv(paste0(PREFIX, "_node_degree.tsv"))
  if (is.null(d)) { message("degree_df: read_odgi_tsv returned NULL"); NULL } else {
  message(sprintf("degree_df: %d rows, cols: %s", nrow(d), paste(colnames(d), collapse=",")))
  colnames(d) <- gsub("^X[.]", "", colnames(d))
  colnames(d) <- gsub("[.]", "_", colnames(d))
  if (ncol(d) >= 4) names(d) <- c("path","start","end","mean_degree")
  message(sprintf("  degree paths sample: %s", paste(head(d$path,3), collapse=" | ")))
  d %>% filter(!grepl("^(CDS|UTR)", path)) %>%
        mutate(genome = clean_genome(path)) %>%
        filter(nchar(genome) > 0) %>%
        # one value per genome: a genome with several paths (fragments) gets the mean
        # weighted by path length, so bars are not stacked
        group_by(genome) %>%
        summarise(mean_degree = weighted.mean(mean_degree, end - start), .groups = "drop")
  }
}, error=function(e) { message("degree_df error: ", e$message); NULL })

# Path depth
depth_df <- tryCatch({
  d <- read_odgi_tsv(paste0(PREFIX, "_path_depth.tsv"))
  if (is.null(d)) { message("depth_df: read_odgi_tsv returned NULL"); NULL } else {
  message(sprintf("depth_df: %d rows, cols: %s", nrow(d), paste(colnames(d), collapse=",")))
  colnames(d) <- gsub("^X[.]", "", colnames(d))
  colnames(d) <- gsub("[.]", "_", colnames(d))
  if (ncol(d) >= 4) names(d) <- c("path","start","end","mean_depth")
  d %>% filter(!grepl("^(CDS|UTR)", path)) %>%
        mutate(genome = clean_genome(path)) %>%
        filter(nchar(genome) > 0) %>%
        # one value per genome: a genome with several paths (fragments) gets the mean
        # weighted by path length, so bars are not stacked
        group_by(genome) %>%
        summarise(mean_depth = weighted.mean(mean_depth, end - start), .groups = "drop")
  }
}, error=function(e) { message("depth_df error: ", e$message); NULL })

# VCF
# Genotype states shown per genome and variant (a genome with no path in the subgraph has no VCF column):
#   SNP/INS/DEL = alternative allele   REF = reference allele (0)   Missing = no call (.), light orange   No path = genome absent from subgraph, orange (matches the untangle/Plotly views)
STATE_LEVELS <- c("SNP","INS","DEL","REF","Missing")
BOUNDARY_BP  <- 100    # variants closer than this to the edge of the extracted window are marked with a dagger
vcf_matrix <- tryCatch({
  vcf_file <- paste0(PREFIX, "_variants.vcf")
  if (!file.exists(vcf_file)) { message("vcf: not found"); NULL } else {

  lines_vcf  <- readLines(vcf_file)
  data_lines <- lines_vcf[!startsWith(lines_vcf, "#")]
  chrom_idx  <- grep("^#CHROM", lines_vcf)
  hdr_line   <- if (length(chrom_idx) > 0) lines_vcf[chrom_idx[1]] else NA

  message(sprintf("vcf: %d total, %d data, #CHROM: %s",
                  length(lines_vcf), length(data_lines),
                  ifelse(is.na(hdr_line), "NO", "YES")))

  if (length(data_lines) == 0) { message("vcf: no data lines"); NULL } else {

  if (is.na(hdr_line)) {
    # No #CHROM — infer column count from data, use numbered sample names
    n_cols  <- max(lengths(strsplit(data_lines, "\t")))
    n_samps <- max(0L, n_cols - 9L)
    message(sprintf("vcf: inferring %d samples", n_samps))
    if (n_samps == 0L) { NULL } else {
    samp_names <- paste0("S", seq_len(n_samps))
    cols <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
              samp_names)
    vcf <- read.table(text=paste(data_lines, collapse="\n"),
                      header=FALSE, sep="\t",
                      col.names=cols[seq_len(n_cols)],
                      stringsAsFactors=FALSE, fill=TRUE,
                      quote="", comment.char="")
    vcf <- vcf %>% mutate(
      var_type = case_when(
        ALT == "."                    ~ "REF",
        nchar(REF)==1 & nchar(ALT)==1 ~ "SNP",
        nchar(REF) < nchar(ALT)       ~ "INS",
        nchar(REF) > nchar(ALT)       ~ "DEL",
        TRUE                          ~ "MNP"
      )
    )
    samp_present <- intersect(samp_names, colnames(vcf))
    message(sprintf("vcf: %d variants, %d samples", nrow(vcf), length(samp_present)))
    lapply(samp_present, function(s) {
      gt <- as.character(vcf[[s]])
      has_alt <- grepl("[1-9]", gt) & !grepl("^[0./|]+$", gt)
      vcf %>% filter(has_alt) %>% count(var_type) %>%
        mutate(genome = paste0("S", which(samp_names == s)))
    }) %>% bind_rows() %>% filter(var_type %in% c("SNP","INS","DEL"))
    } # end n_samps > 0
  } else {
    # Has #CHROM header with named samples
    cols       <- strsplit(sub("^#", "", hdr_line), "\t")[[1]]
    cols[1]    <- "CHROM"
    samp_names <- if (length(cols) >= 10) cols[10:length(cols)] else character(0)
    if (length(samp_names) == 0) { message("vcf: no sample cols"); NULL } else {
    n_data_cols <- max(lengths(strsplit(data_lines, "\t")))
    vcf <- read.table(text=paste(data_lines, collapse="\n"),
                      header=FALSE, sep="\t",
                      col.names=cols[seq_len(min(length(cols), n_data_cols))],
                      check.names=FALSE,   # keep sample names exactly as in the VCF header
                      stringsAsFactors=FALSE, fill=TRUE,
                      quote="", comment.char="")
    vcf <- vcf %>% mutate(
      var_type = case_when(
        ALT == "."                    ~ "REF",
        nchar(REF)==1 & nchar(ALT)==1 ~ "SNP",
        nchar(REF) < nchar(ALT)       ~ "INS",
        nchar(REF) > nchar(ALT)       ~ "DEL",
        TRUE                          ~ "MNP"
      ),
      # Convert local POS to absolute genomic coordinate
      # CHROM format: B73#0#chr8:263230-266417
      # Absolute = subgraph_start + POS
      subgraph_start = as.integer(
        sub(".*:(\\d+)-\\d+$", "\\1", CHROM)
      ),
      genomic_pos = ifelse(is.na(subgraph_start), POS,
                           subgraph_start + POS),
      subgraph_end = as.integer(
        sub(".*:\\d+-(\\d+)$", "\\1", CHROM)
      ),
      near_edge = !is.na(subgraph_start) & !is.na(subgraph_end) &
                  pmin(genomic_pos - subgraph_start, subgraph_end - genomic_pos) < BOUNDARY_BP,
      pos_label = paste0(
        sub(".*#([^:]+):.*", "\\1", CHROM),  # chr name
        ":", genomic_pos,
        ifelse(near_edge, " \u2020", "")
      )
    )
    samp_present <- intersect(samp_names, colnames(vcf))
    message(sprintf("vcf: %d variants, %d named samples", nrow(vcf), length(samp_present)))
    # All samples at all SNP/INS/DEL positions. Genotype "0" = reference, "." = no call, else alternative allele.
    vcf_alt <- vcf %>% filter(var_type %in% c("SNP","INS","DEL"))
    lapply(samp_present, function(s) {
      gt <- sub(":.*", "", as.character(vcf_alt[[s]]))
      has_alt    <- grepl("[1-9]", gt)
      is_missing <- grepl("^[.]([/|][.])*$", gt)
      vcf_alt %>%
        mutate(
          genome        = clean_genome(s),
          var_type_plot = case_when(has_alt ~ var_type, is_missing ~ "Missing", TRUE ~ "REF")
        ) %>%
        select(pos_label, genome, var_type = var_type_plot)
    }) %>% bind_rows() %>%
      # a genome with several paths (fragments) gives one tile: alternative > reference > no call
      group_by(pos_label, genome) %>%
      slice_min(match(var_type, STATE_LEVELS), n = 1, with_ties = FALSE) %>%
      ungroup()
    } # end samp_names
  } # end hdr_line else
  } # end data_lines else
  } # end file.exists else
}, error=function(e) { message("VCF parse error: ", e$message); NULL })


# ── Theme ──────────────────────────────────────────────────────────────────────
theme_stats <- function() {
  theme_minimal(base_size=10) +
  theme(
    plot.title       = element_text(face="bold", size=10, hjust=0.5),
    plot.subtitle    = element_text(size=8, color="grey40", hjust=0.5),
    panel.grid.major = element_line(color="grey92", linewidth=0.3),
    panel.grid.minor = element_blank(),
    axis.text        = element_text(size=8),
    axis.title       = element_text(size=9),
    plot.margin      = margin(6,8,6,8)
  )
}

# ── Panel A: Summary tiles ─────────────────────────────────────────────────────
# Report what data was loaded
message(sprintf("  Data loaded: stats=%s presence=%s degree=%s depth=%s vcf=%s",
  ifelse(is.null(stats_df),   "NULL", paste(dim(stats_df), collapse="x")),
  ifelse(is.null(presence_df),"NULL", paste(dim(presence_df), collapse="x")),
  ifelse(is.null(degree_df),  "NULL", paste(dim(degree_df), collapse="x")),
  ifelse(is.null(depth_df),   "NULL", paste(dim(depth_df), collapse="x")),
  ifelse(is.null(vcf_matrix), "NULL", paste(dim(vcf_matrix), collapse="x"))))

message("  Building panel A (summary)...")
p_summary <- tryCatch({
  if (is.null(stats_df)) stop("no data")
  metrics <- c(
    "Subgraph length (bp)" = format(stats_df$length, big.mark=","),
    "Nodes"                = format(stats_df$nodes,  big.mark=","),
    "Edges"                = format(stats_df$edges,  big.mark=","),
    "Haplotype paths"      = format(stats_df$paths,  big.mark=","),
    "Steps"                = format(stats_df$steps,  big.mark=",")
  )
  if (!is.null(presence_df)) {
    pr <- presence_df[presence_df$path == "all_paths",]
    if (nrow(pr) > 0) metrics <- c(metrics,
      "Mean dist (node)"   = round(pr$in_node_space, 3),
      "Mean dist (nucleotide)" = round(pr$in_nucleotide_space, 3)
    )
  }
  tile_df <- data.frame(
    label = names(metrics), value = unname(metrics),
    x = seq_along(metrics), stringsAsFactors=FALSE
  )
  fills <- rep(c("#DDEEFF","#C8E6FA"), length.out=nrow(tile_df))
  ggplot(tile_df) +
    geom_tile(aes(x=x, y=1), fill=fills, color="white",
              linewidth=1.2, width=0.93, height=0.82) +
    geom_text(aes(x=x, y=1.1, label=value), fontface="bold",
              size=4.2, color="#1a3a5c") +
    geom_text(aes(x=x, y=0.86, label=label), size=2.8,
              color="grey35", lineheight=0.9) +
    scale_x_continuous(limits=c(0.4, nrow(tile_df)+0.6)) +
    scale_y_continuous(limits=c(0.55, 1.45)) +
    labs(title=paste0("Pangenome subgraph statistics  —  ", GENE_ID)) +
    theme_void() +
    theme(plot.title=element_text(face="bold", size=11,
                                  hjust=0.5, margin=margin(b=6)))
}, error=function(e) {
  ggplot() + annotate("text",x=0.5,y=0.5,label="Stats unavailable",
                      size=4,color="grey50") + theme_void()
})

# ── Panel B: Node degree ───────────────────────────────────────────────────────
message("  Building panel B (node degree)...")
p_degree <- tryCatch({
  if (is.null(degree_df) || nrow(degree_df)==0) stop("no data")
  df <- degree_df %>%
    mutate(
      genome = factor(genome, levels=genome_levels),
      color  = coalesce(GENOME_COLORS[genome], "#888888")
    )
  ggplot(df, aes(x=genome, y=mean_degree, fill=genome)) +
    geom_col(width=0.72, show.legend=FALSE) +
    geom_text(aes(label=sprintf("%.2f", mean_degree)),
              hjust=-0.08, size=2.6, color="grey20") +
    scale_fill_manual(values=setNames(df$color, as.character(df$genome)),
                      drop=FALSE) +
    scale_y_continuous(expand=expansion(mult=c(0, 0.18))) +
    coord_flip() +
    labs(title="Mean node degree", x=NULL, y="Mean degree") +
    theme_stats()
}, error=function(e) {
  message("degree panel error: ", e$message)
  ggplot() + annotate("text",x=0.5,y=0.5,label="Node degree unavailable",
                      size=3.5,color="grey50") + theme_void()
})

message("  Building panel C (path depth)...")
p_depth <- tryCatch({
  if (is.null(depth_df) || nrow(depth_df)==0) stop("no data")
  df <- depth_df %>%
    mutate(
      genome = factor(genome, levels=genome_levels),
      color  = coalesce(GENOME_COLORS[genome], "#888888")
    )
  ggplot(df, aes(x=genome, y=mean_depth, fill=genome)) +
    geom_col(width=0.72, show.legend=FALSE) +
    geom_text(aes(label=sprintf("%.2f", mean_depth)),
              hjust=-0.08, size=2.6, color="grey20") +
    scale_fill_manual(values=setNames(df$color, as.character(df$genome)),
                      drop=FALSE) +
    scale_y_continuous(expand=expansion(mult=c(0, 0.18))) +
    coord_flip() +
    labs(title="Mean path depth", x=NULL, y="Mean depth") +
    theme_stats()
}, error=function(e) {
  message("depth error: ", e$message)
  ggplot() + annotate("text",x=0.5,y=0.5,label="Path depth unavailable",
                      size=3.5,color="grey50") + theme_void()
})

# ── Panel D: VCF variant heatmap ──────────────────────────────────────────────
message("  Building panel D (VCF heatmap)...")
p_vcf <- tryCatch({
  if (is.null(vcf_matrix) || nrow(vcf_matrix)==0) {
    # Zero variants is a valid result — the region may be identical to B73
    # across all haplotypes, or too structurally complex for vg deconstruct
    return(
      ggplot() +
        annotate("text", x=0.5, y=0.6,
                 label="No variants detected relative to B73",
                 size=3.5, color="grey40", fontface="bold") +
        annotate("text", x=0.5, y=0.4,
                 label=paste0("This may indicate that all haplotypes are identical\n",
                              "to B73 in this region, or that the region is too\n",
                              "structurally complex for variant calling."),
                 size=3.0, color="grey55") +
        theme_void()
    )
  }
  # VCF heatmap: variants on Y-axis (genomic pos), haplotypes on X-axis
  # Mirrors VCF structure: rows=variants, cols=haplotypes
  has_pos <- "pos_label" %in% colnames(vcf_matrix)
  TYPE_COLORS <- c(SNP="#2171B5", INS="#238B45", DEL="#CB181D",
                   REF="#F0F0F0", Missing="#FDD0A2", "No path"="#FDAE6B")  # "No path" = same orange as the untangle/Plotly "no path" shading
  TYPE_LABELS <- c(SNP="SNP", INS="Insertion", DEL="Deletion", REF="Reference allele",
                   Missing="No call (.) at this site", "No path"="No path in subgraph")

  if (has_pos) {
    # Build wide matrix: one row per variant position, one col per genome
    all_pos    <- unique(vcf_matrix$pos_label)
    all_genomes<- intersect(genome_levels, unique(vcf_matrix$genome))

    # Genomes with no path in the subgraph have no VCF column: add them explicitly (B73 is the reference)
    absent <- setdiff(genome_levels, c("B73", unique(vcf_matrix$genome)))
    mat0 <- vcf_matrix
    if (length(absent) > 0)
      mat0 <- bind_rows(mat0, expand.grid(pos_label=all_pos, genome=absent,
                                          var_type="No path", stringsAsFactors=FALSE))
    n_edge <- sum(grepl("\u2020", all_pos))

    mat <- mat0 %>%
      mutate(
        genome    = factor(genome,    levels=genome_levels),
        pos_label = factor(pos_label, levels=rev(all_pos)),  # genomic order top->bottom
        var_type  = factor(var_type,  levels=c(STATE_LEVELS, "No path"))
      )

    # Compute genome label colors from genomes actually in this matrix
    # (B73 is the reference and absent from sample columns)
    mat_genomes <- as.character(levels(droplevels(mat$genome)))
    label_cols  <- sapply(mat_genomes, function(g)
      if (g %in% names(GENOME_COLORS)) GENOME_COLORS[[g]] else "#888888"
    )
    label_cols <- unname(label_cols)

    # Dense panels: show every k-th coordinate label so labels stay legible (all rows are still drawn)
    nv_h     <- length(unique(vcf_matrix$pos_label[vcf_matrix$var_type %in% c("SNP","INS","DEL")]))
    panel_h  <- if (nv_h > 0) max(2.5, min(nv_h * 0.14, 30)) else 2.0
    lab_step <- max(1L, ceiling(0.14 * length(all_pos) / panel_h))
    y_breaks <- all_pos[seq(1, length(all_pos), by = lab_step)]

    ggplot(mat, aes(x=genome, y=pos_label, fill=var_type)) +
      geom_tile(color="white", linewidth=0.3, height=0.5) +
      scale_fill_manual(values=TYPE_COLORS, labels=TYPE_LABELS, name="Genotype",
                        na.value="grey96", drop=FALSE) +
      scale_x_discrete(position="top") +
      scale_y_discrete(breaks = y_breaks) +
      labs(title="Variants vs B73 reference",
           subtitle=paste0("Rows = variant positions  |  Columns = haplotypes",
                           if (n_edge > 0) paste0("\n\u2020 within ", BOUNDARY_BP, " bp of the extraction boundary") else ""),
           x=NULL, y="Genomic position") +
      theme_stats() +
      theme(
        axis.text.x      = element_text(size=7, angle=90,
                                        vjust=0.5, hjust=0,
                                        color=label_cols),
        axis.text.y      = element_text(size=7),
        axis.title.y     = element_text(size=8),
        panel.grid       = element_blank(),
        legend.position  = "right"
      )
  } else {
    # Fallback: unnamed samples — count heatmap by var_type
    mat <- vcf_matrix %>%
      mutate(var_type = factor(var_type, levels=c("SNP","INS","DEL"))) %>%
      group_by(genome, var_type) %>%
      summarise(n=sum(n), .groups="drop") %>%
      complete(genome, var_type, fill=list(n=0))
    max_n <- max(mat$n, 1)
    ggplot(mat, aes(x=genome, y=var_type, fill=n)) +
      geom_tile(color="white", linewidth=0.6) +
      geom_text(aes(label=ifelse(n>0,n,"")), size=2.8,
                color=ifelse(mat$n > max_n*0.55,"white","grey20")) +
      scale_fill_gradient(low="#EFF3FF", high="#08519C",
                          name="Count", na.value="grey96") +
      scale_x_discrete(position="top") +
      labs(title="Variants vs B73 reference",
           x=NULL, y=NULL) +
      theme_stats() +
      theme(axis.text.x=element_text(size=7,angle=90,vjust=0.5,hjust=0),
            panel.grid=element_blank(),
            legend.position="right")
  }
}, error=function(e) {
  message("vcf panel error: ", e$message)
  ggplot() +
    annotate("text", x=0.5, y=0.6,
             label="Variant visualization could not be generated",
             size=3.5, color="grey40", fontface="bold") +
    annotate("text", x=0.5, y=0.4,
             label=paste0("The VCF file may be malformed or missing.\n",
                          "Check the job log for details."),
             size=3.0, color="grey55") +
    theme_void()
})

# ── Assemble ───────────────────────────────────────────────────────────────────
tryCatch({
  # n_rows drives B+C panel height (max haplotypes in degree/depth)
  n_rows <- max(
    if (!is.null(degree_df) && nrow(degree_df)>0) nrow(degree_df) else 0L,
    if (!is.null(depth_df)  && nrow(depth_df)>0)  nrow(depth_df)  else 0L,
    5L
  )

  summary_h <- 1.8
  bar_h     <- max(4, n_rows * 0.28)

  # VCF panel D height depends on number of variants
  n_variants <- if (!is.null(vcf_matrix) && nrow(vcf_matrix) > 0 &&
                     "pos_label" %in% colnames(vcf_matrix))
    length(unique(vcf_matrix$pos_label[vcf_matrix$var_type %in% c("SNP","INS","DEL")])) else 0L
  vcf_h <- if (n_variants > 0) max(2.5, min(n_variants * 0.14, 30)) else 2.0

  total_h <- summary_h + bar_h + vcf_h + 0.6

  message(sprintf("  Assembling: n_rows=%d bar_h=%.1f n_variants=%d vcf_h=%.1f total_h=%.1f",
                  n_rows, bar_h, n_variants, vcf_h, total_h))

  # Row 2: B (degree) and C (depth) side by side
  bc_row <- plot_grid(
    p_degree, p_depth,
    nrow=1, rel_widths=c(1, 1),
    labels=c("B","C"), label_size=9
  )

  # Row 3: D (VCF) full width
  d_row <- plot_grid(
    p_vcf,
    nrow=1,
    labels=c("D"), label_size=9
  )

  final_plot <- plot_grid(
    p_summary, bc_row, d_row,
    ncol=1,
    rel_heights=c(summary_h, bar_h, vcf_h),
    labels=c("A","",""), label_size=9
  )

  message("  Saving to: ", OUT_PNG)
  # Cap height at 49 inches (ggsave limit) — scale dpi down for tall plots
  max_h   <- 49
  act_h   <- min(total_h, max_h)
  act_dpi <- if (total_h > max_h) round(150 * max_h / total_h) else 150
  message(sprintf("  PNG dimensions: %.1f x %.1f in @ %d dpi", 14, act_h, act_dpi))
  ggsave(OUT_PNG, final_plot,
         width=14, height=act_h, dpi=act_dpi, bg="white")
  message("  Saved: ", OUT_PNG)

}, error = function(e) {
  message("ERROR in assembly/save: ", e$message)
  # Try saving whatever panels we have individually
  tryCatch({
    message("  Trying fallback: summary panel only...")
    ggsave(OUT_PNG, p_summary, width=14, height=2.5, dpi=150, bg="white")
    message("  Saved fallback: ", OUT_PNG)
  }, error = function(e2) {
    message("  Fallback also failed: ", e2$message)
  })
})
