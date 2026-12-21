# ── MaizeGDB Pangenome Browser ─────────────────────────────────────────────
# Bundles: vg, odgi, Python3 + Flask, R + visualization packages
#
# Build:
#   docker build --platform linux/amd64 -t pangenome-browser .
#
# Run (mount your data directory):
#   docker run -p 5000:5000 \
#     -v /path/to/data:/data/work \
#     -v /path/to/output:/data/output \
#     pangenome-browser
#
# Scripts are baked into the image at /app/scripts/ — only data files
# (XG/OG indexes, BED files, etc.) need to be mounted at /data/work
#
# Then open: http://localhost:5000

FROM --platform=linux/amd64 ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
ENV WORK_DIR=/data/work
ENV OUTPUT_DIR=/data/output
ENV SCRIPT_DIR=/app/scripts

# ── System dependencies ───────────────────────────────────────────────────────
RUN apt-get update && apt-get install -y \
    python3 python3-pip \
    r-base r-base-dev \
    wget curl git \
    gawk \
    bedtools \
    pandoc \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libuv1-dev \
    && rm -rf /var/lib/apt/lists/*

# ── Install vg ────────────────────────────────────────────────────────────────
# Check https://github.com/vgteam/vg/releases for latest version
# curl retries on network errors and prints the reason if it still fails (wget -q hid it)
RUN curl -fSL --retry 5 --retry-delay 5 --retry-all-errors \
    -o /usr/local/bin/vg https://github.com/vgteam/vg/releases/download/v1.62.0/vg \
    && chmod +x /usr/local/bin/vg && vg version | head -1

# Second, newer vg used ONLY for the extraction step (vg find + convert). vg 1.62.0
# aborts on some loci ("node ... not present in graph"); v1.76.1 does not and returns
# byte-identical GFA elsewhere. Everything else (gbwt, deconstruct) stays on 1.62.0.
RUN curl -fSL --retry 5 --retry-delay 5 --retry-all-errors \
    -o /usr/local/bin/vg-1.76.1 https://github.com/vgteam/vg/releases/download/v1.76.1/vg \
    && chmod +x /usr/local/bin/vg-1.76.1 && /usr/local/bin/vg-1.76.1 version | head -1
ENV VG_FIND=/usr/local/bin/vg-1.76.1

# ── Install micromamba binary from official image ─────────────────────────────
# Pinned to the version in the tested v1.0.0 image (was :latest)
COPY --from=mambaorg/micromamba:2.10.0 /usr/bin/micromamba /usr/local/bin/micromamba

# ── Install odgi via micromamba/bioconda ──────────────────────────────────────
RUN micromamba install -y -n base \
    -c bioconda \
    -c conda-forge \
    odgi=0.9.4 \
    python=3.14.10 \
    flask=3.1.3 \
    gunicorn=27.0.1 \
    pip \
    && micromamba clean --all --yes
ENV PATH="/root/.local/share/mamba/bin:/root/.local/share/mamba/envs/base/bin:/opt/conda/bin:$PATH"
ENV MAMBA_ROOT_PREFIX="/root/.local/share/mamba"

# ── Install R packages ────────────────────────────────────────────────────────
# CRAN pinned to a dated Posit Package Manager snapshot (date of the last successful build) so rebuilds get the same package versions
RUN Rscript -e 'install.packages( \
    c("ggplot2","dplyr","plotly","htmlwidgets", \
      "scales","forcats","stringr","jsonlite", \
      "tidyr","cowplot"), \
    repos="https://packagemanager.posit.co/cran/__linux__/jammy/2026-11-18", \
    Ncpus=4)' \
    && Rscript -e ' \
      library(ggplot2); library(dplyr); \
      library(plotly);  library(htmlwidgets); \
      library(scales);  library(forcats); library(stringr); \
      message("plotly version:      ", packageVersion("plotly")); \
      message("htmlwidgets version: ", packageVersion("htmlwidgets")); \
      # Verify saveWidget produces selfcontained HTML \
      tmp    <- tempfile(fileext=".html"); \
      tmplib <- paste0(dirname(tmp), "/.plotly_lib_tmp"); \
      dir.create(tmplib, showWarnings=FALSE); \
      p   <- plot_ly(x=1:3, y=1:3, type="scatter", mode="lines"); \
      saveWidget(p, tmp, selfcontained=TRUE, libdir=tmplib); \
      unlink(tmplib, recursive=TRUE); \
      sz  <- file.info(tmp)$size; \
      if (is.na(sz) || sz < 1000) stop("saveWidget selfcontained test FAILED"); \
      message("saveWidget selfcontained test OK (", sz, " bytes)"); \
      unlink(tmp); \
      message("R packages OK")'

# ── Python deps (flask + gunicorn installed via micromamba above) ─────────────

# ── App files ─────────────────────────────────────────────────────────────────
WORKDIR /app
COPY app.py          /app/app.py
COPY templates/      /app/templates/
COPY static/         /app/static/
COPY scripts/        /app/scripts/
COPY images/         /app/images/

# ── Data volumes (mounted at runtime) ────────────────────────────────────────
# /data/work   — WORK_DIR: XG/OG files, BED files, NAM_contig_offsets.tsv
#                (data files only — scripts live in /app/scripts/)
# /data/output — OUTPUT_DIR: job sentinels, output PNGs, HTMLs
RUN mkdir -p /data/work /data/output

EXPOSE 5000

# Use gunicorn for production; flask dev server for local testing
# Switch to gunicorn when deploying publicly:
# CMD ["gunicorn", "--bind", "0.0.0.0:5000", "--workers", "2", "--timeout", "120", "app:app"]
CMD ["/root/.local/share/mamba/bin/python3", "/app/app.py"]
