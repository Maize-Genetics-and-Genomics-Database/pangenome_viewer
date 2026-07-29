"""
app.py
------
Flask replacement for run_job.php + check_status.php
Drop-in backend for the MaizeGDB Pangenome Browser.

Usage:
    python3 app.py

Or via Docker:
    docker run -p 5000:5000 -v /path/to/data:/data pangenome-tool
"""

import os
import re
import io
import json
import uuid
import stat
import zipfile
import subprocess
import threading
from pathlib import Path
from flask import Flask, request, jsonify, send_from_directory, render_template, send_file

app = Flask(__name__)

# ── Configuration ──────────────────────────────────────────────────────────────
# Paths are set via environment variables with Docker-appropriate defaults.
# Override at runtime with: docker run -e WORK_DIR=... -e OUTPUT_DIR=...

WORK_DIR        = os.environ.get('WORK_DIR',   '/data/work')
SCRIPT_DIR      = os.environ.get('SCRIPT_DIR', '/app/scripts')
SCRIPT_PATH     = os.path.join(SCRIPT_DIR, 'odgi_visualization_plotly.sh')
OUTPUT_DIR      = os.environ.get('OUTPUT_DIR', '/data/output')
IMAGES_DIR      = os.environ.get('IMAGES_DIR',
                    os.path.join(os.path.dirname(os.path.abspath(__file__)), 'images'))
BED_TEMPLATE    = 'Zm-{REF}-REFERENCE-NAM-5.0_Zm00001eb.1_merged_odgi.bed'
CDS_BED         = 'Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_CDS_suffix.bed'
UTR_BED         = 'Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_UTR_suffix.bed'
MAX_SPAN        = 10_000

# PATH prepended for all subprocesses
# Includes micromamba base env (odgi) and standard system paths
EXTRA_PATH = '/root/.local/share/mamba/bin:/root/.local/share/mamba/envs/base/bin:/opt/conda/bin:/usr/local/bin:/usr/bin:/bin'
SUBPROCESS_ENV  = {**os.environ, 'PATH': EXTRA_PATH + ':' + os.environ.get('PATH', '')}

# ── Helpers ────────────────────────────────────────────────────────────────────

def sanitize_genome_id(s: str) -> str:
    return re.sub(r'[^A-Za-z0-9\-_.]', '', s)

def sanitize_chr(s: str) -> str:
    return re.sub(r'[^A-Za-z0-9_]', '', s)

def json_err(msg: str, code: int = 400):
    return jsonify({'error': msg}), code

def zoom_r_args(pan_x0, pan_x1, src_prefix: str) -> str:
    """
    Build extra R args for zoom-drill jobs.
    Direct translation of PHP zoomRArgs().
    """
    if pan_x0 is None or pan_x1 is None or not src_prefix:
        return ''

    candidates = [
        os.path.join(OUTPUT_DIR, f'{src_prefix}_sorted_untangled.tsv'),
        os.path.join(OUTPUT_DIR, f'{src_prefix}_untangled.tsv'),
        os.path.join(WORK_DIR,   f'{src_prefix}_sorted_untangled.tsv'),
        os.path.join(WORK_DIR,   f'{src_prefix}_untangled.tsv'),
    ]

    tsv_path = next((c for c in candidates if os.path.exists(c)), None)
    if not tsv_path:
        app.logger.warning(f"zoom_r_args: TSV not found for prefix '{src_prefix}'")
        return ''

    return (f' --src_tsv {tsv_path}'
            f' --pan_xmin {pan_x0}'
            f' --pan_xmax {pan_x1}')


def write_meta(job_id: str, prefix: str, chr_: str, start, stop):
    meta = {
        'jobid':  job_id,
        'prefix': prefix,
        'chr':    chr_,
        'start':  str(start),
        'stop':   str(stop),
    }
    meta_path = os.path.join(OUTPUT_DIR, f'job_{job_id}.meta')
    with open(meta_path, 'w') as f:
        json.dump(meta, f)


def launch_background(job_id: str, script_args: str, glob_tokens: list[str],
                      log_file: str, done_file: str, fail_file: str,
                      wrapper_file: str):
    """
    Write a bash wrapper and launch it in the background.
    Direct translation of PHP launchBackground().
    """
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    output_dir_q = OUTPUT_DIR.replace("'", "'\\''")

    mv_lines = ''
    for tok in glob_tokens:
        tok = tok.strip()
        if not tok:
            continue
        if '*' in tok:
            mv_lines += f"    for f in {tok}; do [ -f \"$f\" ] && mv \"$f\" '{output_dir_q}/'; done\n"
        else:
            mv_lines += f"    [ -f '{tok}' ] && mv '{tok}' '{output_dir_q}/'\n"

    wrapper = (
        "#!/bin/bash\n"
        f"export PATH={EXTRA_PATH}:$PATH\n"
        f"cd '{WORK_DIR}'\n"
        f"echo \"[wrapper] args: {script_args}\" >> '{log_file}'\n"
        f"bash '{SCRIPT_PATH}' {script_args} >> '{log_file}' 2>&1\n"
        "EXIT_CODE=$?\n"
        "if [ $EXIT_CODE -eq 0 ]; then\n"
        + mv_lines +
        f"    rm -f {job_id}_*.og {job_id}_*.bed {job_id}*.adj.bed\n"
        f"    rm -f {job_id}_all_paths*.txt {job_id}_color_paths.temp {job_id}_color_paths.temp_colors\n"
        f"    rm -f {job_id}.og {job_id}_sorted.og\n"
        f"    rm -f {job_id}_sorted.gfa {job_id}.gfa\n"
        f"    rm -f CDS_UTR_injected_{job_id}.og\n"
        f"    rm -f {job_id}_original.gfa\n"
        f"    touch '{done_file}'\n"
        "elif [ $EXIT_CODE -eq 2 ]; then\n"
        f"    echo 'COMPLEX_REGION: This region is too structurally complex for real-time visualization.' >> '{fail_file}'\n"
        f"    touch '{fail_file}'\n"
        "else\n"
        f"    echo \"Script exited with code $EXIT_CODE\" >> '{log_file}'\n"
        f"    touch '{fail_file}'\n"
        "fi\n"
    )

    with open(wrapper_file, 'w') as f:
        f.write(wrapper)
    os.chmod(wrapper_file, 0o755)

    # Launch detached — equivalent to PHP exec(...&)
    subprocess.Popen(
        ['bash', wrapper_file],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        start_new_session=True,   # detach from Flask process
        env=SUBPROCESS_ENV
    )


# ── Routes ─────────────────────────────────────────────────────────────────────

@app.route('/')
def index():
    """Serve the main HTML interface."""
    return send_from_directory('templates', 'index.html')


@app.route('/output/<path:filename>')
def serve_output(filename):
    """Serve files from the output directory (PNGs, HTMLs, etc.)."""
    return send_from_directory(OUTPUT_DIR, filename)


@app.route('/images/<path:filename>')
def serve_images(filename):
    """Serve static images (logos, schema, etc.) from the images/ directory."""
    app.logger.info(f"serve_images: dir={IMAGES_DIR} file={filename} exists={os.path.isfile(os.path.join(IMAGES_DIR, filename))}")
    return send_from_directory(IMAGES_DIR, filename)


@app.route('/run_job', methods=['POST'])
def run_job():
    """
    Replacement for run_job.php.
    Accepts JSON POST, validates, launches background job, returns job_id.
    """
    body = request.get_json(silent=True)
    if not body:
        return json_err('Invalid JSON body.')

    query_type = body.get('queryType', '')
    pangenome  = sanitize_genome_id(body.get('pangenome', 'NAM'))
    ref_genome = 'B73'  # fixed reference for v1.0 — no user selection

    # Zoom-drill optional params — guard against None/null/missing values
    try:
        pan_x0 = float(body['panX0']) if body.get('panX0') is not None else None
    except (ValueError, TypeError):
        pan_x0 = None
    try:
        pan_x1 = float(body['panX1']) if body.get('panX1') is not None else None
    except (ValueError, TypeError):
        pan_x1 = None
    src_prefix = sanitize_genome_id(body.get('srcPrefix', '') or '') or None
    if pan_x0 is not None and pan_x1 is not None and pan_x0 >= pan_x1:
        pan_x0 = pan_x1 = None

    app.logger.debug(f"zoom params: pan_x0={pan_x0} pan_x1={pan_x1} src_prefix={src_prefix}")

    if not pangenome:
        return json_err('Missing pangenome.')
    if query_type not in ('gene', 'coords'):
        return json_err('Invalid queryType.')

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # ── Gene model branch ──────────────────────────────────────────────────────
    if query_type == 'gene':
        gene_id = re.sub(r'[^A-Za-z0-9_]', '', body.get('geneID', ''))
        if not gene_id or not re.match(r'^Z[a-z]', gene_id, re.IGNORECASE):
            return json_err('Invalid gene model ID.')

        bed_file = os.path.join(WORK_DIR, BED_TEMPLATE.replace('{REF}', ref_genome))
        if not os.path.exists(bed_file):
            return json_err(f"BED file not found for reference genome '{ref_genome}'.", 500)

        # BED lookup — synchronous (fast grep)
        try:
            result = subprocess.run(
                f"grep {gene_id!r} {bed_file!r} | awk -F'\\t|#' '{{print $3\"\\t\"$4\"\\t\"$5; exit}}'",
                shell=True, capture_output=True, text=True, env=SUBPROCESS_ENV, timeout=10
            )
            coords = result.stdout.strip().split('\t')
        except subprocess.TimeoutExpired:
            return json_err('BED lookup timed out.', 500)

        if len(coords) < 3:
            return json_err(f"Gene model ID '{gene_id}' not found in annotation BED.")

        j_chr, j_start, j_stop = coords[0], coords[1], coords[2]
        job_id = gene_id

        # Clear stale sentinels
        for ext in ('done', 'fail'):
            sentinel = os.path.join(OUTPUT_DIR, f'job_{job_id}.{ext}')
            try: os.unlink(sentinel)
            except FileNotFoundError: pass

        write_meta(job_id, gene_id, j_chr, j_start, j_stop)

        zoom_args = zoom_r_args(pan_x0, pan_x1, src_prefix)
        glob_tokens = [
            f"{WORK_DIR}/{gene_id}_*.png",
            f"{WORK_DIR}/{gene_id}.gfa",
            f"{WORK_DIR}/{gene_id}_sorted.gfa",
            f"{WORK_DIR}/{gene_id}_namlist",
            f"{WORK_DIR}/{gene_id}_sorted_untangled.tsv",
            f"{WORK_DIR}/{gene_id}_sorted_untangled*_pangenome_view.html",
            f"{WORK_DIR}/{gene_id}_stats.tsv",
            f"{WORK_DIR}/{gene_id}_presence.tsv",
            f"{WORK_DIR}/{gene_id}_node_degree.tsv",
            f"{WORK_DIR}/{gene_id}_path_depth.tsv",
            f"{WORK_DIR}/{gene_id}_variants.vcf",
            f"{WORK_DIR}/{gene_id}_stats_panel.png",
            f"{WORK_DIR}/{gene_id}_sorted_untangled_b73coords.txt",
            f"{WORK_DIR}/{gene_id}_stats.log",
        ]
        launch_background(
            job_id,
            f"'{gene_id}'{zoom_args} --ref_start {j_start} --ref_end {j_stop}",
            glob_tokens,
            log_file    = os.path.join(OUTPUT_DIR, f'job_{job_id}.log'),
            done_file   = os.path.join(OUTPUT_DIR, f'job_{job_id}.done'),
            fail_file   = os.path.join(OUTPUT_DIR, f'job_{job_id}.fail'),
            wrapper_file= os.path.join(OUTPUT_DIR, f'job_{job_id}.sh'),
        )

        return jsonify({
            'status': 'queued',
            'jobid':  job_id,
            'prefix': gene_id,
            'chr':    j_chr,
            'start':  j_start,
            'stop':   j_stop,
        })

    # ── Coordinates branch ─────────────────────────────────────────────────────
    if query_type == 'coords':
        chr_  = sanitize_chr(body.get('chr', ''))
        start = int(body.get('start', 0))
        stop  = int(body.get('stop',  0))

        if not chr_ or not chr_.startswith('chr'):
            return json_err('Invalid chromosome ID.')
        if start <= 0 or stop <= start:
            return json_err('Invalid coordinates.')
        if stop - start > MAX_SPAN:
            return json_err(f'Coordinate span > {MAX_SPAN} bp.')

        prefix = f'{chr_}_{start}_{stop}'
        job_id = prefix

        for ext in ('done', 'fail'):
            sentinel = os.path.join(OUTPUT_DIR, f'job_{job_id}.{ext}')
            try: os.unlink(sentinel)
            except FileNotFoundError: pass

        write_meta(job_id, prefix, chr_, start, stop)

        zoom_args = zoom_r_args(pan_x0, pan_x1, src_prefix)
        glob_tokens = [
            f"{WORK_DIR}/{prefix}*.png",
            f"{WORK_DIR}/{prefix}.gfa",
            f"{WORK_DIR}/{prefix}_sorted.gfa",
            f"{WORK_DIR}/{prefix}_namlist",
            f"{WORK_DIR}/{prefix}_sorted_untangled.tsv",
            f"{WORK_DIR}/{prefix}_sorted_untangled*_pangenome_view.html",
            f"{WORK_DIR}/{prefix}_stats.tsv",
            f"{WORK_DIR}/{prefix}_presence.tsv",
            f"{WORK_DIR}/{prefix}_node_degree.tsv",
            f"{WORK_DIR}/{prefix}_path_depth.tsv",
            f"{WORK_DIR}/{prefix}_variants.vcf",
            f"{WORK_DIR}/{prefix}_stats_panel.png",
            f"{WORK_DIR}/{prefix}_sorted_untangled_b73coords.txt",
            f"{WORK_DIR}/{prefix}_stats.log",
        ]
        launch_background(
            job_id,
            f"'{chr_}' {start} {stop}{zoom_args}",
            glob_tokens,
            log_file    = os.path.join(OUTPUT_DIR, f'job_{job_id}.log'),
            done_file   = os.path.join(OUTPUT_DIR, f'job_{job_id}.done'),
            fail_file   = os.path.join(OUTPUT_DIR, f'job_{job_id}.fail'),
            wrapper_file= os.path.join(OUTPUT_DIR, f'job_{job_id}.sh'),
        )

        return jsonify({
            'status': 'queued',
            'jobid':  job_id,
            'prefix': prefix,
            'chr':    chr_,
            'start':  start,
            'stop':   stop,
        })

    return json_err('Unhandled queryType.')


@app.route('/check_status', methods=['GET'])
def check_status():
    """
    Replacement for check_status.php.
    Poll this endpoint with ?jobid=<id> to check job completion.
    Returns status: queued | done | failed, plus meta if done.
    """
    job_id = request.args.get('jobid', '')
    job_id = re.sub(r'[^A-Za-z0-9_\-]', '', job_id)

    if not job_id:
        return json_err('Missing jobid.')

    done_file = os.path.join(OUTPUT_DIR, f'job_{job_id}.done')
    fail_file = os.path.join(OUTPUT_DIR, f'job_{job_id}.fail')
    meta_file = os.path.join(OUTPUT_DIR, f'job_{job_id}.meta')
    log_file  = os.path.join(OUTPUT_DIR, f'job_{job_id}.log')

    if os.path.exists(done_file):
        meta = {}
        if os.path.exists(meta_file):
            with open(meta_file) as f:
                meta = json.load(f)

        # Read coords sidecar written by R script:
        # Line 1: gene/query start (B73_ABS_START) — for zoom-sync JS B73_OFFSET
        # Line 2: gene/query end   (B73_ABS_END)
        # Line 3: subgraph start   — for JBrowse iframe URL
        # Line 4: subgraph end     — for JBrowse iframe URL
        prefix   = meta.get('prefix', job_id)
        # Check OUTPUT_DIR first, then WORK_DIR (R script writes to TSV directory)
        coords_f = os.path.join(OUTPUT_DIR, f'{prefix}_sorted_untangled_b73coords.txt')
        if not os.path.exists(coords_f):
            coords_f = os.path.join(WORK_DIR, f'{prefix}_sorted_untangled_b73coords.txt')
        if os.path.exists(coords_f):
            try:
                clines = open(coords_f).read().strip().splitlines()
                app.logger.warning(f"coords_f found: {coords_f}, lines={clines}")
                if len(clines) >= 2:
                    meta['b73_start'] = int(clines[0])
                    meta['b73_stop']  = int(clines[1])
                if len(clines) >= 4:
                    meta['start'] = str(int(clines[2]))
                    meta['stop']  = str(int(clines[3]))
                app.logger.warning(f"meta start={meta.get('start')} stop={meta.get('stop')}")
            except Exception as e:
                app.logger.warning(f"coords_f read error: {e}")
        else:
            app.logger.warning(f"coords_f NOT found: {coords_f}")

        # Check which stats files exist and add to meta
        stats_files = {
            'has_stats':     f'{prefix}_stats_panel.png',
            'has_vcf':       f'{prefix}_variants.vcf',
            'stats_png':     f'{prefix}_stats_panel.png',
            'stats_tsv':     f'{prefix}_stats.tsv',
            'degree_tsv':    f'{prefix}_node_degree.tsv',
            'depth_tsv':     f'{prefix}_path_depth.tsv',
            'presence_tsv':  f'{prefix}_presence.tsv',
            'vcf':           f'{prefix}_variants.vcf',
        }
        for key, fname in stats_files.items():
            fpath = os.path.join(OUTPUT_DIR, fname)
            if key.startswith('has_'):
                meta[key] = os.path.exists(fpath)
            elif os.path.exists(fpath):
                meta[key] = fname   # relative filename for /output/ serving

        return jsonify({'status': 'done', **meta})

    if os.path.exists(fail_file):
        # Check if this is a complex region failure (exit code 2)
        fail_content = ''
        if os.path.exists(fail_file):
            with open(fail_file) as f:
                fail_content = f.read()
        if 'COMPLEX_REGION' in fail_content:
            return jsonify({
                'status': 'failed',
                'complex_region': True,
                'log': (
                    'This region is too structurally complex for real-time '
                    'visualization (e.g. centromere or extreme presence/absence '
                    'variation region). The pangenome graph in this area cannot '
                    'be cleanly extracted. Please try a nearby region or a '
                    'different locus.'
                )
            })
        log_tail = '(no log)'
        if os.path.exists(log_file):
            with open(log_file) as f:
                log_tail = f.read()[-800:]
        return jsonify({'status': 'failed', 'log': log_tail})

    # Still running
    return jsonify({'status': 'running'})


@app.route('/download_zip', methods=['POST'])
def download_zip():
    """Zip requested output files and stream back to browser."""
    try:
        raw_files = request.form.get('files', '[]')
        prefix    = re.sub(r'[^A-Za-z0-9_\-.]', '', request.form.get('prefix', 'pangenome'))
        filenames = json.loads(raw_files)
    except Exception:
        return json_err('Invalid request body.', 400)

    if not isinstance(filenames, list) or not filenames:
        return json_err('No files specified.', 400)

    buf = io.BytesIO()
    added = 0
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as zf:
        for fname in filenames:
            safe = re.sub(r'[^A-Za-z0-9_\-.]', '', os.path.basename(fname))
            if not safe:
                continue
            fpath = os.path.join(OUTPUT_DIR, safe)
            if os.path.isfile(fpath):
                zf.write(fpath, arcname=safe)
                added += 1

    if added == 0:
        return json_err('No files found to zip.', 404)

    buf.seek(0)
    zip_name = f'{prefix}_pangenome_files.zip'
    return send_file(buf, mimetype='application/zip',
                     as_attachment=True, download_name=zip_name)


# ── Entry point ────────────────────────────────────────────────────────────────

if __name__ == '__main__':
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    app.run(host='0.0.0.0', port=5000, debug=True)
