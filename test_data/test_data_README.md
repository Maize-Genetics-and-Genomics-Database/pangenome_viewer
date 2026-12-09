# Test dataset

A small version of the NAM pangenome for trying out a deployment of the Pangenome Viewer: B73 chr8:0–500,000 with the matching paths of all 26 NAM genomes, the gene, CDS and UTR annotations for that region, and expected outputs for three test queries.

| File | What it is |
| --- | --- |
| `NAM_xg/NAM_chr8.xg` | Test graph (vg index), B73 chr8:0–500,000 |
| `NAM_og/NAM_chr8.full.og` | The same graph as an odgi index |
| `NAM_contig_offsets.tsv` | Contig offset table for the test graph |
| `Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1_merged_*.bed` | Gene, CDS and UTR BED files for genes in the region |
| `expected/` | Expected outputs for the test queries, with `expected.md5` |

The test data were made from the full NAM graph with `scripts/make_test_data.sh` (B73 coordinates are unchanged, because the region starts at 0).

## Running the test

Build the image as described in the main README, then start it with this folder as the data directory:

```bash
docker run -d -p 5000:5000 \
  -v $PWD/test_data:/data/work \
  -v $PWD/test_output:/data/output \
  --name pangenome-browser-test pangenome-browser:<version>
```

Open `http://localhost:5000`.

The test region contains three B73 v5 gene models. Run each in the **Gene Model** tab, and the region once by coordinates:

| Query | Tab | Input |
| --- | --- | --- |
| 1 | Gene Model | `Zm00001eb332150` |
| 2 | Gene Model | `Zm00001eb332160` |
| 3 | Gene Model | `[Zm00001eb33?270: CONFIRM ID]` |
| 4 | Coordinates | `chr8 363449 365187` |

Queries 2 and 4 are the examples used in the main README. A gene query also fills the Coordinates tab with that gene's B73 coordinates, so you can widen the window and rerun.

Each query should finish in under a minute. Compare its text outputs with `expected/`:

```bash
cd test_output/<job folder>
md5sum *.vcf *untangle*.tsv *stats*.tsv    # compare with expected/expected.md5
```

Images and the interactive HTML can differ in small rendering details between systems, so they are not checksummed; open them and compare by eye with the screenshots in `expected/`.

[CHECK BEFORE PUBLISHING: run one gene on both the test graph and the full graph and confirm that the VCF positions and the list of genomes match.]
