# Deliverome surfaceome library v1

[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24570263.svg)](https://doi.org/10.5281/zenodo.24570263)
[![Data Bundle DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24910923.svg)](https://doi.org/10.5281/zenodo.24910923)

The Deliverome surfaceome library v1 (L1 in the code) is a pooled, barcoded lentiviral library of
cell-surface proteins (2,452 human genes, plus selected human isoforms, 180 mouse orthologs, and 32 paired human–mouse chimeras),
each expressed from its own open reading frame (ORF) with an extracellular epitope tag: SpyTag003
and ALFA in one 51-amino-acid cassette. It is built to screen which surface proteins carry a bound
binder into the cell, and how far, in one pooled experiment: every cell carries one construct, the
tag reports display and uptake, and a 20-nucleotide barcode says which protein the cell expressed.

This repository holds the library's design for external review, and the code and frozen inputs
to rerun every design decision offline. Read and comment inline on the hosted design brief at
[deliverome.org/review/v1-library](https://deliverome.org/review/v1-library/) (no account needed),
and explore all 2,812 members interactively at
[surfaceome.deliverome.org/v1-review](https://surfaceome.deliverome.org/v1-review/).

## Where to start

| Read | What it gives you |
|---|---|
| [Design brief](library/l1/orf-design/reviewer-package/BRIEF.md) ([hosted review page](https://deliverome.org/review/v1-library/)) | the design as one argument: which genes, which protein form of each, where the tag goes and why, the construct and vector, barcodes and readout, and the 4 open decisions we would like reviewers to weigh in on |
| [Flat construct catalog](library/l1/orf-design/reviewer-package/l1_order_catalog.tsv.gz) ([data dictionary](library/l1/orf-design/reviewer-package/DATA_DICTIONARY.md)) | single plate-ordered TSV of all **3,360** planned constructs across **2,812** built CDSs and **35** plates, with gene/species/topology/tag-site metadata, assigned 20-nt barcodes (`0` `N` bases), ColabFold refold metrics, `decided_by`/`reason`, protein sequences, and synthesis-recoded DNA inserts |
| [Provenance & versions](library/l1/orf-design/reviewer-package/PROVENANCE_VERSIONS.md) | exact pinned container digests, Python lockfile, ColabFold/DeepTMHMM/SignalP 6/NetGPI/ProDomino versions and weight checksums, and upstream database releases |
| [Data & code licensing](LICENSING.md) | per-source upstream licenses, attribution, and which datasets are mirrored on public R2 vs. included in the release tarballs |
| [Full plasmid sequences](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/tag/full-vectors-2026-12-20) ([build script](library/l1/orf-design/build_full_vectors.py)) | every one of the **3,360** order inserts placed in `p0076`: one FASTA of complete circular plasmids, an annotated GenBank map per plasmid, and a manifest with plate, well, barcode, length and SHA-256 |
| [Destination backbone map](library/l1/orf-design/p0076_EF1a_IRES_puro_backbone.gb) | insert-agnostic `p0076` (`EF1α – IRES2 – PuroR`) destination backbone (GenBank) |
| [Library layout map](library/l1/orf-design/l1_example_AXL_ires_puro.gb) | one complete construct (AXL as the example ORF) in the library vector, `EF1α – ORF – IRES2 – PuroR`, annotated element by element (GenBank) |
| [Alternative layout map](library/l1/orf-design/l1_example_AXL_sv40_puro.gb) | the same insert with PuroR from its own SV40 promoter, the layout we did not use (GenBank) |

Comments are welcome directly on the [hosted design brief](https://deliverome.org/review/v1-library/) (no account needed — highlight any text to comment inline), on the [3D viewer](https://surfaceome.deliverome.org/v1-review/), or as issues on this repository.

## Rerun the design

**The two release tarballs alone are enough to rerun all 30 pipeline stages offline** (no credentials or network access are used after download); the public R2 bucket is for fetching or citing individual upstream files directly.

You need [uv](https://docs.astral.sh/uv/) and the frozen input bundle, attached to this
repository's release
[`bundle-2026-12-09`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/tag/bundle-2026-12-09)
(and archived on Zenodo at Concept DOI
[`10.5281/zenodo.24910923`](https://doi.org/10.5281/zenodo.24910923))
as two tarballs matching [`bundle_manifest.tsv`](library/l1/orf-design/reviewer-package/bundle_manifest.tsv),
which indexes **3,701 files**: **3,418** `read_by_replay=yes` files [3.63 GB uncompressed]
and **283** `read_by_replay=no` supplement files [1.98 GB uncompressed].
For `bundle-2026-12-09`: `l1-reviewer-bundle-2026-12-09.tar.gz` holds the replay files and historical replay snapshots
(1.56 GB compressed, SHA-256 `a3299fa18bb614a8a762b3f004fb38fda807d0b1df6a90430a39d63f9614c647`)
and `l1-pinned-releases-2026-12-09.tar` holds the supplement files for inspection only
(1.98 GB, SHA-256 `9b751480b6d8761652d50e21e70ac198bc8ebab39e8540b00911227e91ec51db`).

**Where the data lives.** Every bundle file is indexed in
[`data_locations.tsv`](library/l1/orf-design/reviewer-package/data_locations.tsv)
(columns: `bucket`, `key`, `bytes`, `sha256`, `home`, `license`, `location`),
checked by automated tests:

| Source | What | How to get it |
|---|---|---|
| Release tarballs (complete offline bundle) | all **3,701** input files (5.61 GB uncompressed): Deliverome's predictions, curation tables, and historical replay snapshots alongside the pinned upstream reference releases | unpack the two tarballs from release [`bundle-2026-12-09`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/tag/bundle-2026-12-09) (or Zenodo [`10.5281/zenodo.24910923`](https://doi.org/10.5281/zenodo.24910923)) using the commands below |
| Public R2 bucket (`home=public_r2`) | individually addressable copies of **2,997** upstream release files (3.56 GB): AlphaFold DB v6, Ensembl 115/116 & Compara, UniProt, Pfam-A, HPA v23, GTEx v10, APPRIS, and accessible-surfaceome 1.3.0 | open the direct HTTPS URL in the `location` column of [`data_locations.tsv`](library/l1/orf-design/reviewer-package/data_locations.tsv) (no account needed), or run `uv run --locked python library/l1/orf-design/reviewer-package/public_data.py fetch --out ../l1-reviewer-bundle` (checks every SHA-256) |

```bash
gh release download bundle-2026-12-09 --repo Deliverome-Project/deliverome-surfaceome-library-v1 --dir ..
```

```bash
mkdir -p ../l1-reviewer-bundle && tar -xf ../l1-reviewer-bundle-2026-12-09.tar.gz -C ../l1-reviewer-bundle
```

To inspect the full releases as well, unpack the second tarball into the same folder:

```bash
tar -xf ../l1-pinned-releases-2026-12-09.tar -C ../l1-reviewer-bundle
```

```bash
uv sync --locked --no-group flow --no-group flow-gui --no-group modal
```

```bash
cd library/l1/orf-design/reviewer-package
uv run --locked python run_review.py --bundle ../../../../../l1-reviewer-bundle
```

The run checks every unpacked bundle file against `bundle_manifest.tsv`, reruns all **30** pipeline
stages in `library_pipeline.py` offline and reports whether each reproduces its published record,
then recomputes every number in the brief. It takes about three minutes. The
[package README](library/l1/orf-design/reviewer-package/README.md) beside
the brief describes each stage and the bundle's contents.

## Pinned upstream releases

Every upstream dataset the design rests on — along with Deliverome's own bundled DeepTMHMM/NetGPI predictions, compiled expression tables, and ortholog draw records — is included whole inside the two release tarballs above (and on Zenodo at [`10.5281/zenodo.24910923`](https://doi.org/10.5281/zenodo.24910923)). Unpack both tarballs using the commands above to get every file offline; exact per-file paths, source URLs, and SHA-256 checksums are listed in [`bundle_manifest.tsv`](library/l1/orf-design/reviewer-package/bundle_manifest.tsv), with per-file licenses and direct R2 URLs in [`data_locations.tsv`](library/l1/orf-design/reviewer-package/data_locations.tsv).

| Dataset | Version | Files | Size | Source |
|---|---|---:|---:|---|
| AlphaFold DB monomeric structures | v6 | 2,857 | 1.03 GB | https://alphafold.ebi.ac.uk/ |
| Pfam-A | 39.0 | 4 | 659 MB | https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/ |
| Ensembl | 116 | 14 | 531 MB | https://ftp.ensembl.org/pub/release-116/ |
| Ensembl | 115 | 18 | 491 MB | https://ftp.ensembl.org/pub/release-115/ |
| Human Protein Atlas | 23.0 | 4 | 417 MB | https://v23.proteinatlas.org/about/download |
| OpenProt | 2.2 | 1 | 231 MB | https://www.openprot.org/ |
| accessible-surfaceome catalog | 1.3.0 | 3 | 221 MB | https://doi.org/10.5281/zenodo.23445521 |
| UniProtKB & REST snapshots | `2026_03` / `2026_04` / `2026-10`–`12` | 55 | 66 MB | https://rest.uniprot.org/ |
| APPRIS principal isoforms & TRIFID scores (human) | e115v50 (`2026_06.v50`) | 4 | 49 MB | https://apprisws.bioinfo.cnio.es/pub/releases/2026_06.v50/ |
| PeptideAtlas human build | build 607 | 11 | 34 MB | https://peptideatlas.org/ |
| TopDB transmembrane topology database | v3.3 | 1 | 15 MB | https://topdb.unitmp.org/ |
| GTEx tissue median TPM | v10 | 1 | 9 MB | https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression |
| GENCODE Ribo-seq ORFs | `2026-11-01` | 6 | 9 MB | https://www.gencodegenes.org/ |
| ARCHS4 (cell-line panel consensus) | 2.5 | 3 | 9 MB | https://archs4.org/ |
| APPRIS principal isoforms (mouse) | e116v50 (`2026_08.v50`) | 2 | 6 MB | https://apprisws.bioinfo.cnio.es/pub/releases/2026_08.v50/ |
| Tedman et al. 2026 GPCR surface screen | supplementary table | 2 | 0.9 MB | https://doi.org/10.1038/s41467-026-76564-7 |

## Layout

| Path | What it is |
|---|---|
| `library/l1/orf-design/` | the library pipeline, its committed tables, and `reviewer-package/` (brief, runner, bundle tools) |
| `library/l1/surface-filters/` | the surfaceome gene filter |
| `library/l1/proteoform-selection/` | proteoform selection, panels, CDS resolution, and construct assembly |
| `library/l1/tag-site-architecture/`, `tag-site-benchmarking/`, `tag-site-corpus-audit/` | tag-site architecture rules, published-site benchmarks, and corpus audit |
| `library/l1/vector-design/`, `proteomics-gap/`, `figures/` | lentiviral vector design, proteomics-gap analysis, and brief figure scripts |
| `src/deliverome_analysis/` | shared Python utilities imported by the pipeline (offline S3 mirror, sequence tools, topology, plotting) |
| `tests/`, `library/l1/orf-design/tests/` | automated offline test suite (package tests in `tests/`; 38 construct, biological-invariant, barcode, synthesis, and brief-integrity test suites in `library/l1/orf-design/tests/`) |
| `EXPORT_MANIFEST.json` | per-file SHA-256 manifest of the exported review package |

## License and citation

- **Code:** [MIT License](LICENSE).
- **Derived library designs, construct tables, brief, and figures:** dedicated to the public domain under [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/) — see [`LICENSING.md`](LICENSING.md) for full terms and upstream source licenses.
- **Citation:** see [`CITATION.cff`](CITATION.cff) (also available via GitHub's *Cite this repository* button).
