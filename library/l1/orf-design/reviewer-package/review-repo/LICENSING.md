# Data & Code Licensing

This repository (`deliverome-surfaceome-library-v1`) publishes the Deliverome v1 surface-protein ORF library design, scripts, and small derived tables alongside pinned provenance for every upstream dataset used to build and audit the library.

- **Code** (Python scripts, library utilities, tests, and workflow definitions): licensed under the **MIT License** (see [`LICENSE`](LICENSE)).
- **Derived library designs, tables, sequences, brief, and figures** created by Deliverome Bio, Inc.: dedicated to the public domain under **[CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/)**, to the extent we hold rights in them. Please still cite the repository using [`CITATION.cff`](CITATION.cff) when using these designs in published work.

Every input file has one declared home in [`data_locations.tsv`](library/l1/orf-design/reviewer-package/data_locations.tsv), checked by automated tests:

- **Public Cloudflare R2 bucket** (`home=public_r2`, `https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/`): unmodified files from public releases whose upstream terms explicitly permit redistribution (2,960 bundle files + UCSC Xena Toil RSEM, 4.86 GB total; exact direct HTTPS URL in the `location` column of `data_locations.tsv`).
- **Release tarballs** (`home=private_release`, attached to the GitHub bundle release and archived on Zenodo): internal predictions/records, historical replay snapshots, and third-party datasets whose redistribution terms are non-commercial, restricted, or not independently verified for standalone public R2 mirroring (679 files, 1.78 GB). Derived design tables and scripts live in this repository under `library/l1/`.

## Per-source licensing & redistribution table

| Source | Used for | Upstream license / terms | Public R2 / repo status | Attribution |
|---|---|---|---|---|
| **AlphaFold DB (v6)** | 3D monomeric structures, pLDDT, RSA, TMDET placement | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Mirrored on **public R2** (`external/alphafold-db/v6/`) | Jumper et al. 2021; Varadi et al. 2022; Fleming et al. 2025 |
| **Human Protein Atlas (HPA v23)** | Expression gate (GTEx/HPA/TCGA table) & baseline cell-line checks | [CC BY 4.0](https://www.proteinatlas.org/about/licence) | Mirrored on **public R2** (`external/hpa/v23/`) | Human Protein Atlas (Uhlén et al. 2015; Thul et al. 2017; proteinatlas.org) |
| **Accessible Surfaceome (release 1.3.0)** | Candidate surfaceome universe, LLM-curated co-receptor/localization/accessibility catalog | [CC0](https://zenodo.org/) (Zenodo release) | Mirrored on **public R2** (`external/accessible-surfaceome/release-1.3.0/`) | Deliverome Accessible Surfaceome (see upstream `LICENSING.md`) |
| **Ensembl (releases 115, 116 & Compara)** | Canonical transcripts, MANE Select, isoforms, mouse/cyno orthologs | Open (EMBL-EBI terms: no additional restrictions on redistribution) | Mirrored on **public R2** (`external/ensembl/`) | EMBL-EBI / Ensembl (Howe et al. 2024; Vilella et al. 2009) |
| **UniProtKB (2026_03)** | Sequences, signal peptides, disulfides, N-glycans, functional sites, isoforms | [CC BY 4.0](https://www.uniprot.org/help/license) / EMBL-EBI open | Mirrored on **public R2** (`external/uniprot/`) | UniProt Consortium |
| **Pfam (39.0)** | Domain/family membership for ortholog correspondence and fold checks | [CC0](https://www.ebi.ac.uk/interpro/about/pfam/) / EMBL-EBI open | Mirrored on **public R2** (`external/pfam/39.0/`, including `Pfam-A.hmm.gz`, 658 MB, exact SHA-256 verified) | EMBL-EBI / Pfam (Mistry et al. 2021) |
| **APPRIS (v50, e115/e116)** | Principal isoform ranking and TRIFID scores | [CC BY-NC-ND 4.0](https://github.com/appris/appris/blob/master/LICENSE.md) (unmodified non-commercial redistribution with attribution) | Unmodified upstream files on **public R2** (`external/appris/`) | Rodriguez et al. 2022 (`appris.bioinfo.cnio.es`) |
| **ARCHS4 (v2.5)** | 42-line screening panel consensus expression (co-receptor gate) | Open academic/non-commercial RNA-seq resource ([archs4.org](https://archs4.org/)); raw redistribution terms not cleared for public R2 | Sample manifest (`retained_samples_archs4.tsv`) in **this repo**; derived consensus parquet in **release tarballs** only; reproducible from `archs4.org` | Lachmann et al. 2018, *Nat. Commun.* (PMID 29636450) |
| **GTEx (v10 median TPM)** | Expression gate (tissue median TPM) | Open-access summary data via [GTEx Portal](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression) (citation requested) | Mirrored on **public R2** (`external/gtex/v10/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz`, exact SHA-256 verified) | GTEx Consortium 2020, *Science* (PMID 32913098) |
| **UCSC Xena TCGA+GTEx (Toil RSEM)** | Expression gate (tumor & normal cohort TPM, 1.32 GB) | Publicly downloadable via [UCSC Xena](https://xenabrowser.net/datapages/?dataset=TcgaTargetGtex_rsem_gene_tpm&host=https%3A%2F%2Ftoil.xenahubs.net) | Mirrored on **public R2** (`external/tcga-target-gtex-toil/2026-08-26/TcgaTargetGtex_rsem_gene_tpm.gz`, 1.32 GB, exact SHA-256 verified); compiled per-gene summary table in **release tarballs** (`s3/external/expression-tpm/`) | Vivian et al. 2017, *Nat. Biotechnol.* |
| **RCSB PDB (biological assemblies)** | Experimental homomer & heteromer interface vetting (`≤ 5.0 Å`) | [CC0 1.0](https://www.rcsb.org/pages/usage-policy) | Derived contact tables only (`l1_homomer_contacts.tsv.gz`) | Berman et al. 2000; RCSB PDB |
| **Schweke homo-oligomer atlas** | Predicted homomer interface vetting (secondary to PDB) | [CC BY 4.0](https://figshare.com/s/af3c1d5969f7468f2caa) (figshare) | Derived contact tables only | Schweke et al. 2024, *Cell* (PMID 38325096) |
| **TargetScanHuman (8.0)** | Conserved human miRNA seed screening in barcodes | Free for academic/non-profit use ([targetscan.org/vert_80](https://www.targetscan.org/vert_80/)) | Derived seed-site list (`mirna_seed_sites.tsv`) in repo | McGeary et al. 2019, *Science* (PMID 31806698) |
| **PeptideAtlas (Build 607)** | Isoform proteomics evidence | [CC BY-NC 4.0](https://peptideatlas.org/) | Small derived summaries in repo; raw build kept in **release tarballs** (not on public R2) | Deutsch et al. / PeptideAtlas |
| **DeepTMHMM (v1.0.24) & SignalP 6** | Membrane topology & signal-peptide cleavage prediction | DTU Health Tech academic licences | Derived predictions only (tools/weights not redistributed) | Hallgren et al. 2022; Teufel et al. 2022 |
| **ProDomino & ColabFold** | Internal loop insertion scoring & tagged-construct structure validation | Upstream open-source / model licences (see `PROVENANCE_VERSIONS.md`) | Derived scores & structure predictions only (tagged models hosted on viewer R2 bucket) | ProDomino; Mirdita et al. 2022 |
| **GENCODE Ribo-seq, OpenProt, TopDB, Tedman et al.** | Isoform/topology/GPCR reference checks | No confirmed permissive redistribution licence | Kept in **release tarballs** only (not on public R2) | Respective upstream authors (cited in `BRIEF.md`) |

## Before adding a new file to public R2

1. Confirm the upstream licence explicitly permits redistribution of the unmodified file (or check with the team for CC BY-NC-ND / non-commercial exceptions).
2. Add the source pattern and exact licence string to `PUBLIC_SOURCES` in [`public_data.py`](library/l1/orf-design/reviewer-package/public_data.py), regenerate `data_locations.tsv`, and update this table.
