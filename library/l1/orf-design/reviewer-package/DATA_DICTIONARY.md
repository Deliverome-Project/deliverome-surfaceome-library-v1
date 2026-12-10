# Data dictionary: `l1_order_catalog.tsv.gz`

`l1_order_catalog.tsv.gz` is a single flat, plate-ordered table of all **3,341** ordered
constructs (across **2,743** built CDSs, **2,397** human genes, and **35** 96-well plates) for
the Deliverome v1 surface-protein ORF library (order of record `2026-12-09-pre-freeze-i11d`). It is
generated deterministically by [`build_l1_order_catalog.py`](build_l1_order_catalog.py) and every
DNA sequence is verified against `synthesis_compliance.tsv` (`recoded_insert_sha256`) and
`l1_order_inserts_recoded.fasta` (SHA-256 prefix `6b5d93c232fb444f`).

Unpack with `gunzip -k l1_order_catalog.tsv.gz` (or open directly in Python with
`pandas.read_csv("l1_order_catalog.tsv.gz", sep="\t")`).

| Column | Type | Description |
|---|---|---|
| `insert_id` | string | Plate-ordered insert identifier (`l1-i0001`..`l1-i3341`), sorted shortest to longest. |
| `plate` | integer | 96-well synthesis stock plate (`1`..`35`). |
| `well` | string | Column-major 96-well coordinate (`A01`..`H12`). |
| `arm_id` | string | Stable construct arm identifier (`<design_id>-a1`, `-a2`, `-a3`, or `-sn1` for snorkels). |
| `barcode` | string | Assigned 20-nt ViennaRNA- and miRNA-seed-screened construct barcode (`0` `N` bases), stamped into the readout block of `insert_dna` (`l1_barcode_assignments.tsv`). |
| `design_id` | string | Stable member/CDS identifier (`l1-pNNNN`). Multiple arms of an internally tagged CDS share one `design_id`. |
| `gene_symbol` | string | HGNC human gene symbol (shared by human isoforms and mouse/cyno orthologs of that gene). |
| `candidate_set` | enum | `library_reference` (human reference proteoform), `isoform` (human alternate isoform), or `ortholog` (mouse/cyno). |
| `species` | enum | `human`, `mouse`, or `cyno` (*Macaca fascicularis*). |
| `source_key` | string | Candidate key linking back to upstream selection tables (`lib:<GENE>`, `iso:<GENE>:<ID>`, `orth:<SPECIES>:<GENE>:<ID>`). |
| `transcript_or_accession` | string | Source Ensembl transcript ID (`ENST`/`ENSMUST`/`ENSMFAT`) or UniProt accession used to build the CDS. |
| `also_encodes` | string | Additional identical-paralog human gene symbol(s) whose reference protein is 100% identical to this CDS (`;`-separated when >1 paralog shares the protein). |
| `rung` | enum | Tag-placement topology rung: `nterm` (N after SP), `multipass` (N-out >1 TM), `type3` (single-pass N-out no SP), `cterm` (extracellular C-terminus), or `internal` (extracellular loop / snorkel). |
| `placement` | string | Specific placement rule applied (e.g., `native_site`, `igk_swap`, `multipass_igk`, `type3_tag_alone`, `cterm`, `internal_loop`, `snorkel`). |
| `insert_after_residue` | string | 1-based native protein residue after which the 51-aa `GGGGS–SpyTag003–GGGGSGGGGS–P–ALFA–P–GGGGS` cassette is inserted (`1` for residue-1 N-terminal tags; `C-term_snorkel` for appended 106-aa snorkel modules). |
| `n_tm` | integer | Transmembrane helix count predicted by DeepTMHMM 1.0.24 on the exact built native protein. |
| `signal_peptide_aa` | integer | Signal peptide length in residues predicted by DeepTMHMM 1.0.24 (`0` if none). |
| `native_aa` | integer | Native untagged protein length (amino acids, excluding stop). |
| `tagged_aa` | integer | Ordered tagged protein length (amino acids, translated from `insert_dna`, including Igκ leader or snorkel where used). |
| `insert_nt` | integer | Total synthesized DNA insert length in nucleotides (Esp3I shuttle sites, Kozak, tagged ORF, stop+CC pad, T7, JT832 handle, assigned 20-nt barcode, padlock, RT T9A, 10x CS1). |
| `vector_bp` | integer | Total assembled lentiviral plasmid length in base pairs inside destination vector `p0076` (`EF1α–insert–IRES2–PuroR–WPRE`; backbone `8,444 bp` after Esp3I dropout + `insert_nt`). |
| `synthesis_category` | enum | Vendor-calibrated synthesis complexity tier after synonymous recoding (`Low`, `Medium`, `High`; `0` constructs are `Not Accepted`). |
| `codons_recoded` | integer | Number of synonymous codons edited in `synthesis_compliance.py` to clear GC, repeat, or Tn5-ME synthesis thresholds (protein, cassette, and readout block unchanged). |
| `refold_verdict` | string | Legacy ColabFold (`alphafold2_ptm`) binary tag-refold check verdict (`pass` or flagged/dispositioned; all 3,341 constructs refolded). |
| `refold_risk_tier` | enum | Pre-registered 3-tier mechanistic risk classification from [`compute_l1_order_refold_covariates.py`](compute_l1_order_refold_covariates.py): `clean`, `afdb_drift_only` (legacy fail only on AFDB lDDT with `< 5` steric clashes, `< 20` cassette contacts, and zero mechanistic flags), or `clash_or_burial_risk` (`refold_clash_pairs_2p5A >= 5`, `refold_cassette_contact_res >= 20`, epitope RSA `< 0.25`, `>= 5` confident epitope contacts, confident cassette helix, or lost TM1 helix). |
| `refold_mean_plddt` | float | Mean per-residue pLDDT of the ColabFold-predicted tagged protein structure. |
| `refold_clash_pairs_2p5A` | integer | Pre-registered covariate: heavy-atom `< 2.5 Å` cassette–native steric clash residue pairs (excluding covalent junction ±1; benchmark AUROC `0.71` vs. known failures / `0.82` vs. buried cores; `14.6×` failure enrichment at `>= 8`). |
| `refold_clash_cassette_res_2p5A` | integer | Number of distinct 51-aa cassette residues involved in `< 2.5 Å` heavy-atom steric clashes with native protein residues. |
| `refold_cassette_contact_res` | integer | Pre-registered covariate: distinct cassette residues within `4.5 Å` heavy-atom contact of native residues `> 4` aa from the insertion junction (benchmark AUROC `0.75` vs. known failures / `0.87` vs. buried cores). |
| `refold_epitope_confident_contact_res` | integer | Distinct SpyTag003 or ALFA epitope residues confidently packed (`PAE < 10 Å`, `pLDDT >= 50`) onto the native domain (`>= 5` triggers a mechanistic flag). |
| `refold_min_epitope_rsa` | float | Minimum relative solvent-accessible surface area (`min(spytag003_rsa, alfa_rsa)`) across the two epitopes (`< 0.25` triggers a burial flag). |
| `refold_spytag003_min_dist_to_tm_A` | float | Minimum heavy-atom distance (Å) from SpyTag003 to any DeepTMHMM v1 native transmembrane (`M`) helix residue in the ColabFold model (blank for 0-TM GPI/secreted proteins). Tracks juxtamembrane steric occlusion of SpyCatcher003 capture. |
| `refold_alfa_min_dist_to_tm_A` | float | Minimum heavy-atom distance (Å) from the ALFA epitope (`SRLEEELRRRLTE`) to any DeepTMHMM v1 native TM helix residue (blank for 0-TM proteins). |
| `refold_spytag003_z_above_bilayer_A` | float | Mean SpyTag003 Cα height (Å) above the predicted outer leaflet (`median TM Cα projection + 15 Å` along the directed `I → O` TM-helix bundle axis; blank for 0-TM proteins; negative values on long disordered N-tails reflect vacuum AF2 tail looping past the bilayer plane). |
| `refold_alfa_z_above_bilayer_A` | float | Mean ALFA Cα height (Å) above the predicted outer leaflet along the same directed `I → O` TM-helix bundle axis (blank for 0-TM proteins). |
| `refold_lddt_confident` | float | Global Cα lDDT over confident (`pLDDT >= 70`) native residues compared against the untagged reference structure. |
| `refold_lddt_site` | float | Local Cα lDDT over confident native residues within `±15 aa` of the insertion site (blank if no confident native residues lie within ±15 aa). |
| `refold_native_ref_kind` | enum | Reference structure used for lDDT comparison: `afdb`, `own_untagged` (matched ColabFold), or `s3_colabfold`. |
| `shed_risk` | string | Extracellular proteolytic shedding annotation from UniProt/literature curation (`none` or risk label). |
| `decided_by` | string | Provenance label naming the rule, session, or human decision maker for this construct's placement. |
| `reason` | string | Human-readable rationale for the construct's placement, leader swap, or disposition. |
| `insert_sha256` | hex | SHA-256 digest of `insert_dna`, matching `synthesis_compliance.tsv` (`recoded_insert_sha256`). |
| `tagged_protein_aa` | string | Complete amino acid sequence encoded by `insert_dna`. |
| `insert_dna` | string | Complete synthesis-ready DNA insert sequence (uppercase A/C/G/T only, with its assigned ViennaRNA-screened 20-nt barcode stamped into the readout slot; `0` `N` bases). |
