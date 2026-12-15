# The Deliverome v1 surface-protein ORF library: design brief for external review

Library design and computational pipeline by [Becca Carlson](https://www.linkedin.com/in/beccajcarlson); experimental validation, design input, and brief review and editing by [Brenna Remick](https://www.linkedin.com/in/brenna-remick-phd-91b185144) and [Maria ter Weele](https://www.linkedin.com/in/maria-ter-weele). Questions? Contact [becca@deliverome.org](mailto:becca@deliverome.org).

> **Authoring note:** We used AI coding and writing agents extensively to draft the prose and analysis pipelines for this design brief; the Deliverome team directed the library design and reviewed and verified every biological judgment and conclusion.

### Changelog

- **2026-12-15 (isoform & ortholog quality cleanup)** ([PR #69](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/69); building on [PR #67](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/67)): Audited all **2,800** active CDSs against pinned Ensembl 115 GTF annotations, CCDS, UniProtKB/Swiss-Prot, and *Macaca mulatta* RefSeq (`library_reference` and `giant_truncation` had **0** `havana_tagene` or hidden defects), and built a permanent offline CI gate ([`audit_isoform_quality.py`](../audit_isoform_quality.py)) plus a *M. mulatta* RefSeq fallback in [`audit_ortholog_quality.py`](../audit_ortholog_quality.py). Replaced **37** low-confidence or broken human isoforms (**31** `havana_tagene` `prediction_only` uncurated micro-indels/artifacts including TM-deleting `ATP1B3`, **3** broken `ensembl_only` multipass truncations `HCN1`/`SLC6A15`/`TMEM182`, and **3** uncurated micro-indels `TNFSF12`/`ITGB1`/`ADAM33`) with **37** UniProtKB/Swiss-Prot + CCDS-backed isoforms (`100%` UniProt `both`, `100%` CCDS, exact 8-stratum match; raising isoform-panel CCDS coverage `62.7% → 86.7%`, UniProt coverage `58.7% → 83.3%`, and unique genes `132 → 139`), and replaced cynomolgus `LYPD2` (missing 5-aa `VYPFQ` in the LU domain vs. *M. mulatta* RefSeq `XP_015001597.1`) with intact cynomolgus [`LY6K`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3461) (`XP_005564243.2`, bringing cynomolgus orthologs to **100/100** PASS). All **38** replacement members (**44** constructs; **3,360** constructs / **2,800** built CDSs / **35** exact full plates / **176** snorkels / **0** Not Accepted unchanged) passed DeepTMHMM v1, SignalP 6.0, 3D extracellular orientation (`11/11` loops `+12.9` to `+47.6 Å`), and matched native/tagged ColabFold 1.6.2 refolding (`44/44` PASS). See [Section 6](#6-isoforms-and-orthologs).
- **2026-12-15** ([PR #67](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/67); prompted by feedback from [Cameron Gardner](https://www.linkedin.com/in/camerongardner), who spotted an Ensembl exon-16 deletion in cynomolgus `TFRC` [`l1-p2617`]): Built a reusable multi-database ortholog quality audit ([`audit_ortholog_quality.py`](../audit_ortholog_quality.py)) cross-checking all 200 active mouse and cynomolgus orthologs against human L1 references, UniProt functional annotations, NCBI RefSeq isoforms, and mouse Swiss-Prot, and repaired **15** broken or suboptimal Ensembl gene models in place via NCBI RefSeq (**12** cynomolgus + **3** mouse; **3,360** constructs / **2,800** built CDSs / **35** full plates unchanged, **0** broken orthologs remaining in [`ortholog_quality_audit.tsv`](../ortholog_quality_audit.tsv)). Issues caught and fixed included disulfide-destroying ectodomain exon skips (cyno [`TFRC`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2617) −28 aa losing `Cys556–Cys558`, cyno [`MRC2`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3004) −41 aa losing `Cys618–Cys635`), transmembrane-helix deletions (cyno [`TMEM67`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3297) −33 aa deleting TM2, cyno [`MPIG6B`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2587) −24 aa truncating TM1, relocated to `@25`), internal exon skips, insertions, frameshifts, and spurious extensions (cyno [`PCDH9`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3011) −34 aa, cyno [`BEST4`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3358) C-terminal frameshift / +16 aa insertion / +24 aa N-extension trimmed to native Met25 `@270`, cyno [`GGT7`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2943) +17 aa, cyno [`ADGRL3`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2933) −15 aa, cyno [`GDPD2`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3356) +30 aa N-extension `@414`, cyno [`IL9R`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2951) aberrant N-terminus + internal gaps replaced with Igκ `1–43` `@45`, cyno [`FLT4`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3296) +47 aa Ig2 insertion trimmed to Met132, cyno [`GPNMB`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2945) +13 aa splice mismatch; mouse [`NCAM1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3090) −36 aa FN3-2 exon skip, mouse [`CACHD1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3067) −21 aa exon skip, mouse [`IL17RC`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3038) +17 aa insertion). All **15/15** new builds passed DeepTMHMM v1, SignalP 6.0 (`11/11` N-after-SP), 3D extracellular orientation (`BEST4` `+34.7 Å`, `GDPD2` `+40.2 Å`), and matched native/tagged ColabFold 1.6.2 refolding (`15/15` PASS, `0` epitope contacts). See [Section 6](#6-isoforms-and-orthologs).
- **2026-12-13** ([PR #61](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/61); prompted by feedback from [Josh Tycko](https://joshtycko.com/)): Added **26** oversized-gene constructs across **24** human genes (26/26 passing DeepTMHMM v1, SignalP 6.0, and ColabFold): **3** borderline full-length rescues (`SIGLEC1` 5,130 nt, `LY75` 5,169 nt, and epithelial `ITGB4` Beta-4A 5,259 nt) plus **23** pure-ectodomain truncations / natural isoforms across **21** giant receptors with intact transmembrane and cytoplasmic tails (`IGF2R`, `LRP1` [`mLRP2`, `mLRP4`], `LRP1B`, `LRP2`, `LRP4`, `SORL1`, `STAB1` [`N-term`, `C-term`], `STAB2`, `MUC4`, `MUC16`, `MUC17`, `NOTCH1`, `NOTCH2`, `NOTCH3`, `NOTCH4`, `CSPG4`, `CSMD1`, `FAT1`, `MEGF8`, `PTPRB`, `PTPRZ1`). See the [December 13 oversized-gene addendum](#4-genes-from-the-surfaceome-universe-to-2452-candidates).
- **2026-12-12/13** ([PR #60](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/60) & [PR #61](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/pull/61)): Added **23** deterministic surface-proteomics & endolysosomal-cycler rescues (**34** constructs, 34/34 passing QC — including `KIAA0319L` [AAVR], `CACNA2D2`, and endolysosomal cyclers `LAMP1`, `LAMP2`, `LAMP3`, `CD63`, `SCARB2`, `TMEM106B`, `P2RX4`, `CD68`, uniformly excluding Golgi/lysosomal enzymes and transporters), added **8** targeted known therapeutic/delivery additions (**8** constructs, 8/8 passing QC: `ACP3` TM-PAP, `PMEL`, `EREG`, `RNF128`, `TYRP1`, `EDAR`, `TMEM25`, `GPR37`), and kept a single best internal-loop site (retaining paired C-terminal snorkels) for isoforms and orthologs (−49 redundant `loop_2`/`loop_3` arms). Together with the oversized-gene additions above, v1 lands at **2,452** human genes (`2,397 → 2,452`), **2,800** built CDSs (`2,743 → 2,800`), and **3,360** constructs (`3,341 → 3,360`) — **35 exact full 96-well plates** (`0` spare wells). See the [December 12/13 rescue & therapeutic addendum](#4-genes-from-the-surfaceome-universe-to-2452-candidates).

The Deliverome **v1 surface-protein ORF library** (**L1** in construct IDs and tables) is a pooled, barcoded lentiviral library of human cell-surface protein coding sequences (CDSs) — plus stratified human isoform and mouse/cynomolgus ortholog panels — each carrying an extracellular 51-aa dual-epitope tag (N-terminus, C-terminus, or extracellular loop). The library is not yet ordered. We are building v1 as an open **community resource** for academia and industry, and working with Addgene to deposit both the pooled library and individual plasmids.

### Quick start for reviewers: how to inspect plasmids, sequences, and leave feedback

> **Review deadline: January 15, 2027.** We are awarding **\$500 each to the three most useful reviews** across **all valid review channels**: construct-level verdicts on the interactive viewer ([surfaceome.deliverome.org/v1-review/](https://surfaceome.deliverome.org/v1-review/)), inline comments on this review page (highlight any text, no account needed), [GitHub issues](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/issues), or emails to [becca@deliverome.org](mailto:becca@deliverome.org).

| What you want to inspect | Where to find it |
|---|---|
| **Interactive 3D viewer & construct-level comments** *(no account needed)* | **[surfaceome.deliverome.org/v1-review/](https://surfaceome.deliverome.org/v1-review/)** — every protein name and L1 design ID in the rendered brief links directly to its viewer page: tag site(s) and alternatives, 3D native vs. tagged ColabFold models, topology & signal-peptide checks, contact sites, and public **site rationales and web-verified LLM literature reviews** (verdict, assessment, refold metrics, and PMIDs inside each site card's `Details, scores & citations` drawer; previewed below). Click any construct, enter your name, pick a verdict (*Site looks right*, *Concern*, or *Suggest another site* by residue or 3D click), and submit. |
| **Full list of plasmids, constructs & sequences** | Full per-construct table (3,360 constructs, assigned 20-nt barcodes, sequences, tag sites, plate layout, refold metrics): [`l1_order_catalog.tsv.gz`](l1_order_catalog.tsv.gz) · Assigned 20-nt barcodes: [`l1_barcode_assignments.tsv`](../l1_barcode_assignments.tsv) · [LLM literature-review ledger](r3_agent_review_public.tsv) · Synthesis-ready DNA FASTA & code: [GitHub review repository](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1) ([latest release](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/latest)) · Full circular plasmid FASTA & GenBank maps (in `p0076`): [full-vectors-2026-12-15-r2](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/tag/full-vectors-2026-12-15-r2) ([`build_full_vectors.py`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/blob/main/library/l1/orf-design/build_full_vectors.py)) · Permanent open-access Zenodo archives: [code & review repo (`10.5281/zenodo.24570263`)](https://doi.org/10.5281/zenodo.24570263) + [standalone full-reproducibility input bundle (`10.5281/zenodo.24910923`)](https://doi.org/10.5281/zenodo.24910923) · Destination backbone GenBank map: [EF1α backbone GenBank map](../p0076_EF1a_IRES_puro_backbone.gb) · Example full vector map (`AXL`, barcoded): [`l1_example_AXL_ires_puro.gb`](../l1_example_AXL_ires_puro.gb) |
| **4 key open decisions before ordering** | Jump straight to [Decisions we would like reviewers to weigh in on](#decisions-we-would-like-reviewers-to-weigh-in-on) below |
| **Glossary of key terms** | Plain-language definitions of technical terms used across the brief (`snorkel`, `Igκ leader`, `IRES2`, `domestication`, `pLDDT`, `ProDomino`, topology classes, etc.) — see [Glossary of key terms](#glossary-of-key-terms) before [Key references](#key-references). |

![Interactive v1-review viewer showing MS4A1 (CD20)](figures/v1_review_viewer_preview.png)

*Interactive viewer preview ([surfaceome.deliverome.org/v1-review/](https://surfaceome.deliverome.org/v1-review/?m=l1-p1249), showing `MS4A1`/CD20, `l1-p1249`). Search or filter all 2,800 members, toggle or overlay tagged ColabFold refolds against native 3D structures, inspect PDB/literature contacts, validated tag sites, alternative loops, FASTA sequences, and each site card's assessment, refold QC metrics, and `Details, scores & citations` drawer (including PMIDs), or click any residue on the topology bar or 3D structure to submit a verdict.*

Every number in this brief is computed directly from the library's tables ([`brief_numbers.py`](brief_numbers.py)) and verified offline from pinned inputs ([section 11](#11-reproducibility-and-provenance)).

## Executive summary

We designed v1 as a single pooled lentiviral library to support multiple readouts from the same integrated constructs: near-term surface display and internalization screens across cell lines, medium-term trafficking and delivery assays, and downstream optical pooled screening (in situ sequencing) or 10x Genomics Feature Barcoding.

This brief is organized vector-first: construct, readout, and barcode swapping ([sections 1–3](#1-the-library-construct-and-vector)); gene curation, panels, tag placement, and structural QC ([sections 4–8](#4-genes-from-the-surfaceome-universe-to-2452-candidates)); and synthesis, pooling, and reproducibility ([sections 9–11](#9-domestication-synthesis-compliance-and-linker-diversification)).

| Topic | Summary | Section |
|---|---|---|
| **Construct & vector** | **3,360** lentiviral constructs across **2,800** proteins, each carrying an extracellular dual-epitope tag (`SpyTag003–ALFA`; 1×/`2× ALFA` under pilot test) in our [EF1α backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) (`EF1α–insert–IRES2–PuroR`, single transcript; `EF1α` vs. `EFS` open). | [Section 1](#1-the-library-construct-and-vector) |
| **Barcodes & readout** | Unique 20-nt error-correcting barcodes flanked by handles for bulk sequencing, optical pooled screening (T7/ISS), and a 10x Genomics capture sequence. | [Section 2](#2-the-barcode-and-readout-region-and-the-assays-it-could-support) |
| **Barcode swapping** | Per-construct diversified `GGGGS` linkers, **20 synonymous tag variants** each for `SpyTag003` (≤ 14 nt shared) and `P-ALFA-P` (≤ 11 nt), and diversified C-terminal [*snorkels*](#glossary-of-key-terms) limit lentiviral template switching (modeled upper bound: **2.5%** [2.47%] wrong-protein integrants, **2.6%** [2.58%] including signal-peptide swaps; 2.37% median per-barcode impurity). | [Section 3](#3-barcode-swapping-in-the-pool), [Section 9](#9-domestication-synthesis-compliance-and-linker-diversification) |
| **Gene selection** | **2,452** human surface genes: 2,431 full-length genes (2,164 core, 118 little-studied UniProt, 85 screen-validated GPCRs, 12 overexpression-displayed, 41 recurring [intact-cell surface proteomics](https://surfaceome.deliverome.org/surface-proteomics/) & endolysosomal-cycler rescues, 8 targeted known therapeutic/delivery additions, and 3 borderline > 5 kb rescues: `SIGLEC1`, `LY75`, `ITGB4`) plus **21** oversized (> 5 kb) genes represented by 23 pure-ectodomain truncations. | [Section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates) |
| **Proteoforms & panels** | **2,427** unique human reference CDSs across **2,431** full-length genes (4 paralog duplicates) + **23** pure-ectodomain truncations across **21** giant genes, plus **150** human isoforms (139 genes) and **200** mouse/cynomolgus orthologs (100 each) stratified across all six membrane classes = **2,800** total CDSs. | [Section 5](#5-proteoforms-one-reference-protein-per-gene), [Section 6](#6-isoforms-and-orthologs) |
| **Tag placement** | We place tags extracellularly as predicted by [DeepTMHMM v1](https://doi.org/10.1101/2022.04.08.487609): N-terminus after a native or murine [Igκ signal peptide](#glossary-of-key-terms) (1,957: 1,358 N-after-SP, 558 multipass res-1, 41 Type III), C-terminus/stalk/furin (217), or 1–3 extracellular loops ± a C-terminal [*snorkel*](#glossary-of-key-terms) (626; 1,010 loops + 176 snorkels, ≤ 3 constructs/protein). | [Section 7](#7-tag-placement-topology-and-placement-rules) |
| **Loop ranking & QC** | Loop sites are ranked by local AlphaFold flexibility (low pLDDT) and [ProDomino](https://pubmed.ncbi.nlm.nih.gov/40759748/), filtered against membrane, disulfide, glycan, ligand, and homomer interfaces, and audited across 1,376 challenging CDSs (including baseline internal-loop CDSs) by web-verified LLM literature assessment. Every construct is refolded with [ColabFold](https://pubmed.ncbi.nlm.nih.gov/35637307/) against its native structure (3,247 / 3,360 [96.6%] show no predicted fold disruption, epitope burial, or tag clash; the 113 flagged constructs are still built and annotated for downstream QC). | [Section 8](#8-internal-site-ranking-refold-validation-and-construct-qc) |
| **Synthesis & codons** | Native human codons kept throughout, with synonymous edits only for Type IIS cloning sites, native internal poly(A)+DSE signals, and severe synthesis blockers. | [Section 9](#9-domestication-synthesis-compliance-and-linker-diversification) |
| **Ordering & pooling** | **35** exact full length-sorted 96-well plates; plasmids will be pooled directly from stock plates (2 subpools/plate) using a **3-plasmid** titer ladder to set length-weighted pooling volumes. | [Section 10](#10-how-the-library-is-ordered) |
| **Reproducibility** | Every sequence, tag site, and figure is generated deterministically from pinned files in our public GitHub repo and open data archive. | [Section 11](#11-reproducibility-and-provenance) |

## Decisions we would like reviewers to weigh in on

| Question | Why it matters | How we're addressing it |
|---|---|---|
| **1. Promoter: EF1α (current default) vs. EFS**, with IRES2–PuroR selection ([section 1](#the-vector-backbone-promoter-and-selection-marker)). | On TfR1 across three cell lines, our default **EF1α** [backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) gives ~1.5–2.4× brighter SpyCatcher signal and more Spy+ cells, whereas EFS gives ~6–13 percentage points higher internalization and a 967-bp shorter viral genome. Within EF1α wells, TfR1 internalization is flat across expression quintiles (top vs. lower expression quintiles), and we can FACS-gate out top expressors if overexpression perturbs specific receptors. | Our ongoing broader pilot across receptor classes in direct `IRES2–PuroR` (EF1α vs. EFS), plus your experience trading higher expression against overexpression artifacts in trafficking/internalization screens. |
| **2. Tag design: dual SpyTag003–ALFA (current design) vs. `1× ALFA` or `2× ALFA`** ([section 1](#the-construct)). | In our current 51-aa dual SpyTag003–ALFA tag, SpyTag003 is dim in internal loops, while DogTag is known to be dim at protein termini. Switching to 1× or tandem `2× ALFA` would give bright nanobody staining at both termini and internal loops using a mix of cleavable (`ALFAnb-SS`) and non-cleavable anti-ALFA nanobodies, at the cost of some signal dimming since both nanobodies compete for the same epitope. | Our **ongoing** head-to-head pilot testing `SpyTag003–ALFA`, `1× ALFA`, and `2× ALFA` across terminal and loop-tagged receptors (including 70/30 and 50/50 mixes of cleavable `ALFAnb-SS` and non-cleavable anti-ALFA nanobodies), plus your experience with ALFA-only vs. dual SpyTag/ALFA display and internalization readouts. |
| **3. Internal loop-site selection & snorkel strategy (≤ 3 constructs/protein)** ([section 7](#5-internal-loops-and-snorkels-626-built-cdss), [section 8](#2-internal-loop-site-selection)). | For the 626 proteins without an accessible terminus, we tag 1–3 ranked extracellular loops (1,010 loop constructs; single best loop for isoforms and orthologs). We score sites with ProDomino and low AlphaFold pLDDT after excluding membrane-proximal regions, disulfides, N-glycans, functional sites, and homomer interfaces, and check every construct by ColabFold refolding. For cytoplasmic-C multipass proteins whose best loop is short, close to a TM helix, low-scoring, or homomer-constrained, we pair 1–2 loops with a C-terminal *snorkel* ([Brown et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24023844/); 176 constructs). | Your experience tagging multipass extracellular loops vs. C-terminal snorkels, whether our ProDomino/structural scoring, interface vetoes, and snorkel criteria make sense, and any protein families where you would prefer a specific loop or snorkel override via the [v1-review viewer](https://surfaceome.deliverome.org/v1-review/). |
| **4. Murine Igκ signal peptide on 885 of 2,800 built CDSs (31.6%)** ([section 7](#7-tag-placement-topology-and-placement-rules)). | **1,915** built proteins (68.4%) keep their native sequence; **885** (31.6%) use the cleaved murine Igκ leader across three groups: (1) all **558** leader-free extracellular-N multipass proteins (500 GPCRs, 58 others), (2) **38/41** single-pass type III proteins (leaving 3 dual-topology dimers leader-free), and (3) **289/1,358** native-SP proteins where native cleavage is weak or lost after tagging, a multipass N-tail is short (≤ 50 aa), or replacing the native leader/propeptide with Igκ avoids disrupting an N-terminal disulfide, N-glycan sequon, or pseudo-SP (all gene lists in [`igk_lists/`](igk_lists/README.md)). | Whether murine Igκ should be the default on all leader-free extracellular-N multipass and non-dual-topology type III proteins, and whether SignalP re-prediction plus the ≤ 50 aa multipass N-tail filter cleanly capture native-SP cleavage risk. |

## 1. The library, construct, and vector

### What is in the library

The v1 library contains **3,360** constructs across all **2,800** active proteins (one plasmid per construct). All **2,174** terminally tagged proteins get 1 construct (1,358 N-after-SP, 558 multipass residue-1, 41 Type III, and 217 C-terminal/stalk/furin). The **626** internally tagged proteins get **1–3 constructs** each (**1,186** constructs total: **1,010** extracellular-loop sites and **176** C-terminal *snorkels*, [Brown et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24023844/)). Of those 626, **231** get 1 construct where a single loop leads (including single-loop isoforms and orthologs); the other **395** get 2–3 constructs (**955** total) when a second loop scores within 10%, no loop clears the published-site median, the top loop is short (≤ 20 aa) or cramped against a TM helix or homomer interface (adding a longer-loop rescue or C-terminal snorkel), or we include a published loop site as a backup ([section 7](#7-tag-placement-topology-and-placement-rules), [section 8](#8-internal-site-ranking-refold-validation-and-construct-qc)).

**Size.** CDSs span 186–5,259 nt (shortest is `CD52`, a 61-aa GPI protein; four built full-length CDSs slightly exceed the 5,000-nt cap — `SIGLEC1` 5,130 nt, `NRXN2` α 5,139 nt, `LY75` 5,169 nt, and epithelial `ITGB4` Beta-4A 5,259 nt — alongside 23 pure-ectodomain truncations of giant genes under 5,000 nt; Figure 1, [section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates)). Adding the 153-nt tag (and the Igκ leader where used) and the constant 158 nt of Esp3I sites, Kozak, barcode, and readout block (Figure 2) gives a median full insert of 1,775 nt (497–5,570; [`l1_insert_lengths.py`](../l1_insert_lengths.py), [`l1_order_plan.tsv`](l1_order_plan.tsv); 108 inserts exceed 4,300 nt). In our current `EF1α` [backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) (8,639 bp), assembled plasmids span **8,941–14,014 bp** and unspliced packaged lentiviral genomes span **5.6–10.6 kb** ([section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates)).

![What v1 is made of](figures/l1_candidate_sets.png)

*Figure 1. Library composition and native CDS length distribution by candidate set (2,800 CDSs). (A) Counts split by human reference (2,427), giant-gene ectodomain truncations (23), human isoforms (150), mouse orthologs (100), and cynomolgus orthologs (100). (B) Native CDS length distributions (violin, interquartile bar, and median dot; dashed line marks the 5.0 kb ORF cap). Data: [`l1_tag_paths.tsv`](../l1_tag_paths.tsv); script: [`brief_numbers.py`](brief_numbers.py).*

### The construct

![The L1 construct](figures/l1_orf_construct.png)

*Figure 2. Top (not to scale): barcoded insert between Esp3I sites showing the three tag positions, `stop + 2-nt CC pad`, and readout block (sense T7 promoter, `JT-832` handle, 20-nt barcode, `lentiGuide-BC` padlock arm, `T9A` RT site, and 10x CS1; [section 2](#2-the-barcode-and-readout-region-and-the-assays-it-could-support)). Bottom (to scale, cPPT to 3′ LTR): `AXL` in our default `EF1α` backbone vector (`EF1α–insert–IRES2–PuroR`; [`l1_example_AXL_ires_puro.gb`](../l1_example_AXL_ires_puro.gb), 11,440 bp; archived SV40-puro map [`l1_example_AXL_sv40_puro.gb`](../l1_example_AXL_sv40_puro.gb)). Generated by [`plot_l1_construct_schematic.py`](../plot_l1_construct_schematic.py).*

Each construct inserts a 51-aa dual-epitope tag (`GGGGS`–SpyTag003–`GGGGSGGGGS`–`P`–ALFA–`P`–`GGGGS`; [Keeble et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31822621/); [Götzke et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31562305/)) into an extracellular region of the protein, followed by a stop codon and a 3′ barcode and readout block (Figure 2). Although this extracellular tag and barcode architecture is flexible for diverse pooled surface-protein screens (e.g., surface presentation and trafficking), the first assay we have optimized is a ratiometric internalization screen (Figure 3): SpyCatcher binds SpyTag003 covalently to normalize for expression, while a disulfide-linked anti-ALFA nanobody conjugate (`ALFAnb-SS-fluor`) labels the same protein so membrane-impermeant TCEP strips fluorophore from surface-bound complexes, leaving internalized signal intact.

**Tag design under active review (SpyTag003–ALFA vs. 1×/2× ALFA; [Open decision 2](#decisions-we-would-like-reviewers-to-weigh-in-on)).** Because SpyTag003 is dim in internal loops and DogTag ([Keeble et al., 2022](https://pubmed.ncbi.nlm.nih.gov/34324879/)) is known to be dim at termini, we are piloting 1× and 2× ALFA tags before ordering. An ALFA-only tag would give bright detection at both termini and internal loops, using a mix (e.g., 70/30 or 50/50) of TCEP-cleavable (`ALFAnb-SS`) and non-cleavable anti-ALFA nanobodies for ratiometric internalization readouts — at the cost of some signal dimming because both nanobodies compete for the same ALFA epitope.

![The internalization assay](../../../../library/l1/figures/figures/fro_internalization_assay.png)

*Figure 3. Ratiometric internalization assay. SpyCatcher labels every tagged protein; after uptake at 37 °C, membrane-impermeant TCEP (reducing agent) cleaves the disulfide-linked fluorophore off surface-bound anti-ALFA nanobody. Remaining ALFA signal normalized to SpyCatcher reports internalization; we sort cells on this ratio and sequence their barcodes. Generated by [`fig_internalization_assay.py`](../../../../library/l1/figures/fig_internalization_assay.py).*

### The vector: backbone, promoter and selection marker

**Backbone.** Our `EF1α` [backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) (8,639 bp; [EFS counterpart](../p0039_EFS_IRES_puro_backbone.gb)) is derived from pAG Lenti CMV Empty Puro ([Addgene #236083](https://www.addgene.org/236083/); [vector-design record](../../vector-design/README.md)). We removed all five `Esp3I`/`BbsI` sites, replaced `CMV` with the 1,179-bp `EF1α` promoter (948-bp intron A), and coupled `PuroR` via Fragmid's domesticated `IRES2_v1`; each insert replaces a 195-bp stuffer after `EF1α`.

**EF1α vs. EFS ([Open decision 1](#decisions-we-would-like-reviewers-to-weigh-in-on)).** We compared promoters driving the `TFRC–SpyTag003–ALFA–barcode–IRES2–mScarlet3–P2A–PuroR` cassette across four cell types at 72 h pre-selection (Figure 4A), dropping PGK as consistently dimmest (0.29–0.64× EFS). Post-selection, we measured surface display and internalization across HEK293T, K562, and Nalm-6 (30 min dual labeling at 4 °C or 37 °C with non-cleavable SpyCatcher-3CYS-CF488A and TCEP-strippable ALFAnb-SS-CF640R, ± TCEP) in two independent runs (1 well/condition/run; the HEK293T TCEP strip failed in run 1 and succeeded in the repeat; Figure 4B–C).

![Promoter and selection comparison](figures/l1_promoter_comparison.png)

*Figure 4. Promoter and selection-marker comparison on TfR1 ([Brenna Remick](https://www.linkedin.com/in/brenna-remick-phd-91b185144/)). (A) Pre-selection 72 h mScarlet3 gMFI vs. PGK (= 1) across four virus doses (K562 lacked a fresh domesticated-IRES EFS well): domesticated `IRES2_v1` beats EMMA `#100673` IRES2 in every line, and EF1α is brightest (1.7–4.0× EFS). (B) Post-selection 37 °C SpyCatcher+ fraction and EF1α/EFS gMFI gain (1.5–2.4× on Spy+ cells; 1.7–2.7× all live); SV40–PuroR leaves 40–73% Spy−. (C) 37 °C TfR1 % internalized (bars = repeat, diamonds = first run, n = 1 well/run; K562 EFS = stable K562 EFS line). Data: [`promoter_comparison_data.tsv`](promoter_comparison_data.tsv); [`brief_numbers.py`](brief_numbers.py).*

Across all three lines, EF1α gives more Spy+ cells (92–95% vs. 76–87%) and 1.5–2.4× brighter signal on Spy+ cells (1.7–2.7× all live; Figure 4B) with clean 4 °C TCEP stripping (0.4–14.5% residual). EF1α reports slightly lower TfR1 % internalized than EFS (34% vs. 41% HEK293T; 45% vs. 53% K562; 23% vs. 36% Nalm-6; Figure 4C) — even within expression-matched SpyCatcher bins — yet within EF1α wells internalization is flat between top and lower expressors (Q5 vs. Q1–Q4: 32% vs. 34% HEK293T, 46% vs. 44% K562, 22% vs. 22% Nalm-6) and rises in K562 from 45% to 50% at lower virus dose (15 → 4 µL). That indicates bulk `ALFAnb-SS-CF640R` (1:1000) depletion in dense monoclonal wells rather than endocytic saturation — a non-issue in a 3,360-construct pool, where we can also FACS-gate out top expressors. Flanking `Esp3I` sites (`GACC`/`AAAG`, [section 9](#9-domestication-synthesis-compliance-and-linker-diversification)) allow pooled shuttling between our [EF1α](../p0076_EF1a_IRES_puro_backbone.gb) and [EFS](../p0039_EFS_IRES_puro_backbone.gb) backbones later.

**Selection is coupled via a domesticated IRES2.** Translating `PuroR` from the ORF transcript ties survival to ORF transcription (at the cost of weaker selection for poorly transcribed ORFs); by contrast, an uncoupled `SV40–PuroR` cassette (`EFS–TfR1 / SV40–PuroR`) left 40–73% of puromycin-selected cells SpyCatcher-negative at 37 °C (61–89% at 4 °C) across HEK293T, K562, and Nalm-6 (Figure 4B). We used Fragmid's domesticated `IRES2_v1` ([Addgene #216067](https://www.addgene.org/216067/), from [Fragmid Kit #1000000237](https://www.addgene.org/kits/doench-fragmid/); [McGee et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38484704/)), which removes two `BbsI` and one `ApaLI` site from EMMA EMCV IRES2 ([Addgene #100673](https://www.addgene.org/100673/); [Martella et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28418644/)). Because this domesticated variant is relatively untested in mammalian screens, we verified it both computationally and experimentally: RNA folding and 79-isolate conservation checks ([`ires_domestication_analysis.py`](../../vector-design/ires_domestication_analysis.py), [`ires_domestication_edits.tsv`](../../vector-design/ires_domestication_edits.tsv)) confirm the edits do not perturb the eIF4G J–K core or initiator AUG, and in head-to-head testing (`EFS–TfR1–IRES2–mScarlet3–P2A–PuroR`) it outperformed undomesticated IRES2 in HEK293T (1.4–2.2× 72 h mScarlet3 gMFI; ~2× surface SpyCatcher, matched 41% internalization), HeLa (3–7×), and Nalm-6 (1.5–1.6×; Figure 4A).

**Ongoing validation across broader ORFs.** Promoter data so far come from TfR1 in `IRES2–mScarlet3–P2A–PuroR` at unmatched virus volumes. In an arrayed **22-construct** K562 pilot spanning **14 receptors** ([Brenna Remick](https://www.linkedin.com/in/brenna-remick-phd-91b185144/) and [Maria ter Weele](https://www.linkedin.com/in/maria-ter-weele/)), all 14/14 yielded viable puromycin-selected cells with detectable surface display above wild type — 12 strong positives ([ERBB2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0587), [AXL](https://surfaceome.deliverome.org/v1-review/?m=l1-p0168), [NECTIN4](https://surfaceome.deliverome.org/v1-review/?m=l1-p1283), [FOLR1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0654), [VSIG10](https://surfaceome.deliverome.org/v1-review/?m=l1-p2333) [Igκ], [SLC9A3](https://surfaceome.deliverome.org/v1-review/?m=l1-p2028), [TFRC](https://surfaceome.deliverome.org/v1-review/?m=l1-p2131), [SLC2A4](https://surfaceome.deliverome.org/v1-review/?m=l1-p1921), [CNR1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0448) [Igκ], [CCR5](https://surfaceome.deliverome.org/v1-review/?m=l1-p0248) [Igκ], [ACKR3](https://surfaceome.deliverome.org/v1-review/?m=l1-p0020), and [AVPR2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0167)) plus weak-but-above-WT [CD20/MS4A1](https://surfaceome.deliverome.org/v1-review/?m=l1-p1249) and [OR51E2](https://surfaceome.deliverome.org/v1-review/?m=l1-p1472) [Igκ] — and already informed our [section 7](#7-tag-placement-topology-and-placement-rules) placement rules; matched-MOI EF1α vs. EFS tests on dimmer ORFs in direct `IRES2–PuroR` and 1×/`2× ALFA` tag tests are underway.

## 2. The barcode and readout region, and the assays it could support

Every construct ends in the same 3′ readout block (transcribed from `EF1α`, upstream of `IRES2–PuroR`), designed so one integrated library supports **bulk amplicon sequencing** (`JT-832` handle), **optical pooled screening / in situ sequencing** (sense T7 promoter for fixed-cell in situ transcription plus `lentiGuide-BC` padlock and `T9A` RT handles), and **10x Genomics 3′ Feature Barcoding** (sense Capture Sequence 1):

| Element | Sequence | Source & role |
|---|---|---|
| T7 promoter | `TAATACGACTCACTATAGGG` | T7 class III promoter (−17 to +3, sense) for fixed-cell in situ transcription ([Askary et al., 2020](https://pubmed.ncbi.nlm.nih.gov/31740838/); [Kudo et al., 2025](https://pubmed.ncbi.nlm.nih.gov/39375449/); [Fandrey et al., 2025](https://pubmed.ncbi.nlm.nih.gov/39702735/)) |
| 5′ handle | `AGTCGTTAGCTGCCGTTCC` | `JT-832` PCR primer / 5′ padlock handle ([Tycko et al., 2020](https://pubmed.ncbi.nlm.nih.gov/33326746/); [Addgene article #28228872](https://www.addgene.org/browse/article/28228872/)) |
| Barcode | 20 nt, one per construct | Assigned from our reserved 3,644-barcode L1 pool ([`l1_barcode_assignments.tsv`](../l1_barcode_assignments.tsv); [details below](#how-the-barcodes-were-designed)) |
| Padlock arm | `ACTGGCTATTCATTCGC` | `lentiGuide-BC` 3′ padlock arm, verbatim ([Feldman et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31626775/); [Addgene #127168](https://www.addgene.org/127168/)) |
| RT site | `CCTTTGGGAAAGCACACGTC` | `lentiGuide-BC` RT site with `T9A` edit removing a `GGG·GTAAG` splice donor (+0.6 °C Tm shift) |
| 10x Capture Sequence 1 (CS1) | `GCTTTAAGGCCGGTCCTAGCAA` | Sense 10x Genomics 3′ Feature Barcoding handle ([Replogle et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32231336/)) |

The block sits after the stop codon and a 2-nt pad, so 44 nt separate the start of the stop codon from the barcode and 37 nt separate the barcode from CS1. The insert ends at CS1, keeping the backbone and Golden Gate junction unchanged from earlier constructs ([`build_constructs.l1_readout`](../build_constructs.py)).

### How the barcodes were designed

We design barcodes explicitly rather than drawing them at random for two reasons: to enforce fixed edit-distance separation for error-correcting readout across assays, and because the barcode sits in the transcribed region between the ORF stop codon and the IRES, where an unintended microRNA seed, splice donor, or poly(A) motif could suppress or truncate that construct's transcript.

The initial 30,000-barcode pool (20 nt) is generated from a fixed seed by [`generate_barcodes.py`](../../vector-design/generate_barcodes.py) and filtered by nine sequence, regulatory-motif, and edit-distance rules (GC 40–60%, homopolymers ≤ 2, no `ATG`/poly(A)/hairpins/Type IIS sites, no conserved miRNA 6-mer seeds or `GT[AG]AG` splice donors, and `Levenshtein ≥ 3` / `Hamming ≥ 4`; [`barcode_filter_stack.py`](../../vector-design/barcode_filter_stack.py), [Appendix A](#appendix-a-barcode-filter-stack-and-readout-flank-design)), yielding our 28,506-barcode active pool ([`barcodes_20nt_30k.tsv`](../../vector-design/barcodes_20nt_30k.tsv)).

**No UMI.** Because each L1 plasmid is synthesized as an arrayed clone carrying one fixed sequence, the plasmid itself cannot encode a random per-molecule UMI.

**Full-context junction checks.** We also screen barcodes across their full flanking context (`5′ handle + barcode + 3′ T9A flank + CS1 + 3′ Esp3I`) for Type IIS sites, splice donors (`GT[AG]AG`), RBP/poly(A) motifs ([Appendix A](#appendix-a-barcode-filter-stack-and-readout-flank-design)), and junction-spanning conserved 7-mer miRNA seeds ([`reserve_barcodes.py`](../reserve_barcodes.py), [`rbp_motif_screen.py`](../rbp_motif_screen.py)). In this flanking context, **21,394 / 28,506** barcodes pass (6,911 fail miRNA seed, 201 Type IIS, 0 splice donor; 3,741 drawable at 10-nt prefix `d ≥ 3`).

**Assigned v1 barcodes, RNA accessibility, and error correction.** All 20-nt barcodes satisfy **Levenshtein ≥ 3 and Hamming ≥ 4** (correcting 1 substitution or indel). To support 10–12-cycle in situ sequencing (ISS) with 1-base error correction (< 0.06% miscorrection), L1's **3,644** reserved barcodes ([`reserve_l1_block.py`](../reserve_l1_block.py), [`barcode_prefix_screen.py`](../barcode_prefix_screen.py)) also enforce **10-nt prefix Hamming `d ≥ 3`** (leaving 8,896 barcodes at 12-nt prefix `d ≥ 3` for future libraries). Before 1-to-1 assignment across all **3,360** constructs ([`assign_l1_barcodes.py`](../assign_l1_barcodes.py), [`l1_barcode_assignments.tsv`](../l1_barcode_assignments.tsv)), we screened all 3,644 barcodes in their flanking readout context with ViennaRNA (`mean_unpaired ≥ 0.28`, passing 3,522 / 3,644; 162 spares). Barcode RNA expression here is expected (as in `lentiGuide-BC`) but not yet measured.

### Readout caveats

- **Optical pooled screening (ISS / T7):** The 5′ padlock arm sits on 15 nt of `JT-832` (Tm 45.7 °C vs. 46.1 °C on the 3′ arm; flank motif and uniqueness checks in [Appendix A](#appendix-a-barcode-filter-stack-and-readout-flank-design)). Keeping the sense T7 promoter for Pol II–independent in situ amplification adds ~1 percentage point to modeled template switching ([section 3](#3-barcode-swapping-in-the-pool); [`swap_t7_scenario.py`](../swap_t7_scenario.py)), and spacing to the 5′ padlock arm is shorter than in PerturbView/NIS-Seq (7 nt vs. 60–65 nt), so we will pilot T7 readout before relying on it.
- **10x 3′ Feature Barcoding:** Sense CS1 leaves Read 2 (`JT-832`) unaffected, but capture efficiency at this internal position on `ORF–IRES2–PuroR` is not yet benchmarked.

## 3. Barcode swapping in the pool

During lentiviral reverse transcription, template switching across shared sequence between co-packaged RNA genomes uncouples barcodes from ORFs, irreversibly corrupting barcode-only screens. Following [Walton et al. (2025)](https://pubmed.ncbi.nlm.nih.gov/38558968/), a shared block of *L* bp swaps with probability *Y*(*L*) = ½[1 − exp(−2*kL*)] at *k* = 5.3 × 10⁻⁴ per bp ([`seqtools.barcode_swap_rate`](../../../../src/deliverome_analysis/cloning/seqtools/__init__.py)). Across our 3,360-construct pool, we weight each construct partner by molar pool share under our initial 3.5×/kb length weighting (average 1/3,360, median 1/12,322; [section 10](#10-how-the-library-is-ordered)).

**Modeled swap rates.** We modeled an upper-bound scenario in which every virion carries two distinct constructs (Figure 5). The predicted rate of integrants with the wrong protein–barcode pairing falls from 6.7% (6.72%) without sequence diversification to 5.3% (5.34%) with diversified `GGGGS` linkers alone, and to **2.5%** (2.47% exact; 2.37% median per-barcode impurity) in our order of record. Rather than keeping one shared tag sequence (2.95% tag chimeras) or generating 3,360 unvalidated tag encodings, this design combines per-construct diversified `GGGGS` linkers with **20 synonymous tag variants** (built from high-frequency human codons) each for `SpyTag003` (≤ 14 nt shared) and `P-ALFA-P` (≤ 11 nt shared; 400 orthogonal pairs, seeded with our validated baseline tag sequence, zero rare codons, and screened in full flanking context; [`l1_tag_palette.tsv`](../l1_tag_palette.tsv), [`l1_tag_palette_assignments.tsv`](../l1_tag_palette_assignments.tsv), [section 9](#9-domestication-synthesis-compliance-and-linker-diversification)). This cuts tag chimeras **21-fold** (`2.95% → 0.14%`) while confining sequence variation to 20 high-frequency human-codon designs, bringing the total within 0.13 percentage points of the 2.34% full-recoding floor — where 2.2% comes from the non-recodable pre-barcode tail (keeping the 20-nt T7 promoter roughly doubles that tail floor, `1.2% → 2.2%`; [`swap_t7_scenario.py`](../swap_t7_scenario.py)).

**`2× ALFA` contingency.** If our pilot selects `2× ALFA`, we will draw `ALFA1` and `ALFA2` from disjoint halves of these same 20 synonymous variants (≤ 11 nt shared) for the same ~0.14% tag-chimera rate and zero intramolecular repeats.

**Signal-peptide swaps.** Because N-terminal tags sit directly downstream of the signal peptide (`SP – tag – ORF`), template switching inside a shared N-terminal tag can also swap cleavable leaders between constructs (preserving mature protein–barcode pairing, though potentially affecting translocation; Igκ-to-Igκ swaps leave the sequence unchanged and count as correct). Diversifying the tag itself into 20 synonymous variants — without recoding any signal peptides — removes that crossover site and cuts predicted leader swaps **19-fold**, from 2.20% with diversified linkers alone (3.15% undiversified) down to **0.11%** (0.113%; 0.03% with full tag recoding), for a combined rate of **2.6%** (2.58%).

![Barcode swapping schematic and modeled wrong-protein integrants across diversification scenarios](figures/l1_swap_bottom_line.png)

*Figure 5. Barcode swapping across the 3.5×/kb length-weighted pool (`n = 3,360` constructs; [`l1_swap_pool_model.py`](../l1_swap_pool_model.py), [`l1_order_plan.tsv`](l1_order_plan.tsv), [Walton et al., 2025](https://pubmed.ncbi.nlm.nih.gov/38558968/) fit). (A) Color-coded schematic of where shared sequence sits across the lentiviral insert (teal: immutable 41-nt pre-barcode tail; red: 51-aa / 153-nt tag cassette expanded across all four diversification scenarios; amber: homologous ORF tracts shared only by specific partners; dashed lavender: cleavable signal peptide where swaps preserve mature protein identity). (B) Upper-bound wrong-protein integrants (plus SP-to-SP leader swaps) for undiversified (6.72%; [`swap_nothing_diversified_scenario.py`](../swap_nothing_diversified_scenario.py)), linkers-only (5.34%), the **order of record** pairing diversified linkers with 20 synonymous tag variants (2.47%; [`assign_l1_tag_palette.py`](../assign_l1_tag_palette.py), [`l1_tag_palette.tsv`](../l1_tag_palette.tsv)), and all-3,360 tags recoded (2.34%; [`swap_tags_recoded_scenario.py`](../swap_tags_recoded_scenario.py)). Full tabular breakdown (including the C-terminal tag mislabel term) in [Appendix A](#barcode-swapping-scenario-breakdown-section-3). Generated by [`plot_swap_bottom_line.py`](../plot_swap_bottom_line.py).*

**Specific partners and length weighting.** Specific-partner swapping is small: 0.18% library-wide (0.1% chimeras, 0.07% mislabels) and 0.07% median per barcode ([`l1_swap_pool_model.py`](../l1_swap_pool_model.py), [`l1_swap_pool_model.tsv`](../l1_swap_pool_model.tsv), [`l1_swap_pool_model_summary.json`](../l1_swap_pool_model_summary.json)). Same-CDS siblings (725 pairs) share a median 275 nt — a 12.6% swap rate when co-packaged — yet add only 0.014% total across all 725 pairs after pool-share weighting. Length-weighted pooling barely increases swapping for long ORFs (median specific-partner swap rate: 0.09% in the longest quarter vs. 0.07% in the shortest; Spearman `r = 0.31`): only the 2 barcodes > 1% (max 1.3%, 1.27% exact — 4.5–4.7 kb `ADGRL2` isoforms, still ≥ 98.7% correct) are flagged in [`l1_swap_pool_model.tsv`](../l1_swap_pool_model.tsv) for routine long-read QC.

These upper bounds assume two distinct genomes per virion, that short 41–48-nt blocks switch at the modeled per-base rate, and representation matching input molar ratios. We will measure template switching directly by long-read ORF–barcode sequencing and HEK293T packaging/incorporation from transduced-cell representation ([section 10](#10-how-the-library-is-ordered)).

## 4. Genes: from the surfaceome universe to 2,452 candidates

Genes start from the 5,332-gene accessible-surfaceome catalog, release 1.3.0 ([Carlson & Smallegan, 2026](https://doi.org/10.5281/zenodo.23445521), CC0). A gene enters the core set by passing nine sequential gates in [`final_library.py`](../../surface-filters/final_library.py) ([`GATE_METHODS.md`](../GATE_METHODS.md)) evaluated on UniProtKB 2026_03 canonical sequences ([UniProt Consortium, 2025](https://pubmed.ncbi.nlm.nih.gov/39552041/)) and pinned expression tables (gate 02, accessibility, excludes 0 genes and is folded into row 1 below); the table notes whether each gate uses LLM-curated literature calls or deterministic rules.

| Gate (execution step) | Source | Rule | Remaining | Excluded (examples) |
|---|---|---|---:|---:|
| **1–2.** Surface evidence | Catalog LLM curation | canonical or likely surface tier (gate 2, accessibility, excluded 0 genes) | [3,035](gate_lists/01_surface_evidence_passed.tsv) | [2,297](gate_lists/01_surface_evidence_excluded.tsv) (e.g. A2ML1, AADACL2, AATK) |
| **3.** Surface fraction | Catalog LLM curation | surface-dominant or mixed steady-state localization | [2,673](gate_lists/03_surface_fraction_passed.tsv) | [362](gate_lists/03_surface_fraction_excluded.tsv) (e.g. ABCA2, ABCA4, ABCB6) |
| **4.** Anchored | Deterministic (DeepTMHMM v1.0.24) + catalog GPI | ≥ 1 transmembrane helix on the canonical sequence or GPI-anchored ([`gpi_set.tsv`](../gpi_set.tsv), refined by NetGPI 1.1, [Gíslason et al., 2021](https://doi.org/10.1016/j.crbiot.2021.01.001); EPPIN, FRMD3, and LMLN removed below) | [2,532](gate_lists/04_anchored_passed.tsv) | [141](gate_lists/04_anchored_excluded.tsv) (e.g. AAMP, ADAMTS5, AGRN) |
| **5.** Co-receptor | Catalog LLM curation + deterministic expression | no obligate heterologous partner required for surface trafficking — or all required partners reach ≥ 10 CPM in ≥ 2 of [42 candidate human screening lines](../coreceptor_host_line_line_pass.tsv) in ARCHS4 v2.5 ([Lachmann et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29636450/)) | [2,414](gate_lists/05_coreceptor_passed.tsv) | [118](gate_lists/05_coreceptor_excluded.tsv) (e.g. [ABCC8](https://surfaceome.deliverome.org/ABCC8/), [ABCC9](https://surfaceome.deliverome.org/ABCC9/), [ABCG5](https://surfaceome.deliverome.org/ABCG5/), [CD3D](https://surfaceome.deliverome.org/CD3D/)/[E](https://surfaceome.deliverome.org/CD3E/)/[G](https://surfaceome.deliverome.org/CD3G/), [HLA-DRA](https://surfaceome.deliverome.org/HLA-DRA/)) |
| **6.** Expression | Catalog LLM curation + deterministic expression (GTEx v10, HPA v23, TCGA) | passes if marked expressed by catalog LLM curation, or if ≥ 5 TPM in ≥ 1 tissue or cell line across GTEx v10 ([GTEx Consortium, 2020](https://pubmed.ncbi.nlm.nih.gov/32913098/)), HPA v23 ([Uhlén et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25613900/)), and TCGA ([Vivian et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28398314/)) | [2,333](gate_lists/06_expression_passed.tsv) | [81](gate_lists/06_expression_excluded.tsv) (e.g. CLRN2, GPR31, KIR2DS1) |
| **7.** Localization | Catalog LLM curation | not secreted-only, intracellular-only, inner-leaflet anchored, MHC-presented, or complex-only without qualifying partners | [2,318](gate_lists/07_localization_passed.tsv) | [15](gate_lists/07_localization_excluded.tsv) (all 15 `stable_complex_partner`, e.g. [BSND](https://surfaceome.deliverome.org/BSND/), [CD79A](https://surfaceome.deliverome.org/CD79A/), [KCNQ3](https://surfaceome.deliverome.org/KCNQ3/), [NCSTN](https://surfaceome.deliverome.org/NCSTN/), [RAMP1](https://surfaceome.deliverome.org/RAMP1/); note [CD79B](https://surfaceome.deliverome.org/v1-review/?m=l1-p3167) is in the library) |
| **8.** ORF size | Deterministic (sequence) | canonical ORF ≤ 5,000 nt | [2,217](gate_lists/08_orf_size_passed.tsv) | [101](gate_lists/08_orf_size_excluded.tsv) (e.g. [ABCA1](https://surfaceome.deliverome.org/ABCA1/), [ABCA7](https://surfaceome.deliverome.org/ABCA7/), [ADGRV1](https://surfaceome.deliverome.org/ADGRV1/), [CACNA1A](https://surfaceome.deliverome.org/CACNA1A/), [NALCN](https://surfaceome.deliverome.org/NALCN/)) |
| **9.** Ectodomain | Deterministic (DeepTMHMM v1.0.24) | ≥ 30 total extracellular residues (GPI-anchored proteins exempt) | [2,167](gate_lists/09_ectodomain_passed.tsv) | [50](gate_lists/09_ectodomain_excluded.tsv) (e.g. CMTM2, CMTM4, CMTM6, FXYD2) |

**The ORF cap.** Our [EF1α backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) has **5,054 bp** between LTRs ([`l1_example_AXL_ires_puro.gb`](../l1_example_AXL_ires_puro.gb)) plus ~310–370 bp for tag/barcode, so a 5,000-nt ORF packages at **~10.4 kb unspliced** (library range **5.6–10.6 kb**). Titer falls ~2–3.5×/kb and drops sharply above ~10 kb ([Kumar et al., 2001](https://pubmed.ncbi.nlm.nih.gov/11589831/); [Sweeney & Vink, 2021](https://pubmed.ncbi.nlm.nih.gov/34095341/); [Moon et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42031729/)); `ERBB2` (3,765 nt CDS; tested in our EFS backbone at **~8.2 kb** unspliced) is our longest tested ORF so far. This **5,000-nt cap** excludes [101 oversized genes](gate_lists/08_orf_size_excluded.tsv) (1,682–14,507 aa) from the automated full-length core; in the December 13 oversized-gene addendum below, we rescued **3** borderline full-length receptors just over 5 kb (`SIGLEC1`, `LY75`, `ITGB4` Beta-4A, joining `NRXN2` α at 5,139 nt; [`orf_size_cap.py`](../orf_size_cap.py), [`orf_size_cap_genes.tsv`](../orf_size_cap_genes.tsv)) and designed **23** pure-ectodomain truncations / natural isoforms across **21** high-value giant receptors (`IGF2R`, `LRP1`, `LRP1B`, `LRP2`, `LRP4`, `SORL1`, `STAB1`, `STAB2`, `MUC4`, `MUC16`, `MUC17`, `NOTCH1`, `NOTCH2`, `NOTCH3`, `NOTCH4`, `CSPG4`, `CSMD1`, `FAT1`, `MEGF8`, `PTPRB`, `PTPRZ1`).

**Entry tiers beyond the core.** Genes passing all nine gates form the **2,167-gene core** ([`10_tier_core.tsv`](gate_lists/10_tier_core.tsv)). Because LLM literature curation can miss understudied, screen-validated, or overexpression-displayed proteins, three additional evidence tiers admit genes with direct annotation or experimental support for cell-surface display:

| Tier | Rule | Genes |
|---|---|---:|
| Little-studied UniProt surface proteins | UniProtKB 2026_03 plasma-membrane annotation (`SL-0039`; same cutoff as [Carlson & Smallegan, 2026](https://doi.org/10.5281/zenodo.23445521)), < 100 papers, not already canonical in the catalog, membrane-anchored, ≥ 5 TPM in ≥ 1 tissue/line, ORF ≤ 5,000 nt, and ≥ 30 total extracellular residues (GPI exempt) | [118](gate_lists/11_tier_low_literature_uniprot.tsv) |
| GPCRs with measured surface display | GPCRs with anti-HA surface immunostaining ≥ 1,000 a.u. in HEK293T ([Tedman et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42736269/)) not already in the core (63 failed surface evidence, 16 expression, 5 surface fraction, 1 co-receptor; 11 also meet the little-studied UniProt criteria and are counted once here) | [85](gate_lists/12_tier_screen_validated_gpcr.tsv) |
| Surface pool on overexpression | Proteins classified by catalog LLM curation as mostly intracellular at baseline yet displaying a functional plasma-membrane pool when overexpressed (the `DLL3`, `GLUT4` [`SLC2A4`], and `FcRn` [`FCGRT`] pattern), passing every gate except surface fraction | [12](gate_lists/13_tier_overexpression_surface.tsv) |

- **Non-surface exclusions (−3; [`gene_list_exclusions.tsv`](../gene_list_exclusions.tsv)):** We exclude three core genes that lack a true membrane anchor on manual inspection: `EPPIN` (no UniProt GPI anchor, unanchored across all 5 forms in NetGPI 1.1, and no DeepTMHMM TM helix), `LMLN` (invadolysin, an intracellular M8 metalloprotease on lipid droplets, the nuclear envelope, and centrosomes; [PMID 31615765](https://pubmed.ncbi.nlm.nih.gov/31615765/), unanchored in NetGPI 1.1), and `FRMD3` (a cytoplasmic FERM-domain protein whose predicted "TM helix" at residues 531–550 overlaps its intracellular nephrin-binding FERM domain at 506–553).
- **Retained with caveat (`ZP1–ZP4`):** Although furin cleaves their C-terminal transmembrane propeptide during egg-coat secretion ([Jovine et al., 2004](https://pubmed.ncbi.nlm.nih.gov/15079052/)), full-length transmembrane-tethered precursors still transit and display transiently at the plasma membrane prior to cleavage ([Jovine et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17566273/); [Monné & Jovine, 2011](https://pubmed.ncbi.nlm.nih.gov/21715714/)), so we retain them as screening candidates with that furin-cleavage caveat ([section 7](#cross-cutting-special-cases-gpi-anchors-overrides-and-shedding)).

### Independent validation against published surface proteomics

To independently validate our 2,379-gene candidate set, Deliverome assembled a cross-method survey of published human cell-surface proteomics (currently **357 datasets across 230 papers**, with **109 intact-cell surface-labeling arms across 88 publications** passing quality review on the [surface-proteomics viewer](https://surfaceome.deliverome.org/surface-proteomics/); we are seeking confirmation from study authors and will share full details in a forthcoming blog post). For this build, we used a pinned snapshot of **102 intact-cell surface-labeling arms** (87 publications) contrasted against **78 unlabeled membrane-fractionation controls** (75 publications; [surface-proteomics audit table](../s3e8_gap_gate_reasons.tsv)). Restricting to membrane-anchored proteins (≥ 1 TM helix or GPI anchor), we flagged proteins consistently enriched in surface labeling over membrane-fractionation controls either broadly across cell lines or within a single lineage. Among hits passing our inclusion filters (ORF ≤ 5,000 nt, ≥ 30-aa ectodomain, no missing obligate partner, plasma-membrane), our candidate gene set already captured **95.0%** (284/299) of broad and **95.4%** (104/109) of lineage-specific hits. We added the remaining **18 qualifying surface proteins** (15 broad, 5 lineage, 2 in both) to v1 — 16 had lacked a canonical or likely surface-evidence call in the catalog (15 rated low/uncertain at Gate 1 and `MYORG`, which had no catalog record), and 2 (`LNPEP`, `PCDH11X`) had been excluded at Gate 3 (surface fraction). Full rules, the 46-gene exclusion table, background-control diagnostic (Figure S1), and trafficking accessory factors are in [Appendix B](#appendix-b-surface-proteomics-gap-audit-and-trafficking-accessory-factors).

**Gate 3 (surface fraction) audit.** Of 362 Gate 3 exclusions, 21 enter v1 via overexpression, GPCR screen, or the surface-proteomics additions above, and 218 fail another gate — leaving **123** excluded solely by surface fraction. None of those 123 meet our broad or lineage surface-proteomics enrichment criteria, confirming that Gate 3 is not broadly over-excluding recurring surface proteins.

**Total gene count (2,452).** Combining the four baseline tiers (`2,167` core + `118` little-studied UniProt + `85` GPCR screen + `12` overexpression = `2,382`), removing the **3** non-surface-anchored genes (`2,379`), adding the **18** baseline surface-proteomics hits (`2,397`), adding the **23** December 12/13 deterministic surface-proteomics & endolysosomal-cycler rescues (`2,420`), adding the **8** targeted known therapeutic/delivery additions (`2,428`), and adding the **24** December 13 oversized-gene rescues below (**3** borderline full-length reference genes = `2,431` full-length reference genes in [`14_library_genes.tsv`](gate_lists/14_library_genes.tsv), plus **21** giant genes covered by pure-ectodomain truncations) yields **2,452** human surface genes in v1.

> **December 12/13, 2026 rescue & therapeutic addendum (+31 genes; `2,397 → 2,428` full-length genes, +42 constructs):** Following an update of our surface-proteomics survey (`118` arms / `92` publications vs. `77` membrane controls), we added **23** deterministic rescues ([`13b_tier_s3e8_rescue.tsv`](gate_lists/13b_tier_s3e8_rescue.tsv), [`s3e8_rescue_rules.py`](../../surface-filters/s3e8_rescue_rules.py)): **22** Gate 3 (`surface fraction`)–only exclusions with ≥ 5 surface-proteomics publications, direct surface evidence, non-ER/mitochondrion/nucleus/cytosol/secreted primary compartment, and uniformly excluding Golgi/lysosomal enzymes and transporters (`ATP6AP2`, `CDC50B`, `CD63`, `CD68`, `ELAPOR1`, `GLG1`, `HLA-F`, `ITM2A`, `KIAA0319L` [AAVR], `LAMP1`, `LAMP2`, `LAMP3`, `LAMP5`, `P2RX4`, `PLD4`, `PTTG1IP`, `RNF167`, `SCARB2`, `SLC11A2`, `TMEM106B`, `TRPV2`, `TSPAN3`; `LNPEP` was already in v1), plus **1** Gate 4 (`anchored`)–only exclusion enriched in surface proteomics (`24/92` vs. `12/77`, `lod > 0.5`) with a reviewed UniProt `TRANSMEM` helix (`CACNA2D2`). Alongside those 23 deterministic rescues (**34** constructs), we added **8** targeted known therapeutic/delivery additions (**8** N-after-SP constructs: `ACP3` transmembrane TM-PAP `P15309-2`, `PMEL`, `EREG`, `RNF128`, `TYRP1`, `EDAR`, `TMEM25`, and `GPR37`). All **31** genes (**42** constructs) passed SignalP 6.0, 3D membrane-side, and ColabFold QC (`42/42` pass, `0` clash/burial risk).

> **December 13, 2026 oversized-gene addendum (+24 genes / +26 constructs; `2,428 → 2,452` genes, `2,774 → 2,800` CDSs, `3,334 → 3,360` constructs, 35 exact full plates):** To recover high-value endocytic, delivery, and therapeutic receptors blocked by the 5,000-nt ORF cap — while preserving every native transmembrane domain and full cytoplasmic tail (zero artificial cytoplasmic-tail deletions) — we added **26** N-after-SP constructs (`l1-p3382`–`l1-p3407`) across **24** human genes:
> - **3 borderline full-length rescues (`library_reference`, 5.13–5.26 kb CDSs):** `SIGLEC1` (CD169; 5,130 nt), `LY75` (DEC-205; 5,169 nt), and epithelial `ITGB4` Beta-4A (`P16144-2`, 5,259 nt; partners with broadly expressed `ITGA6`).
> - **23 pure-ectodomain truncations / natural isoforms (`giant_truncation`, 21 genes, 459–4,851 nt CDSs):** classical LYTAC/ERT/endocytic mini-receptors (`IGF2R` domains 9–15 + TM/tail, `LRP1` mini-receptors mLRP2 [`DII`] and mLRP4 [`cIV`], `LRP1B` cluster IV, `LRP2` megalin cluster IV, `LRP4` ΔEGF, `SORL1` CR+FN3), scavenger/mucin/proteoglycan stalks (`STAB1` N-term and C-term fasciclin/EGF halves, `STAB2` physiological 190-kDa HARE isoform, `MUC4` β-subunit, `MUC16` c114, `MUC17` EGF–SEA–TM–tail, `CSPG4` D3), ligand-independent/NRR-intact `NOTCH1`, `NOTCH2`, `NOTCH3`, `NOTCH4` NRR–TM–ICD modules, and large single-pass C-terminal ectodomain-plus-tail constructs (`CSMD1`, `FAT1`, `MEGF8`, `PTPRB`, and natural short isoform `PTPRZ1`).
>
> All 26 constructs passed DeepTMHMM v1 (`SP+TM`, 1 TM helix, N-out), SignalP 6.0 post-tag cleavage (`p = 0.968–0.990`: 19 native SP, 7 Igκ swaps [`MUC16`, `MUC17`, `STAB1`, `STAB2`, `NOTCH1`, `LRP1B`, `LY75`], 0 split N-glycan sequons, 0 disrupted cysteines), and ColabFold 1.6.2 tagged-vs.-native refolding (**26/26 PASS**, native Cα `lDDT = 0.973–1.000`, median `0.995`, **0** epitope contacts), filling **35 exact full 96-well plates** (`96` wells on Plate 35, `0` spare wells).

## 5. Proteoforms: one reference protein per gene

While many surface genes express multiple biologically real proteoforms (we sample a 150-form alternative-isoform panel in [section 6](#6-isoforms-and-orthologs)), the core library requires one transcript-backed reference CDS per gene. The **2,428** ≤ 5 kb genes from [section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates) enter automated reference-proteoform selection ([`select_reference.py`](../../../../library/l1/proteoform-selection/select_reference.py)), joined by our **3** borderline > 5 kb full-length rescues (`SIGLEC1`, `LY75`, and epithelial `ITGB4` Beta-4A), producing **2,427 distinct reference CDSs** across **2,431** full-length genes (the 4 duplicates are residue-for-residue identical paralogs built once: `OPN1MW2`/`OPN1MW3` → `OPN1MW`, `OR2A42` → `OR2A1`, `UPK3BL2` → `UPK3BL1`) alongside **23** pure-ectodomain giant-gene truncations across **21** oversized genes (**2,452** human genes total).

### Quality checks on all 2,774 full-length + 26 oversized designed CDSs

We automatically verify all **2,761 v1 CDSs** (2,411 human references, 150 human isoforms, and 200 mouse/cynomolgus orthologs) against their pinned Ensembl transcripts and UniProt protein records ([`check_library_transcripts.py`](../check_library_transcripts.py); full table in [`library_transcript_check.tsv`](../library_transcript_check.tsv)). Human CDSs are drawn from Ensembl release 115 and orthologs from Ensembl release 116; all 2,561 human CDSs and their chosen reference transcripts (detailed below) are 100% unchanged in release 116:

| Check | Result across all 2,761 CDSs |
|---|---|
| Whole codons, terminal stop, no internal stop | **2,761 / 2,761** |
| Translation equals the designed protein residue for residue | **2,761 / 2,761** |
| CDS matches its pinned Ensembl transcript base for base | **2,746 / 2,761**; the other **15** carry a recorded edit: 3 non-ATG starts replaced with ATG (`OR8G3, SLC22A17, TRPV6`), 4 upstream 5′ trims (human `EPHA6` restarted 94 codons in; cynomolgus `CHRM3, OR3A2, NIPAL4` restarted at the Met aligned to human Met1), 3 terminal stops added where the alt-haplotype Ensembl record omits one (`KIR2DL5A, KIR2DS2, KIR2DS5`), and 5 segregating-LoF allele restorations (`FCGR2C, OR10AC1, OR8J2, SIGLEC16, OR52P1`; [`allele_restorations.tsv`](../allele_restorations.tsv)) |
| Source transcript biotype is `protein_coding` | **2,753 / 2,761**; the other **8** translate to intact proteins from our intronless CDSs (`CD58` GPI override [NMD]; `OR8G3` ATG edit [LoF]; `FCGR2C, OR10AC1, OR8J2, SIGLEC16, OR52P1` restored LoF alleles; `CD300H` reference pick [LoF]) |
| Human CDS identical to a reviewed UniProt protein (canonical or reviewed isoform) | **2,436 / 2,561** human CDSs (2,230 match the UniProt canonical entry — 2,219 / 2,411 reference CDSs + 11 panel isoforms of genes with non-canonical references — and 206 match a reviewed isoform; the remaining 125 are Ensembl/MANE splice forms or common-SNP alleles) |

### Choosing one reference protein per gene (`MANE Select → APPRIS principal → UniProt canonical`)

To pick the best-supported coding transcript for each gene — rather than defaulting to UniProt canonical — we compare two transcript-level standards on the exact protein they encode:

- **MANE Select** ([Morales et al., 2022](https://pubmed.ncbi.nlm.nih.gov/35388217/)): the single representative transcript per gene jointly agreed between NCBI RefSeq and Ensembl/GENCODE, read directly from the pinned Ensembl 115 GTF ([Dyer et al., 2025](https://pubmed.ncbi.nlm.nih.gov/39656687/); [`Homo_sapiens.GRCh38.115.gtf.gz`](https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/external/ensembl/release-115/gtf/Homo_sapiens.GRCh38.115.gtf.gz), parsed by [`derive_mane_select.py`](../derive_mane_select.py) into [`mane_select_ensembl115.tsv`](https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/external/ensembl/release-115/derived/mane-select-from-gtf/mane_select_ensembl115.tsv)).
- **APPRIS principal** ([Rodriguez et al., 2022](https://pubmed.ncbi.nlm.nih.gov/34755885/), e115v50; [`appris_homo_sapiens_e115v50.txt`](https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/external/appris/e115v50/appris_homo_sapiens_e115v50.txt)): a structural-domain and evolutionary-conservation transcript rank (`PRINCIPAL:1` highest to `PRINCIPAL:5` lowest).

We pick **MANE Select** first, then **APPRIS principal**, then **UniProt canonical** (checking DeepTMHMM v1 to avoid soluble splice forms; 6 soluble-vs.-GPI cases are overridden in [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations)). Across **2,415** genes, MANE Select and APPRIS agree on **2,212 (91.6%)**, and **92.0% of all built reference CDSs (2,219 / 2,411)** end up residue-for-residue identical to the UniProt canonical protein. Otherwise, **178** disagree and default to MANE Select, **15** have only APPRIS, and **9** have neither and take UniProt canonical (Figure 6).

**Why default to MANE Select when it disagrees with APPRIS (178 genes).** MANE Select is jointly curated by NCBI RefSeq and Ensembl/GENCODE as each gene's primary clinical and biological transcript. To test whether proteomics should automatically override MANE in favor of APPRIS on these 178 disagreements, we checked [PeptideAtlas](https://pubmed.ncbi.nlm.nih.gov/41490290/) build 607 ([Deutsch et al., 2026](https://pubmed.ncbi.nlm.nih.gov/41490290/)) for peptides unique to one isoform: among strictly unilateral cases (peptides on only one form, zero on the other), all 20 strong cases supported MANE, whereas the 8 APPRIS-only cases had weak support (1–2 peptides in 2–7 samples; all 8 stay on MANE). GENCODE Ribo-seq ORFs ([Mudge et al., 2022](https://pubmed.ncbi.nlm.nih.gov/35831657/)) gave 0 / 178 distinguishing calls. We therefore default to MANE Select across the 178 disagreements and manually override only **12 of those 178** to APPRIS on PeptideAtlas evidence: **10** dual-observed genes where *both* isoforms had peptides (falling outside the unilateral check above) but APPRIS was much more abundant (e.g., [ADGRL2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0075), 29 vs. 4 peptides; [MS4A6A](https://surfaceome.deliverome.org/v1-review/?m=l1-p1257), 22 vs. 2), plus [PTPRM](https://surfaceome.deliverome.org/v1-review/?m=l1-p1714) (7 vs. 0 exon-junction peptides) and [ROBO2](https://surfaceome.deliverome.org/v1-review/?m=l1-p1743) (2 vs. 0 peptides; MANE encodes an unreviewed 1,473-aa Ensembl isoform with 0 peptides).

We evaluate **GPI anchoring per proteoform** ([`build_gpi_set.py`](../build_gpi_set.py); **157 GPI genes** combining NetGPI 1.1's default positive call across 918 forms with curated [`gpi_anchored_genes.tsv`](../gpi_anchored_genes.tsv) — any NetGPI-positive isoform counts as anchored, while on curated GPI genes low-confidence NetGPI negatives [non-GPI likelihood < 0.55] defer to curation and confident negatives [≥ 0.55, 4 genes] were verified against primary literature; detailed in [section 7](#cross-cutting-special-cases-gpi-anchors-overrides-and-shedding) and [Appendix D](#gpi-anchored-proteins-157-genes-190-l1-cdss)) because several genes (`ACHE, BCAN, CD55, CD58, NCAM1, TFPI`) encode both GPI-anchored and transmembrane/secreted isoforms.

Across all **2,415** library genes, the automated ladder selects **MANE Select for 2,364, APPRIS for 12, and UniProt canonical for 9**; for the remaining **30** genes, a **manual override** ([`reference_overrides.tsv`](../../../../library/l1/proteoform-selection/reference_overrides.tsv); Figure 6) selects a specific APPRIS or UniProt isoform over the automated default — **12** backed by PeptideAtlas (above), **7** in favor of a membrane-anchored isoform where the default lacked a GPI or TM anchor (6 GPI-anchored and `MICA`), **6** for an intact native signal peptide, **3** for an intact alt/patch scaffold over a GRCh38 frameshift (`KIR2DS4, OR12D1, OR5AL1`), and **2** to replace truncated Ensembl-only models (`DISP2, TSPAN10`; full table in [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations)). Auditing all **190** non-canonical picks (whose protein sequence differs from UniProt canonical) confirmed zero unintended domain losses; the 14 genes lacking an intact primary GRCh38 copy resolve into **4** paralog merges, **5** intact alt/patch scaffolds, and **5** restored segregating-LoF alleles ([`allele_restorations.tsv`](../allele_restorations.tsv); [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations)).

![How each gene's reference protein was chosen](figures/l1_reference_ladder.png)

*Figure 6. Reference-protein selection across library genes (n = 2,415, log scale), colored by the final source built (MANE Select, APPRIS, UniProt canonical, or manual override in [`reference_overrides.tsv`](../../../../library/l1/proteoform-selection/reference_overrides.tsv)). Script: [`brief_numbers.py`](brief_numbers.py).*

## 6. Isoforms and orthologs

In addition to one reference protein per gene, the v1 library includes **150 human isoforms** (139 genes) and **200 mouse and cynomolgus orthologs** (100 per species). Both panels are stratified across six membrane classes so rare architectures — type II, type III, and GPI-anchored proteins — are not crowded out by type I and multipass genes (single-pass type I [N-out, SP], type II [N-in], type III [N-out, no SP], GPI-anchored, and multipass by N-terminal orientation; definitions in [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations) and [Glossary](#glossary-of-key-terms)).

**Human isoform panel (150 CDSs; [`isoform_panel.tsv`](../isoform_panel.tsv)).** Across all UniProt and Ensembl 115 alternate isoforms of our **2,393** unique reference genes, **2,136 forms** (1,027 genes) meet our evidence threshold ([`isoform_cohorts.py`](../../../../library/l1/proteoform-selection/isoform_cohorts.py), [`rebuild_isoform_cohort.py`](../rebuild_isoform_cohort.py)): either **observed** by mass spectrometry or Ribo-seq (PeptideAtlas build 607 or [OpenProt 2.2](https://www.openprot.org/) `TE > 0`, [Leblanc et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37956315/)) or **prediction-only** via APPRIS's functional-isoform predictor (`TRIFID > 0.5`, [Pozo et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34046593/); `AUROC 0.731` separating observed from undetected alternates in our cohort, [`isoform_appris.py`](../../../../library/l1/proteoform-selection/isoform_appris.py)). Of those, **1,920** (960 genes: 805 observed, 1,115 prediction-only) retain membrane anchoring. Requiring an exact Ensembl 115 CDS with a native ATG, retained reference SP, and no short fragments (≥ 25% of reference length and not both < 100 aa and < 50%) leaves **1,769** eligible isoforms across 911 genes (677 observed, 1,092 prediction-only; [`gate_isoform_cohort.py`](../gate_isoform_cohort.py), [`isoform_gate_2026_11_23.tsv`](../isoform_gate_2026_11_23.tsv); 151 exclusions in [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations)).

Stratification roughly doubles type II, type III, and GPI representation while trimming type I and multipass strata by ~15% (Figure 7; full stratum counts in [Appendix C](#appendix-c-per-gene-reference-overrides-and-grch38-allele-restorations)). We split multipass genes by N-terminal orientation (680 extracellular vs. 549 cytoplasmic), which determines whether an N-terminal tag sits outside the cell.

**Within-stratum draw.** We draw 100 observed and 50 prediction-only forms uniformly across eligible isoforms in each `(tier, class)` stratum, and each receives independent DeepTMHMM v1 tag placement ([section 7](#7-tag-placement-topology-and-placement-rules)). Following web-verified LLM literature review and the December 15 isoform quality audit below, non-displaying and uncurated/broken panel isoforms were replaced within their exact strata (preserving 150 forms across 139 genes).

![Architecture classes in the library, the isoform cohort, the isoform panel, and the ortholog panel](../figures/isoform_architecture_classes.png)

*Figure 7. Stratified representation across all six membrane-architecture classes: share of all unique built library reference genes (n = 2,393), gate-passing isoforms (n = 1,769), the 150-form isoform panel, and the 200-form ortholog panel (exact counts shown above each bar; class-stratified sampling boosts rare type II, type III, and GPI classes ~2–3× over an unstratified draw; full counts and fold enrichments in [`isoform_architecture_classes.tsv`](../isoform_architecture_classes.tsv)). Generated by [`isoform_architecture_classes.py`](../isoform_architecture_classes.py).*

| Panel | CDSs | Draw | Composition |
|---|---:|---|---|
| Isoforms | 150 (139 genes) | 100 observed + 50 prediction-only | type I 61, multipass N-terminus cytoplasmic 32, multipass N-terminus extracellular 19, type II 17, GPI 16, type III 5 |
| Orthologs | 200 | 100 mouse + 100 cyno, split 50/50 into near and diverged bands | type I 54, multipass N-terminus cytoplasmic 41, multipass N-terminus extracellular 40, GPI 28, type II 28, type III 9 |

**Ortholog panel (200 CDSs; [`ortholog_panel_adopted.tsv`](../ortholog_panel_adopted.tsv)).** From 3,643 high-confidence 1:1 Ensembl Compara 116 gene–species pairs (preferring APPRIS principal for mouse and highest correspondence score for cyno), we independently draw 100 mouse and 100 cynomolgus orthologs across 194 human genes (94 mouse-only, 94 cyno-only, 6 both), each paired with a built human CDS ([`l1_completeness.py`](../l1_completeness.py)). Within each species, picks are stratified across all six membrane classes ([`ortholog_6class_rebalance_2026-12-05_changes.tsv`](../ortholog_6class_rebalance_2026-12-05_changes.tsv)) and split 50/50 at median sequence identity into near and diverged bands (0.8644 mouse, 0.9595 cyno; [`ORTHOLOG_DRAW_POLICY_UPDATE.md`](../ORTHOLOG_DRAW_POLICY_UPDATE.md)).

Every ortholog passes the same CDS, signal-peptide, and membrane-anchor gates as the isoform panel (3 cyno 5′ start trims: `CHRM3`, `OR3A2`, `NIPAL4`; [`ortholog_start_trims.tsv`](../ortholog_start_trims.tsv), [`ORTHOLOG_CDS_POLICY.md`](../ORTHOLOG_CDS_POLICY.md)), plus matching N-terminal orientation/TM1 and no indel-associated loss of human Pfam 39.0 domains. Defective gene models — concentrated in diverged cyno assemblies (16.6% [146/881] fail vs. 0.8% [7/898] near) — are replaced within stratum (7 faulty cyno models plus 4 orthologs of < 30-aa-ectodomain human genes; [`ORTHOLOG_CORRESPONDENCE_REVIEW.md`](../ORTHOLOG_CORRESPONDENCE_REVIEW.md)).

**Cross-database RefSeq ortholog audit & 15 in-place repairs (2026-12-15; prompted by [Cameron Gardner](https://www.linkedin.com/in/camerongardner)).** Because Ensembl-only gene-model selection can still admit subtle single-exon skips or spurious insertions that preserve global Pfam hits — as Cameron Gardner spotted in cynomolgus [`TFRC`](https://surfaceome.deliverome.org/v1-review/?m=l1-p2617) (`ENSMFAT00000020322`, 732 aa, skipping human exon 16 and the `Cys556–Cys558` ectodomain disulfide vs. intact 760-aa NCBI RefSeq `XP_045243212.2`) — we built a reusable cross-database quality audit ([`audit_ortholog_quality.py`](../audit_ortholog_quality.py); [`ortholog_quality_audit.tsv`](../ortholog_quality_audit.tsv)) comparing every ortholog CDS against its paired human L1 protein, human UniProt disulfides/transmembrane/functional sites, NCBI RefSeq isoforms, and mouse UniProtKB/Swiss-Prot. Auditing all 200 active orthologs uncovered **15** Ensembl models with cleaner, intact NCBI RefSeq replacements (**12** cynomolgus and **3** mouse): two disulfide-destroying ectodomain exon skips (cyno `TFRC` −28 aa, cyno `MRC2` −41 aa losing `Cys618–Cys635`), two transmembrane-helix deletions (cyno `TMEM67` −33 aa deleting TM2, cyno `MPIG6B` −24 aa truncating TM1), and 11 internal exon skips, insertions, frameshifts, or splice/start defects (cyno `PCDH9` −34 aa, `BEST4` C-terminal frameshift / +16 aa insertion / +24 aa N-extension, `GGT7` +17 aa, `ADGRL3` −15 aa, `GDPD2` +30 aa N-extension, `IL9R` aberrant N-terminus + internal gaps, `FLT4` +47 aa Ig2 insertion, `GPNMB` +13 aa splice mismatch; mouse `NCAM1` −36 aa FN3-2 exon skip, `CACHD1` −21 aa exon skip, `IL17RC` +17 aa mouse-only insertion). All 15 were rebuilt in place from NCBI RefSeq (`BEST4` and `FLT4` 5′-trimmed to their human-aligned native Met25 and Met132, `MPIG6B` shifted to `@25`, `IL9R` using Igκ `1–43` `@45`), domesticated to zero Type IIS sites, and verified end-to-end by DeepTMHMM v1, SignalP 6.0 (`11/11` N-after-SP), 3D extracellular orientation (`BEST4` `@270` `+34.7 Å`, `GDPD2` `@414` `+40.2 Å`), and matched native/tagged ColabFold 1.6.2 refolding (`15/15` PASS, `0` epitope contacts).

**Isoform quality audit, *M. mulatta* RefSeq fallback & 38 replacements (2026-12-15).** Extending the same cross-database principle across all 2,800 active CDSs (checking Ensembl 115 GTF annotation source, CCDS membership, UniProtKB/Swiss-Prot curation, and *Macaca mulatta* RefSeq fallback when *M. fascicularis* lacks a RefSeq record) confirmed **0** `havana_tagene` or hidden gene-model defects in the `library_reference` (2,427) and `giant_truncation` (23) sets, while identifying **37** low-confidence or broken human isoforms (**31** `havana_tagene` `prediction_only` uncurated long-read/micro-indel models including TM-deleting `ATP1B3`, **3** broken `ensembl_only` multipass truncations `HCN1`/`SLC6A15`/`TMEM182`, and **3** uncurated micro-indels `TNFSF12`/`ITGB1`/`ADAM33`) plus cynomolgus `LYPD2` (missing a 5-aa `VYPFQ` LU-domain segment vs. *M. mulatta* RefSeq `XP_015001597.1`). We replaced all 37 isoforms within their exact `(tier, class)` strata using **100% UniProtKB/Swiss-Prot (`source = both`) + 100% CCDS-backed** isoforms (raising isoform-panel CCDS coverage from `62.7% → 86.7%` and UniProt coverage from `58.7% → 83.3%`), and replaced `cyno:LYPD2` in stratum `(cyno, GPI, diverged)` with intact cynomolgus [`LY6K`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3461) (`XP_005564243.2`, bringing cynomolgus orthologs to **100/100 PASS**; the remaining 9 mouse flags reflect genuine mouse–human divergence). All **38** new members (**44** constructs) passed DeepTMHMM v1, SignalP 6.0, 3D extracellular orientation (`11/11` loops `+12.9` to `+47.6 Å`), and matched native/tagged ColabFold 1.6.2 refolding (`44/44 PASS`). Both [`audit_ortholog_quality.py`](../audit_ortholog_quality.py) (`--fail-on-broken`) and [`audit_isoform_quality.py`](../audit_isoform_quality.py) (`--fail-on-fail`) now run as permanent offline CI gates on every future build.

## 7. Tag placement: topology and placement rules

### Topology and experimental validation

Membrane topology determines where the 51-aa tag can sit extracellularly without disrupting translocation or folding. We run **DeepTMHMM v1** (1.0.24; [Hallgren et al., 2022](https://doi.org/10.1101/2022.04.08.487609)) on every built protein sequence rather than v2 because v1 has higher signal-peptide recall on UniProt-annotated surface proteins (99.5% vs. 92.9%); **SignalP 6.0** ([Teufel et al., 2022](https://pubmed.ncbi.nlm.nih.gov/34980915/)) independently checks every cleavage site below.

**Experimental membrane-orientation concordance at our tag sites: 99.7% across 1,122 CDSs.** Of all **2,743** CDSs, **1,122** (40.9%: 1,045 human, 39 cyno, 38 mouse) have experimental topology annotations in UniProtKB/Swiss-Prot or [TOPDB v3.3](https://topdb.unitmp.org/) ([Dobson et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25392424/); 872 exact matches, 250 aligned at ≥ 60% identity). DeepTMHMM v1 agrees on the extracellular tag-side orientation for **1,119 / 1,122 (99.7%)**, with only **3 (0.3%)** terminal discordances — each from a single weak or contradicted experimental record (`KCNE2`, `PDCD1LG2`, `SEL1L2`), kept as designed. Because DeepTMHMM v1 was trained on well-studied UniProt/TOPDB membrane proteins, discordance on the unannotated 59.1% may be modestly higher ([Supplemental Table S1](#supplemental-table-s1-topology-discordances-3-of-1122-cdss); [`topology_vs_experiment.tsv`](../topology_vs_experiment.tsv)).

### The five tag placements

Each CDS takes the **first matching placement rule** (Figure 8 and summary table below). We also refold every tagged construct and compare it to its untagged structure ([section 8](#3-validation-literature-gold-standard-and-colabfold-refolding)); refold checks flag borderline constructs for downstream interpretation rather than drop proteins — we only relocate or replace a construct when refolding shows a clear defect such as the tag folding against a native domain or forming a spurious helix.

![Five L1 tag placement rules by membrane topology and built CDS breakdown](figures/placement_rules_schematic.png)

*Figure 8. The five L1 tag-placement rules (panels 1–5) and CDS breakdown by candidate set (panel 6; `n = 2,800`: 2,427 reference, 23 giant truncation, 150 isoform, 200 ortholog). Each protein takes the first matching DeepTMHMM v1 rule (with 47 experimental overrides). Teal box: 51-aa SpyTag003–ALFA tag; dashed box: cleaved native SP or murine Igκ leader; dashed amber helix: optional C-terminal snorkel. Script: [`plot_placement_rules_schematic.py`](plot_placement_rules_schematic.py).*

| Placement | Topology rule | How the tag is built | Built CDSs |
|---|---|---|---:|
| **1. N after SP** | Extracellular N-terminus with a cleavable signal peptide (includes 184 of 190 GPI CDSs; the other 6 route to internal loops) | Between SP cleavage and fold onset ([metapredict](https://pubmed.ncbi.nlm.nih.gov/34480923/), [NetSurfP-3.0](https://pubmed.ncbi.nlm.nih.gov/35648435/), [AlphaFold pLDDT](https://pubmed.ncbi.nlm.nih.gov/34293799/)), re-verified by SignalP 6 with tag in place: native SP (1,069) or Igκ swap (289) | **1,358** |
| **2. Multipass, residue 1** | Extracellular N-terminus, no SP, > 1 TM helix | Cleaved murine Igκ leader + tag (558/558) | **558** |
| **3. Type III, residue 1** | Extracellular N-terminus, no SP, 1 TM helix | Cleaved murine Igκ leader + tag (38), or directly after Met1 (3 obligate dual-topology [MRAP](https://surfaceome.deliverome.org/v1-review/?m=l1-p1238)/[MRAP2](https://surfaceome.deliverome.org/v1-review/?m=l1-p1239)) | **41** |
| **4. C-terminal** | Extracellular C-terminus, cytoplasmic N-terminus | Tag at native C-terminus (206), or relocated (11 total): moved to a passing stalk site after failing C-terminal structure refold ([HPN](https://surfaceome.deliverome.org/v1-review/?m=l1-p0864), [KLRF1](https://surfaceome.deliverome.org/v1-review/?m=l1-p1070); 2) or upstream of a constitutive C-terminal furin cleavage site ([ITM2B](https://surfaceome.deliverome.org/v1-review/?m=l1-p0976), [COL23A1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0464) [ref/[mouse](https://surfaceome.deliverome.org/v1-review/?m=l1-p3074)], [COL25A1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0465) [ref/[cyno](https://surfaceome.deliverome.org/v1-review/?m=l1-p2983)], [EDA](https://surfaceome.deliverome.org/v1-review/?m=l1-p0539) [ref/[iso](https://surfaceome.deliverome.org/v1-review/?m=l1-p2435)/[cyno](https://surfaceome.deliverome.org/v1-review/?m=l1-p2986)], [TNFSF12](https://surfaceome.deliverome.org/v1-review/?m=l1-p2245); 9) | **217** |
| **5. Internal loops (+ snorkels)** | Neither terminus freely extracellular (both ends cytoplasmic, C-GPI [BST2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0188), or terminal fallback) | 1–3 ranked extracellular loop sites (1,010 loop constructs) + C-terminal snorkel companions (176; capped at ≤ 3 constructs/protein) | **626** |

### Cross-cutting special cases: GPI anchors, overrides, and shedding

- **GPI-anchored proteins (157 genes, 190 CDSs):** Because GPI attachment cleaves the C-terminal propeptide at the ω-site, **184/190** GPI CDSs sit on `N after SP`. The remaining **6** route to passing internal extracellular loops — [BST2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0188) (cytoplasmic N-terminus, GPI-tethered C-terminus) plus 5 proteins whose N-terminal tags folded against or disrupted their native domains in ColabFold refolding ([EFNA1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0543) ref `l1-p0543` `@159` and isoform [`l1-p3238`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3238) `@57`, [LYPD6](https://surfaceome.deliverome.org/v1-review/?m=l1-p1181), [PRND](https://surfaceome.deliverome.org/v1-review/?m=l1-p1675), and [MDGA2](https://surfaceome.deliverome.org/v1-review/?m=l1-p1204); details in [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)). GPI calls combine NetGPI 1.1 with curated records per proteoform ([`build_gpi_set.py`](../build_gpi_set.py)).
- **Experimental topology overrides (47 active CDSs):** Recorded in [`lane_overrides.tsv`](../lane_overrides.tsv) whenever structural biology contradicts DeepTMHMM v1 — 10 topology reversals/confirmations (`MFSD2A`, `AQP12B`, `SLC68A1`, `SLC41A2`, `GLP2R`, `CRHR2`, `SLC1A6` isoform `l1-p3274`, plus three literature-review multipass rescues `SLC61A1`, `SLC2A11` isoform `l1-p3279`, and `STEAP1B`), 5 signal-peptide corrections, and 32 terminal-tag or MHC-I/`MR1` groove-clearance rescues into internal loops/stalks (incl. `HLA-F` α3-stalk `@300`; full breakdown in [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)).
- **Ectodomain shedding vs. constitutive proteolytic processing:** Using the shedding annotations from the Accessible Surfaceome Catalog release 1.3.0 ([Carlson & Smallegan, 2026](https://doi.org/10.5281/zenodo.23445521)), [`shed_form_risk.tsv`](../shed_form_risk.tsv) flags **695** catalog genes (**527** active L1 genes / 657 CDSs; [`l1_tag_paths.tsv`](../l1_tag_paths.tsv)). We then used our web-verified LLM literature audit ([section 8](#4-final-construct-summary-and-literature-audit)) to separate regulated cell-surface shedding from constitutive secretory-pathway cleavage. For inducible ectodomain shedding (mostly single-pass or GPI proteins with no inter-TM loop, or multipass proteins like [ADGRB1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0057) whose inter-TM loops are ≤ 20 aa), tags stay on the ectodomain so they report intact full-length surface display. By contrast, where constitutive secretory cleavage would remove a terminal tag, we relocate it: **9** Type II CDSs move upstream of constitutive C-terminal furin sites ([subsection 4 below](#4-c-terminal-placement-217-built-cdss)), N-terminal propeptide-cleaved CDSs shift downstream of UniProt or literature propeptides (48 automated UniProt shifts plus 19 literature-review propeptide/SP updates, including `ADGRF5`, `BACE2`, `PIANP`, and `ADAM9`), and [CDH3](https://surfaceome.deliverome.org/v1-review/?m=l1-p0347) routes internally past propeptide 25–107 ([Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)).

### Detailed rules and calibration by placement class

Three placements tag the N-terminus (`N after SP`, `multipass residue 1`, and `type III residue 1`), sharing our policy on when to prepend the cleaved murine **Igκ leader** (`METDTLLLWVLLLWVPGSTG`, leaving `+1 Asp` after cleavage). At every residue-1 placement we retain the **full 51-aa tag** (including its leading `GGGGS` spacer) so SpyTag003's hydrophobic `VPHIVMV` core does not sit directly behind Met1 and trigger cryptic signal-peptide cleavage (DeepTMHMM v1 called cryptic SP cleavage inside SpyTag003 on 12/62 trimmed type III constructs vs. 0/62 with the leading `GGGGS` spacer; [`TYPE3_NTERM.md`](../TYPE3_NTERM.md)).

#### 1. N after the signal peptide (1,358 built CDSs)

![Which signal peptide each CDS placed after it ends with](figures/signal_peptide_rule_simple.png)

*Figure 9. Outcomes for N-after-SP placement by first decision branch reached (native SP [1,069], Igκ swap [289], or routed internal [3]; full branch counts and gene lists in [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)). Data: [`nterm/nterm_decisions.tsv`](nterm/nterm_decisions.tsv); script: [`signal_peptide_figures.py`](signal_peptide_figures.py).*

**Four-step site rule** (adapted from the signal-peptide GPCR screen of [Tedman et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42736269/); [`nterm/admissible_interval.py`](nterm/admissible_interval.py), [`nterm/nterm_site_picks.py`](nterm/nterm_site_picks.py)):

1. *Cleavage boundary:* take the later of DeepTMHMM v1 and SignalP 6.0 cleavage calls so the tag is never cleaved with the SP.
2. *Candidate window before fold onset:* combine three disorder predictors — [metapredict](https://pubmed.ncbi.nlm.nih.gov/34480923/), [NetSurfP-3.0](https://pubmed.ncbi.nlm.nih.gov/35648435/), and [AlphaFold `1 − pLDDT/100`](https://pubmed.ncbi.nlm.nih.gov/34293799/) — and generate a candidate tagged sequence at every position from `cleavage + 1` to 2 aa past their median fold onset (first 5 consecutive ordered residues; capped at 20 aa post-cleavage or shifted past any UniProt N-terminal propeptide).
3. *Post-tag cleavage check:* re-run SignalP 6.0 on each tagged candidate sequence and keep sites retaining upstream cleavage (`p ≥ 0.5`). Among passing sites, prefer positions strictly before fold onset and rank sites with near-native cleavage probability (≤ 0.07 drop) ahead of borderline ones, breaking ties closest to cleavage ([`nterm/nterm_build_options.py`](nterm/nterm_build_options.py)). Only if no candidate keeps `p ≥ 0.5` do we swap the native SP for the cleaved murine Igκ leader.
4. *3D N-terminal disulfide-clearance sweep:* Because starting at `cleavage + 1` can place the tag downstream of an N-terminal disulfide-bonded `Cys1` (e.g., LRRNT caps or SCR1 in `CD46`), we swept all 1,358 N-after-SP constructs against AlphaFold `SG–SG < 3.5 Å` disulfide pairs and UniProt `DISULFID` records. This caught **43** covalent disulfide splits, all relocated upstream of `Cys1` (32 keeping their native SP and 11 using `Igκ`, verified by SignalP 6.0 and ColabFold refolding).

**Why re-predict after tagging.** Among 1,064 human references with a native SignalP 6 call, **159** lose cleavage at *every* candidate — **95** despite native `p ≥ 0.9` — so native confidence misses most tag-induced failures. Re-prediction gating preserves cleavage for **905 / 1,064** CDSs, versus 726 at `cleavage + 1` and 728 at the most disordered site within 20 aa ([`nterm/nterm_build_options.json`](nterm/nterm_build_options.json)). Overall across 1,361 decided CDSs (3 routed internal, 14 refold flags across 1,358 built; Figure 9 and [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)), **1,069** keep their native SP (523 before fold, 298 inside predicted fold, and 248 across shifted-cleavage, ortholog/supplemental SignalP, propeptide, refold, and literature/disulfide/N-glyc updates). The other **289** swap to Igκ (131 post-tag cleavage loss/supplemental/refold, 44 weak SignalP 6, 52 DeepTMHMM v1-only SP, 5 short-N-tail multipass ≤ 50 aa motivated by [SLC9A3](https://surfaceome.deliverome.org/v1-review/?m=l1-p2028), 1 pseudo-SP [CRHR2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0475), and 56 literature-review / 3D disulfide / post-tag SignalP 6 / N-glyc swaps).

#### 2. Multipass N-out at residue 1 (558 built CDSs)

All **558** leader-free N-out multipass CDSs (500 GPCRs, 58 non-GPCRs; `SLC61A1` was rescued to `internal` EC1 `@70` during literature review) receive the cleaved murine Igκ leader ahead of the tag (558/558 `igk_tag`). Without an SP, TM1 must translocate the 51-aa tag unassisted; in K562, prepending Igκ rescued [CNR1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0448) **37×** and boosted [CCR5](https://surfaceome.deliverome.org/v1-review/?m=l1-p0248) **3.7×** (ALFA) / **8.4×** (SpyCatcher). Native-SP GPCRs (99 7-TM CDSs: Class B1/C, adhesion, Frizzled) sit in `N after SP` (84 native SP, 15 Igκ swap).

**Hidden/pseudo-SP check.** Because DeepTMHMM v1 alone can miss weak or atypical signal peptides on multipass receptors, we cross-checked SignalP 6.0 (0/505 SP calls in [`nterm_res1_signalp6.tsv`](../nterm_res1_signalp6.tsv)), UniProt `SIGNAL`, and DeepTMHMM v2 ([`nterm_res1_multipass.tsv`](../nterm_res1_multipass.tsv)) across leader-free N-out candidates. This identified **2 additional receptors** missed by DeepTMHMM v1 — [GLP2R](https://surfaceome.deliverome.org/v1-review/?m=l1-p0724) (DeepTMHMM v2 SP 1–66, matching mouse Glp2r and low 121 a.u. HA-after-Met1 display in Tedman et al.) and [CRHR2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0475) (UniProt `SIGNAL 1–19` uncleaved hydrophobic pseudo-SP with unpaired Cys14; [Rutz et al., 2006](https://pubmed.ncbi.nlm.nih.gov/16766521/)) — which move into `N after SP` with Igκ replacing their native leaders. `OR10G6`, `OR52L1`, and `TLCD1` retain standard N-out profiles behind Igκ.

**Comparison to [Tedman et al. (2026)](https://pubmed.ncbi.nlm.nih.gov/42736269/) across both N-terminal GPCR classes (530 shared GPCRs; 99.2% same SP class):**

- **Leader-free GPCRs (461/530):** Unlike Tedman et al. (who placed tags at residue 1 without a leader, where 223/461 fell < 1,000 a.u.), all 461 prepend the cleaved murine Igκ leader ahead of Met1 to boost translocation and surface display.
- **Native-SP GPCRs (65/530):** 56 keep their native SP (51 before fold, median 3 aa downstream of SP cleavage, matching Tedman's placement rule); 9 swap to Igκ after failing post-tag SignalP 6 cleavage.
- **SP/placement class differences (4/530 — all 4 classified as leader-free residue-1 in Tedman et al.):** [HTR2C](https://surfaceome.deliverome.org/v1-review/?m=l1-p0877) (UniProt `SIGNAL 1–32`), [GLP2R](https://surfaceome.deliverome.org/v1-review/?m=l1-p0724) (DeepTMHMM v2 SP 1–66), and [CRHR2](https://surfaceome.deliverome.org/v1-review/?m=l1-p0475) (UniProt `SIGNAL 1–19` pseudo-SP) move into `N after SP` (replacing their native leader with Igκ rather than tagging ahead of it), and [FZD1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0662) routes to an internal loop (`ECL3 @588`; 0 clashes, `lDDT 0.992`, clear of the Wnt-binding CRD) because DeepTMHMM v1 calls its hydrophobic N-terminal segment (51–62) as an 8th TM helix (N-in/C-in) rather than a cleaved SP.

#### 3. Single-pass type III at residue 1 (41 built CDSs)

Extending our K562 Igκ rescue on leader-free N-out GPCRs (especially for 10 type III proteins with > 100-aa N-tails like `NRG1` and `BMPR1B`), **38/41** type III CDSs carry `igk_tag` — including propeptide-trimmed `PRRG1` (1–20) and `PRRG3` (1–19) so the tag is not removed with their γ-carboxylation propeptide (all 38 pass SignalP 6; 1 is built and flagged on refolding — [PRRG3](https://surfaceome.deliverome.org/v1-review/?m=l1-p1684) shows AFDB-drift-only native lDDT 0.704 < 0.85 after its propeptide trim; [`TYPE3_NTERM.md`](../TYPE3_NTERM.md), [`build_l1_type3_arms.py`](../build_l1_type3_arms.py)). Only the **3** antiparallel dual-topology dimers (`MRAP` human/cyno, `MRAP2`) stay `tag_alone`.

**Igκ leader summary ([Open decision 4](#decisions-we-would-like-reviewers-to-weigh-in-on)).** Overall, **885 of 2,800 built CDSs (31.6%)** carry the cleaved murine Igκ leader (289 N-after-SP swaps, 558 leader-free multipass, and 38 type III) and **1,915 (68.4%)** keep their native sequence (per-group gene lists in [`igk_lists/`](igk_lists/README.md) and code rules in [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)).

#### 4. C-terminal placement (217 built CDSs)

Type II and C-out multipass CDSs (extracellular C-terminus, cytoplasmic N-terminus) take the tag directly before the native stop codon (206 CDSs; diversified linkers in [section 9](#9-domestication-synthesis-compliance-and-linker-diversification)). Eleven shift upstream of the C-terminus: **2** move to passing stalk sites after C-terminal refold failure ([HPN](https://surfaceome.deliverome.org/v1-review/?m=l1-p0864) `@43` and [KLRF1](https://surfaceome.deliverome.org/v1-review/?m=l1-p1070) `@84`), and **9** move upstream of constitutive C-terminal furin cleavage sites caught in our web-verified LLM literature audit — where furin sheds the C-terminal ectodomain during secretory maturation (`ITM2B`, `COL23A1`, `COL25A1`, `EDA`, and `TNFSF12` plus their isoforms/orthologs listed in the table above and [Appendix D](#appendix-d-tag-placement-edge-cases-overrides-and-worked-examples)). Together with the 176 snorkel companions below, [`constructs_l1_cterm.tsv`](../constructs_l1_cterm.tsv) holds 393 constructs; during literature review, `SLC2A11` (`l1-p3279`) and `STEAP1B` (`l1-p2079`) were rerouted from C-terminal to `internal` after primary literature established cytoplasmic C-termini.

#### 5. Internal loops and snorkels (626 built CDSs)

When neither terminus is freely extracellular, we insert the tag into a ranked extracellular loop ([section 8](#8-internal-site-ranking-refold-validation-and-construct-qc)). Across the **626** internally tagged CDSs (**1,186** constructs: **1,010** loops and **176** C-terminal snorkels, capped at ≤ 3 constructs/protein), cytoplasmic-C multipass proteins with poor or crowded loops also receive a **C-terminal snorkel** ([Brown et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24023844/)), which flips the cytoplasmic C-terminus extracellularly via a reversed TM helix. We **never order a snorkel alone** because an extra C-terminal TM helix can alter intracellular motif accessibility and internalization kinetics ([Open decision 3](#decisions-we-would-like-reviewers-to-weigh-in-on)); whenever triggered, it takes 1 of the protein's 2–3 construct slots alongside 1–2 loop constructs.

**Loop & construct allocation ([Open decision 3](#decisions-we-would-like-reviewers-to-weigh-in-on)).** Full extracellular-loop filtering, scoring, and 1–3 construct allocation rules are detailed in [section 8.2](#2-internal-loop-site-selection); across 626 internal CDSs, **231** carry 1 construct, **230** carry 2, and **165** carry 3 (including snorkels; [`l1_internal_arm_decisions.tsv`](../../tag-site-benchmarking/l1_internal_arm_decisions.tsv)).

**K562 pilot calibration.** Live-cell anti-ALFA labeling on six internal-loop constructs ([Brenna Remick](https://www.linkedin.com/in/brenna-remick-phd-91b185144/) and [Maria ter Weele](https://www.linkedin.com/in/maria-ter-weele/); table below) showed that our site and loop percentiles tracked live-cell display cleanly — with `MS4A1` (CD20) as the main exception. Specifically, the top-ranked 35-aa EC1 loop on `SLC2A4` (74th/52nd pct) displayed brightly (81.0%), whereas low-scoring short loops failed on `SLC2A4` EC4 (`39th/22nd`, 13.8%), `AVPR2` ECL3 (`27th/19th`, 8.2%), and `CCR5` ECL3 (1.3%) despite strong N-terminal display controls on `AVPR2` (63%) and `CCR5` (81%). By contrast, on `MS4A1` (CD20), monomer models scored the 47-aa EC2 loop reasonably (`48th/37th` site, `49th` loop) yet live cells showed weak display (17.5%/13.6%) — consistent with possible juxtamembrane crowding (`@146`, 4 aa past TM3) or homomer-dimer burial (`@161`, 3.19 Å from the dimer face in cryo-EM `6VJA`; [Rougé et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32079680/)), neither of which monomer models capture, though reduced expression, folding, or trafficking cannot be ruled out.

| Protein | Site (loop) | Loop context | Site / loop pct | K562 37 °C ALFA+ |
|---|---|---|---|---|
| `SLC2A4` | `@67` (EC1) | 35 aa, unobstructed | **74th / 52nd** | **81.0%** *(6.4× WT)* |
| `SLC2A4` | `@319` (EC4) | 14 aa (8 aa clear), tight | 39th / 22nd | 13.8% |
| `AVPR2` | `@302` (ECL3) | 14 aa, tight (N-term 63%) | 27th / 19th | 8.2% |
| `CCR5` | `@263` (ECL3) | 20 aa, tight (N-term 81%) | — | 1.3% |
| `MS4A1` (CD20) | `@146` (EC2) | 47 aa; 4 aa past TM3 (16.1 Å from dimer) | 48th / 49th | 17.5% |
| `MS4A1` (CD20) | `@161` (EC2) | 47 aa; buried dimer face (3.19 Å in `6VJA`) | 37th / 49th | 13.6% |

Applying both lessons across all 616 internal proteins:

1. **Preferring longer extracellular loops (17 constructs):** Whenever a protein has a passing > 20-aa extracellular loop (> 6 aa from a TM boundary), we include its top-ranked site (`scores 0.555–0.939`, median 0.711) rather than relying solely on a tight micro-loop, staying within the ≤ 3 construct cap.
2. **Homomer-interface clearance (62 proteins):** Using PDB biological assemblies (144 proteins) and [Schweke et al. (2024)](https://pubmed.ncbi.nlm.nih.gov/38325366/) models (170; 232/616 covered; [`build_homomer_contacts.py`](../build_homomer_contacts.py)), we exclude loop sites ≤ 5.0 Å from a homomer interface (72 blocked positions), selecting 57 dimer-clear loops plus 8 snorkel companions (`CALHM2`, `KCNQ1`, `MIP`, `MS4A1`, `SCNN1A`, `SLC30A1`, `TRPM4`, `TRPV6`) — placing [MS4A1](https://surfaceome.deliverome.org/v1-review/?m=l1-p1249) at the dimer-clear EC2 apex `@172` (9.48 Å from the dimer face) plus a snorkel.
3. **C-terminal snorkels (176 constructs; [Open decision 3](#decisions-we-would-like-reviewers-to-weigh-in-on)):** Each snorkel appends a 106-aa module (11-aa Gly/Ser linker, 11-aa juxtamembrane, 26-aa reversed mouse `PDGFRB` TM helix, 7-aa linker, and 51-aa tag; Figure 8, panel 5; [`snorkel_design.py`](../../tag-site-benchmarking/snorkel_design.py)). On cytoplasmic-C multipass proteins, we pair a snorkel with 1–2 loop constructs whenever (1) the top loop's 5-feature absolute quality score ([section 8](#2-internal-loop-site-selection)) falls below 0.741 (25th percentile of published internal sites; raising this threshold to < 0.80 or < 0.837 would add up to 92 or 155 snorkels), (2) the best loop is ≤ 20 aa, ≤ 6 aa from a TM helix, or fails refolding, or (3) a homomer-interface veto leaves < 10 aa clear or no high-scoring dimer-clear loop (< 0.82). Extending the first linker from 11 to 30 aa rescued 0/5 failing snorkels and broke both controls ([`snorkel_spacer_test.json`](../../tag-site-benchmarking/snorkel_spacer_test.json)), so we keep 11 aa. The order carries 176 snorkel constructs, 174 of which pass refolding (174/176; 2 built flagged).

## 8. Internal-site ranking, refold validation, and construct QC

For **626** library proteins (94.6% multipass), neither terminus sits freely outside the cell, so we insert the 51-aa tag inside an exposed extracellular loop (paired with a C-terminal snorkel when loops are weak or crowded) and check every construct structurally. Below we cover native 3D structure models, our four-step loop-selection pipeline (calibrated on a hand-audited gold standard of published internal-tag insertions), validation of both loop ranking and ColabFold refolding, and the final construct summary and literature audit across all **2,800** CDSs (**3,360** constructs; full benchmarks in [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks)).

### 1. Native 3D structure models

Every geometric step below — membrane orientation, local flexibility (`pLDDT`), solvent accessibility (`RSA`), oligomer clearance, and tagged refold comparison — requires an exact-sequence 3D model of the built protein. Because AlphaFold DB v6 models ([Varadi et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37933859/)) fetched by UniProt accession can represent a different isoform from our built CDS — and length checks alone miss 23 same-length sequence differences — we verify every fetched model residue for residue against the built protein (**2,459** active AlphaFold DB v6 models; audit in [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks)). Every mismatched or missing CDS receives a dedicated untagged ColabFold 1.6.2 model ([Mirdita et al., 2022](https://pubmed.ncbi.nlm.nih.gov/35637307/); AlphaFold2 weights, [Jumper et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34265844/); **341** CDSs), giving 100% exact-sequence native structure coverage across all **2,800 / 2,800** active CDSs ([`library_manifest_l1.tsv`](../library_manifest_l1.tsv)).

### 2. Internal loop-site selection

All **626** internal CDSs (553 genes; 94.6% multipass) are built in **1,186** constructs (**1,010** loops and **176** C-terminal snorkels; ≤ 3 constructs/protein). Loop constructs come from [`design_l1_internal_v8_prodomino.py`](../design_l1_internal_v8_prodomino.py) and literature-verified functional-clearance placements, supplemented by 17 > 20 aa long-loop picks, 8 MHC-I/`MR1` α3-stalk sites (incl. `HLA-F`), and 3 literature backups (`SLC2A1`, `SLC15A1`, `ABCB1`). For each internal protein, site selection proceeds in four deterministic steps:

1. **3D membrane-side gate ([TMDET](https://pubmed.ncbi.nlm.nih.gov/15539454/) / TmAlphaFold).** Because 1D topology predictors like DeepTMHMM v1 can flip short loops across the lipid bilayer, we orient all 579 scorable internal CDSs (multipass plus scorable single-pass; remaining single-pass/GPI overrides lack a multipass slab) in a 3D membrane slab using TMDET ([Tusnády et al., 2005](https://pubmed.ncbi.nlm.nih.gov/15539454/)) via TmAlphaFold ([Dobson et al., 2023](https://pubmed.ncbi.nlm.nih.gov/36318239/); 440 CDSs) or a helix-axis fit (139 CDSs; median 7.8° / 2.3 Å from TMDET). Only residues clearing **≥ 14.0 Å** above the membrane mid-plane qualify — a cutoff calibrated to the shallowest published surface-displayed internal tag (`CNR1 @179`; full cutoffs in [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks); [`l1_extracellular_mask_residues.tsv`](../membrane-side-gate/l1_extracellular_mask_residues.tsv)).
2. **Hard biological vetoes (before ranking).** Before scoring surviving extracellular junctions, we hard-veto sites that would disrupt folding, maturation, oligomerization, or ligand binding: flanking disulfide cysteines (positions 0/+1), split N-glycan sequons (−1/0), deposited/homolog/literature ligand contacts (`n−2` to `n+3`, e.g. catching `SLC1A3 @156`, `STEAP4 @234`, `XKR8 @40`, and shifting `SLC6A2 @197 → @195`), cleaved UniProt `PROPEP` propeptides, sites < 12 aa from a GPI ω-site, and **structural homomer interfaces ≤ 5.0 Å** from either flanking residue (`n` or `n+1`; [`build_homomer_contacts.py`](../build_homomer_contacts.py), [`l1_homomer_contacts.tsv.gz`](../l1_homomer_contacts.tsv.gz)). Interface gaps ≥ 5 aa split contiguous spans so dimer-clear lengths trigger snorkels accurately. Automated post-build checks ([`membrane-side-gate/`](../membrane-side-gate/)) verify that none of the **1,042** built loop constructs place a tag on the cytoplasmic face, inside the lipid bilayer core (except the literature-validated `KCNQ2 @123` S1–S2 HA site), or inside a cleaved propeptide, while keeping every site ≥ 12 aa from a GPI ω-site and ≥ 25 aa apart when two sites share a loop (2 edge cases built flagged: `ATRN @1038` single-pass, `SLC44A1 @273` unconfirmed face).
3. **Two-stage scoring (within-protein ranking, then cross-protein quality):** Candidate site selection separates two questions — *where* on a given protein to insert the tag, and *how strong* its best loop is relative to published insertions:
    - **Stage 1 — Within-protein ranking (`s_rank`, which loop to pick):** Surviving extracellular junctions in a protein are scored on a 0–1 within-protein percentile scale (1 = most tolerant) by equally averaging local AlphaFold flexibility (lower `pLDDT` across a ±5-aa window) and [ProDomino](https://pubmed.ncbi.nlm.nih.gov/40759748/) predicted insertion tolerance ([Wolf et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40759748/)). Sites near buried cores, domain boundaries, disulfide cysteines, steric crowding, or heteromer/homomer interfaces receive small Empirical-Bayes downward penalties ([`design_l1_internal_v8_prodomino.py`](../design_l1_internal_v8_prodomino.py); exact equations and calibration in [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks)).
    - **Stage 2 — Cross-protein quality score (`s_abs`, whether to add backups or a snorkel):** Because within-protein percentiles always produce a "#1" residue even on a cramped transporter with no good loops, a separate 0–1 logistic model (combining `pLDDT`, ProDomino, solvent exposure, steric crowding, and distance to neighboring domains; trained on our hand-audited dataset of 149 confirmed extracellular insertions across 108 human surface proteins, [subsection 3 below](#3-validation-literature-gold-standard-and-colabfold-refolding)) rates each loop on an absolute cross-protein scale. The median (`0.837`) and 25th percentile (`0.741`) of out-of-fold peak scores across published tag-hosting loops set the construct-count and snorkel thresholds in step 4.
4. **Construct count (1–3 per protein) and snorkel pairing.** Each internal human reference protein gets **1** loop construct if a single loop reaches ≥ 0.837, **2** if a runner-up region reaches ≥ 90% of the top score (within 10%), and up to **3** if no loop reaches 0.837 (same-loop picks ≥ 25 aa apart, preferring > 20 aa loops over tight micro-loops); isoforms and orthologs keep their single best loop construct. On cytoplasmic-C multipass proteins whose top loop scores < 0.741, is ≤ 20 aa or ≤ 6 aa from a TM helix, fails refolding, or has < 10 aa clear / no high-scoring site outside a homomer veto, a C-terminal snorkel takes 1 of the 2–3 construct slots alongside 1–2 loop constructs ([section 7](#5-internal-loops-and-snorkels-626-built-cdss), [Open decision 3](#decisions-we-would-like-reviewers-to-weigh-in-on)).

### 3. Validation: literature gold standard and ColabFold refolding

- **Loop-ranking validation (156 audited literature sites; [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks)):**
  To test whether simple structural rules or a trained ML ranker better locate tolerated loop sites, we built a hand-audited gold standard: an LLM literature search extracted 176 candidate internal insertions across 127 human surface proteins, and we verified every row against its primary paper in canonical UniProt numbering (156 confirmed sites on 113 proteins; 149 DeepTMHMM-extracellular on 108 proteins). Evaluated under **5-fold `GroupKFold` cross-validation** across all **108** proteins (held out by gene and by HGNC gene family; reweighted to L1's 94.6%-multipass class mix), our deployed `50/50 ProDomino + (−pLDDT)` composite with strict in-fold Empirical-Bayes soft penalties and hard contact vetoes leads on both **Top-1 accuracy** (**50.9%** within ±10 aa at L1's class mix; 45.4% unweighted) and **Top-3 recovery** (**78.7%** gene split / **79.9%** HGNC-family split; 71.3% / 72.2% unweighted; `AUROC 0.771` vs. `0.781` unvetoed), matching or edging out a trained random forest (73.9% L1-mix Top-3; 50.4% Top-1). Its clearest separation over individual predictors and the trained forest appears on **Top-1 precision at tighter ±3 to ±5 aa loop-apex tolerances**: **34.9% (±3 aa)** and **44.4% (±5 aa)** at L1's class mix (29.6% / 39.8% unweighted; 5.6% exact; Top-3 **54.4% / 69.2%**), ahead of ProDomino alone by +11 to +13 percentage points (39.8% vs. 27.8% unweighted at ±5 aa, `p = 0.041`), EpicTope by +14 to +15 points (39.8% vs. 25.0%, `p = 0.007`), and the trained forest by +7 to +10 points ([Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks), Figures S3–S4). Notably, `low pLDDT` with the same vetoes and EB penalties already captures most of this performance (75.9% L1-mix Top-3, 39.1% ±5-aa Top-1); blending ProDomino 50/50 adds a modest, consistent lift (+2.8 to +5.3 points, `p = 0.21–0.51`) while hedging against single-modality AlphaFold confidence artifacts — and avoids fitting 800 tree weights to 108 literature proteins. On an independent check against [TOPDB v3.3](https://topdb.unitmp.org/) epitope insertions, built L1 picks land within 5 residues of a published insertion on **5/6** overlapping internal-tag proteins (**3/6** from purely automated/structure-cleared picks — `ABCG2`, `AQP1`, and held-out `ANO7` — plus two manual literature backups, `SLC15A1 @106` and `ABCB1 @741`).
- **Structure-refold validation (3,360 / 3,360 ColabFold refolds; 263 benchmarked insertions; [Appendix E](#appendix-e-internal-site-ranker-and-refold-validation-benchmarks)):**
  We refold every ordered construct (**3,360 / 3,360**) as its full tagged protein with ColabFold 1.6.2 and score it against the untagged structure ([`score_tagged_folds.py`](../tag_refold/score_tagged_folds.py)). Under our standard binary check, a construct passes unless native Cα lDDT < 0.85, local ±15-aa site lDDT < 0.70, SpyTag003 or ALFA relative SASA < 0.25, ≥ 5 epitope residues pack onto the protein, or the tag forms a confident helix. Benchmarking on **263** insertions of the exact 51-aa tag revealed that binary AFDB pass/fail verdicts cannot separate working from failing insertions (`AUROC 0.51–0.53`) due to two opposite failure modes: the native MSA holds buried cores rigid (missing clashes on buried helices), whereas AFDB baseline drift falsely fails small proteins (≤ 300 aa, failing 7/13 working sites). By contrast, two continuous metrics from the exact same refolds carry strong signal: **matched untagged (`own_ref`) lDDT** (`AUROC 0.69–0.78`) and **tag–protein steric clashes (< 2.5 Å, `AUROC 0.71–0.75`, 6.5× failure enrichment)**.
- **Resulting refold policy for v1:** Accordingly, binary refold verdicts **flag rather than omit** constructs (except clear mechanistic defects such as epitope packing onto a folded domain or a spurious tag helix). We used `own_ref` lDDT and clash screening for targeted construct upgrades (clearing 51/102 AFDB-drift flags, rescuing `PANX1`, swapping high-clash sites on `SLCO4C1` and `SLC6A1`, and dropping 1 redundant failing construct on `SLCO6A1`) and archived continuous refold and membrane-proximity covariates for every ordered construct in [`l1_order_refold_covariates.tsv`](l1_order_refold_covariates.tsv) (3,084 clean [91.8%], 234 clash/burial risk [7.0%], 42 AFDB-drift-only [1.3%]) so the v1 screen can calibrate an empirical structural filter directly.

### 4. Final construct summary and literature audit

Across the entire library (**2,800** CDSs, **3,360** constructs), **96.6% (3,247 / 3,360)** pass standard ColabFold refolding (113 flagged and retained for downstream QC) with **100% residue-for-residue agreement** (3,360 / 3,360) between every folded structure and the recoded synthesis FASTA — 2,769 verified as the full precursor and 591 residue-1 Igκ constructs verified as the mature chain after leader cleavage ([`fold_order_check.py`](fold_order_check.py), [`fold_order_check.tsv`](../fold_order_check.tsv), [`l1_consistency.py`](../l1_consistency.py)). `Multipass res 1` drives 54% (61/113) of all refold flags because short leader-free GPCR N-terminal tails place SpyTag003 close to the extracellular loop bundle (55/61 `clash_or_burial_risk` — predominantly low SpyTag003 RSA with ALFA still solvent-exposed — and 6/61 AFDB drift-only; all 61 are built and flagged with ALFA as the display control):

| Placement | CDSs | Built | Refold of the built constructs |
|---|---:|---:|---|
| N after SP | 1,358 | 1,358 | 1,344 pass; 14 fail (built and flagged) |
| N at residue 1, multipass | 558 | 558 | 497 pass; 61 fail (54% of all flags; built and flagged; [`multipass_refold_dispositions.tsv`](../multipass_refold_dispositions.tsv)) |
| N at residue 1, type III | 41 | 41 | 40 pass; 1 fail (built and flagged; [`type3_decisions.tsv`](../type3_decisions.tsv)) |
| C-terminal | 217 | 217 | 217 constructs: 213 pass (203 C-terminal, 8 before furin, 2 stalk), 4 fail (3 C-terminal, 1 `ITM2B` before furin) |
| internal | 626 | 626 | 1,010 loop + 176 snorkel = 1,186 constructs: 1,153 pass (979 loop + 174 snorkel), 33 fail (31 loop + 2 snorkel); no CDS's only construct is a snorkel |
| **All with a tag path** | **2,800** | **2,800** | **3,360 constructs: 3,247 pass, 113 fail (96.6% pass); every failure is built and flagged** |

**Web-verified literature and structural audit (1,376 CDSs).** Automated predictors alone can miss primary-literature cleavage sites, covalent disulfide loops, split N-glycan sequons, or wrong-side termini. Before finalizing the design, we ran a deterministic pre-check plus multi-pass web-verified LLM literature audit across **1,376 CDSs** (50.2% of the library, including **100% of all 616 internal-loop CDSs**), paired with post-tag SignalP 6.0 checks on all 1,909 N-terminal constructs (0 lost SPs after 2 Igκ swaps), a 3D `SG–SG` AlphaFold disulfide sweep across all 1,312 N-after-SP constructs (43 covalent `Cys1` splits resolved upstream of `Cys1`), and an N-terminal N-glycan sequon sweep (12 split sequons cleared). Every verified defect was resolved and validated via **163** new ColabFold tagged refolds plus **8** native folds — spanning 2 non-surface exclusions, 3 reference proteoform upgrades, 5 replacement isoforms, 3 multipass rescues, 9 Type II furin stalks, 76 N-terminal updates, 7 Type III propeptide/start trims, 43 internal loop relocations, and 14 redundant defective-construct drops. Full category counts, gene lists, and audit protocol are in [Appendix E](#web-verified-literature-and-structure-audit), and all 2,032 construct-level verdicts, rationales, and primary citations are publicly inspectable on [surfaceome.deliverome.org/v1-review/](https://surfaceome.deliverome.org/v1-review/) and in our [LLM literature-review ledger](r3_agent_review_public.tsv).

## 9. Domestication, synthesis compliance, and linker diversification

**Domestication and motif cleanup.** We clear `BbsI`, `Esp3I` (shuttle), and `BsaI` from every ORF by synonymous edits only, preserving native codons everywhere else — editing 8,504 codons across 2,456 of v1's **2,800** CDSs (median 3, max 20; 344 untouched; [`audit_domestication_barcodes.py`](../audit_domestication_barcodes.py)). Each vector carries two inward-pointing `Esp3I` sites for single-reaction backbone shuttling; unused Type IIS sites (`AarI/PaqCI`, `BtgZI`, `SapI`) are cataloged in [`l1_domestication_barcode_audit.json`](../l1_domestication_barcode_audit.json).

Auditing those 8,504 edits cleared all **14** inadvertently introduced motifs (3 poly(A), 7 6-mer splice-donor, and 4 early-ATG codons via [`synthesis_compliance.py`](../synthesis_compliance.py) and hardened [`seqtools.domesticate()`](../../../../src/deliverome_analysis/cloning/seqtools/__init__.py)), leaving **0** domestication-introduced poly(A) signals or 6-mer `GT[AG]AGT` splice donors. We also swept every built ORF for **native internal `AATAAA` motifs paired with a strong downstream `GT/T`-rich (DSE) element** (premature-polyadenylation signals that can truncate lentiviral genomic RNA during packaging), clearing all editable sites across **21** CDSs by silent 1-nt recoding (the identical site inside the protected native SP of `GLIPR1L1` ref & isoform is intentionally retained).

**Synthesis compliance.** While evaluating Twist alongside other synthesis vendors, we first benchmarked an untagged draft of 2,735 CDSs on Twist's complexity scorer to calibrate our local proxy rules: 2,290 Low, 316 Medium, 104 High, and 25 Not Accepted (13 Tn5 mosaic-end [`Tn5-ME`] near-matches triggering rejection, 11 high-GC 100-bp windows, 1 long tandem repeat in `CLEC4M`). Those calibrated local proxy rules in [`synthesis_compliance.py`](../synthesis_compliance.py) reproduce all 25 draft refusals and screen all **3,360** final tagged inserts across **2,800** members (targeting 50-bp GC ≤ 88%, no `Tn5-ME` near-match, no ≥40-nt exact direct repeat, and no ≥100-nt near-repeat; [`synthesis_compliance_summary.json`](../synthesis_compliance_summary.json)) before live Twist scoring at order submission:

| Stage (3,360 tagged inserts / 2,800 members) | Low | Medium | High | Not Accepted | Edits applied |
|---|---:|---:|---:|---:|---|
| Before recoding | 2,416 | 723 | 177 | 44 | — |
| After minimal synonymous recoding ([`synthesis_recodes.tsv`](../synthesis_recodes.tsv)) | **2,428** | **906** | **26** | **0** | 244 inserts (195 fixable High/Not-Accepted + 49 Low/Medium motif-cleanup; 835 codons across 199 members: 540 GC50, 239 repeat, 30 native `AATAAA+DSE`, 12 Tn5 ME, 7 splice donor, 4 early ATG, 3 domestication poly(A); remaining 26 High sit inside protected native SPs) |

All **26** remaining High-complexity warnings sit strictly inside protected native signal peptides (90–98% GC 50-bp windows) left unedited to preserve cleavage; if Twist's live scorer refuses any at order submission, we will apply minimal 1–2-codon synonymous edits inside the hydrophobic core and re-verify cleavage with SignalP 6. Automated offline checks verify exact protein identity ([`fold_order_check.tsv`](../fold_order_check.tsv)), common human codons (≥ 10% human usage, 0 rare codons; [Nakamura et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10592250/)), zero new restriction/poly(A)/splice/Tn5-ME sites, byte-identical protected regions (`Met1`, 51-aa tag ±1 flanking codon, Igκ leaders, native SPs +3 codons, wrappers, and readout block), and 0 off-target barcode hits ([`synthesis_compliance.tsv`](../synthesis_compliance.tsv)).

**Linker, tag-variant, and snorkel diversification.** As modeled in [section 3](#3-barcode-swapping-in-the-pool), we diversify shared synthetic segments across three shared elements while leaving native ORFs untouched:

- **Linkers:** Every construct's four `GGGGS` linkers are synonymously diversified so all **3,360 tag sequences are unique** (verified by [`l1_pool_qc.py`](../l1_pool_qc.py)), and terminal 15-nt linker blocks are unique across all C-terminal and snorkel constructs (dropping worst-partner C-terminal tracts to the 56-nt floor: 41-nt fixed tail and 15-nt terminal linker).
- **20 synonymous tag variants:** `SpyTag003` (48 nt) and `P-ALFA-P` (45 nt) each draw orthogonally from **20 synonymous tag variants** ([`assign_l1_tag_palette.py`](../assign_l1_tag_palette.py), [`l1_tag_palette.tsv`](../l1_tag_palette.tsv), [`l1_tag_palette_assignments.tsv`](../l1_tag_palette_assignments.tsv); 400/400 pairs used, 166–170 constructs per variant). Every variant avoids rare codons (≥ 16% usage in `SpyTag003`, ≥ 13% for 6-codon Leu in `P-ALFA-P`), caps pairwise overlap at ≤ 14 nt / ≤ 11 nt, and passes ±40 nt flanking motif checks (Type IIS, splice, poly(A), RBP, homopolymer, Tn5-ME, GC) plus ±20 nt ViennaRNA folding.
- **Snorkel modules & native homology:** Each of the 176 snorkel constructs carries its own diversified 55-aa module DNA ([`diversify_snorkel_modules.py`](../diversify_snorkel_modules.py); pairs share ≤ 29 nt). All **249** CDSs exceeding our 100-nt shared-tract gate arise from native 3′ ORF homology (same-gene isoform/ortholog pairs and paralogs, including `OR9G1/OR9G9` at 102 nt and `FCGR2A/FCGR2C` at 174 nt; [`l1_swap_risk.tsv`](../l1_swap_risk.tsv)), which is never recoded.

## 10. How the library is ordered

**Plates and target DNA amounts.** We will order all 3,360 constructs as purified plasmid at **100 ng/µL** in IDTE buffer (10 mM Tris, 0.1 mM EDTA, pH 8.0), stored at −80 °C in low-binding 96-well plates sorted shortest-first by synthesized insert length so each plate holds similar-length inserts ([`l1_order_plan.tsv`](l1_order_plan.tsv); we are still benchmarking V-bottom vs. skirted PCR 96-well and **384-well** formats). The **3,360** constructs across **2,800** built CDSs fill **35** plates completely, with 96 constructs on Plate 35 (Figure 10).

![Ordered insert-length histogram and per-plate length windows across all 35 stock plates](figures/l1_insert_length_by_plate.png)

*Figure 10. Ordered insert-length distribution across the 35 length-sorted 96-well stock plates. (A) Stacked 25-nt insert-length histogram colored by stock plate (shortest first, Plates 1–35), with dotted brackets marking the widening length windows of tail Plates 31–35. (B) Per-plate insert lengths across all 35 plates (Plates 2–33 span narrow length windows, whereas the high-mass tail concentrates spread on Plates 34–35 and Plate 1). Data: [`l1_order_plan.tsv`](l1_order_plan.tsv). Generated by [`plot_plate_length_histogram.py`](plot_plate_length_histogram.py).*

Our preferred tier is **8–10 µg** per construct, requiring zero top-ups (the longest construct needs `≤ 9.9 µg` even at a 3.5×/kb packaging slope; below). At a **4 µg** baseline (4 µg ordered → 3 µg delivered at 75% minimum vendor yield `= 30 µL` at 100 ng/µL: two 5-µL pooling plates and one 20-µL stock plate), only the **108** constructs over 4.3 kb exceed a single 5-µL pooling well and need a single top-up tier (e.g., **10 µg**). Delivered concentration scales total master-pool mass proportionally (at 3.5×/kb: **247.8 µg** per pool at 100 ng/µL, **185.8 µg** at 75 ng/µL, **123.9 µg** at 50 ng/µL).

**Length-weighted pooling strategy (direct 100 ng/µL, 2 µL/well subplate pooling).** Longer lentiviral genomes package at lower functional titer (~2×/kb in [Sweeney & Vink, 2021](https://pubmed.ncbi.nlm.nih.gov/34095341/) to ~3.5×/kb in [Moon et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42031729/); [section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates)). Across our 497–5,570 nt inserts in our [EF1α backbone vector](../p0076_EF1a_IRES_puro_backbone.gb) (unspliced packaged genomes 5.6–10.6 kb; plasmids 8,941–14,014 bp), shortest-to-longest weighting spans **34×–576×** in moles, or **53×–902×** in DNA mass/volume including plasmid size:

| Assumed titer drop per kb | Longest vs. median (`pmol` / `ng`) | Longest vs. shortest (`pmol` / `ng`) | Extra DNA > 4.3 kb at 4 µg base (delivered / ordered) | Largest single order |
|---|---:|---:|---:|---:|
| 2.0× | 14× / 19× | 34× / 53× | 42.4 µg / 56.5 µg | 6.2 µg |
| 2.5× | 32× / 44× | 104× / 164× | 59.5 µg / 79.3 µg | 7.4 µg |
| 3.5× | 115× / 157× | 576× / 902× | 90.7 µg / 120.9 µg | 9.9 µg |

We pool directly from 100 ng/µL stock plates at a uniform 2 µL/well into **2 half-plate subpools per plate** (**70 tubes**), then combine subpools at their geometric-mean volumes (all transfers ≥ 0.8 µL, requiring no intermediate dilutions):

| Strategy (at 100 ng/µL, 2 µL/well on Plates 1–33, scaled up on Plates 34–35; 3.5×/kb) | Subpool tubes | Worst construct vs. ideal | **Total library skew (max / min)** | 95% of constructs within | Master-pool transfer range |
|---|---:|---:|---:|---:|---|
| No length weighting (equimolar) | 35 | ~116× | **576×** (molar) | — | uniform |
| **1 pool / plate** (all 35 plates) | 35 | 2.23× (plate 35) | **4.98×** | 1.20× | 3.64–1,159.4 µL |
| **2 subpools / plate** *(recommended)* | 70 | 1.79× (plate 35) | **3.22×** | 1.09× | 1.75–720.5 µL |
| **4 subpools / plate** | 140 | 1.57× (plate 35) | **2.48×** | 1.04× | 0.83–410.9 µL |

At 2.0×–2.5×/kb, `2 subpools/plate` cuts total skew to **1.97×–2.39×** (95% within 1.05×–1.06×). Because intra-plate length spread sits on just 2–3 tail plates (Figure 10B and Figure 11B), we can optionally split those extreme plates into 4–8 subpools (1–2 column strips) while keeping Plates 2–33 at 2 subpools/plate. A uniform 2 µL/well covers Plates 1–33, with slightly larger uniform volumes on Plates 34–35 for the high-mass tail.

![Expected library skew and subplate pooling discretization error](figures/l1_pooling_volume_by_length.png)

*Figure 11. (A) Expected representation vs. ideal across insert length (`n = 3,360` constructs) comparing equimolar pooling under a 3.5×/kb titer drop (crimson, 576× span), guessing 3.5×/kb if the true slope is 2.0×/kb (amber dashed, 17× overcorrection — showing why pre-pooling slope calibration matters), and calibrated 2-subpool/plate pooling (teal). (B) Per-construct discretization error (`realized / ideal` DNA) across all 35 length-ordered stock plates at 2 µL/well from 100 ng/µL, comparing 1, 2, and 4 subpools/plate at 3.5×/kb. Data: [`l1_order_plan.tsv`](l1_order_plan.tsv), [`l1_order_plan_summary.json`](l1_order_plan_summary.json). Generated by [`order_plan.py`](order_plan.py).*

**Pre-pooling 3-plasmid titer ladder.** Subplate discretization error is tiny next to misestimating the titer slope (Figure 11A: 16× overcorrection at 3.5×/kb if true loss is 2.0×/kb). Before pooling, we measure the empirical slope across 3 `EF1α` L1 plasmids spanning **3.16 kb** (6.1, 7.6, and 9.3 kb LTR-to-LTR unspliced genomes: `FOLR1` 6,130 / 9,520 bp, `TFRC` 7,648 / 11,038 bp, `PTPRC` 9,286 / 12,676 bp unspliced genome / plasmid), packaged in parallel from equimolar input in 3 replicates and titered by low-MOI integrated-copy qPCR/ddPCR. We then set the empirical length-weighting factor in [`order_plan.py`](order_plan.py) and verify pooled representation and template switching by barcode and long-read sequencing ([section 3](#3-barcode-swapping-in-the-pool)).

## 11. Reproducibility and provenance

Every sequence, tag site, table, and figure is generated deterministically from pinned inputs (with fixed seeds for barcode generation, isoform/ortholog draws, and linker/snorkel diversification) and can be replayed **CPU-only and completely offline** — because GPU-heavy predictor outputs (ColabFold refolds, DeepTMHMM, SignalP 6, ProDomino) are cached and pinned inside the reviewer bundle alongside locked Python 3.14 (`uv.lock`) and Docker environments:

| Resource | Where to find it | Scope |
|---|---|---|
| **Public review repo, decision logs & site rationales** | [Deliverome-Project/deliverome-surfaceome-library-v1](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1) ([package README](README.md), [`REBUILD.md`](../REBUILD.md), [`CODE_MAP.md`](../CODE_MAP.md), [`DECISION_LOG.md`](DECISION_LOG.md), [LLM literature-review ledger](r3_agent_review_public.tsv), [`EXPORT_MANIFEST.json`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/blob/main/EXPORT_MANIFEST.json)) + interactive reviewer at [surfaceome.deliverome.org/v1-review/](https://surfaceome.deliverome.org/v1-review/) | Full build code, locked environment, decision logs (rationale and alternatives considered) for every reversible protein-level choice, and live public web-verified LLM literature-review verdicts, rationales, and citations |
| **Pinned external, processed & archival data** | **Two open-access Zenodo archives** (Rebecca J. Carlson, Brenna C. Remick, Maria A. ter Weele): (1) GitHub review repo Concept DOI [10.5281/zenodo.24570263](https://doi.org/10.5281/zenodo.24570263) and (2) standalone offline reproducibility bundle (3.62 GB: git bundle + `l1-pinned-releases.tar` + `l1-reviewer-bundle.tar.gz` + `RERUN.md` + `SHA256SUMS`) evergreen Concept DOI [10.5281/zenodo.24910923](https://doi.org/10.5281/zenodo.24910923) + public R2 mirror (indexed in [`bundle_manifest.tsv`](bundle_manifest.tsv)) + [latest GitHub release](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/latest) | Permanent, self-contained DOI-archived release enabling full offline CPU-only replay without external hosting, plus 3,696 pinned bundle files (2,996 public R2 files, 3.56 GB + 1.32 GB UCSC Xena = 4.88 GB total) covering Ensembl 115/116, AlphaFold DB v6, UniProt, Pfam 39.0, HPA v23, GTEx v10, and surfaceome v1.3.0 |
| **Order of record** | Synthesis-recoded FASTA with assigned 20-nt barcodes & 20 synonymous tag variants ([`l1_order_inserts_recoded.fasta`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/latest/download/l1_order_inserts_recoded.fasta), SHA-256 `8e110bd06c9de25f`) + [`l1_order_catalog.tsv.gz`](l1_order_catalog.tsv.gz) + [`l1_barcode_assignments.tsv`](../l1_barcode_assignments.tsv) + [`l1_tag_palette.tsv`](../l1_tag_palette.tsv) + [full circular plasmids & GenBank maps](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/releases/tag/full-vectors-2026-12-15-r2) ([`build_full_vectors.py`](https://github.com/Deliverome-Project/deliverome-surfaceome-library-v1/blob/main/library/l1/orf-design/build_full_vectors.py)) | One canonical file holds all **3,360** constructs across **2,800** built CDSs |
| **Automated offline checks** | [`library_pipeline.py`](../library_pipeline.py) `verify` (30/30), [`run_review.py`](run_review.py), [`order_plan.py`](order_plan.py), [`fold_order_check.py`](fold_order_check.py), [`l1_consistency.py`](../l1_consistency.py), [`l1_pool_qc.py`](../l1_pool_qc.py), [`synthesis_compliance.py`](../synthesis_compliance.py) `--check` | Reproduces all 30/30 pipeline stages byte-for-byte, verifies 100% sequence-to-fold and prose-to-table identity, and enforces all biological, barcode, and synthesis rules |

---

## Appendix A: Barcode filter stack and readout flank design

Referenced in [section 2](#2-the-barcode-and-readout-region-and-the-assays-it-could-support).

### Nine-rule barcode filter stack

| Rule | Why | Source |
|---|---|---|
| GC 40–60% | amplification and sequencing behavior | [Hawkins et al., 2018 (FREE)](https://pubmed.ncbi.nlm.nih.gov/29925596/); [Shiroguchi et al., 2012](https://pubmed.ncbi.nlm.nih.gov/22232676/) |
| no homopolymer run above 2 | miscalls and indels in homopolymers | [Hawkins et al., 2018 (FREE)](https://pubmed.ncbi.nlm.nih.gov/29925596/) |
| no `ATG` anywhere | a spurious start codon in the readout region | ours |
| no `AATAAA`, and none of its 18 single-base point mutants | a polyadenylation signal would truncate the transcript | [Vainberg Slutskin et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29410437/) |
| no 3-bp non-overlapping self-complementarity | hairpins | [Hawkins et al., 2018 (FREE)](https://pubmed.ncbi.nlm.nih.gov/29925596/) |
| no conserved microRNA 6-mer seed target site (207 sites from 219 conserved human families) | the repression described above | [TargetScanHuman 8.0](https://www.targetscan.org/vert_80/) ([McGeary et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31806698/)) |
| no `GT[AG]AG` splice-donor core | a cryptic donor here would splice out the IRES and the selection marker | ours |
| no BbsI, Esp3I/BsmBI or BsaI sites (both strands) | avoids cloning-enzyme cuts inside barcodes (palindromic 6-cutters are already excluded by the 3-bp self-complementarity rule) | ours |
| min Levenshtein distance ≥ 3 and min Hamming distance ≥ 4 | corrects one substitution or single-base indel over the full 20-nt barcode | [Vainberg Slutskin et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29410437/); [Hawkins et al., 2018 (FREE)](https://pubmed.ncbi.nlm.nih.gov/29925596/) |

The microRNA rule rejects 6-mer seed matches (from the 219
broadly conserved and conserved human families out of 2,064 total in TargetScanHuman 8.0; committed
at [`mirna_seed_sites.tsv`](../../vector-design/mirna_seed_sites.tsv))
rather than 7mer-m8 sites, and since every 7mer-m8 site contains its 6-mer core, the 6-mer rule
rejects a strict superset. The splice-donor rule is ours and has no published precedent; it exists
because the barcode sits upstream of an IRES in the same transcript.

### Full-context RBP and poly(A) motif screen

In addition to the nine intrinsic rules above, [`rbp_motif_screen.py`](../rbp_motif_screen.py) and [`reserve_barcodes.py`](../reserve_barcodes.py) screen every barcode across its full flanking context (`5′ handle + 20-nt barcode + 3′ T9A flank + CS1 + 3′ Esp3I`) for five destabilizing or truncating RNA-binding-protein and poly(A) motifs: **Pumilio** (`TGTA[ACT]ATA`), **AU-rich element (ARE)** (`ATTTA`), **CPEB** (`TTTTAT` / `TTTTAAT`), **poly(A)** (`AATAAA` / `ATTAAA`), and **CFIm25** (`TGTA` pairs within 50 nt).

### Readout 3′ flank (`T9A` vs. Feldman native `T` and `T9C`)

| Base 9 | Splice-donor motif | Hairpin with the padlock arm | Added miRNA seed 7-mer | RT-site Tm |
|---|---|---|---|---:|
| T (Feldman) | `GGG·GTAAG`, in the packaged transcript | Tm 42.5 °C, ΔG −0.38 | none | 53.4 °C |
| C (earlier) | none | `GGGC`/`GCCC` stem, Tm 62.2 °C, ΔG −2.13 | miR-636 | 56.7 °C |
| A (adopted) | none | Tm 43.4 °C, ΔG −0.36 | none | 54.0 °C |

### Barcode-swapping scenario breakdown (Section 3)

Referenced in [section 3](#3-barcode-swapping-in-the-pool) (Figure 5). Exact modeled upper-bound integrant fractions across the 3.5×/kb length-weighted 3,360-construct pool:

| Shared sequence | Present in | No codon diversification | Linkers only (fixed tags) | **Order of record: linkers + 20 tag variants** | All 3,360 tags recoded |
|---|---|---:|---:|---:|---:|
| the constant tail between stop codon and barcode (T7 included) + C-terminal tag mislabels* | every pair | 2.21% | 2.18% | **2.16%** | 2.17% |
| the tag (wrong-protein fusions) | every pair | 4.31% | 2.95% | **0.14%** | 0.03% |
| native sequence or tag sequence shared by a specific partner | siblings, isoforms, orthologs, paralogs | 0.19% | 0.22% | **0.17%** | 0.14% |
| **total wrong-protein integrants** | | **6.72%** | **5.34%** | **2.47%** | **2.34%** |
| *SP-to-SP leader swaps (same mature protein, tracked separately)* | *cleavable-SP pairs* | *3.15%* | *2.20%* | ***0.11%*** | *0.03%* |
| *combined (wrong protein + SP-to-SP leader swap)* | | *9.87%* | *7.54%* | ***2.58%*** | *2.37%* |

*\*The 2.21% → 2.18% → 2.16% → 2.17% drop comes from C-terminal-tagged constructs: recombination inside a C-terminal tag transfers an intact upstream ORF onto another barcode (counted as a mislabel rather than a chimera), contributing 0.053% without diversification, 0.022% with diversified `GGGGS` linkers alone, 0.0008% with 20 synonymous tag variants, and 0.0002% when all 3,360 tags are recoded.*

## Appendix B: Surface-proteomics gap audit and trafficking accessory factors

Referenced in [section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates).

### Enrichment rules, 46-gene exclusion audit, and background comparison

Deliverome assembled a cross-method survey of published human cell-surface proteomics (currently
**357 datasets across 230 papers**, with **109 intact-cell surface-labeling arms across 88
publications** passing quality review in the
[surface-proteomics viewer](https://surfaceome.deliverome.org/surface-proteomics/); we are seeking
confirmation from study authors and will share full details in a forthcoming blog post). Using the
pinned audit snapshot (**102 counted intact-cell surface-labeling arms across 87 publications**,
contrasted against **78 unlabeled membrane-fractionation controls across 75 publications**), we
pre-filtered to membrane-anchored proteins (≥ 1 predicted TM helix or GPI anchor by UniProt /
DeepTMHMM, matching Gate 4, so soluble secreted and cytoplasmic-only contaminants are excluded
before enrichment scoring) and devised two complementary enrichment rules:

- **Broad rule:** expression-conditioned surface-vs.-membrane enrichment (Wald `z > 2.0` on TM/GPI
  proteins). Studies match HPA v23 cell lines by exact name or same-lineage proxy lines (surface:
  63 exact arms, 37 lineage-proxy, 1 atlas, 1 unmatched → 86/87 publications; membrane:
  25 exact, 30 lineage-proxy, 23 unmatched → 54/75 publications); per protein, we score
  matched publications where `nTPM ≥ 5` (unpaired). Against 906 UniProt organelle-only TM/GPI
  controls (annotated exclusively to ER, Golgi, lysosome, endosome, mitochondrion, or nucleus with
  zero plasma-membrane annotation), only 2/906 pass (AUROC 0.940 vs. 1,273 UniProt
  plasma-membrane-only controls). Because `z > 2.0` requires consistent expressed surface excess
  over membrane fractions, **328** proteins qualify: **299 (91.2%)** are in the final 2,397-gene v1 library, and the 29 outside
  are oversized (> 5,000 nt) or ER-membrane hits.
- **Lineage-specific rule:** proteins detected in < 20 total surface-proteomics publications but
  ≥ 35% of one lineage's publications (minimum 3; each study is mapped to one of seven lineage
  buckets—B-cell/myeloma, T-cell, myeloid/erythroid, neural/glioma, mesenchymal/vascular, hepatic,
  or epithelial—using Cellosaurus annotations and study metadata), with `lod_lineage > 1.2`,
  `lod_membrane > 0.3`, and an impermeable biotin-amine check (`lod_biotin > 0`, ≥ 2 biotin
  publications) to guard small glycocapture-heavy cohorts. **128** proteins qualify (**109 [85.2%]**
  in the final 2,397-gene v1 library; 26 overlap broad, and the 17 lineage-only hits outside v1 all fail > 5,000 nt,
  co-receptor, anchoring, or < 30 aa ECD). Both rules yield zero additional qualifying
  plasma-membrane genes beyond the 18 added below.

**We added 18 additional candidate surface proteins to v1** — **16** outside the canonical/likely surface
tiers (`ANO9, C1orf159, CSF1, FAM171B, FAM234A, KLRG2, MFAP3, MYORG, RNF149, RNF150, SLC45A4,
SUSD5, SV2A, TM2D1, TMEM117, TMEM248`) plus **2** `likely`-tier hits under the 5,000-nt cap
previously blocked only by `mostly_intracellular` steady-state specificity (`LNPEP`, 3,078 nt, 81
surface-labeling pubs; `PCDH11X`, 4,044 nt, Neural/glioma lineage hit). Across both enrichment rules
combined, **46** qualifying hits remain outside v1 (**29** broad + **17** lineage-only; full
gate-outcome audit in the [surface-proteomics audit table](../s3e8_gap_gate_reasons.tsv), regenerated
by our [audit script](../s3e8_gap_gate_reasons.py)):

| Reason excluded from v1 | Broad (29) | Lineage-only (17) | Status in v1 | Examples |
|---|---:|---:|---|---|
| Intracellular / ER-membrane (not plasma membrane) | 3 | 0 | Excluded | `KIAA1549, TMEM94, TMEM63C` |
| ORF > 5,000 nt | 26 | 7 | Excluded (lentiviral packaging cap; future truncation candidates) | `FAT4, PIEZO1, CR1, IGF2R` (7,476 nt) |
| Co-receptor (obligate partner) | 0 | 8 | Excluded (single-chain MHC-II or TCR–CD3) | `CALCRL, HLA-DQA1/DQB1, CD3D, CD3G, PTPRCAP` |
| Anchored (no TM helix or GPI) | 0 | 1 | Excluded | `CLEC2B` |
| Ectodomain (< 30 aa) | 0 | 1 | Excluded | `SIT1` (18 aa ECD) |

As shown in **Figure S1**, contrasting intact-cell surface labeling against unlabeled
membrane-fractionation controls separates v1 surface proteins from intracellular membranes far more
cleanly than contrasting against post-lysis whole-lysate glycoproteomes (where 820 non-v1 proteins
falsely clear a raw log-odds cutoff) or unpaired whole-cell proteomes ([ProCan](https://pubmed.ncbi.nlm.nih.gov/35839778/) DIA-MS across 949
lines reaches AUROC 0.77 vs. 0.94 for membrane fractionation). By contrast, when a **matched
whole-cell proteome** is measured in the same cells, normalizing surface abundance to whole-cell
abundance sharply improves ranking (in [George et al. 2026](https://www.biorxiv.org/content/10.64898/2026.09.16.752145v1) across 25 leukemia lines, median
surface-vs.-non-surface AUROC rises from 0.72 on surface abundance alone to 0.96 on
`log2(surface / whole-cell)`).

![Surface-proteomics background comparison across recurring proteins](../figures/surface_proteomics_logodds_compare.png)

*Figure S1. Diagnostic comparison of membrane fractionation vs. whole-lysate glycoproteomes as the
background for intact-cell surface proteomics (`n = 2,108` recurring proteins). (A) Surface vs.
membrane-fractionation log-odds (x-axis) against surface vs. whole-lysate glycoproteome log-odds
(y-axis), shaded where membrane log-odds > 0.5; 820 non-v1 proteins clear the lysate background
but fail the membrane background. (B, C) Marginal distributions showing clean separation of v1
surface proteins from non-v1 intracellular proteins under membrane fractionation (B) versus heavy
overlap under whole-lysate glycoproteomes (C). Generated by
[`surface_proteomics_logodds_compare.py`](../surface_proteomics_logodds_compare.py).*

**Host trafficking accessory factors.** Unlike obligate co-receptors, trafficking chaperones
are rarely annotated in the catalog, so four receptor families in v1 depend on cell-type-specific
accessory factors absent in many standard screening lines:

| Family in v1 | Accessory factor | What the factor does | CDSs (Core / Low-lit / Screen-val) | Factor-free HEK293T ≥ 1,000 / < 1,000 / unmeasured |
|---|---|---|---:|---:|
| Odorant receptors (OR) | RTP1/2 (REEP1 weaker) | Promotes OR ER exit and surface trafficking ([Saito et al., 2004](https://pubmed.ncbi.nlm.nih.gov/15550249/); [Zhuang & Matsunami, 2007](https://pubmed.ncbi.nlm.nih.gov/17387175/); some ORs traffic independently, [Sharma et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28262096/)) | 190 (55 / 58 / 77) | 84 / 100 / 6 |
| Bitter taste receptors (TAS2R) | RTP3/4 | Improves surface localization for some TAS2Rs ([Behrens et al., 2006](https://pubmed.ncbi.nlm.nih.gov/16720576/)) | 22 (21 / 1 / 0) | 2 / 19 / 1 |
| GABA-A α subunits (`GABRA1, 2, 4, 6`) | a β subunit (`GABRB1–3`) | Single α subunits are retained in the ER without β ([Connolly et al., 1996](https://pubmed.ncbi.nlm.nih.gov/8550630/)) | 4 (4 / 0 / 0) | — / — / 4 |
| `CHRNA7` | NACHO (`TMEM35A`) | Promotes α7 pentamer folding and surface expression ([Gu et al., 2016](https://pubmed.ncbi.nlm.nih.gov/26875622/)) | 1 (1 / 0 / 0) | — / — / 1 |
| **Total** | | | **217 (81 / 59 / 77)** | **86 / 119 / 12** |

In total, **217 of the 2,800 active v1 CDSs (7.8%)** belong to these four accessory-factor-dependent
families (of 205 measured in factor-free HEK293T in
[Tedman et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42736269/), 86 still displayed at ≥ 1,000 a.u.
and 119 fell below); they remain in the library for cell-type-appropriate or
chaperone-complemented screens ([`accessory_factor_dependence.py`](../accessory_factor_dependence.py),
[`accessory_factor_dependence.tsv`](../accessory_factor_dependence.tsv)).

## Appendix C: Per-gene reference overrides and GRCh38 allele restorations

Referenced in [section 5](#5-proteoforms-one-reference-protein-per-gene) and [section 6](#6-isoforms-and-orthologs).

### Per-gene overrides (30 active genes; [`reference_overrides.tsv`](../../../../library/l1/proteoform-selection/reference_overrides.tsv))

30 active library genes use a manual override in
[`reference_overrides.tsv`](../../../../library/l1/proteoform-selection/reference_overrides.tsv)
(labeled *"Manual override"* in Figure 6; a 31st historical row covers `LMLN`, excluded during agent dossier review):

| Genes | Why the default pick is not built | Built instead |
|---|---|---|
| `ACHE, BCAN, CD55, CD58, NCAM1, TFPI` (6) | default pick lacks a GPI anchor on a GPI-set gene | GPI-anchored proteoform (`P22303-2`, `Q96GW7-2`, `P08174`, `P19256-2`, `P13591-3`, `P10646-2`) |
| `MICA` (1) | default pick frameshifts mid-TM helix | anchored canonical `Q29983` (383 aa) |
| `KIR2DS4, OR12D1, OR5AL1` (3) | primary GRCh38 copy carries a frameshift (`protein_coding_LoF`) | intact alt/patch scaffold copy (`OR11H7` and `OR4Q2` also use intact patch copies) |
| `CD200R1L, LRRC37B, CACHD1, ADGRF3, RGMB` (5) | default pick lacks the canonical signal peptide (or adds 41 aa upstream on `RGMB`) | signal-peptide-intact canonical form ([`l1_proteoform_decisions.tsv`](../l1_proteoform_decisions.tsv)) |
| `DISP2, TSPAN10` (2) | APPRIS-only Ensembl model truncates TM helices | UniProt canonical (`A7MBM2`, `Q9H1Z9`) |
| `PTPRM, LY6H` (2) | `PTPRM` deletion-junction peptides favor canonical (7 vs 0); `LY6H` MANE adds 21 aa upstream of SP | UniProt canonical / APPRIS (`P28827`, `O94772`) |
| `ADGRL2, MS4A6A` (2) | abundant PeptideAtlas support for APPRIS (4–5 peptides in ≥ 10 samples vs. 0 in ≥ 10 samples for MANE) | APPRIS form (`O95490-2`, `Q9H2W1`) |
| `ADGRG6, ATP1A3, CSPG5, DPP10, DPP6, KCNQ2, ROBO2, SLC12A3, SLC4A7` (9) | both isoforms observed in PeptideAtlas or APPRIS has ≥ 10-sample support | APPRIS form kept on peptide support, flagged for reviewer input |

**Audit of the 187 non-canonical picks.** Of the **187** active built references differing from UniProt
canonical, down from 188 prior to dossier-review exclusions (including 46 genes where no Ensembl 115 transcript encodes the UniProt canonical
  protein — 9 same-length allele differences and 37 length differences; [`reference_vs_uniprot.py`](../reference_vs_uniprot.py)),
[`audit_l1_proteoforms.py`](../audit_l1_proteoforms.py) found 55 of the
  188 non-canonical picks tripped a structural/SP/TM/Pfam check and 11 carried an unflagged > 10%
length extension — each reviewed in [`l1_proteoform_decisions.tsv`](../l1_proteoform_decisions.tsv)
and resolved by override whenever a display-critical signal peptide, anchor, or domain was lost, or
retained when the difference was an optional exon or tail.
In [`proteoform_review_2026-11-22.tsv`](../proteoform_review_2026-11-22.tsv), querying PeptideAtlas build 607 across all 726 reviewed UniProt accessions of 212 differing genes
  (32 peptides only for our form, 34 only for canonical, 67 both, 79 neither) left only two
non-canonical picks (`ACHE` GPI form and the synthesizable 273-aa non-VNTR APPRIS form of `MUC1`) with ≥ 10-sample
canonical-only peptides, both intentional. Every downstream tool matches built proteins
by exact sequence ([section 8](#1-native-3d-structure-models)).

### Genes without an intact primary GRCh38 copy

Fourteen library genes have no standalone intact coding sequence on the Ensembl 115 GRCh38 primary
assembly ([section 4](#4-genes-from-the-surfaceome-universe-to-2452-candidates)'s gates read catalog
and UniProt records of intact proteins, while section 5 pulls coding DNA from Ensembl 115). They
fall into three groups
([`genes_without_reference_cds.tsv`](../genes_without_reference_cds.tsv),
[`genes_without_reference_cds.py`](../genes_without_reference_cds.py)):

**1. Identical protein already built under a paralog (4 genes → 0 extra CDSs).** `OPN1MW2` and
`OPN1MW3` (built as `OPN1MW`), `OR2A42` (`OR2A1`), and `UPK3BL2` (`UPK3BL1`) encode 100% identical
proteins to a paralog already in L1 and are not duplicated.

**2. Primary GRCh38 copy broken, intact copy on an Ensembl 115 alt/patch scaffold (5 genes → all 5
built unedited).** At these five loci, an Ensembl 115 alt haplotype or patch scaffold carries an
intact `protein_coding` transcript:

| Gene | Entered by | Primary GRCh38 defect | Built unedited from Ensembl 115 scaffold |
|---|---|---|---|
| `KIR2DS4` | core gates | frameshift (3 stops) | `ENST00000617825` (alt KIR haplotype; exact UniProt `P43632`) |
| `OR12D1` | little-studied UniProt tier | frameshift (8 stops) | `ENST00000703726` (alt MHC haplotype; exact UniProt `P0DN82`) |
| `OR5AL1` | GPCR screen tier (1,114 a.u.) | frameshift (10 stops) | `ENST00000710330` (`HG2568_PATCH`; exact UniProt `P0C617`) |
| `OR11H7` | core gates | stop at codon 227 | `ENST00000708727` (`HG2526_HG2573_PATCH`; exact UniProt `Q8NGC8`) |
| `OR4Q2` | GPCR screen tier (1,116 a.u.) | frameshift (4 stops) | `ENST00000710368` (`HG2526_HG2573_PATCH`, `protein_coding`, 313 aa — displayed at 1,116.3 a.u. in [Tedman et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42736269/); tracked with zero sequence edits in [`allele_restorations.tsv`](../allele_restorations.tsv)) |

**3. No intact copy anywhere in Ensembl 115 (including patch scaffolds) — segregating human LoF
polymorphisms (5 genes → all 5 restored and built).**
We checked every primary, alt-haplotype, and patch scaffold transcript in Ensembl 115 for all five
genes: **none of the five has an intact patch copy**. All five are restored by recorded edits in
[`allele_restorations.tsv`](../allele_restorations.tsv) (verified by
[`allele_restorations.py`](../allele_restorations.py)) to encode the intact UniProt human protein:

| Gene | Ensembl 115 copies & defect | Status | Intact human allele & evidence |
|---|---|---|---|
| `FCGR2C` | primary only (`ENST00000466542`, no patch copy): stop at codon 57 | **Built** | Single-base edit `TAG → CAG` at codon 57 restores the functional human *FCGR2C-ORF* allele ([van der Heijden et al., 2012](https://pubmed.ncbi.nlm.nih.gov/22198951/); [Li et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24353158/)); matches UniProt `P31995` except 1 common SNP (`Q83P`). |
| `OR10AC1` | primary + `HG708_PATCH`: both carry 1-bp insertion at CDS nt 264–267 (codon 88–89; stop at codon 125) | **Built** | Single 1-bp deletion in a 4-G run (`rs34333193`; **73%** intact allele in gnomAD v4) restores UniProt `Q8NH08` **100% identically** (0 residue diffs). |
| `OR8J2` | primary + 2 patch/novel copies (`HG142_HG150_NOVEL_TEST`, `HG2568_PATCH`): **all three** carry stop at codon 64 | **Built** | Single-base stop repair (`rs55684887`, `TGA → CGA` at codon 64, ~6% intact allele) restores UniProt `Q8NGG1` **100% identically** (0 residue diffs). |
| `SIGLEC16` | primary only (`ENST00000602139`, no patch copy): 4-bp `TTCT` null deletion (*SIGLEC16P*) | **Built (DAP12-dependent)** | Intact human functional *SIGLEC16* allele (~22% global / ~40–50% European carriers; [Cao et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18629938/)) restores UniProt `A6NMB1` (481 aa) **100% identically** (0 residue diffs; requires DAP12 for surface display). |
| `OR52P1` | primary only (`ENST00000438474`, **no patch copy**): double frameshift (3 stops) | **Built (from UniProt `Q8NH57`)** | Fixes both GRCh38 frameshifts (`rs34463490` del `T` + `rs10627966` ins `GAGC`; ~60% intact allele) plus 5 coding substitutions to encode UniProt `Q8NH57` (321 aa) **100% identically** (0 residue diffs) while keeping all other GRCh38 codons unchanged. |

*(Note: 8 of the 14 genes above are olfactory receptors, and 6 are described as segregating
pseudogenes in the catalog's text; that text is not a gate, and `OR4Q2` (`ENST00000710368`, 313 aa intact patch copy on `HG2526_HG2573_PATCH`, 1,116.3 a.u.) and `OR5AL1` (`ENST00000710330` / UniProt `P0C617`, 329 aa intact patch copy on `HG2568_PATCH`, 1,114.1 a.u.) both displayed at > 1,100 a.u. in Tedman et al.'s HEK293T GPCR screen using those exact intact patch-scaffold full-length ORFs with HA after Met1.)*

### Isoform gating and membrane-class stratification

Evidence sources for the isoform cohort ([`isoform_cohorts.py`](../../../../library/l1/proteoform-selection/isoform_cohorts.py), [`rebuild_isoform_cohort.py`](../rebuild_isoform_cohort.py)): **observed** forms require a distinguishing PeptideAtlas build 607 peptide (`peptideatlas_build607_pools.json` and `isoform_cohort_rebuild_peptides.json`, pinned in [`bundle_manifest.tsv`](bundle_manifest.tsv)) or an [OpenProt 2.2](https://www.openprot.org/) ([Leblanc et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37956315/)) translation-evidence score > 0 ([`openprot_evidence.py`](../../../../library/l1/proteoform-selection/openprot_evidence.py), pinned in [`bundle_manifest.tsv`](bundle_manifest.tsv)); **prediction-only** forms have no MS evidence and APPRIS `TRIFID > 0.5` ([`appris_data.appris.txt`](https://pub-e53f37f6fe6b4745829c2066350fe26f.r2.dev/external/appris/2026_06.v50/e115v50/homo_sapiens/appris_data.appris.txt)).

| Gate criterion | Purpose |
|---|---|
| starts at a native ATG supported by an exact Ensembl 115 CDS | ensures the built CDS is a native sequence, not a repaired one |
| keeps the reference's signal peptide (when the reference has one) | preserves ER targeting for N-terminally tagged (after-SP) isoforms ([section 7](#7-tag-placement-topology-and-placement-rules)) |
| passes the short-fragment guard (≥ 25% of reference length, and not < 100 aa while < 50% of reference) | excludes severe partial fragments without a blunt 50% floor that would drop valid shorter isoforms (e.g. `HLA-G` at 46%) |

A gene's membrane class is read from its reference protein's DeepTMHMM v1 topology, and every isoform takes its gene's class (type III uses UniProt's single-pass definition: one TM helix, N-terminus outside, no signal peptide):

| Class | Rule, applied in this order |
|---|---|
| GPI | the gene is in the GPI set, whatever its helix count |
| multipass, N-terminus extracellular | two or more TM helices, N-terminus outside |
| multipass, N-terminus cytoplasmic | two or more TM helices, N-terminus inside |
| type I | one TM helix, a signal peptide, N-terminus extracellular |
| type II | one TM helix, no signal peptide, N-terminus cytoplasmic |
| type III | one TM helix, no signal peptide, N-terminus extracellular |

All **2,427** unique built reference genes (4 identical paralogs share their partner's CDS) are classified below (0 unclassified, 0 excluded; 1 gene — `CACNA2D2` — has `0` DeepTMHMM v1 TM helices while carrying UniProt `TRANSMEM 1114–1134`), covering all **1,920** membrane-anchored cohort forms and **1,769** relaxed-gate-passing isoforms:

| Class | Library genes | Cohort forms | Passing the gate | Panel forms (observed + prediction-only) | Uniform expectation | Panel / uniform |
|---|---:|---:|---:|---:|---:|---:|
| type I | 880 | 917 | 833 | 61 (43 + 18) | 71.2 | 0.86 |
| multipass, N-terminus extracellular | 681 | 292 | 271 | 19 (13 + 6) | 23.0 | 0.83 |
| multipass, N-terminus cytoplasmic | 556 | 496 | 471 | 32 (21 + 11) | 38.3 | 0.84 |
| type II | 134 | 108 | 103 | 17 (10 + 7) | 8.9 | 1.91 |
| GPI | 146 | 84 | 69 | 16 (10 + 6) | 6.5 | 2.45 |
| type III | 29 | 23 | 22 | 5 (3 + 2) | 2.1 | 2.35 |

**Isoform cohort attrition details.** Starting from all UniProt and Ensembl 115 alternate isoforms of the **2,393** unique built reference genes, **2,136 forms** (1,027 genes) clear the evidence bar and **1,920** (960 genes: 805 observed, 1,115 prediction-only) keep membrane anchoring (216 excluded: 189 lose surface anchoring, 27 soluble GPI without anchor, 0 unjudgeable; [`rebuild_isoform_cohort.py`](../rebuild_isoform_cohort.py), [`audit_isoform_coverage.py`](../audit_isoform_coverage.py)). On each form's own DeepTMHMM v1 prediction, **1,769 of 1,920** pass the relaxed gate (677/805 observed across 492 genes, 1,092/1,115 prediction-only across 627 genes; 911 genes total); the 151 failures are lost signal peptides (66), missing exact Ensembl 115 transcripts (45), non-M/non-ATG starts (22), short fragments (14), or translation mismatches (4). All **150/150** built panel isoforms ([`isoform_panel.tsv`](../isoform_panel.tsv)) sit inside this 2,393-gene cohort and pass the relaxed gate with zero class changes (27 picks from an initial pre-gate draw were replaced within their strata).

**Dossier-review isoform panel swaps (5 forms; exact stratum counts preserved).** Five previously drawn isoforms that fail membrane anchoring or plasma-membrane trafficking on structural/literature review were replaced by continuing the same seeded RNG (`seed = 20261009`) within each member's exact stratum, preserving all 150-form class and tier counts across **132 genes**:
- `CD36:P16671-2` → **`SERINC2:Q96SA4-2`** (`l1-p3359`, `observed / multipass N-in`; built at EC1 `@84` and EC4 `@314`, both passing refold): `P16671-2` lacks TM2 and loses its native dual-pass membrane anchor.
- `NT5E:P21589-2` → **`GFRA4:Q9GZZ7`** (`l1-p3360`, `observed / GPI`; built at `@21` after SP 1–20): the CD73S splice variant (`P21589-2`) is ER-retained and fails to traffic to the cell surface.
- `PCDHA1:Q9Y5I3-2` → **`CRB3:Q9BUF7-2`** (`l1-p3361`, `observed / type I`; built at `@46` after SP 1–26, passing refold): `Q9Y5I3-2` lacks the C-terminal transmembrane anchor and is secreted rather than membrane-anchored.
- `TSPAN6` (`l1-p3320`) → **`SLC12A6:Q9UHW9-2`** (`l1-p3362`, `observed / multipass N-in`; `ENST00000290209`, built at internal loop `@364`, passing refold): `l1-p3320` is a 3-TM C-out truncation of tetraspanin-6 that loses native tetraspanin fold integrity.
- `PMEPA1` → **`SUSD3:Q96L08-2`** (`l1-p3363`, `prediction-only / type III`; `ENST00000375469`, built at residue 1 with `Igκ` leader, passing refold): the truncated `PMEPA1` isoform lacks an extracellular domain suitable for surface display.

## Appendix D: Tag-placement edge cases, overrides, and worked examples

Referenced in [section 7](#7-tag-placement-topology-and-placement-rules).

### GPI anchors, topology overrides, and proteolytic shedding

#### GPI-anchored proteins (157 genes, 190 L1 CDSs)

GPI-anchored proteins are tagged at their free extracellular N-terminus. Because GPI attachment cleaves off the C-terminal propeptide at the
ω-site, a C-terminal tag would be lost, whereas **nearly all GPI-anchored proteins have a cleavable
N-terminal signal peptide and a free extracellular N-terminus**. Consequently, **184 of our 190 GPI
CDSs** sit directly on the **N after SP** placement (all 184 built), with **0 ω-proximal** placements.

Only **6 of the 190 GPI CDSs** are tagged in an internal extracellular loop instead:

- **`BST2` (tetherin):** a rare type II transmembrane + C-terminal GPI protein whose N-terminus is
  cytoplasmic and whose C-terminus is cleaved at the ω-site, leaving neither terminus available —
  so it is routed directly to a passing internal ectodomain loop (`@149`, ≥ 12 aa upstream of ω).
- **`EFNA1` (ref and isoform `l1-p3238`), `LYPD6`, `PRND`, and `MDGA2`:** moved from N-after-SP to passing internal loops
  because their N-terminal tags caused genuine folded-domain disruption — not flexible-tail drift
  (`EFNA1` ref packed 10 epitope residues onto its folded ephrin domain and is built at `D159|N160`;
  `EFNA1` isoform `l1-p3238` packed 13–14 epitope residues on native-SP and Igκ N-terminal forms and
  was rescued at exposed domain loop `@57` passing `own_ref` refold; `LYPD6` disrupted the
  disulfide-rich three-finger fold right after cleavage, `site lDDT 0.544`; `PRND` dropped native
  fold `lDDT` to 0.791; and `MDGA2`'s SP had no second-predictor confirmation).

GPI anchoring is called **per protein form** (because genes such as `ACHE`, `BCAN`, `CD55`, `CD58`, `NCAM1`,
and `TFPI` encode both GPI and non-GPI forms), combining NetGPI 1.1
([Gíslason et al., 2021](https://doi.org/10.1016/j.crbiot.2021.01.001)) with catalog curation
([`build_gpi_set.py`](../build_gpi_set.py), [`gpi_set.tsv`](../gpi_set.tsv)). Primary literature
settled all four NetGPI-negative curated genes: `CFC1`
([Watanabe et al., 2008](https://pubmed.ncbi.nlm.nih.gov/18930707/)), `CRIPTO`
([Lee et al., 2016](https://pubmed.ncbi.nlm.nih.gov/27881714/)), `RAET1G` (dual TM + GPI at
Gly218: [Bacon et al., 2004](https://pubmed.ncbi.nlm.nih.gov/15240696/);
[Eagle et al., 2009](https://pubmed.ncbi.nlm.nih.gov/19223974/)), and `GML`
([Furuhata et al., 1996](https://pubmed.ncbi.nlm.nih.gov/8934543/)); all four are tagged after
their N-terminal signal peptide. During agent dossier review, **`LMLN`** (invadolysin) was removed from the active
library ([`gene_list_exclusions.tsv`](../gene_list_exclusions.tsv)) as an intracellular M8 metalloprotease localized to lipid
droplets, nuclear envelope, and centrosomes ([PMID 31615765](https://pubmed.ncbi.nlm.nih.gov/31615765/))
and the sole NetGPI reference false positive (bringing active GPI CDSs from 191 to 190 while
`NT5E:P21589-2 → GFRA4:Q9GZZ7` swapped one-for-one within the GPI isoform stratum).

| GPI calling basis | Genes | In the GPI set |
|---|---:|---|
| NetGPI calls a form anchored | 138 | yes |
| curated GPI; NetGPI's negative call is low-confidence | 15 | yes |
| curated GPI; NetGPI confidently calls it unanchored (`CFC1, CRIPTO, GML, RAET1G`) | 4 | yes, resolved by primary literature above |
| NetGPI calls every form unanchored and curation does not list it | 2 | no |

That gives 157 GPI genes with 190 L1 CDSs.

#### Topology overrides and proteolytic shedding

Where structural biology or experimental topology contradicts DeepTMHMM v1, a recorded override in
[`lane_overrides.tsv`](../lane_overrides.tsv) (**47** active overrides total; 52 rows including 5 retired/swapped entries) moves the CDS to the
experimentally supported placement:

| Override group | CDSs | Concrete examples and reason |
|---|---:|---|
| Experimental/structural topology reversal or confirmation | 10 | `MFSD2A`, `AQP12B`, & `SLC1A6` isoform `l1-p3274` → internal (both termini cytoplasmic by cryo-EM/aquaporin/EAAT4 topology); dossier-review multipass rescues `SLC61A1` (`l1-p1994`, 12-TM N-in/C-in → EC1 `@70`), `SLC2A11` isoform (`l1-p3279`, 12-TM GLUT11 → EC1 `@64`), and `STEAP1B` (`l1-p2079`, 6-TM STEAP N-in/C-in → EC1 `@104` / EC2 `@202`) → internal; `SLC68A1` (`Q14CX5` C-out) → C-terminal; `SLC41A2` → multipass residue 1 ([Sahni et al., 2007](https://pubmed.ncbi.nlm.nih.gov/16984228/)); `GLP2R` (1–66) & `CRHR2` (1–19 pseudo-SP, [Rutz et al., 2006](https://pubmed.ncbi.nlm.nih.gov/16766521/)) → N after SP with Igκ replacing the N-terminal leader segment |
| Signal-peptide correction | 5 | `OR11H6`, `TMEM63B`, `OR10G6` → multipass residue 1 (unsupported v1 SP call; cryo-EM or leader-free GPCR screen confirms intact N-tail); `ENTPD2` (human & cyno) → internal (predicted SP is TM1 signal anchor) |
| Terminal-tag failure or groove-obstruction rescued by an internal loop/stalk | 32 | 22 N-after-SP CDSs (incl. `CDH3`, `EFNA1` ref & isoform `l1-p3238`, `LYPD6`, `PRND`, `MDGA2`), 8 α3-containing MHC-I/`MR1` CDSs (`HLA-A`, `HLA-B`, `HLA-C` ×2, `HLA-E`, `HLA-F` `@300`, `HLA-G` canonical, `MR1`) moved from N-after-SP to 0-clash α3-to-TM stalk junctions to keep the peptide-binding groove clear, and 2 C-terminal CDSs (`VTCN1` human & cyno) |

**Proteolytic shedding, propeptides, and furin processing.** All 5,332 surfaceome catalog genes
were audited for ectodomain shedding via the Accessible Surfaceome v1.3.0 literature curation
([`shed_form_risk.tsv`](../shed_form_risk.tsv)), identifying **695** genes with documented shedding
(**527** active L1 genes / 657 CDSs in [`l1_tag_paths.tsv`](../l1_tag_paths.tsv)). For most shed
receptors, there is no alternative membrane-anchored extracellular loop that escapes cleavage, so
the tag stays on the ectodomain to report intact surface-resident protein. By the same principle,
**`ZP1–ZP4`** are retained on N-after-SP (`ZP1`, `ZP2` via Igκ swap; `ZP3`, `ZP4` native SP):
although zona pellucida proteins undergo C-terminal consensus furin cleavage site (CFCS) maturation
during egg-coat assembly, intact transmembrane-anchored precursors traffic to and display
transiently at the plasma membrane in HEK293/CHO cells before CFCS cleavage, making their
ectodomains accessible to cell-surface staining. Where proteolytic processing removes a terminal
peptide while leaving the membrane ectodomain intact, we relocate the tag past the cut:
- **N-terminal propeptide / furin relocations:** **48** baseline N-after-SP CDSs shift past an
  annotated UniProt N-terminal propeptide, [`CDH3`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0347)
  routes to an internal loop (`PROPEP 25–107`), and web-verified agent dossier review relocated
  additional propeptide/furin-processed genes past their cleavage sites — **`ADAM8`** (`@200`, past
  furin `R199|V200`), **`ADAM9`** (ref & isoform `@206`, past furin `R205|A206`), **`ADGRF5`** (`@51`, past furin),
  **`BACE2`** (`Igκ(1–22)` + tag `@69` past `L62|A63` autoprocessing), **`PIANP`** (`@84`, past `RSRR@78`),
  **`MSLN`** (reference `@296` past furin `R295`, avoiding tag loss with shed MPF 38–295),
  **`SLC39A6`** (`@232`, clearing the N-terminal PEST/cleavage region), **`SORCS1`** (`igk_swap 1–110`) and
  **`SORCS2`** (`@120`, clearing furin-cleaved propeptides), **`CDH22`** (`igk_swap 1–62`) and
  **`CDH26`** (`igk_swap 1–54`, clearing cadherin propeptides), and Type III propeptide/start
  trims **`PRRG1`** (`igk_tag` trimming 1–20), **`PRRG3`** (`igk_tag` trimming 1–19), **`KLB`** (human & cyno trimming 1–52), and **`NRG1`** (×3 trimming 1–19).
- **C-terminal furin-cleavage relocations (9 CDSs):**
  [`ITM2B`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0976) (human, `@235` upstream of the
  23-aa Bri23 peptide) plus eight dossier-review membrane-proximal pre-furin stalk moves — **`COL23A1`**
  (human `@80`, mouse `@72`), **`COL25A1`** (human & cyno `@80`, upstream of furin 112–113),
  **`EDA`** reference & isoform (`@108`, upstream of furin 159–160), **`cyno:EDA`** (`@106`), and
  **`TNFSF12`** (`@68`, upstream of furin 93–94) —
  all eight new furin-stalk moves passing ColabFold refold cleanly (the other two C-terminal stalk
  moves, [`HPN`](https://surfaceome.deliverome.org/v1-review/?m=l1-p0864) and
  [`KLRF1`](https://surfaceome.deliverome.org/v1-review/?m=l1-p1070), moved on structure-refold
  failure rather than cleavage).

### N-after-SP decision branches and worked examples

Of the 1,361 CDSs decided here, 1,069 keep their own signal
peptide, 289 have it replaced by the Igκ leader, 0 get no N-terminal construct, and 3 route to internal sites (`ATRN`, `NRG2`, and `EFNA1` isoform [`l1-p3238`](https://surfaceome.deliverome.org/v1-review/?m=l1-p3238); Figure 9 and worked examples in Figure S2):

- **Native SP kept (1,069):** cleavage preserved before the fold (523), at the most disordered
  cleavage-keeping site inside the predicted fold (298), slightly shifted but still upstream of
  the tag (38), verified in ortholog/supplemental SignalP 6 runs (73: 42 ortholog + 31
  supplemental), placed past an annotated UniProt N-terminal propeptide (48), moved to the next
  SignalP-passing site after an initial refold flag (15), dossier-review, 3D disulfide-clearance &
  N-glyc sequon relocations (63: 32 covalent N-terminal disulfide-split fixes before `Cys1` such as `CD46` ×4, `RTN4R/RL1`, `ISLR`, `ANTXR2` ×2, `LRRC38`, `LRRTM3`, `IZUMO2` ×2, `IZUMO3`, `IL18R1`, 6 N-glyc sequon-split shifts [`CA12`, `HTR3A`, `PODXL`, `SLC8A2`, `SLITRK1`, `TM7SF3`], plus propeptide/SP moves on `ADAM8`, `ADAM9` ×2, `ADGRF5`, `PIANP`, `MSLN`, `SLC39A6`, `SORCS2`, `NPR2`, `PTGFRN`, `CSF1α`, and isoform swaps `GFRA4`/`CRB3`), or kept native when every surviving site initially failed refold
  (11: 5 disposition rule + 6 built-and-flagged; across all 1,358 built N-after-SP
  constructs, 14 carry a final refold flag). Four ambiguous weak-SP calls (`TMEM81, MXRA8,
  IL1RAPL2, KIAA0319`) also retain their native SP with a signal-peptide caution flag.
- **Swapped to Igκ leader (289):** six explicit rules trigger an Igκ swap:
  1. *Native cleavage lost at every tagged candidate site* (131: 110 rule 4 + 18 supplemental + 3
     next-passing after refold);
  2. *Weak SignalP 6 cleavage probability (< 0.5) on the native or tagged sequence* (44,
     including `L1CAM` and `SIGLEC16`; [`nterm/weak_sp.py`](nterm/weak_sp.py));
  3. *DeepTMHMM-only SP confirmed (44, including `GLP2R` 1–66, `KIAA0319L` 1–49, `CACNA2D2` 1–60) or re-anchored (8) via UniProt/DeepTMHMM v2* (52);
  4. *Short-N-tail multipass receptors* (`n_tm ≥ 2` and DeepTMHMM v1 mature N-tail ≤ 50 aa, 5:
     `GPRC5C`, `SLC9A3`, `CCR7`, `SLC8A1` ×2, addressing
     native-SP cleavage ambiguity observed on `SLC9A3` in our K562 surface-display pilot; `GPRC5B` and `SLC9A4` were subsequently shifted past N-terminal N-glycan sequons under rule 6);
  5. *Class B1 pseudo-SP replacement* (1: `CRHR2`, replacing residues 1–19); and
  6. *Dossier-review, 3D disulfide-clearance, post-tag SignalP 6 & N-glyc Igκ swaps* (56): propeptide/SP trims (`BACE2` 1–22 + `@69`,
     `CDH22` 1–62, `CDH26` 1–54, `SORCS1` 1–110, `LRTM1`, `CACNA2D4`), covalent `Cys1`
     disulfide-split Igκ swaps/shifts (e.g., `CRB1`, `FLRT2`, `IL12RB1`, `IL21R`, `ITGB6`, `LINGO2`, `LRRTM2`,
     `NTRK2`, `RELT`, and `SLC8A3` ×2 shifted `@48 → @32`), post-tag SignalP 6 `LOST_SP` Igκ swaps (`IFNAR1`, `IL13RA2`), N-glycan sequon-clearance Igκ shifts/swaps (`CD163L1`, `GPRC5B`, `HEPACAM`, `IL18RAP`, `SLC9A4`, `VSIG10L`), oversized-gene & endolysosomal Igκ swaps (`LY75`, `MUC16`, `MUC17`, `STAB1`, `STAB2`, `NOTCH1`, `LRP1B`, `CD68`), and Igκ refold-swap upgrades (all verified by pinned SignalP 6.0 and ColabFold refolding).

**Dossier-review Igκ boundary worked examples (`LRTM1` and `CACNA2D4`).**
- **`LRTM1` (`l1-p1156`, `igk_swap 1–18` vs. 1–27):** A naive 1–27 SP trim deletes the
  N-terminal LRRNT disulfide capping motif (`C19–C27`), destabilizing the leucine-rich-repeat cap.
  Swapping only residues 1–18 for the Igκ leader (cassette inserted after the mature +1 Asp,
  native residue 18) preserves the intact `C19–C27` LRRNT cap and passes ColabFold refolding cleanly
  (`lDDT 0.976`, 0 epitope contacts).
- **`CACNA2D4` (`l1-p0218`, `igk_swap 1–64`):** DeepTMHMM v1 placed cleavage at residue 60 inside a
  long hydrophobic N-terminal segment (45–60), leaving a hydrophobic SP remnant if trimmed at
  1–60. Replacing residues 1–64 with the Igκ leader trims the entire native hydrophobic SP
  (45–60) cleanly and passes ColabFold refolding (`lDDT 0.991`, 0 epitope contacts).

![Three worked examples of the rule](figures/signal_peptide_example.png)

*Figure S2. Worked examples over the first 60 residues: `ERBB2` (a, native SP before fold), `FOLR1`
(b, cleavage-keeping site inside fold), and `VSIG10` (c, native cleavage lost everywhere → Igκ
swap). Upper track: SignalP 6 cleavage probability; lower track: three disorder predictors (▼ fold
onset; red dashed line, chosen site). Generated by [`signal_peptide_figures.py`](signal_peptide_figures.py).*

#### Summary of Igκ leader usage (885 of 2,800 built CDSs, 31.6%)

Across all **2,800** built CDSs in v1, **885 (31.6%) carry the cleaved murine Igκ leader** and
**1,915 (68.4%) do not** (1,069 native SP, 3 leader-free type III, 217 C-terminal, and 626
internal). Of the CDSs tagged after a signal peptide, 1,069 keep their own and
289 have it replaced by the Igκ leader; at residue 1, 558 multipass and 38 type III CDSs
carry the leader ahead of the tag. The murine Igκ leader is used only under these three named
code rules and never otherwise, and 885 CDSs carry it:

| Placement | Igκ | Without Igκ | Concrete rule (code) |
|---|---:|---:|---|
| N after SP | 289: [cleavage lost](igk_lists/nterm_igk_native_cleavage_lost.tsv), [weak SP](igk_lists/nterm_igk_weak_signal_peptide.tsv), [v1-only / pseudo-SP confirmed](igk_lists/nterm_igk_deeptmhmm_only_cleaved_sp_confirmed.tsv), [re-anchored](igk_lists/nterm_igk_deeptmhmm_only_unconfirmed.tsv), [short-N-tail multipass](igk_lists/nterm_igk_short_n_tail_multipass.tsv) | [1,069 native](igk_lists/nterm_native.tsv) | [`nterm_decide.py`](nterm/nterm_decide.py): native cleavage lost, weak native or tagged SP < 0.5, v1-only / Class B1 pseudo-SP confirmed (incl. `CRHR2` & `CDH22`) or re-anchored (incl. `CACNA2D4`), short-N-tail multipass ≤ 50 aa (5), or dossier-review / 3D disulfide / post-tag SignalP 6 / N-glyc swaps (incl. `CD160`) |
| Multipass, residue 1 | [558](igk_lists/multipass_igk_tag.tsv) | 0 | [`build_l1_multipass_arms.py`](../build_l1_multipass_arms.py): uniform Igκ on all leader-free extracellular-N multipass (500 GPCR + 58 non-GPCR) |
| Type III, residue 1 | [38](igk_lists/type3_igk_tag.tsv) | [3 tag alone](igk_lists/type3_tag_alone.tsv) | [`build_l1_type3_arms.py`](../build_l1_type3_arms.py): Igκ on all non-dual-topology type III CDSs (38, incl. propeptide/start-trimmed `PRRG1`/`PRRG3`/`KLB`/`NRG1`); only obligate antiparallel dimers (`MRAP` ×2, `MRAP2`) stay leader-free |
| C-terminal & Internal | 0 | 843 (217 C-term + 626 internal) | Cytoplasmic N-terminus — no N-terminal leader added |
| **All built CDSs** | **885 (31.6%)** | **1,915 (68.4%)** | |

*(Lists generated by [`igk_leader_lists.py`](igk_leader_lists.py) → [`igk_lists/`](igk_lists/README.md);
full SignalP details in [N-terminal placement brief](nterm/BRIEF.md). **Main N-terminal weak spots:**
523 of 1,358 N-after-SP builds (298 on the primary native-SP branch plus 225 across shifted,
ortholog, propeptide, dossier-review/disulfide/N-glyc, and Igκ branches) have cleavage-keeping sites only inside the predicted fold; 14 carry
a final refold flag; SignalP evaluates engineered junctions it was
not trained on; and the 591 residue-1 Igκ constructs were refolded as the mature chain after leader
cleavage.)*

### C-terminal edge-case audit (217 built CDSs)

**Rule.** A CDS with an extracellular C-terminus and cytoplasmic N-terminus (type II / C-out
multipass) receives the tag immediately after its final residue before the native stop codon
(206 native C-terminal + 2 stalk refolds [`HPN`, `KLRF1`] + 9 furin-cleavage relocations =
217 built CDSs),
with per-construct diversified linkers ([section 9](#9-domestication-synthesis-compliance-and-linker-diversification)).
Edge cases are logged in [`l1_cterm_decisions.tsv`](../l1_cterm_decisions.tsv):

| Edge case | Decision | CDSs |
|---|---|---:|
| Terminus ends inside a predicted fold | Kept at C-terminus (`GGGGS` spaces the tag); `HPN` & `KLRF1` moved to passing stalk sites on refold | 38 (2 moved to stalk) |
| Furin cleavage removes C-terminal peptide / ectodomain | `ITM2B` human (23-aa Bri23 peptide, `@235`) plus 8 dossier-review pre-furin membrane-proximal stalk moves (`COL23A1` human `@80` / mouse `@72`, `COL25A1` human & cyno `@80`, `EDA` ref & isoform `@108`, `cyno:EDA @106`, `TNFSF12 @68`, all 8 passing refold cleanly); other shed ectodomains kept C-terminal | 34 (9 moved) |
| UniProt cyto vs. DeepTMHMM v1+v2 C-out | Primary literature confirmed C-out for `LYSMD3`, `LYSMD4`, `SLC24A1` (kept C-terminal; `SLC41A2` and `VTCN1` ×2 moved via overrides above) | 3 kept |
| Weak C-out call (< 5-aa tail, v2 no TM/cyto/absent) | Kept on v1 unless another source places C-terminus inside: `SLC1A6` isoform `l1-p3274`, `SLC2A11` isoform `l1-p3279`, and `STEAP1B` rerouted to internal; `FRMD3` excluded and truncated isoforms (`CD36`, `TSPAN6`) swapped | 20 kept |
| Tagged refold fails | Moved to stalk site (`HPN`, `KLRF1`); 2 moved pre-furin and passed (`EDA` iso `@108`, `cyno:EDA @106`); 3 cleared on matched untagged refolding (`CD209`, `CD70`, `SCARA5`); 4 kept and flagged (`BRICD5, MCEMP1, TNFSF18` at C-terminus; `ITM2B` pre-furin) | 11 evaluated (4 moved & passed, 3 cleared, 4 flagged) |

Including the 176 C-terminal snorkel companions below, **382** ordered constructs terminate in
the tag (206 C-terminal + 176 snorkel; the 11 stalk/pre-furin constructs `HPN`,
`KLRF1`, `ITM2B`, `COL23A1` ×2, `COL25A1` ×2, `EDA` ×3, and `TNFSF12` do not).

## Supplemental Table S1: Topology discordances (3 of 1,122 CDSs)

Referenced in [section 7](#7-tag-placement-topology-and-placement-rules) (*Experimental topology concordance: 99.7% across 1,122 CDSs*). Compares our DeepTMHMM v1 tag-side calls against published experimental membrane-topology records in UniProtKB/Swiss-Prot (`ECO:0000269` / `ECO:0007744`) and **[TOPDB v3.3](https://topdb.unitmp.org/)** ([Dobson et al., 2015](https://pubmed.ncbi.nlm.nih.gov/25392424/); cryo-EM/X-ray/NMR structures, glycosylation, proteolysis, and engineered insertions — not our internal pilot; 872/1,122 exact sequence matches, 250 mapped at ≥ 60% identity with matching upstream crossings and `≥ 2/3` multi-record consensus; [`topology_vs_experiment.py`](../topology_vs_experiment.py), [`topology_vs_experiment.tsv`](../topology_vs_experiment.tsv)). Because the 40.9% with experimental evidence are enriched for well-studied receptors, error rates on the remaining 59.1% may be modestly higher.

| Placement | Members | With experimental evidence | Concordant | Discordant | Discordant, % (95% CI) | Wrong side | Site inside a helix |
|---|---:|---:|---:|---:|---:|---:|---:|
| N after SP | 1,312 | 551 | 549 | 2 | 0.4 (0.1–1.3) | 2 | 0 |
| N at residue 1, multipass | 559 | 204 | 204 | 0 | 0.0 (0.0–1.8) | 0 | 0 |
| N at residue 1, single-pass (type III) | 41 | 10 | 9 | 1 | 10.0 (1.8–40.4) | 1 | 0 |
| C-terminal | 215 | 82 | 82 | 0 | 0.0 (0.0–4.5) | 0 | 0 |
| Internal | 616 | 275 | 275 | 0 | 0.0 (0.0–1.4) | 0 | 0 |
| **All** | **2,743** | **1,122** | **1,119** | **3** | **0.3 (0.1–0.8)** | **3** | **0** |

These 3 rows are the only discordances (1,119/1,122 concordant; all 3 on N-after-SP / type III, with 0/275 internal, 0/82 C-terminal, and 0/204 multipass discordances; all 3 previously flagged internal helix-boundary sites on `ABCC4`, `SLC12A6`, and `XPR1` were shifted out of cryo-EM TM boundaries — specifically, we verified `SLC12A6` [`l1-p1836`] kept its cryo-EM-concordant EC3 `@415` arm while dropping the C390-adjacent `@388` arm rather than reverting to transmembrane-boundary `@307`/`@469`):

| Gene | Placement | DeepTMHMM v1 says | Experiment says | Evidence | Disposition |
|---|---|---|---|---|---|
| `KCNE2` | N at res 1 (type III) | N-terminus outside | N-terminus inside | One micelle NMR structure (`2m0q`), side inferred by similarity | Keep (single weak item) |
| `PDCD1LG2` | N after SP | Mature N-terminus outside | Inside | One PDB side annotation (`8j3v`) | Keep (contradicts extracellular PD-L2 Ig domain) |
| `SEL1L2` | N after SP | Mature N-terminus outside | Inside | One MCF-7 ubiquitination PTM ([Denis et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17370265/)) | Keep (single PTM site) |

## Appendix E: Internal-site ranker and refold validation benchmarks

Referenced in [section 8](#8-internal-site-ranking-refold-validation-and-construct-qc).

### Structure-model audit and TMDET cutoffs

#### Native AlphaFold DB v6 sequence-matching audit

Because an AlphaFold DB v6 model ([Varadi et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37933859/))
fetched by accession can represent a different isoform than our built CDS (a length check alone
misses 23 same-length differences), every fetched model is compared residue for residue against the
built protein before use (initial 2,604-CDS audit breakdown below; with subsequent library additions and dossier-review updates — including exact AlphaFold DB v6 native matches for
`mouse:PTCH1`, `mouse:SLC34A2`, `cyno:EDA`, and full-length `P2RX5-FL`, plus fresh ColabFold native folds for
`CSF1α`, `SLC22A7` hOAT2-546, and replacement isoforms `SERINC2:Q96SA4-2`, `GFRA4:Q9GZZ7`, `CRB3:Q9BUF7-2`, `SLC12A6:Q9UHW9-2`, and `SUSD3:Q96L08-2` — active AFDB coverage
totals 2,433 identical + 26 contained = 2,459):

| Verdict (fetched AlphaFold DB models) | CDSs | Meaning |
|---|---:|---|
| identical | 2,396 | the model is of exactly this protein |
| contained | 26 | the built protein is a subsequence of the modeled one |
| different | 177 | the model is another form; its numbering cannot be carried onto the construct |

Every `different` or missing CDS receives its own untagged ColabFold model, giving **100% native
structure coverage across all 2,800 active CDSs** (2,459 AlphaFold DB v6 and 341 ColabFold;
[`library_manifest_l1.tsv`](../library_manifest_l1.tsv)).

#### 3D membrane-side gate (TMDET) cutoffs

| Verdict | Height above membrane mid-plane | Basis for cutoff |
|---|---:|---|
| pass | ≥ 14.0 Å | shallowest published internal tag with demonstrated surface display (`CNR1 @179` across 88 multipass sites) |
| review | 11.7–14.0 Å | within 2.3 Å (helix-axis fit median error) of the pass line |
| fail, membrane core | −13.0 to 11.7 Å | 13.0 Å is TMDET's median hydrophobic half-thickness |
| fail, cytoplasmic | < −13.0 Å | beyond the hydrophobic core on the cytoplasmic side |

### Benchmarking internal-site ranking on 156 audited literature sites

To decide whether to deploy a supervised ML ranker or a simpler structural/pretrained-predictor
composite in production, we built an audited gold standard of internal tag insertions and
benchmarked a trained random-forest ranker (**trained RF baseline** below) directly against
published insertion predictors (**ProDomino**, **EpicTope**, **INDELi-E**) and single-feature
baselines (`low pLDDT`, `RSA`, disorder). Because combining `ProDomino` and `low pLDDT` equally
matched or outperformed the trained random forest across held-out genes and gene families (results
below), we deployed that non-overfit equal-weight composite rather than fitting tree weights to 108
literature proteins.

**How the literature tag-site corpus was retrieved and audited.** To build an empirical benchmark without cherry-picking, an automated LLM literature-retrieval pass scanned published papers across human surface proteins for internal extracellular epitope-tag, fluorescent-protein, and transposon insertions, extracting **176 initial candidate sites across 127 proteins** (and verifying local flanking residues against human canonical UniProt sequences). Because automated flank checks alone cannot catch a wrong gene, a misread paper, or mouse/rat/mature-protein numbering offsets, we then **audited every one of the 176 rows by hand against its cited primary paper** in human canonical UniProt numbering ([`tag_site_ranker_confirmed.py`](../tag_site_ranker_confirmed.py); full audit log in [`tag-site-corpus-audit/audit.tsv`](../../tag-site-corpus-audit/audit.tsv)): 125 were confirmed exact, 23 were confirmed after correcting numbering shifts (−16 to +34 residues from mouse/rat orthologs, mature-chain numbering, or isoforms), 11 were demoted to region-only labels (paper named a loop rather than an exact junction), and 17 were withdrawn (7 unsupported/wrong gene, 5 unmappable non-human numbering, 5 truncated termini misfiled as internal). Each surviving row's surface-display and function claims were also re-graded directly from whether the cited paper ran a non-permeabilized surface or functional assay on the tagged construct itself (36/151 agent surface claims and 18/67 function claims lacked a direct assay and were downgraded). Splitting multi-site reports yields:

- **Gold standard (156 confirmed sites on 113 proteins):** 120 with demonstrated surface
  display and 75 with preserved function (overlapping), plus 4 shown not to reach the surface
  (kept in the 149 sites below so the literature-retrieval evaluation matches the exact audited corpus, and separated as failures alongside 5 additional experimentally failed sites — leaving 143 tolerated gold-standard sites — in calibration and refold validation); 22 loop/domain-only
  citations are kept separate as region labels. All 156 confirmed sites are archived in
  [`tag-site-corpus-audit/audit.tsv`](../../tag-site-corpus-audit/audit.tsv) (for example,
  [ABCB1](https://surfaceome.deliverome.org/v1-review/?m=l1-p0002) sites `@105, 324, 740, 745, 965`).
- **Training/evaluation frame (149 DeepTMHMM-extracellular positives on 108 proteins):** paired
  with 200 random unlabeled extracellular residues per positive (excluding ±10 residues around any
  cited site or region label) plus 2,014 **hard negatives** weighted ×5: buried core (`RSA < 0.1`
  and `pLDDT ≥ 80`), UniProt disulfide Cys, UniProt N-glycan and N-X-S/T sequon Asn, saturating
  ion-channel insertion-intolerant junctions (`Kir2.1/KCNJ2`, `ASIC1`, `KCNA3`, `P2RX3`;
  [Coyote-Maestas et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34880224/);
  [Macdonald et al., 2023](https://pubmed.ncbi.nlm.nih.gov/36829241/)), and structural ligand
  contacts (< 5 Å in [BioLiP2](https://pubmed.ncbi.nlm.nih.gov/37522378/), PDBe,
  [GPCRdb](https://pubmed.ncbi.nlm.nih.gov/43031550/), and
  [IUPHAR](https://pubmed.ncbi.nlm.nih.gov/37897341/)). Literature-curated contacts are held out of
  training and act only as pick-time vetoes.

| Protein class (DeepTMHMM v1 helices) | Benchmark proteins | Confirmed sites | Unlabeled residues | Hard negatives | L1 internal CDSs (`n = 616`) |
|---|---:|---:|---:|---:|---:|
| single-pass (1 TM) | 27 (25%) | 39 | 15,673 | 888 | 28 (4.5%) |
| multipass, 2–6 TM | 38 (35%) | 48 | 4,426 | 352 | 304 (49.4%) |
| multipass, 7+ TM | 37 (34%) | 56 | 6,701 | 579 | 279 (45.3%) |
| no TM helix (GPI and others) | 6 (6%) | 6 | 3,959 | 195 | 5 (0.8%) |
| **All** | **108** | **149** | **30,759** | **2,014** | **616** |

Because single-pass proteins represent 25% of benchmark proteins (and half of unlabeled residues) but
only **4.5%** of L1's internal CDSs (**94.6%** are multipass), we report every metric both unweighted
and **reweighted to L1's class mix**, evaluated under five-fold `GroupKFold` held out both **by
gene** and **by HGNC gene family** (preventing close paralogs from straddling train/test folds).

**Scoring equations and Empirical-Bayes penalty calibration ([`design_l1_internal_v8_prodomino.py`](../design_l1_internal_v8_prodomino.py), [`negative_calibration.json`](../tag-site-models/negative_calibration.json)):**

- **Stage 1 within-protein rank (`s_rank`):** For each protein, we convert `−pLDDT_w5` (mean AlphaFold `pLDDT` across a ±5-aa window, negated so flexible loops rank high) and `ProDomino` to within-protein percentile ranks on `[0, 1]` (`0` = lowest, `1` = highest tolerance within that protein) and average them equally — `base_rank = 0.50 × rank_pct(−pLDDT_w5) + 0.50 × rank_pct(ProDomino)` (falling back to the available signal if one is absent). We then subtract calibrated soft penalties on the same 0–1 scale: `s_rank = base_rank − 0.08 × soft_pen − 0.05 × I(heteromer) − 0.15 × I(homomer 5–8 Å)`.
- **Empirical-Bayes (`EB`) soft-penalty calibration:** For each structural risk class `c`, we measure depletion of our **149 confirmed literature insertions** relative to all background extracellular residues on those 108 proteins and take the Laplace-smoothed log-relative-rate penalty `penalty_c = −ln(RR_smooth, c)` (refit strictly inside each training fold during cross-validation in [`strict_oof_verify.json`](../tag-site-models/strict_oof_verify.json) and [`unified_108_benchmark.json`](../tag-site-models/unified_108_benchmark.json)), scaled by `0.08` on the 0–1 rank scale (cutting crowded-site picks `4.7% → 0.0%` and domain-seam picks `13.1% → 5.6%` without overruling clear loops):

| Structural risk class | Confirmed vs. background | `−ln(RR_smooth)` | Rank shift (`× 0.08`) |
|---|---|---:|---:|
| Steric crowding (≥ 459 / 380–459 atoms in 14 Å) | 2/149 (1.3%) vs. 10.2% / 6/149 (4.0%) vs. 25.1% | 1.81 / 1.76 | −0.145 / −0.141 |
| Buried core (`RSA < 0.1` and `pLDDT ≥ 80`) | 0/149 (0.0%) vs. 1.3% | 1.38 | −0.110 |
| Disulfide neighborhood (`−2..+3` around Cys) | 8/149 (5.4%) vs. 11.6% | 0.72 | −0.058 |
| Domain seam (`≤ 6 Å` / `6–8 Å` to another domain) | 8/98 (8.2%) vs. 14.9% / 15/98 (15.3%) vs. 25.2% | 0.55 / 0.48 | −0.044 / −0.038 |

- **Stage 2 cross-protein quality score (`s_abs`):** Class-balanced L2-regularized logistic regression (`C = 0.5`) over 5 standardized features — `[1 − pLDDT_w5/100, ProDomino, RSA_w5, −protrusion_14, min(d_other_domain, 30 Å)]`, where `protrusion_14` is the heavy-atom count within 14 Å (negated so uncrowded loops score higher) and `d_other_domain` is distance to the nearest neighboring domain (capped at 30 Å) — trained on the 149 confirmed extracellular sites vs. background extracellular residues (> 10 aa from any cited site or region label). Under 5-fold HGNC-family out-of-fold scoring, we take the maximum predicted probability `s_abs` within each extracellular loop hosting a confirmed literature site; the median (`0.837`) and 25th percentile (`0.741`) of those published-loop peaks set the thresholds for ordering 1 vs. 2–3 loop constructs and adding a C-terminal snorkel.

**Benchmarked RF baseline (not deployed).** For comparison, the **trained RF baseline** below is a class-balanced random forest (800 trees, depth 4, min leaf 12) over within-protein z-scored per-residue features (±2 score smoothing): AlphaFold DB v6 `pLDDT` (residue and ±5; native ColabFold for `KCNH7`), relative solvent accessibility (`rsa` and `rsa_w5`), [metapredict 3.0.2](https://pubmed.ncbi.nlm.nih.gov/34480923/) disorder (residue, ±5, ±15, and disordered/ordered class), [NetSurfP-3.0](https://pubmed.ncbi.nlm.nih.gov/35648435/) secondary structure (`ss3`), sequence hydropathy (±7), Pro/Gly fraction (±7), Cys count (±10), N-glycan sequon indicators/distance, and DeepTMHMM v1 topology class.

![Top-3 and top-1 hit rates of the deployed L1 ranker, baselines, and published predictors across all 108 benchmark proteins](figures/tag_site_ranker_heldout.png)

*Figure S3. Unified held-out benchmark comparing the **deployed L1 ranker** (`50/50 ProDomino + (−pLDDT) + strict in-fold EB/veto`, teal highlight), the unvetoed 50/50 blend, published insertion predictors (bold), the trained RF baseline, and single-feature baselines under 5-fold `GroupKFold` cross-validation: fraction of held-out proteins where any of the top 3 picks (≥ 11 residues apart, left) or the top pick (right) lies within 10 residues of a confirmed site (dashed line: random extracellular residue, 0.163 unweighted / 0.189 at L1's class mix). Red circles: held out by gene; green squares: held out by HGNC gene family; gold diamonds: reweighted to L1's live 616-CDS class mix (95% bootstrap intervals over proteins). Truth: 149 confirmed sites on 108 proteins; all 8 core models including ProDomino and EpicTope are evaluated on all 108/108 proteins, and INDELi-E is evaluated on all 81/108 exact-length proteins in its published human proteome predictions ([`unified_108_benchmark.json`](../tag-site-models/unified_108_benchmark.json)).*

| Model (unified 5-fold `GroupKFold` CV) | Proteins | **Top-3 within 10 aa** (gene / family) | **Top-1 within 10 aa** (gene / family) | **L1 class mix**: top-3 / top-1 | Median site rank (↓ better) | Mean AUROC (gene / L1 mix) |
|---|---:|---|---|---|---:|---:|
| **Deployed L1 ranker: 50/50 ProDomino + `(−pLDDT)` + strict in-fold EB/veto** | **108** | **0.713 / 0.722** | **0.454 / 0.454** | **0.787 / 0.509** *(0.799 family)* | 0.092 | 0.771 / 0.776 |
| 50/50 ProDomino + `(−pLDDT)` (no EB/veto) | 108 | 0.704 / 0.704 | 0.454 / 0.454 | 0.774 / 0.509 | **0.077** | **0.781 / 0.797** |
| [ProDomino](https://pubmed.ncbi.nlm.nih.gov/40759748/) alone | 108 | 0.685 | 0.361 | 0.761 / 0.392 | 0.117 | 0.743 / 0.758 |
| Low `pLDDT` alone (`−plddt_w5`) | 108 | 0.667 | 0.407 | 0.733 / 0.488 | 0.111 | 0.779 / 0.797 |
| Trained RF baseline | 108 | 0.704 / 0.704 | 0.444 / 0.444 | 0.739 / 0.504 | 0.112 | 0.775 / 0.788 |
| Solvent accessibility (`RSA`) alone | 108 | 0.667 | 0.361 | 0.743 / 0.423 | 0.140 | 0.756 / 0.753 |
| [EpicTope](https://pubmed.ncbi.nlm.nih.gov/41816951/) | 108 | 0.639 | 0.361 | 0.762 / 0.416 | 0.166 | 0.672 / 0.703 |
| [INDELi-E](https://pubmed.ncbi.nlm.nih.gov/40097423/)\* | 81 | 0.667 | 0.358 | 0.715 / 0.379 | 0.186 | 0.736 / 0.732 |
| Disorder alone (`disorder_w5`) | 108 | 0.602 | 0.389 | 0.653 / 0.408 | 0.154 | 0.723 / 0.720 |
| Random residue | 108 | — | 0.163 | — / 0.189 | 0.500 | 0.500 / 0.500 |

*\*`Median site rank` is the median normalized rank percentile of the best-ranked true literature site across proteins (`0.0` = ranked #1 among all extracellular residues; `0.500` = random; lower is better). All 8 core models (including ProDomino, EpicTope, and native ColabFold `KCNH7`) are evaluated on the exact same 108/108 proteins under the same unified evaluation script (adding hard biological vetoes clips ligand-pocket and split-sequon legacy tags, nudging AUROC `0.781 → 0.771` and median rank `0.077 → 0.092` while improving top-3 recovery `0.704 → 0.713 / 0.722` and `0.774 → 0.787 / 0.799` at L1's class mix). `INDELi-E` (`n = 81`) is scored directly from [Topolska et al. (2025)](https://pubmed.ncbi.nlm.nih.gov/40097423/)'s published human proteome insertion predictions (`−INDELi score: 1aa ins before`, lower predicted destabilization = higher insertion tolerance; Zenodo `10830272`), covering 100% of exact-length benchmark proteins in that file (25 exceed its ESM-1v 1,024-aa length cap, `ASIC1` is scored on a 528-aa isoform vs. our 574-aa canonical sequence, and `NRXN1` is absent). On those exact 81 matched proteins, the deployed L1 ranker reaches **0.753 / 0.765** top-3 (gene / family) and **0.444** top-1 vs. INDELi-E's `0.667` top-3 and `0.358` top-1 (`p = 0.12–0.17` top-3, `p = 0.25` top-1).*

![Precision-vs-tolerance curves from exact residue to ±10 aa for the deployed L1 ranker vs. baselines and published predictors](figures/tag_site_ranker_tolerance.png)

*Figure S4. Precision across distance tolerances from exact residue (`0 aa`) to `±10 aa` (reweighted to L1's 616-CDS class mix; gene-held-out 5-fold CV; `n = 108`, `INDELi-E* n = 81`). Left: Top-1 pick within tolerance (dash-dot line: random extracellular residue, 1.2% exact / 7.7% ±3 aa / 11.5% ±5 aa / 18.9% ±10 aa). Right: any of top-3 picks within tolerance. While coarse `±10 aa` hit rates tighten across methods that find the same loop, the deployed 50/50 L1 ranker opens its widest lead in the `±3–5 aa` loop-apex zone (shaded): Top-1 hits **34.9% (±3 aa)** and **44.4% (±5 aa)** (29.6% / 39.8% unweighted; Top-3 **54.4% / 69.2%**, 46.3% / 61.1% unweighted) vs. 23.7% / 31.3% for ProDomino alone, 25.0% / 37.8% for the trained RF, 20.6% / 29.7% for EpicTope, and 16.7% / 36.2% for INDELi-E.*

![Topology-class composition and per-class top-3 and top-1 hit rates of the deployed L1 ranker vs. ProDomino, low pLDDT, and trained RF baseline](figures/tag_site_ranker_by_class.png)

*Figure S5. Performance by membrane topology class across all 108/108 proteins (matched counts inside every bar: 27 single-pass, 38 multipass 2–6 TM, 37 multipass 7+ TM, 6 no-TM). Left: topology class mix in the 108-protein gold standard vs. L1's 616 internal CDSs (94.6% multipass). Middle and right: held-out top-3 and top-1 recovery within 10 aa (95% bootstrap intervals; black bars: random residue). The deployed L1 ranker reaches **86.8%** (33/38) top-3 on 2–6 TM multipass proteins and **73.0%** (27/37) on 7+ TM proteins.*

**Key benchmark findings:**

- **79% top-3 and 51% top-1 recovery at L1's multipass mix:** Across all **108/108** proteins under 5-fold `GroupKFold`, the deployed L1 ranker (`50/50 ProDomino + (−pLDDT) + strict in-fold EB/veto`) reaches **78.7%** top-3 at L1's class mix (**79.9%** holding out entire HGNC gene families; **50.9%** top-1; `0.713 / 0.722` unweighted; Figures S3 and S5), matching or edging out the trained RF baseline (`73.9%` L1-mix top-3; paired `p = 0.23` at ±5 aa) and cutting crowded-site picks `4.7% → 0.0%` and domain-seam picks `13.1% → 5.6%` ([`unified_108_benchmark.json`](../tag-site-models/unified_108_benchmark.json), [`residue_scorer.json`](../tag-site-models/residue_scorer.json)). RF modeling variants (global vs. z-scored features, removing ±2 smoothing, hard-negative weighting, or explicit UniProt N-glycan features) all stay within ±0.03 on top-3 and top-1 (`p ≥ 0.125`; archived in [`tag_site_ranker_confirmed.py`](../tag_site_ranker_confirmed.py)).
- **Sharpest advantage on Top-1 at tighter ±3 to ±5 aa loop-apex tolerances (Figure S4):** At `±10 aa`, multiple methods land somewhere on the right extracellular loop, but at `±3–5 aa` — where placing a 51-aa tag at the flexible loop apex rather than a helix flank matters most — combining ProDomino and `−pLDDT` outperforms every individual predictor and the trained RF by **+6 to +15 percentage points** at L1's class mix (Top-1 `34.9% / 44.4%` at `±3 / ±5 aa` vs. `23.7% / 31.3%` ProDomino, `25.0% / 37.8%` RF, `20.6% / 29.7%` EpicTope, `16.7% / 36.2%` INDELi-E; unweighted paired sign tests at `±5 aa`: `p = 0.041` vs. ProDomino, `p = 0.007` vs. EpicTope, `p = 0.0009` vs. RSA, `p = 0.009` vs. disorder). Top-3 recovery reaches **54.4% (±3 aa)** and **69.2% (±5 aa)** at L1's class mix (`46.3% / 61.1%` unweighted).
- **Why we deploy the 50/50 composite (and how much ProDomino adds over `low pLDDT`):** On unweighted top-3 recovery across all 108 proteins, the deployed 50/50 composite (`0.713 / 0.722`), unvetoed 50/50 blend (`0.704`), and trained RF baseline (`0.704`) are statistically tied, while the 50/50 composite outperforms the RF on `±3–5 aa` Top-1 localization (Figure S4), median site rank (`0.077` unvetoed vs. `0.112`), and L1-mix top-3 (`0.787` vs. `0.739`) without fitting 800 tree weights to 108 literature proteins. In a direct ablation holding vetoes and EB penalties constant, `low pLDDT + EB/veto` alone already captures most of this signal (`0.685` / `0.759` L1-mix top-3; `0.343` / `0.391` ±5-aa top-1); adding ProDomino 50/50 provides a modest, consistent lift (`+2.8` points on L1-mix top-3, `+5.3` points on ±5-aa top-1, `+5.2` points on 2–6 TM multipass; paired `p = 0.21–0.51`) while hedging against single-modality AlphaFold confidence artifacts.
- **Why hard negatives stay in the pipeline despite flat top-3 numbers:** Positive-only literature
  benchmarks measure finding good loops, not avoiding bad ones (there are only 9 published failed
  sites). Hard negatives and explicit pick-time vetoes guard against functional disruption (ligand
  pockets, disulfides, N-glycans) that positive hit rates cannot see.
- **Independent check against TOPDB v3.3 epitope insertions:** [TOPDB v3.3](https://topdb.unitmp.org/)
  contains 89 human extracellular epitope-insertion sites across 37 unique human proteins — too small
  and noisy to train on (32/89 are bacterial-topology fusions or chimeric constructs), so we held it
  out as an independent test. Six of those 37 genes are human L1 internal-tag proteins (`ABCG2`,
  `AQP1`, `ANO7`, `ABCB1`, `SLC15A1`, `SLC19A1`), including two completely absent from our curated
  gold standard (`ANO7`, `SLC15A1`). Across all 6 overlapping genes, built L1 picks land within 5
  residues of a TOPDB epitope insertion on **5/6** proteins: **3/6** come from purely automated or
  structure-cleared picks — `ABCG2` (`@621` vs. TOPDB `@623`, 2 aa), `AQP1` (`@122` vs. `@120`,
  2 aa), and held-out `ANO7` (`@566` vs. TOPDB `@621–622` → `@567–568` after the −54 aa isoform
  offset, 1 aa) — while the other 2 hits (`SLC15A1 @106` [0 aa] and `ABCB1 @741` vs. `@740–747`
  [0 aa]) come from the manual literature backups noted in section 8 (`SLC19A1 @359` misses its
  nearest TOPDB site at `@297`). Restricting to TOPDB sites > 10 aa away from our curated gold
  standard (5 genes: `ABCG2`, `AQP1`, `ANO7`, `SLC15A1`, `SLC19A1`), automated/structure-cleared
  picks alone still hit within 5 residues on **3/5** genes (**4/5** including the `SLC15A1 @106`
  literature backup).

Single-pass ectodomains are the hardest class for all methods because a 10-aa window covers only ~6% of a long folded ectodomain (vs. ~20% of multipass loops), whereas on multipass proteins (94.6% of L1 internal CDSs) the deployed L1 ranker reaches **86.8%** top-3 on 2–6 TM and **73.0%** on 7+ TM proteins (Figure S5). *Limits:* there is no independent prospective test set prior to the v1 pooled screen itself, and although EB soft penalties were verified strictly out-of-fold (`strict_oof_verify.json`), model selection over candidate rankers used the same 108-protein literature corpus.

### How well the refold check predicts display

Every built L1 construct is folded as its tagged protein with ColabFold (`alphafold2_ptm` model 1,
3 recycles, unrelaxed, native MSA with tag gap columns) and scored by
[`score_tagged_folds.py`](../tag_refold/score_tagged_folds.py) against its untagged structure. A
construct passes unless native-region Cα lDDT < 0.85, local ±15-aa site lDDT < 0.70, SpyTag003 or
ALFA relative SASA < 0.25, ≥ 5 epitope residues pack on the protein, or the tag forms a
confident helix.

Because those thresholds were originally calibrated only on 17 untagged proteins, we benchmarked
them against **263** insertions of the exact 51-aa L1 tag across four classes (Figure S6; scripts and
tables: [`refold_check_validation.py`](../refold_check_validation.py),
[`refold_check_validation_pass_rates.tsv`](../refold_check_validation_pass_rates.tsv),
[`refold_check_validation_auroc.tsv`](../refold_check_validation_auroc.tsv),
[`refold_check_clash_validation.py`](../refold_check_clash_validation.py),
[`refold_check_validation_clashes.tsv`](../refold_check_validation_clashes.tsv), and
[`refold_check_validation_clashes_auroc.tsv`](../refold_check_validation_clashes_auroc.tsv)):

| Benchmark class | Sites (proteins) | Definition |
|---|---:|---|
| Literature site works | 131 (97) | audited gold-standard internal site with demonstrated surface display or function |
| Literature site failed | 9 (7) | 5 published construct failures (`NFASC` ×2, `SLC6A3` ×2, `TRPV1`) + 4 sites shown not to reach the surface (`LRRC8A, PTH1R, SHISA9, SMO`) |
| Decoy: buried core | 75 (75) | most buried confident extracellular helix/strand residue (`RSA < 0.05`, `pLDDT ≥ 80`), > 10 aa from any cited site |
| Decoy: ranker hard negative | 48 (48) | hard-negative residue from the ranker frame (buried, disulfide, glycan, intolerant junction, or ligand contact), > 10 aa from any cited site |

![Refold-check scores and pass rates by class](../figures/refold_check_validation.png)

*Figure S6. Left: per-construct refold metrics across the four benchmark classes (black bars:
medians; dashed lines: production thresholds). Right: pass rates overall (solid) and for proteins
≤ 300 aa (pale) with 95% Wilson intervals. Generated by
[`refold_check_validation.py`](../refold_check_validation.py).*

| Pass rate by protein length | Works | Failed | Buried-core decoy | Hard-negative decoy |
|---|---:|---:|---:|---:|
| All proteins | 120/131 (92%) | 8/9 (89%) | 65/75 (87%) | 42/48 (88%) |
| Proteins > 300 aa | 114/118 (97%) | 8/9 | 61/66 (92%) | 40/42 (95%) |
| Proteins ≤ 300 aa | 6/13 (46%) | none tested | 4/9 | 2/6 |

| Metric | AUROC, works vs. failed (131 vs. 9) | AUROC, works vs. buried-core decoy (131 vs. 75) |
|---|---:|---:|
| Binary pass/fail verdict (AFDB ref) | 0.51 (0.44–0.68) | 0.53 (0.49–0.56) |
| Native-region lDDT (AFDB ref → matched ColabFold `own_ref`) | 0.59 → **0.69** (0.52–0.81) | 0.63 → **0.78** (0.73–0.83) |
| Site lDDT (AFDB ref; ±8 `own_ref`* on `101 vs. 6` / `101 vs. 75`†) | 0.60 (0.45–0.73); ±8: **0.72** | 0.69 (0.62–0.75); ±8: 0.68 |
| Epitope exposure (lower RSA of SpyTag003 / ALFA) | 0.66 (0.46–0.84) | 0.61 (0.54–0.67) |
| Tag–native contacting residues (`cassette_contact_res`*) | **0.75** (0.44–0.95, `p = 0.011`) | **0.87** (0.81–0.92) |
| Tag–native steric clashes (< 2.5 Å heavy-atom pairs*) | **0.71** (0.47–0.94, `p = 0.017`) | **0.82** (0.75–0.88) |

*\*Reproduced offline by [`refold_check_clash_validation.py`](../refold_check_clash_validation.py) (`--report-only`) from [`refold_check_validation_clashes.tsv`](../refold_check_validation_clashes.tsv) and [`refold_check_validation_clashes_auroc.tsv`](../refold_check_validation_clashes_auroc.tsv). †30 working and 3 failed sites have no confident native residues within ±8 aa of the insertion and are omitted from the ±8 `own_ref` AUROC.*

**Refold-check failure modes and continuous metrics:**

- **Two opposite failure modes in the binary AFDB rule:** (1) *Too loose on real clashes:* using the
  native MSA causes AlphaFold2 to hold the native core rigid even when a tag is jammed into a buried
  helix, crashing unrelaxed tag atoms straight through the core (~87–89% of decoys and known
  failures pass `lDDT ≥ 0.85`). (2) *Too noisy on small proteins:* comparing ColabFold against AFDB
  introduces baseline drift on proteins ≤ 300 aa, falsely failing 7/13 working sites (e.g., `CD52
  @29` scores 0.76 vs. AFDB purely from untagged drift, jumping to `0.92 PASS` against our own
  untagged fold `own_ref`).
- **Two continuous metrics from the exact same PDBs carry genuine signal:**
  1. **Matched untagged reference (`own_ref`) lDDT** lifts AUROC from `0.63 → 0.78` on buried cores,
     `0.57 → 0.74` on hard negatives, and `0.59 → 0.69` on known failures (64/72 untied proteins
     vs. decoys and 3/3 paired proteins: `NFASC`, `SLC6A3`, `TRPV1`), while cutting small-protein
     false fails from `7/13 → 4/13`.
  2. **Tag–protein steric clashes (< 2.5 Å) and crowding (`cassette_contact_res`)** are orthogonal
     to static ranker features (`ρ = 0.00–0.38`) and catch exposed-loop failures where static RSA
     scores only 0.55: ≥ 5 clash pairs flag 4/9 (44%) known failures vs. 9/131 (6.9%)
     working sites (**6.5× enrichment**, `p = 0.017`; ≥ 8 clashes give **14.6× enrichment** at
     1.5% FPR).
- **Policy for v1 (and limits):** With only 9 observed literature failures (mostly shorter tags and
  zero terminal/snorkel controls), we do not omit CDSs on binary AFDB refold verdicts; refold
  **flags rather than omits** constructs (except mechanistic epitope burial or tag helices on internal
  sites). Matched `own_ref` scoring and clash screening were used for targeted pre-order upgrades —
  clearing 51/102 constructs flagged solely for AFDB lDDT drift (including 30/37 proteins > 270 aa), rescuing
  `PANX1` (3 zero-clash constructs), swapping 2 high-clash sites (`SLCO4C1`, `SLC6A1`), and dropping 1
  redundant failing construct (`SLCO6A1`).
- **Pre-specified continuous covariates:** Every ordered construct carries continuous refold and
  membrane-proximity covariates in [`l1_order_refold_covariates.tsv`](l1_order_refold_covariates.tsv)
  (3,084 clean [91.8%], 234 clash or burial risk [7.0%: 163 passing the binary check + 71 failing it],
  and 42 low-lDDT-only flags without clashes or burial [1.3%, still below the lDDT cutoff against
  matched untagged ColabFold; 71 + 42 = 113 binary failures],
  along with each epitope's distance to native TM helices and height above the outer bilayer for all
  3,182 TM-containing constructs) so we can calibrate an
  empirical structural filter directly on the **3,360-construct** v1 readout.

### Web-verified literature and structure audit

Before finalizing the v1 synthesis order, we ran a multi-pass, live-web-verified literature and
structure audit alongside deterministic sweeps for 3D N-terminal disulfide splits, post-tag SignalP 6.0 cleavage,
and N-glycan sequon splits across the library to catch mechanistic defects — constitutive furin/propeptide
cleavage, covalent `Cys1` disulfide splits, split N-glycan sequons, disulfide-loop insertions,
wrong-side termini, non-functional splice alleles, unanchored secreted isoforms, and primary-literature
functional sites — that automated predictors alone can miss:

1. **Targeted queue (1,376 Opus 5-audited CDSs, 50.2% of library):** Expanded our initial 1,083
   Pass 1 CDS reviews and 187 Pass 2 escalations to **1,376 unique CDSs audited with `claude-opus-5`**,
   achieving **100% coverage of all 616 internal-loop CDSs** plus all priority terminal, isoform,
   and ortholog targets.
2. **Deterministic pre-checks and Pass 1 (`claude-sonnet-5-5`, up to 2 live web searches/CDS):**
   Screened all 1,083 queued CDSs against UniProt
   disulfide/glycan/propeptide annotations, `R.[KR]R` furin motifs, `DeepTMHMM v1/v2` and `SignalP 6`
   agreement, NetGPI anchor status, and ColabFold geometry/clashes.
3. **Pass 2 (`claude-opus-4-6`, 187 escalated CDSs) and Passes 2–4 (`claude-opus-5`, 1,376 CDSs total):**
   Every escalated `reject`, topology conflict, high-priority `concern`, flagged terminal construct,
   all 616 internal-loop CDSs, and panel isoforms were audited with live primary-literature
   web search.
4. **Deterministic N-terminal safety sweeps (1,909 post-tag SignalP 6.0, 1,312 3D `SG–SG` disulfide, and N-glyc sequons):**
   Swept all 1,312 N-after-SP constructs against native AlphaFold `SG–SG < 3.5 Å` pairs and UniProt
   `DISULFID` annotations (43 covalent `Cys1` splits resolved upstream of `Cys1`: 32 native SP, 11 Igκ),
   verified post-tag SignalP 6.0 across all 1,909 N-terminal constructs (0 lost SPs after swapping
   `IFNAR1` and `IL13RA2` to Igκ), and cleared all 12 N-terminal N-glycan sequon splits (6 native SP
   shifts, 6 Igκ shifts/swaps).
5. **Resolution and validation:** Every verified defect across all passes was resolved and validated
   through **163 new ColabFold tagged refolds** (and 8 native folds; every new or relocated internal
   construct passes refold 100%):

| Resolution category | Count | Final disposition & key examples |
|---|---:|---|
| Root-list exclusions | 2 CDSs | Excluded `FRMD3` (cytoplasmic-face FERM protein with no extracellular domain) and `LMLN` (invadolysin; secreted/lipid-droplet metalloprotease with no membrane anchor; [Abhinav et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31615765/)). Retained `ZP1–ZP4` as flagged controls. |
| Reference proteoform upgrades | 3 CDSs | Upgraded `CSF1` to membrane-anchored `CSF1α` (`ENST00000420111`, 256 aa), `SLC22A7` to functional `hOAT2-546` (`ENST00000372589`, 546 aa), and `P2RX5` from the non-functional exon-10-skipped European allele (422 aa) to full-length `hP2X5-FL` (`ENST00000697413`, 444 aa, restoring TM2). |
| Replacement isoforms | 5 CDSs | Swapped truncated/unanchored panel isoforms (`CD36`, `NT5E`, `PCDHA1`, `TSPAN6`, `PMEPA1`) via fixed-seed stratum replacement to `SERINC2:Q96SA4-2`, `GFRA4:Q9GZZ7`, `CRB3:Q9BUF7-2`, `SLC12A6:Q9UHW9-2`, and `SUSD3:Q96L08-2` (5 fresh native ColabFold models and passing tagged constructs). |
| Multipass wrong-side rescues | 3 CDSs | Rerouted cytoplasmic-terminus multipass targets to passing extracellular loops: `SLC61A1` (`@70` EC1 and snorkel), `SLC2A11` (`@64` EC1), and `STEAP1B` (`@104/@202` EC1/EC2). |
| Type II furin stalk relocations | 9 CDSs | Moved `COL23A1` (human `@80`, mouse `@72`), `COL25A1` (human & cyno `@80`), `EDA` (human ref/iso `@108`, cyno `@106`), and `TNFSF12` (human ref/iso `@68`) into the retained juxtamembrane stalk upstream of constitutive trans-Golgi furin cleavage. |
| N-term propeptide, SP, SignalP 6, disulfide & N-glyc updates | 76 CDSs | Resolved 43 covalent `Cys1` N-terminal disulfide splits (32 native SP, 11 Igκ, e.g. `CD46` ×4, `NTRK1/2/3`, `LINGO1/2/3`, `RTN4R/RL1`, `ANTXR2` ×2, `LRRC38`, `LRRTM2/3`, `IZUMO2/3`, `SLC8A3` ×2), 19 propeptide/SP-boundary updates (`ADAM8`, `ADAM9` ×2, `ADGRF5`, `BACE2`, `PIANP`, `CDH22`, `CDH26`, `LRTM1`, `MSLN` ×2, `SLC39A6`, `SORCS1`, `SORCS2`, `NPR2`, `CACNA2D4`, `PTGFRN`), 2 post-tag SignalP 6 `LOST_SP` Igκ swaps (`IFNAR1`, `IL13RA2`), and 12 N-glyc sequon-split fixes (`CA12`, `HTR3A`, `PODXL`, `SLC8A2`, `SLITRK1`, `TM7SF3`, `CD163L1`, `GPRC5B`, `HEPACAM`, `IL18RAP`, `SLC9A4`, `VSIG10L`). |
| Type III propeptide & start trims | 7 CDSs | Trimmed cleaved N-terminal propeptides/starts on `PRRG1` (1–20), `PRRG3` (1–19), `KLB` (human & cyno 1–52), and `NRG1` (×3 1–19), built as mature `Igκ–tag–chain` constructs. |
| Internal loop relocations | 43 constructs | Relocated disulfide, functional-site, glycan, ligand, and topology-conflict constructs (including `ABCG2`, `ABCG4`, `ASIC1` ×2, `CD53`, `CDH3 @310`, `CDH5 @351`, `GJA3/9/10`, `GJB6`, `GJC3`, `KCNQ2 @123`, `KCNN1`, `MS4A4A`, `P2RX3`, `PLPP3 @57`, `PLPP4`, `PLPPR3`, `PTCH1` human/mouse, `SERINC1`, `SLC12A2` ×2, `SLC16A3`, `SLC22A1 @47` and snorkel, `SLC4A10`, `SLC6A8`, `SLC6A14 @181/@386`, `SLCO4A1`, `TRPC7`, `TRPM8`, `TSPAN16`, `mouse:SLC34A2 @138`, plus `TRPC5`, `SERINC5`, `KCNJ1`, `SLC2A5`, `DISP1`). |
| Defective-construct drops | 14 constructs | Dropped defective redundant constructs where clean companion constructs already cover the gene (`ATP1A1` snorkel, `GJA9`, `HCN4`, `KCNJ1`, `KCNJ6`, `MARVELD3`, `MS4A2`, `cyno:PAQR5` snorkel, `SLC19A2`, `SLC30A10`, `TSPAN2`, `XKR8`, plus retaining cryo-EM-concordant `SLC12A6 @415`). |

6. **Public audit ledger:** All 2,032 construct-level review records (1,376 CDSs
   adjudicated by `claude-opus-5`) are archived in our public
   [LLM literature-review ledger](r3_agent_review_public.tsv) and surfaced live inside each member's
   site card (`Details, scores & citations`) at
   [`https://surfaceome.deliverome.org/v1-review/`](https://surfaceome.deliverome.org/v1-review/).

### Fold-to-order verification (100% of 3,360 constructs)

All **2,800 of 2,800** active CDSs are built in the current library design (not yet ordered). Every
count is verified automatically by [`l1_consistency.py`](../l1_consistency.py) (0 mismatches):
the canonical order of record holds all **3,360** constructs across **2,800** built CDSs, and
[`fold_order_check.py`](fold_order_check.py) translates each of the 3,360 constructs from the
recoded order FASTA to confirm **100% residue-for-residue fold-to-order match**. All 3,360 folded constructs match residue for residue, 591 of them as the mature chain after the
20-residue Igκ leader ([`fold_order_check.tsv`](../fold_order_check.tsv)).

## Glossary of key terms

| Term | Plain-language definition |
|---|---|
| **CDS vs. construct** | A **CDS** (coding sequence) is one target protein sequence (2,800 built in v1); a **construct** is an individual cloned plasmid (3,360 total). Terminally tagged proteins get 1 construct, whereas internally tagged proteins can get 1–3 constructs to cover alternative loop sites or a snorkel. |
| **Dual-epitope tag (`SpyTag003–ALFA`)** | The 51-aa extracellular tag placed on every protein: SpyTag003 binds SpyCatcher covalently to normalize for total surface expression, while the ALFA tag binds a cleavable anti-ALFA nanobody (`ALFAnb-SS`) that is stripped from the surface with TCEP to measure internalization. |
| **Snorkel** | A C-terminal transmembrane helix + extracellular tag module (reversed mouse PDGFRB transmembrane domain; [Brown et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24023844/)) appended to proteins with cytoplasmic C-termini so the tag projects outside the cell when extracellular loops are too short, cramped, or interface-occluded. |
| **Membrane topology classes** | **Type I:** single-pass, extracellular N-terminus with a cleaved signal peptide (SP). **Type II:** single-pass, cytoplasmic N-terminus and extracellular C-terminus. **Type III:** single-pass, extracellular N-terminus with no SP. **GPI:** anchored to the outer membrane by a C-terminal glycolipid (no TM helix in the mature protein). **Multipass:** ≥ 2 transmembrane helices (either N-out or N-in). |
| **Signal peptide (SP) & Igκ leader** | A short N-terminal peptide that directs nascent membrane proteins into the ER and is cleaved off during translocation. When a protein lacks an SP (e.g., most GPCRs) or tagging disrupts native SP cleavage, we prepend or swap in the cleaved murine **Igκ** leader. |
| **IRES2** | Internal Ribosome Entry Site (here Fragmid's domesticated `IRES2_v1`): an RNA element that translates puromycin resistance (`PuroR`) from the same mRNA transcript as the ORF, preventing cells from surviving selection while silencing the tagged receptor. |
| **Domestication** | Minimal silent (synonymous) nucleotide edits that remove internal Type IIS cloning sites (`Esp3I`/`BsaI`/`BbsI`), cryptic splice donors, poly(A) signals, or synthesis blockers while preserving the exact amino-acid sequence and native human codon usage elsewhere. |
| **Barcode swapping (template switching)** | During reverse transcription of heterozygous lentiviral particles carrying two different RNA genomes, reverse transcriptase can jump across shared sequences (such as identical linkers or tags), pairing one construct's ORF with another construct's barcode. |
| **pLDDT & ProDomino** | **pLDDT** is AlphaFold's per-residue structural confidence score (0–100; low values flag flexible, solvent-exposed loops). **[ProDomino](https://pubmed.ncbi.nlm.nih.gov/40759748/)** is a protein-language-model score predicting how well a residue tolerates peptide insertion. |
| **Refold check (ColabFold)** | Automated AlphaFold2/[ColabFold](https://pubmed.ncbi.nlm.nih.gov/35637307/) structure prediction of each tagged protein compared against its native fold to flag domain disruption, buried tags, or steric clashes. |
| **Optical pooled screening (ISS) & 10x CS1** | Readout handles built into every construct's 3′ tail: a T7 promoter and padlock/RT sites enable in situ sequencing (**ISS**) of barcodes directly inside fixed cells, while **10x CS1** (Capture Sequence 1) enables single-cell RNA-seq capture with 10x Genomics Feature Barcoding. |

## Key references

All cited papers link directly to PubMed or their DOI inline throughout the brief; the list below
collects the foundational methods and datasets that major design choices rest on.

- [Abhinav et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31615765/). The conserved metalloprotease
  invadolysin is present in invertebrate haemolymph and vertebrate blood. Biol Open 8:bio044073.
  doi:10.1242/bio.044073.
- [Askary et al., 2020](https://pubmed.ncbi.nlm.nih.gov/31740838/). In situ readout of DNA
  barcodes and single base edits facilitated by in vitro transcription. Nat Biotechnol 38:66–75.
  doi:10.1038/s41587-019-0299-4.
- [Brown et al., 2013](https://pubmed.ncbi.nlm.nih.gov/24023844/). Snorkel: an epitope tagging
  system for measuring the surface expression of membrane proteins. PLoS One 8:e73255.
  doi:10.1371/journal.pone.0073255.
- [Carlson & Smallegan, 2026](https://doi.org/10.5281/zenodo.23445521). The accessible human
  surfaceome (release 1.3.0). Zenodo. doi:10.5281/zenodo.23445521.
- [Dobson et al., 2023](https://pubmed.ncbi.nlm.nih.gov/36318239/). TmAlphaFold database: membrane
  localization and evaluation of AlphaFold2 predicted alpha-helical transmembrane protein
  structures. Nucleic Acids Res 51:D517–D522. doi:10.1093/nar/gkac928.
- [Fandrey et al., 2025](https://pubmed.ncbi.nlm.nih.gov/39702735/). NIS-Seq enables
  cell-type-agnostic optical perturbation screening. Nat Biotechnol 43:1337–1347.
  doi:10.1038/s41587-024-02516-5.
- [Feldman et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31626775/). Optical pooled screens in
  human cells. Cell 179:787–799. doi:10.1016/j.cell.2019.09.016.
- [Gíslason et al., 2021](https://doi.org/10.1016/j.crbiot.2021.01.001). Prediction of GPI-anchored
  proteins with pointer neural networks (NetGPI). Curr Res Biotechnol 3:6–13.
  doi:10.1016/j.crbiot.2021.01.001.
- [Götzke et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31562305/). The ALFA-tag is a highly
  versatile tool for nanobody-based bioscience applications. Nat Commun 10:4403.
  doi:10.1038/s41467-019-12301-7.
- [Hallgren et al., 2022](https://doi.org/10.1101/2022.04.08.487609). DeepTMHMM predicts alpha and
  beta transmembrane proteins using deep neural networks. bioRxiv. doi:10.1101/2022.04.08.487609.
- [Hawkins et al., 2018](https://pubmed.ncbi.nlm.nih.gov/29925596/). Indel-correcting DNA barcodes
  for high-throughput sequencing. Proc Natl Acad Sci U S A 115:E6217–E6226.
  doi:10.1073/pnas.1802640115.
- [Jumper et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34265844/). Highly accurate protein
  structure prediction with AlphaFold. Nature 596:583–589. doi:10.1038/s41586-021-03819-2.
- [Keeble et al., 2019](https://pubmed.ncbi.nlm.nih.gov/31822621/). Approaching infinite affinity
  through engineering of peptide-protein interaction. Proc Natl Acad Sci U S A 116:26523–26533.
  doi:10.1073/pnas.1909653116.
- [Kudo et al., 2025](https://pubmed.ncbi.nlm.nih.gov/39375449/). Multiplexed, image-based pooled
  screens in primary cells and tissues with PerturbView. Nat Biotechnol 43:1091–1100.
  doi:10.1038/s41587-024-02391-0.
- [Martella et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28418644/). EMMA: an extensible mammalian
  modular assembly toolkit for the rapid design and production of diverse expression vectors.
  ACS Synth Biol 6:1380–1392. doi:10.1021/acssynbio.7b00016.
- [McGee et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38484704/). Modular vector assembly
  enables rapid assessment of emerging CRISPR technologies. Cell Genomics 4:100519.
- [Mirdita et al., 2022](https://pubmed.ncbi.nlm.nih.gov/35637307/). ColabFold: making protein
  folding accessible to all. Nat Methods 19:679–682. doi:10.1038/s41592-022-01488-1.
- [Moon et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42031729/). A combinatorial domain
  screening platform reveals epigenetic effector interactions for transcriptional perturbation.
  Nat Commun 17. doi:10.1038/s41467-026-72227-9.
- [Morales et al., 2022](https://pubmed.ncbi.nlm.nih.gov/35388217/). A joint NCBI and EMBL-EBI
  transcript set for clinical genomics and research. Nature 604:310–315.
  doi:10.1038/s41586-022-04558-8.
- [Pozo et al., 2021](https://pubmed.ncbi.nlm.nih.gov/34046593/). Assessing the functional
  relevance of splice isoforms. NAR Genom Bioinform 3:lqab044. doi:10.1093/nargab/lqab044.
- [Replogle et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32231336/). Combinatorial single-cell
  CRISPR screens by direct guide RNA capture and targeted sequencing. Nat Biotechnol 38:954–961.
- [Rodriguez et al., 2022](https://pubmed.ncbi.nlm.nih.gov/34755885/). APPRIS: selecting
  functionally important isoforms. Nucleic Acids Res 50:D54–D59. doi:10.1093/nar/gkab1058.
- [Rougé et al., 2020](https://pubmed.ncbi.nlm.nih.gov/32079680/). Structure of CD20 in complex
  with the therapeutic monoclonal antibody rituximab. Science 367:1224–1230.
  doi:10.1126/science.aaz9356.
- [Schweke et al., 2024](https://pubmed.ncbi.nlm.nih.gov/38325366/). An atlas of protein
  homo-oligomerization across domains of life. Cell 187:999–1010.e15.
  doi:10.1016/j.cell.2024.01.022.
- [Sweeney & Vink, 2021](https://pubmed.ncbi.nlm.nih.gov/34095341/). The impact of lentiviral
  vector genome size and producer cell genomic to gag-pol mRNA ratios on packaging efficiency
  and titre. Mol Ther Methods Clin Dev 21:574–584.
- [Tedman et al., 2026](https://pubmed.ncbi.nlm.nih.gov/42736269/). Efficient experimental
  characterization of the GPCRome via deep receptor scanning. Nat Commun 17.
  doi:10.1038/s41467-026-76564-7.
- [Teufel et al., 2022](https://pubmed.ncbi.nlm.nih.gov/34980915/). SignalP 6.0 predicts all five
  types of signal peptides using protein language models. Nat Biotechnol 40:1023–1025.
  doi:10.1038/s41587-021-01156-3.
- [Topolska et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40097423/). Deep indel mutagenesis reveals
  the impact of amino acid insertions and deletions on protein stability and function (INDELi). Nat
  Commun 16:2589. doi:10.1038/s41467-025-57510-5.
- [Tusnády et al., 2005](https://pubmed.ncbi.nlm.nih.gov/15539454/). TMDET: web server for
  detecting transmembrane regions of proteins by using their 3D coordinates. Bioinformatics
  21:1276–1277. doi:10.1093/bioinformatics/bti121.
- [Tycko et al., 2020](https://pubmed.ncbi.nlm.nih.gov/33326746/). High-throughput discovery and
  characterization of human transcriptional effectors. Cell 183:2020–2035.
  doi:10.1016/j.cell.2020.11.024.
- [Varadi et al., 2024](https://pubmed.ncbi.nlm.nih.gov/37933859/). AlphaFold Protein Structure
  Database in 2024. Nucleic Acids Res 52:D368–D375. doi:10.1093/nar/gkad1011.
- [Walton et al., 2025](https://pubmed.ncbi.nlm.nih.gov/38558968/). CROPseq-multi: a universal
  solution for multiplexed perturbation in high-content pooled CRISPR screens. bioRxiv
  (preprint). doi:10.1101/2024.03.17.585235.
- [Wolf et al., 2025](https://pubmed.ncbi.nlm.nih.gov/40759748/). Rational engineering of allosteric
  protein switches by in silico prediction of domain insertion sites (ProDomino). Nat Methods
  22:1849–1859. doi:10.1038/s41592-025-02741-z.
- [Zinski et al., 2026](https://pubmed.ncbi.nlm.nih.gov/41816951/). EpicTope: predicting and
  validating non-disruptive epitope tagging sites. Development. doi:10.1242/dev.204502.
