# Deterministic Pre-Order & Future Library Guardrail Checks (L1 → L2+)

Recorded 2026-12-07 during L1 pre-order computational stress testing (`3,389` constructs / `2,743` CDSs).
Every item below is a fast, deterministic (`$0` / penny-cost) check discovered outside the existing CI suite (`38` test files) that should be promoted into automated CI or library-build gates for final L1 freeze and future libraries (L2+).

## 1. Protein / Tag-Placement Deterministic Gates
1. **100% Post-Tag SignalP 6.0 Verification (`N after SP`, `multipass_igk_tag`, `type3_igk_tag`):**
   - Run SignalP 6.0 on **every** built tagged protein sequence (not just native or Igκ-swapped subsets) and fail CI if inserting the 51-aa tag at `SP+2` or fusing `Igκ + tag` to the native N-terminus abolishes SP prediction (`P(SP) < 0.5`) or shifts the cleavage site away from the intended residue.
2. **3D SG–SG Disulfide Proximity Gate Across All Rungs (≤ 3.0 Å in Native Structure):**
   - Already caught `43` Cys1 splits on `N after SP`. Generalize to deterministic CI across **all 5 rungs**:
     - `N after SP`: zero tag insertions separating a 3D SG–SG bonded Cys1–Cys2 pair (`d ≤ 3.0 Å`).
     - `C-terminal` / `multipass_igk_tag`: flag disulfides within `≤ 2 aa` of the tagged terminus for manual/refold review (`13` unreviewed hits surfaced in L1).
3. **N-Glycosylation Sequon (`N-X-[ST]`, `X ≠ P`) Split Gate:**
   - Prevent terminal (`N after SP` / `multipass`) and internal tag placements from splitting an `N-X-[ST]` sequon across the insertion junction (`12` unreviewed `N after SP` splits found in L1; shift ±1–2 aa when SignalP 6 allows).
4. **Ortholog & Isoform Placement Parity Gate vs. Parent Human Gene:**
   - Whenever a human reference gene receives a manual/LLM placement override (e.g., `N after SP` → `internal_loop`), automatically flag any mouse/cyno ortholog or human isoform of that gene that did not inherit the same placement class (caught cyno `IL12RB1` `l1-p2947` still at `N after SP` res 23 after human `IL12RB1` moved to `internal_loop`).
5. **UniProt Functional-Site & Cleavage-Family Deterministic Pre-Filter:**
   - Check every construct (all `2,743` CDSs, not only internal loops) against UniProt `PROPEP`, `ACT_SITE`, `BINDING`, `DISULFID`, `LIPID` (`0` unreviewed N-term `PROPEP` overlaps in L1), C-terminal ER retention motifs (`KDEL`/`HDEL`/`KKXX`/`KXKXX`), and proteolytic cleavage families (PARs `F2R/F2RL*`, adhesion GPCRs `ADGR*` GAIN/GPS).
6. **Zero Unreviewed Non-Canonical / Refold-Fail Constructs Gate:**
   - Hard CI assertion that `0` built constructs with `refold_verdict != pass` or non-canonical placement (`internal_*`, `type3_*`) lack a recorded adjudication row in `r3_agent_review_public.tsv` (caught `FLT3LG`, `LRRTM2`, `PRIMA1`, `KLRF1`, `SUSD3`, `SLC12A6`).

## 2. Lentiviral RNA, Translation & Barcode Deterministic Gates
7. **Native Internal Canonical Poly(A) (`AATAAA`) + Downstream GU/U-Rich DSE Screen:**
   - Domestication currently clears *newly introduced* poly(A) hexamers from restriction-site edits and barcodes, not native `AATAAA` inside the human ORF (`694` inserts contain native `AATAAA`; **`22` CDSs / `33` inserts** pair `AATAAA` with a strong downstream GU/U-rich DSE + upstream `UGUA` USE, e.g., `TRPM8`, `SLC16A1`, `SLC16A10`, `OR14A16`, `TRPA1`, `HTR4`).
   - Promotion target: score all assembled LTR-to-LTR lentiviral transcripts and synonymously recode high-scoring internal `AATAAA` hexamers (`AAT→AAC` or `AAA→AAG`) to prevent premature 293T viral genomic RNA cleavage and titer loss.
8. **Full-Transcript Cryptic Splice Donor & Acceptor Screen (Incl. Backbone Junctions):**
   - Score `5′` splice donors (9-mer `MAG|GTRAGT`, `≥ 10.5` bits: `128` CDSs) and `3′` polypyrimidine-tract + `YAG|G` acceptors (`182` CDSs) across the **full assembled `5′ LTR → EF1α → insert → barcode → IRES2 → PuroR → 3′ LTR`** transcript (including vector–insert and insert–readout junctions) so no cryptic splice pair truncates the packaged genome.
9. **ViennaRNA 5′ Kozak / Start-Codon Secondary-Structure Gate:**
   - Fold `-30..+45 nt` around the `ATG` in the assembled `p0076` transcript (`RNA.fold`); flag constructs with extreme hairpins locking the `AUG` (`≤ -28 kcal/mol` with all 3 bases paired: `47` constructs in L1, worst `-36.4 kcal/mol` on `ELFN1`, `DAGLA`, `CNNM3`, `LIM2`, `EPHA2`) for optional synonymous recoding of codons 2–10 (when outside protected native SPs).
10. **ViennaRNA 3′ Barcode + Readout Flank Accessibility Gate (`pf_fold`):**
    - Fold every candidate 20-nt barcode in its exact `GCCGTTCC<BC>ACTGGCTATTC` flanking context (`RNA.fold_compound.pf()`); reject barcodes with mean unpaired probability `< 0.20` (`~20–30` barcodes out of `3,389`, down to `0.052` unpaired where the full 20-nt barcode pairs into a `-40.1 kcal/mol` duplex against the 3′ readout flank) to protect ISS padlock hybridization and 10x Feature Barcoding capture.
11. **In-Silico Readout / NGS Primer Off-Target Binding Gate:**
    - Assert `0` exact `15-nt` 3′-anchored forward or reverse-complement matches to the invariant readout primer blocks inside any ORF body (verified **`0/3,389`** in L1 — promote to permanent CI test!).
12. **Homopolymer Ceiling & Live Vendor Complexity Parity:**
    - Track max homopolymer runs (`36` inserts `≥ 9 nt`, max `11 nt` in L1) and sync `synthesis_compliance.py` against live Twist scoring on the exact tagged `l1_order_inserts_recoded.fasta` prior to PO.

## Scripts & Artifacts (Current Session)
- Zero-cost stress-test runner: `scratch/becca/agentic-tag-sites/run_preorder_stress_tests.py`
- Stress-test outputs: `scratch/becca/agentic-tag-sites/runs/r3_dossier_review/opus5_audit/preorder_stress_tests_summary.json`, `preorder_stress_flags.tsv`, `3d_cterm_multipass_disulf_audit.json`, `vienna_real_barcode_audit.json`
- SignalP 6.0 post-tag sweep (all `1,909` N-term/Igκ constructs): `scratch/becca/agentic-tag-sites/runs/r3_dossier_review/opus5_audit/signalp6_posttag_all/`
- Opus 5 Phase 4 Tier 1 extension (`414` CDSs): `scratch/becca/agentic-tag-sites/run_opus5_tier1_extension.py`
