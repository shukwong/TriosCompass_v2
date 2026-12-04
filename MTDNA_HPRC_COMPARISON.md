# HG002 mitochondrial comparison with the HPRC-distributed consensus

Comparison completed on 4 December 2026. All **12 consensus SNVs were present and caller PASS in the saved HG002 callset**. This measures agreement with a versioned consensus sequence; it is not an exhaustive truth-set sensitivity or precision estimate. The six heteroplasmies mentioned in the 2022 HPRC publication could not be matched because their exact site coordinates and alleles were not resolved from the available publication/supplement evidence.

## Source and callset scope

The downloaded sequence is **T2T-HG002 Q100 v1.1**, distributed through the HPRC public bucket as `hg002v1.1.mat_MT.PanSN.fa.gz`, mitochondrial header `HG002#2#chrM`. It is a later sequence and is **not established to be the same mitochondrial reference used for Figure 10 in the 2022 HPRC assembly paper**. The maternal-assembly label identifies an HG002 assembly component; it does not mean that the sequence is from the mother, HG004.

- [HPRC-distributed Q100 v1.1 source](https://human-pangenomics.s3.us-west-2.amazonaws.com/working/HPRC_PLUS/HG002/assemblies/Q100/pansn/hg002v1.1.mat_MT.PanSN.fa.gz)
- [2022 HPRC assembly study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9668749/)
- [Source retrieval receipt](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/sources/hprc/consensus_retrieval.json)
- [Published-site assessment](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/sources/hprc/reported_heteroplasmies.json)

The saved sample is `HG002_NA24385_son`, called in the completed November 2026 GIAB run from the existing 80× whole-genome BAM. Its historical settings used **Mutect2 assembly BQ30, final fragment MQ20/BQ30, and caller minimum AF 0.005**. These HG002 calls were not rerun with the later SMaHT assembly-BQ10/AF0 defaults. The exact DNA-batch match between this Illumina input and the publication’s HiFi material is not established.

## Consensus comparison

The 16,570-base consensus was circularly oriented to rCRS using an origin offset of 15,992 bases. Both the primary global alignment and an independent minimap2 2.31 alignment reconstruct the complete consensus and agree on the following differences:

| Difference class | Result |
|---|---|
| SNVs | 12 consensus SNVs; all 12 discovered and caller PASS. |
| Control-region complex indel | One sequence-level event, `chrM:310 T>CTC`; not an exact saved caller record. Representation and phasing require separate interpretation. |
| Ambiguous reference base | The consensus lacks rCRS `N` at position 3107. The corresponding anchored `chrM:3106 CN>C` event is explicitly excluded from allele comparison and retained for sequence reconstruction. |

The matching SNVs are `263A>G`, `456C>T`, `750A>G`, `1438A>G`, `4336T>C`, `4769A>G`, `6800A>G`, `8557G>A`, `8860A>G`, `15175C>T`, `15326A>G`, and `16304T>C`.

At the control-region C-runs, applying the separate saved alleles `302A>AC` and `310T>TC` on the same molecule produces exactly the same local sequence as the consensus event `310T>CTC`. **This equivalence is conditional on the two insertions being in cis; their phase is not established by separate-site counts.** Both component calls retain their original filtering labels. The comparison does not count an isolated `310T>C` substitution as a consensus SNV, call the composite event recovered, or interpret its representation-dependent CIGAR-span fraction as a phased haplotype frequency.

[Independent sequence-equivalence proof](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/validation/comparison_audit/complex_haplotype_equivalence.json).

## Additional passing SNVs outside the consensus

The saved callset contains six additional caller-PASS SNVs. Their final MQ20/BQ30 fragment measurements are shown below. DP is usable fragment depth; AD is the alternate-fragment count; VAF is AD/DP and is distinct from GATK’s likelihood-derived AF.

| rCRS allele | Fragment DP | Alternate AD | ALT forward/reverse | Measured VAF |
|---|---:|---:|---:|---:|
| 817G>A | 25,903 | 335 | 187/148 | 1.2933% |
| 6210T>C | 29,497 | 1,774 | 981/793 | 6.0142% |
| 9518C>T | 39,937 | 379 | 224/155 | 0.9490% |
| 13376T>C | 32,998 | 861 | 425/436 | 2.6092% |
| 14502T>C | 34,746 | 430 | 206/224 | 1.2376% |
| 15737G>A | 36,675 | 836 | 506/330 | 2.2795% |

These fractions span approximately **0.95–6.01%**. Absence from a consensus does not make a heteroplasmic call false: a consensus generally represents the predominant sequence. These six calls are **not automatically false positives**, and the coincidental count of six does **not** establish that they are the publication’s six reported heteroplasmies.

## Six published heteroplasmies

The 2022 article reports six SNPs above 1% frequency from HiFi reads and provides an illustrative major-T/minor-C read-count example. The retrieved evidence did not resolve a complete set of exact coordinates and allele identities. Their assessment is therefore **NOT_ASSESSABLE_EXACT_SITES_UNRESOLVED**, with no recovery fraction, false-negative count, or VAF agreement assigned. A newer consensus cannot substitute for that missing site-level information.

## Preservation and independent audit

Original GIAB calling outputs, QC, and completed SMaHT comparison results remain unchanged. The run snapshots small source/result files and the prior portable bundle; original and snapshot fingerprints are recorded. The independent audit passed **878 checks**, including all 31 comparison-row discovery/PASS assignments, 48 source-allele records reconstructed from raw VCF FILTER/allele-specific status/AF, all 210 pre-existing fragment-count fields, independent whole-consensus alignment/reconstruction, and preservation checks. The original large whole-genome BAM and whole-genome reference were checked by size and modification time; their full content was not rehashed. Final mitochondrial BAM fingerprints were checked.

The first comparison stopped before read counting because an overlapping substitution-plus-insertion representation required a combined haplotype event. That failed attempt remains in `results/comparison/`. The successful continuation in `results/comparison_recovery1/` reused the completed global alignment, corrected the event representation, then performed the diagnostic counts. No scientific caller or successful counting analysis was replayed.

- [Successful comparison](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/results/comparison_recovery1/comparison.json)
- [Complete allele table](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/results/comparison_recovery1/alleles.tsv)
- [Independent audit](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/validation/comparison_audit/audit.json)
- [Preservation receipt](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/baseline/preservation.json)

## QC report integration

The report helper accepts the optional `--external-comparison-json` input, or `external_comparison_json` in `build_report(...)`. A complete, sample-matched, schema-versioned descriptive comparison appears in a separate external-reference section. It does not modify the existing sample QC, caller filters, biological eligibility gates, SMaHT scores, or unperformed-assessment states.

- [Combined comparison report](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/results/bundle/index.html)
- [Portable results ZIP](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/results/TriosCompass_mtDNA_HG002_HPRC_comparison.zip)
- [Run status and provenance](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_hg002_hprc_20261204/status.md)

The report extension passed all 17 focused tests. Rendering preserved 104 numeric and UNKNOWN-state checks. The offline browser audit checked all comparison table cells, the unchanged SMaHT scores, the BQ20/BQ30 diagnostic table, four sample coverage tracks and 115 local links. All nine desktop/mobile screenshots were visually inspected. The portable ZIP contains the previous bundle under `baseline/`; its 268 original payloads and the archived ZIP are checked byte-for-byte. Final receipts are in `validation/final_report/` and `report_execution.json`.

This comparison does not establish a clinical detection limit, low-level sensitivity across the genome, complete trio-classification accuracy, or independently measured contamination, identity, haplogroup, or NUMT assessments.
