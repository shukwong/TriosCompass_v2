# Remaining low-level mtDNA misses and nontruth calls

This investigation did not establish an additional improvement in passing-call sensitivity or precision. We retain the completed sensitivity fix and its scientific settings. The new implementation adds base-quality sensitivity measurements to QC; it does not relabel calls. Both completed analyses and their original reports are preserved.

## Measured accuracy

The same 112 truth SNVs are used throughout. Precision is TP/(TP+FP); recall is TP/112. The pooled experiment filters the saved raw calls together across the mitochondrial genome, with the same GATK version, artifact controls, nuclear depth, NUMT assumptions and final evidence thresholds. It does not rerun assembly or alignment.

| Analysis | TP | FP | FN | Precision | Recall | Nominal 0.5% PASS |
|---|---:|---:|---:|---:|---:|---:|
| Original completed baseline | 63 | 5 | 49 | 92.65% | 56.25% | 0/12 |
| Completed assembly-quality fix | 92 | 9 | 20 | 91.09% | 82.14% | 4/12 |
| New pooled-filter experiment | 92 | 9 | 20 | 91.09% | 82.14% | 4/12 |

All five newer false-positive SNVs remain. The experiment introduced no passing-call gains, losses or additional false positives. The three previously rescued high-support alleles (263A>G, 8860A>G and 11719G>A) remain passing, and nominal 2% recovery stays 39/46. All 11 self-reference edits are unchanged. Pooled filtering removes the strand_bias label at 10609T>C, but possible_numt still prevents PASS. Independent raw-VCF reconstruction and scoring passed. See the [pooled comparison](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/filtering/pooled/experiment/comparison.json), [allele results](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/filtering/pooled/experiment/alleles.tsv), and [preserved before-and-after report](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/baseline/index.html).

## The eight remaining nominal 0.5% misses

| Alleles | Current result | What the evidence establishes |
|---|---|---|
| 6962G>A, 10963A>G, 12882C>T | Discovered; possible_numt | GATK ALT counts 192, 183 and 202 are below the unchanged 223-read NUMT boundary. |
| 10609T>C | Discovered; possible_numt and strand_bias | ALT count 205 is below the same boundary; strand bias is an additional blocker. |
| 3777T>C | Not discovered | Original reads contain low-level support, but BQ30 removes all reverse ALT fragments. No emitted complex allele accounts for the miss. |
| 5585G>A and 5587T>C | Not discovered | The linked alternate haplotype is present. Prior BQ30 assembly emitted both with ALT AD 143, still NUMT-filtered. Graph-input comparisons do not identify a causal assembly fix. |
| 12406G>A | Not discovered | Strong reference-quality selection inflates the BQ30 fraction, with elevated clipping. Prior ALT AD 178 also failed NUMT filtering. |

The four passing low-level controls remain 7357T>C, 7765A>G, 10223C>T and 15024G>A. Counts from targeted diagnostic queries do not turn undiscovered or filtered alleles into passing calls. Reducing the NUMT boundary could lift some of these flags, but the available evidence does not justify weakening that safeguard. See the [complete 12-allele accounting](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/nominal_0p5_baseline.tsv) and [missing-discovery review](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/missing_discovery/review.md).

## The five new false-positive SNVs

All five already have the same alternate-fragment support in the original whole-genome alignment and both mtDNA alignments at BQ20 and BQ30. MtDNA remapping did not create that support. Their exact benchmark classification remains false positive because they are absent from the fixed truth set.

| Allele | BQ20 ALT forward/reverse | BQ30 ALT forward/reverse | Interpretation |
|---|---:|---:|---|
| 3976T>C | 115/110 | 41/100 | Quality selection changes strand balance. |
| 4357T>C | 296/228 | 119/2 | Strong allele/strand-dependent quality selection. |
| 5532G>A | 117/104 | 95/96 | Balanced support; biological origin remains unresolved. |
| 15150G>A | 294/276 | 272/239 | Balanced support; biological origin remains unresolved. |
| 15622T>C | 5,560/4,925 | 4,999/2 | Strong quality selection; distinct from true 15622T>G. |

Both original sequencing lanes contribute. GATK's allele-specific statuses were parsed correctly. The original processing includes base-quality recalibration, but original-quality tags are unavailable, so the specific upstream cause cannot be established. Balanced reads do not exclude unrepresented NUMTs or prove a truth-set omission. A blacklist or automatic strand-based removal is not supported. See the [false-positive investigation](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/false_positives/review.md) and [read-support table](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/false_positives/quality_retention.tsv).

## New QC measurements and interpretation

The [updated QC report](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/updated/report/mtdna_qc.html) compares the configured final base-quality cutoff with BQ20, using the same alignments, mapping-quality cutoff, allele coordinates and fragment rules. It reports comparator depth, reference/alternate counts by strand, VAF changes and final/comparator support ratios. The [complete allele table](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/updated/qc/SMACUIX7SY21.variants.tsv) preserves every prior measurement and caller-filter label. No new biological pass/fail flag is assigned.

At missed 12406G>A, the measured fraction rises from about 0.493% at BQ20 to 2.168% at BQ30 because most reference-supporting observations disappear. At 3777T>C it falls from 0.452% to 0.224%, with no reverse ALT fragment remaining. Both effects predate mtDNA realignment. A higher quality cutoff therefore does not necessarily yield a less biased allele fraction.

The complete 184-candidate measurement-only comparison reproduces all seven preserved SNV tiers before changing only the measured quality cutoff. Existing discovery and caller-PASS decisions remain fixed.

| Reporting threshold on existing PASS calls | BQ30 TP/FP/FN | BQ20 TP/FP/FN | Precision, BQ30 to BQ20 | Recall, BQ30 to BQ20 |
|---|---:|---:|---:|---:|
| Measured VAF at least 0.5% | 91/7/21 | 92/9/20 | 92.86% to 91.09% | 81.25% to 82.14% |
| Measured VAF at least 1% | 87/6/25 | 87/7/25 | 93.55% to 92.55% | 77.68% to 77.68% |

BQ20 moves true 10223C>T above 0.5%, but also moves nontruth 3976T>C and 4357T>C above it. The latter also crosses 1%. At the 3%, 5% and 10% gates, respectively, 11, 4 and 3 truth alleles drop below the gate; they remain caller PASS. Thus simply lowering the measurement cutoff does not demonstrate a simultaneous sensitivity and precision improvement. Nominal 0.5% caller-PASS recovery remains 4/12; only membership above the measured 0.5% reporting level changes from 3/12 to 4/12.

This is not a full BQ20 workflow benchmark: alignment, discovery, caller filtering and nuclear-depth/NUMT assumptions are held fixed. The four undiscovered low-level alleles have no BQ20 candidate measurement and remain excluded. See the [full measurement-only comparison](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/quality_counterfactual/comparison.json), [all threshold crossings](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/quality_counterfactual/threshold_changes.tsv), and [independent consistency checks](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/quality_counterfactual/receipt.json). The earlier [ten-allele targeted comparison](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/diagnostics/false_positives/measurement_only_counterfactual.json) agrees. Fragment sets at two cutoffs need not be nested because mate disagreements or representative strands can change; support ratios may exceed one.

## Scope and reproducibility

The experiment reused saved raw VCFs, statistics, orientation evidence and final fragment counts, with coordinate/phase and allele-order parity checks. All 11 commands completed successfully in 195.66 seconds; the independent audit reproduced the metrics and confirmed unchanged self-reference edits. No long caller was rerun and no threshold was selected by optimizing this truth set. The additive QC/report code passed 31 focused tests and is committed locally as 5fdf36f6d5c8734e4c0ee081ebc908d895d70dd6 on feat/mtdna-lowaf-precision. The refreshed 184-allele QC passed 5,520 legacy-field comparisons; coverage bytes and reused original-read measurements are unchanged. The saved-data audit checked 1,288 final counts, all 184 source-filter rows and 1,656 derived quality formulas. Preservation checks verified metadata and file membership for all 463 baseline files and checksums for 15 original/snapshot pairs. Both original ZIP archives remain available in the package.

This is one development mixture. Nominal donor proportions are not independently measured mitochondrial molecular fractions, and the truth alleles derive from donor assemblies. These findings do not establish a clinical detection limit or trio/child-only accuracy. Indels remain supplementary exact normalized comparisons. Unperformed contamination, identity, haplogroup and independent NUMT assessments remain UNKNOWN. The [published benchmark methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13781599/) describe how the mitochondrial truth set and nominal heteroplasmy levels were constructed.

Current recommendation: retain the completed assembly-quality fix and conservative calling safeguards; use the new quality-comparison evidence to guide review. Further changes require evidence that distinguishes genuine low-level mtDNA from NUMTs and upstream quality artifacts, rather than a truth-site rescue or a relaxed filter chosen to raise this score.

## Durable deliverables

- [Combined report](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/refinement_bundle/index.html)
- [Portable comparison ZIP](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/results/TriosCompass_mtDNA_refinement_results.zip)
- [Completed report receipt](/vf/users/DCEG_Trios/wendy/RERF_newfeatures/integration_test/mtdna_smaht_refinement_20261202/report_execution.json)

The ZIP contains 268 members and preserves all 80 members of the prior sensitivity bundle byte-for-byte, plus both original ZIP files. Its SHA256 is `c4a086cd9e227e2a0a8510b367dd767417f6748e45938d5577b6bea2e0278602`. The reporting preflight detected a launcher-status checksum transition after the counterfactual analysis. Its exact earlier bytes were reconstructed and verified; the original receipt and the reconciliation are preserved. No scientific analysis was rerun.
