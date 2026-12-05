# Why transmitted spike-ins lost their phase markers

All eight simulated transmissions that moved from default PASS at `2610686` to REVIEW at `6a171b8` were in the 35% VAF arm. At every one of their former carrier markers, the joint DeepVariant/GLnexus VCF reported a balanced heterozygote with GQ 5–17. The marker threshold is GQ ≥20. All eight still received a parental call at REVIEW. This regional experiment used the edited reads and upstream genotypes from the spike-in design. [GT, AD and GQ from both callers](marker_genotypes.tsv) · [Per-transmission changes](carrier_marker_changes.tsv)

| Target parental VAF | Previously marked transmissions | Carrier marker changed | Correct-parent PASS moved to REVIEW |
|---|---:|---:|---:|
| 2% | 30 | 0 | 0 |
| 5% | 27 | 0 | 0 |
| 10% | 24 | 1 | 0 |
| 20% | 30 | 8 | 0 |
| 35% | 35 | 10 | 8 |

Each arm contained 96 designed transmissions. A previously marked transmission had a selected carrier marker in the `2610686` evidence. A change includes selecting a different marker or losing the last eligible marker. Of the 19 changes, 18 arose from low DeepVariant GQ alone. The other old marker also had allele balance below 35% (34/98 ALT, 34.7%, GQ 9). In that 20% maternal transmission the caller selected another marker, retained partial phase, and kept PASS. [Counts by VAF](by_target_vaf.tsv)

The revised evidence records one `<role>_marker_vetoes` field per sample. A marker proposal requires a called diploid REF/ALT heterozygote at a normalized SNV in at least one joint source. Each entry is a 1-based marker coordinate followed by all caller-qualified reasons, for example `65311461=DV.allele_balance,DV.low_gq`. A pipe separates positions. The field covers every rejected proposal within 150 bp, excludes the candidate's own position, and contains a dot when there are none. Reasons include low depth, missing ALT AD, allele balance, low GQ, competing genotype and an overlapping non-SNV allele. A missing GT casts no vote. A rejected marker can appear alongside a different eligible marker in the same row. The existing `<role>_marker_pos` identifies the marker used to measure phase. [Marker vetoes and REF MAPQ at all 1,075 regional alleles](regional_annotations.tsv.gz)

## REF and ALT mapping quality on the 19-call shortlist

We remeasured all 19 parental PASS alleles from the three unedited 80× BAMs. Per-sample usable depth, REF/ALT/other counts and median ALT MAPQ matched the `6a171b8` evidence for every allele. Four paternal calls with median ALT MAPQ 40 had median REF MAPQ of 57–60. At these four, none of the ALT fragments had MAPQ ≥50. At maternal chr20:26,482,169 G>C the carrier's median REF MAPQ was 40 and median ALT MAPQ was 41, with 3/18 ALT fragments reaching MAPQ 50. This site has low mapping quality on both alleles. The five calls retained by the reviewed depth and ALT-MAPQ criteria had carrier REF and ALT medians of 60 and all their carrier ALT fragments had MAPQ ≥50. [Per-allele and per-sample measurements](shortlist_mapq.tsv)

In this `16cdf41` replay each median uses the mapping quality of the representative observation of each usable fragment after the production filters and overlapping-mate reconciliation. Observations with unavailable mapping quality (SAM 255) contribute to fragment counts and are excluded from MAPQ medians and MAPQ ≥50 counts. A median is missing when no fragment for that allele has a known MAPQ. The carrier columns report median REF and ALT MAPQ and the count of ALT fragments at MAPQ ≥50. The per-sample columns use a dot for a missing allele. Individual observations at MAPQ 30–49 are still included in the caller's evidence. [Historical parental shortlist](../genome/marker_veto_z5/manifest.json)

## Reproduction

From the benchmark directory, run the package checker. It verifies file hashes and the 1,075-allele set, recounts marker changes by VAF from the original truth and evidence, checks all 19 old-marker reasons against the deposited joint GT/AD/GQ, and reconciles shortlist carrier counts and ALT MAPQ with the archived evidence.

```bash
python3 replays/marker_veto_audit/audit.py --check
```

To regenerate these historical products from BAMs, use the `16cdf41` checkout and set `RUN` to a new run directory. Set `SPIKE_INPUTS` to the completed eight-region spike-in input directory, `FASTA` to the indexed GRCh38 reference and `BAM_DIR` to the directory of the three unedited `SAMPLE_80X.bam` files with their indices. The audit compares all earlier evidence columns, including class, tier and reason, against the deposited `6a171b8` default for all 1,075 regional alleles. It checks the input hashes against the earlier run manifest and saves the six new columns. [Regional input manifest](../regions/marker_veto_default/manifest.json) · [Audit checksums](manifest.json)

```bash
python3 replays/run_marker_regions.py --inputs "$SPIKE_INPUTS" --reference "$FASTA" \
    --profile default --output "$RUN/regional-default"
python3 replays/marker_veto_audit/audit.py --inputs "$SPIKE_INPUTS" --regional-run "$RUN/regional-default" \
    --bam-dir "$BAM_DIR" --output "$RUN/marker-audit"
python3 replays/marker_veto_audit/audit.py --check --output "$RUN/marker-audit"
```
