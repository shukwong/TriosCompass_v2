# Child ALT mapping quality in the HG002 80× trio

A floor of 50 on the median mapping quality of child ALT-supporting fragments moved 68 of 108 scored false-positive child calls to REVIEW. It retained all 79 previously passing GIAB truth alleles. The largest absolute reduction came at observed VAF 5–<10%, where false positives fell from 90 to 35. The cutoff was evaluated on the HG002 trio used to select it. [Precision by observed VAF](precision_by_vaf.tsv) · [Recall by orthogonal truth VAF](recall_by_vaf.tsv)

## Child operating points

The archive contains 739,719 nominated alleles across chr1–22. Precision uses exact chromosome, position, REF and ALT matches among child PASS queries in the GIAB mosaic BED with **observed child VAF 5–30% inclusive**. The checker verifies that all 187 scored default PASS queries are also in the trio coverage-callable mask. Every stricter profile retains a subset of these queries, so the GIAB BED and the GIAB BED ∩ callable mask give identical precision counts here. Recall uses all 85 HG002 mosaic truth alleles. Strict child settings require at least five child ALT fragments and zero ALT in each parent. All 85 truth alleles remain in child PASS or REVIEW in all four profiles. [Genome counts and denominators](profiles.tsv) · [Archived discovery and scoring inputs](../genome/followup_default/manifest.json)

| Child settings | Autosomal PASS | Scored PASS | TP | FP | Precision | PASS recall |
|---|---:|---:|---:|---:|---:|---:|
| Default | 1,134 | 187 | 79 | 108 | 42.2% | 79/85 (92.9%) |
| Default + child MAPQ ≥50 | 691 | 119 | 79 | 40 | 66.4% | 79/85 (92.9%) |
| Strict | 455 | 93 | 77 | 16 | 82.8% | 77/85 (90.6%) |
| Strict + child MAPQ ≥50 | 378 | 82 | 77 | 5 | 93.9% | 77/85 (90.6%) |

Of the 1,134 default PASS, 892 lie outside the benchmark BED and another 55 lie inside at observed VAF below 5%. Adding the floor moved 358 of the 892 and 17 of the 55 to REVIEW. Those 375 changes measure a reduction in call burden. There is no precision or recall estimate for the 892 outside-BED calls. The 93.9% precision applies to the 82 strict-plus-floor calls that could be scored. [Scored and unscored strata](profiles.tsv)

| VAF bin | Precision, default → +floor | Precision, strict → +floor | PASS recall, default with/without floor | PASS recall, strict with/without floor |
|---|---:|---:|---:|---:|
| <5% | Outside scoring range | Outside scoring range | 2/2 | 2/2 |
| 5–<10% | 13/103 → 13/48 | 12/26 → 12/16 | 31/35 | 30/35 |
| 10–<20% | 64/80 → 64/69 | 63/65 → 63/64 | 46/47 | 45/47 |
| 20–30% | 2/4 → 2/2 | 2/2 → 2/2 | 0/1 | 0/1 |

For precision the bin uses the observed child ALT fraction in the evaluated BAM. For recall it uses ALT and total depths pooled across orthogonal Duplex, BGI, Element and PacBio data. This explains how the 20–30% bin can include two matching queries and just one truth allele. The machine-readable tables include two-sided 95% Wilson intervals. [Precision denominators](precision_by_vaf.tsv) · [Recall denominators](recall_by_vaf.tsv)

## Signal overlap and uncertainty

Among the 108 scored default false positives, 49 have both child median ALT MAPQ <50 and at least one parental ALT fragment, 19 have low child MAPQ alone, 21 have parental ALT alone and 19 have neither. A zero-parental-ALT rule would also demote one of the 79 default true positives. All 85 truth alleles, including the six already in REVIEW, have median child ALT MAPQ 60. The floor demoted 0/79 previously passing truth alleles. A one-sided 95% exact binomial upper bound for that conditional loss is 3.72%. For the separate observation of low MAPQ among all measured truth alleles, 0/85 gives an upper bound of 3.46%. Both use `1 − 0.05^(1/n)`. These descriptive bounds assume representative independent sites. This single trio and its benchmark regions provide limited evidence about hard-to-map sequence or other datasets. [Signal overlap](signal_overlap.tsv) · [Audit counts](audit.json)

## Read-backed verification

The current workflow remeasured all 85 child truth alleles and all 108 previously scored child false positives with the floor off and at 50. All 79 truth PASS calls stayed PASS and all six truth REVIEW calls stayed REVIEW. The floor moved all 12 false positives overlapping known germline alleles and 56/96 other false positives to REVIEW. The parent replay covers all 16 previously guarded z ≥ 5 candidates. [Paired production family VCFs and allele-level results](live/README.md)

The edited-BAM spike-in replay ran the current classifier across all eight blocks with the child MAPQ floor of 50 under the broad and parental z ≥ 5 profiles. The regional check compares every observed allele with the archived fragment evidence and compares the correct-parent counts at each target VAF. [Direct spike-in replay and checksums](regions/) · [Counts by parent and target VAF](live/spikes_by_vaf.tsv)

## Historical phase and reproduction

The genome counts reuse the measured trio evidence and marker policy packaged for commit `2610686`. Removing the child’s phase changes the PASS decision at 70 of the 1,134 historical child PASS sites. One of the 70 markers falls at a nominated position, which has only an inherited call. None falls at a position with a non-inherited nominee. None of the 79 passing truth alleles depends on child phase. Only marker **positions** are available in this archive. The current caller uses exact marker alleles and updated marker votes. The BAM replay of selected neighborhoods evaluates those rules directly. [Archive audit](audit.json) · [BAM-based measurements](live/)

Run the following command from the repository root with Python 3.9+ and pysam. It verifies archive SHA-256 digests, reconciles all baseline child PASS and truth records by exact allele, and independently checks the four production classifier decisions for each. All three opt-in criteria can only add a review reason, so archived child PASS plus all truth alleles suffice for scoring. The checker reads the full genome evidence a second time for historical marker positions and compares recomputed tables with the packaged files. Use `--write` to regenerate the tables from the same inputs. [Scoring implementation](score_archive.py)

```bash
python benchmarks/mosaic_giab80x/replays/child_alt_mapq/score_archive.py
```
