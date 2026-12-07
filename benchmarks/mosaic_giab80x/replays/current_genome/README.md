# Fresh whole-genome mosaic calling in the 80× HG002 trio

The production caller and family reporter from `f0e15ba` reread the original HG002, HG003 and HG004 alignments across all 22 autosomes. The current workflow nominated alleles again from the raw input VCFs, including sites outside the prior PASS sets. It recomputed their BAM measurements, selected phase markers, marker dependency decisions and the callable mask. Each of three profiles ran the shard classifier and family gather separately. Holding the original joint DeepVariant/GLnexus and HaplotypeCaller calls and all 300 child Mutect2 discovery VCFs fixed makes changes in measurement and classification comparable across runs. An end-to-end run starting from newly aligned FASTQs or new discovery VCFs could yield different nominations.

| Profile | Child and parental settings |
|---|---|
| `default` | Stock settings after enabling the mosaic workflow, including four child ALT fragments, up to one ALT per parent for child PASS, and the phase-marker guard |
| `z5` | Default child settings. For parental PASS, require carrier balance z ≥5 and depth ≤1.5× the carrier’s autosomal coverage-QC median. |
| `z5_both50` | Same z and depth thresholds, plus median child ALT MAPQ ≥50 on child and parental calls and median carrier ALT MAPQ ≥50 on parental calls. |

A fresh chromosome-coverage QC run on the same three BAMs with the production bedcov script and samtools 1.23 reproduced all three archived autosomal medians exactly (child 77.468281, father 77.187672, mother 76.582828). Relative-depth modes were off, and parental PASS allowed the ordinary imbalance route without requiring partial phase. In the optional child count profiles, a MAPQ floor of 50 and at least five child ALT fragments gave 78 scored TP and 14 FP (418 autosomal PASS). Also requiring zero ALT fragments in both parents gave 77 TP and five FP (378 autosomal PASS). [Trio calibration](../coverage_gates/trio_qc.tsv) · [Optional count profiles](count_profiles.tsv)

## Genome-wide results

| Profile | Autosomal child PASS | Scored child TP | Scored child FP | Scored precision | Child truth PASS | Paternal PASS | Maternal PASS |
|---|---:|---:|---:|---:|---:|---:|---:|
| `default` | 1,134 | 79 | 108 | 42.2% | 79/85 | 655 | 521 |
| `z5` | 1,134 | 79 | 108 | 42.2% | 79/85 | 8 | 8 |
| `z5_both50` | 691 | 79 | 40 | 66.4% | 79/85 | 5 | 7 |

All 16 z ≥5 parental PASS alleles and all 12 with both MAPQ floors agreed exactly with the prior targeted shortlist, including the transmitting parent. [Prior per-allele projections](../child_alt_mapq/live/parent_z5.tsv)

Precision below uses the child’s observed 80× VAF. Recall uses the independent reference VAF, so the two denominators describe different sets of sites. All three profiles retained every truth allele in child PASS or REVIEW. The `default` and `z5` profiles produced the same child precision in each bin.

| VAF | Precision, default or z5 | Precision, z5 and both MAPQ floors | Child truth PASS / truth, all three profiles |
|---|---:|---:|---:|
| <5% | Outside scoring range | Outside scoring range | 2/2 |
| 5-<10% | 13/103 | 13/48 | 31/35 |
| 10-<20% | 64/80 | 64/69 | 46/47 |
| 20-30% | 2/4 | 2/2 | 0/1 |

## What changed since the 2610686 genome run?

The two full default runs nominated the same 739,719 exact alleles with identical nomination sources and usable fragment depths and ALT counts in all three family members. The selected marker position changed for at least one person at 37,147 alleles, and measured phase changed at 13,930. Overall, 1,043 alleles changed classification and 1,170 changed tier. All 1,134 historical child PASS alleles remained PASS. The fresh broad caller retained 1,140 of the 1,366 old parental PASS, lost 226 and gained 36. Among the 226 losses, 171 now explicitly cite a required candidate phase marker. [Whole-genome change counts](archive_comparison.json) · [Every exact PASS gain and loss](pass_changes.tsv.gz)

| Default PASS origin | Historical PASS | Retained | Lost | Gained | Current PASS | Losses now in candidate-marker REVIEW |
|---|---:|---:|---:|---:|---:|---:|
| Child | 1,134 | 1,134 | 0 | 0 | 1,134 | 0 |
| Father | 766 | 639 | 127 | 16 | 655 | 99 |
| Mother | 600 | 501 | 99 | 20 | 521 | 72 |

On the 1,176 new broad parental PASS calls, 813 satisfy a child-only ALT MAPQ floor of 50, 818 a carrier-only floor and 801 both floors. Seventeen fail only in the child, 12 only in the carrier and 346 in both. These counts apply the individual floors to newly measured broad PASS records. The z ≥5 profiles in this benchmark were run directly. [Fresh broad floor counts by parent](broad_parent_mapq.tsv) · [Archived broad floor counts](../child_alt_mapq/broad_parent_mapq.tsv)

## Callable regions

The fresh mask covers 2,638,404,883 bp across the three samples. It shares 2,638,394,878 bp with the archived 2,638,412,351 bp mask. There are 17,473 bases callable only in the archive and 10,005 only in the fresh run. The current workflow ran samtools 1.23 with the `mapq < 255` input filter, MAPQ ≥30, BQ ≥20, overlap suppression and the 20–200 depth range in every person. The archived generation used samtools 1.21 without the explicit unavailable-MAPQ filter. The two changes were measured together. [Fresh whole-genome mask](GIAB.callable.bed.gz)

## Evidence and scoring

The indexed default family VCF is downloadable for use with bcftools or IGV. Its reference header gives the FASTA basename. The remaining header and all decompressed variant records match the native production VCF. [Default family VCF](default/GIAB.vcf.gz) · [Tabix index](default/GIAB.vcf.gz.tbi)

The complete default evidence table contains one row per nominated exact allele, including REJECT, REVIEW and PASS. The other profiles share the same nominations and fragment measurements. Their two compressed change tables store the exact profile-specific decisions, required-phase roles, out-of-region marker annotations and parental neighbor flags. The verifier reconstructs each entire uncompressed evidence stream and checks its SHA-256 against the corresponding direct gather. The manifest also gives the file hashes of each original BGZF evidence table, VCF/index, family summary, depth table and callable BED. Packaging compared every VCF record’s exact allele, tier, origin and reason with its family evidence row. When repeating the native scorer, compare decompressed table contents because gzip timestamps can differ. The PASS inventory is ordered by reference and includes the sample fragment counts. [Default evidence](default/GIAB.evidence.tsv.gz) · [All three PASS sets](pass.tsv.gz) · [z ≥5 changes](z5/delta.tsv.gz) · [z ≥5 and MAPQ changes](z5_both50/delta.tsv.gz) · [Input and output digests](manifest.json)

Child precision uses exact truth matches among child PASS queries in the GIAB mosaic BED intersected with the freshly measured trio callable mask at 5–30% observed child VAF. Child recall uses all 85 GIAB GRCh38 v1.1 mosaic SNVs. Reference VAF bins pool the independent Duplex, BGI, Element and PacBio counts. Native scorer tables report two-sided 95% Wilson intervals, denominators in each bin, and a separate analysis using published pooled VAF. A passing parental candidate has no genome-wide parental truth label. The z-score, depth and MAPQ thresholds were evaluated on HG002 itself. Its downsampled HiSeq reads overlap the Illumina data used in truth discovery, and child precision remains unmeasured outside the scored regions and VAF window. [Default child scores](default/child/) · [z ≥5 scores](z5/child/) · [z ≥5 and MAPQ scores](z5_both50/child/) · [Independent CEPH 1463 trio validation](../../../mosaic_platinum1463/README.md)

## Reproduction

Verify the deposited results from this directory with Python 3.9 or newer. The first command verifies the two direct profile reconstructions. The second independently compares the full current and historical default evidence, including exact PASS origins. To export a tuned profile’s full evidence, add `--restore z5_both50 --output /new/path/evidence.tsv.gz` to the first command.

```sh
python verify.py
python compare_archive.py
```

For a fresh BAM run, supply the indexed GIAB trio BAMs and discovery VCFs used for the original 80× benchmark. The BAM filenames are the full sample IDs followed by `_80X.bam`. The workflow output directory supplies the archived upstream germline callsets used by the native child scorer. Preparation checks release and input hashes, BAM sizes and index digests, the reference and all 300 Mutect2 files. It copies the pinned classifier, family reporter, callable reducer and child scorer into the new run directory. If the checkout contains a later caller, the measured source must be available in local Git history. [Original data and scoring methods](../../rebenchmark/README.md)

```sh
python prepare.py --run "$RUN" --reference "$REF" --bam-dir "$BAMS" --mutect-dir "$MUTECT" \
  --dv "$DV" --hc "$HC" --truth "$TRUTH" --workflow-output "$WORKFLOW_OUT" --samtools "$SAMTOOLS"
for i in $(seq 0 413); do
  python "$RUN/frozen/run.py" piece --run "$RUN" --index "$i"
done
for i in $(seq 0 299); do
  python "$RUN/frozen/run.py" mask --run "$RUN" --index "$i"
done
for profile in default z5 z5_both50; do
  python "$RUN/frozen/run.py" gather --run "$RUN" --profile "$profile"
done
python pack.py --run "$RUN" --output "$NEW_PACKAGE_DIR"
```

Indices within each loop are independent and can be distributed across workers. Three dense cores were subdivided at multiples of the caller’s native 65,536-base block size, giving 414 measurement pieces for 300 original 10 Mb discovery cores. Each piece uses its owning Mutect2 VCF, queries the padded joint calls for phase markers, and completes all three profiles. The family gather joins marker dependencies across piece boundaries in reference order. Across all three profiles, the subdivisions introduced zero additional out-of-region phase-marker roles within an original discovery core. The 300 fresh depth jobs use the production `samtools depth` flags and reducer. The measured software versions and source identities are in the manifest.
