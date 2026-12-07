# Testing the HG002 thresholds in an independent blood trio

In the public CEPH 1463 trio, **8 of 16** published child postzygotic SNVs received child-mosaic PASS, and four more received child-mosaic REVIEW. Of six published parental postzygotic SNVs transmitted to this child, five could be evaluated on GRCh38. **None of those five received correct-parent PASS** and one received maternal-mosaic REVIEW. The broad defaults and the frozen HG002 profile gave the same counts. All 21 assessable positive sites had median MAPQ 60 on the focal person's ALT fragments, and the child ALT median was also 60 at all five parental sites. This experiment measures recovery at externally labeled sites. It provides no genome-wide precision or burden estimate for this family. [Per-site origins, reasons and counts](per_site.tsv) · [All tested settings](profiles.tsv)

| Published label among mapped sites | Sites | Nominated | Correct mosaic PASS | Additional correct mosaic REVIEW |
|---|---:|---:|---:|---:|
| Child postzygotic | 16 | 13 | 8 | 4 |
| Transmitted paternal postzygotic | 3 | 2 | 0 | 0 |
| Transmitted maternal postzygotic | 2 | 2 | 0 | 1 |

The three unnominated child sites each had just one usable child ALT fragment. The remaining missed child allele was classified as constitutional. Among the five parental positives, all had local carrier depths of 21–31 fragments and carrier ALT counts of 8–11. Three resembled ordinary inherited heterozygotes, one had no qualifying nomination and one had borderline parental balance. At chr13:56,619,294 G>A, the mother had 9/31 ALT fragments, the child had 21/40, and both ALT medians were MAPQ 60. The broad classification was maternal REVIEW; the tuned run also recorded the parental z-score reason. [Direct counts, including unnominated alleles](fragment_counts.tsv)

| Published HiFi VAF in the affected person | Child PASS / total | Transmitted paternal PASS / total | Transmitted maternal PASS / total |
|---|---:|---:|---:|
| <10% | — | — | — |
| 10–<20% | 2/7 | — | — |
| 20–30% | 4/4 | — | 0/1 |
| >30% | 2/5 | 0/3 | 0/1 |

A dash denotes zero assessable labels. The by-VAF table uses published HiFi balance and the per-site table includes the observed ALT counts in the tested Illumina alignment. The five mapped transmitted alleles had published HiFi VAFs of 25.7–46.9%. The positive set therefore has limited coverage of low-VAF parental transmissions. Among 127 mapped germline controls (78 child de novo, 49 transmitted inherited), neither profile assigned any mosaic PASS. [HiFi-VAF denominators and REVIEW counts](by_vaf.tsv)

## Effect of the parental depth and z-score requirements

The HG002 profile requires parental z ≥5, a maximum carrier fragment depth of 1.5 times that parent's autosomal coverage median, and median ALT MAPQ ≥50 in both the child and transmitting parent. All four thresholds were fixed before measuring this family. The workflow's standard bedcov method gave median autosomal coverage of **29.80× child, 29.12× father, and 29.08× mother** from 32 one-kilobase windows per autosome. This corresponds to integer carrier-depth ceilings of **43** in each parent. With four ALT fragments and the default heterozygote overdispersion of 0.005, **at least 46** usable fragments are required to reach z ≥5. More ALT fragments raise that minimum. These two settings together prevent parental PASS anywhere in this trio at the measured calibration. The broad profile also yielded zero correct-parent PASS at the five evaluated sites. Applying the two MAPQ floors alone did not change the outcomes at the published targets. [Per-chromosome depth measurements](autosomes.tsv) · [Trio calibration](depth.tsv) · [Independent and combined gates](profiles.tsv)

## Samples and external labels

The child is NA12886 (BAM sample 2189), the father is NA12877 (2209), and the mother is NA12878 (2188). We used the consortium's open GRCh38 Illumina blood BAMs aligned with DRAGEN 4.2.4. The original BAM read-group SM tags are the listed numeric aliases and match the archived trio genotype samples. The public index bytes matched the local indexes by SHA-256 and the release MD5 records matched the local BAM sidecars. Supplementary Table 2 reports nominal Illumina sequencing depths of 34.77×, 34.07× and 34.04× in child, father and mother. This is a lower-coverage, different-aligner test of a threshold calibrated on the HG002 BWA-MEM 80× data. [Consortium pedigree and public sample mapping](https://github.com/Platinum-Pedigree-Consortium/Platinum-Pedigree-Datasets#readme) · [Public BAM URLs and file identities](public_alignments.json) · [Porubsky et al., *Nature* (2025)](https://doi.org/10.1038/s41586-025-08922-2)

We selected the first trio in the existing public manuscript analysis (1463c1) before looking at its mosaic classifications. In Supplementary Table 10, sheet “SNVs”, we included all rows attributed to NA12886 plus all rows attributed to either parent where “children with allele” explicitly listed NA12886. We retained the authors' germline/postzygotic labels. The study used multiple sequencing technologies and family segregation. The benchmark family is independent of HG002, and the truth ascertainment included Illumina reads from the same family. All 21 assessable positive sites had ALT evidence in both the publication's HiFi blood and Illumina blood measurements. ONT also recorded ALT at 14/16 child sites and all five parental sites; the study used cell-line DNA for much of its ONT sequencing. None of these positives has exclusively non-Illumina support. The published table gives allele balance, including zero, rather than per-platform counts. [Open supplementary spreadsheet used for the labels](https://pmc-oa-opendata.s3.amazonaws.com/PMC12240836.1/41586_2025_8922_MOESM12_ESM.xlsx) · [Publication and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12240836/)

Of 158 selected published rows, 155 were autosomal and 148 had an assessable GRCh38 SNV. We checked all source REF bases against T2T-CHM13v2.0 at the authors' one-based coordinates, then required a unique same-chromosome UCSC lift in both directions, exact return to the source base and strand, and agreement with the GRCh38 REF after strand conversion. Three rows were nonautosomal, three had no forward mapping, three lacked a unique reciprocal same-chromosome mapping, and one had a target REF mismatch. A maternal chr17 SNV accounted for the single unmapped parental positive. Every excluded row is listed with its reason. [Published-to-GRCh38 allele map and exclusions](targets.tsv)

## Discovery and verification

We merged ±1 kb GRCh38 neighborhoods around **all** mapped positive and control alleles into 147 discovery intervals. Region selection used published coordinates. Mutect2 4.3.0.0 received only intervals and the original child BAM. We used the original pre-hard-filter HaplotypeCaller joint trio VCF and GLnexus 1.4.1 with `DeepVariant_unfiltered` on interval subsets of three original WGS DeepVariant gVCFs. No caller received a target-allele list. The production evidence run applied the production caller and exact-allele phase guard twice, with broad and frozen settings, to every nominee within ±150 bp of the mapped coordinates. The guard was also applied after combining intervals. Both runs evaluated 110 distinct neighborhood alleles. A second pair of runs on the same BAMs using the packaged discovery VCFs reproduced the six direct measurement files and the three derived tables byte for byte. Counts at each mapped study site were independently measured from the BAMs, even if discovery missed the allele. These neighborhood measurements cannot detect false positives elsewhere in the genome. [Discovery VCFs, sample lists, per-record and input hashes](discovery/manifest.json) · [Read-backed run manifest](manifest.json) · [Full source file digests](raw_sources.sha256)

From the repository root, run the following check on the saved direct profiles, component gates and regenerated tables.

```sh
python benchmarks/mosaic_platinum1463/evaluate.py
```

The scorer compares all broad and frozen decisions, reasons and phase requirements to the production classifier with the corresponding settings. The component profiles reuse the broad read measurements. In `profiles.tsv`, the `origin_pass` and `origin_review` columns count the mosaic class matching the listed role. For germline controls any mosaic PASS is an error within that control set.

### Repeat from the public alignments

Use Python 3.9+ with pysam and openpyxl, UCSC liftOver and samtools. Use the caller from commit `f0e15ba` (`mosaic_snv.py` SHA-256 in the manifest). `BAMS` holds the three public BAMs and their indexes; `HS1` and `REF` are the indexed CHM13v2.0 and GRCh38 reference FASTAs. The supplied indexed discovery VCFs retain all original regional VCF records. Their headers carry only the VCF declarations, primary autosomes and the public trio's sample IDs. This permits remeasurement with the public BAMs using numeric sample names directly.

```sh
PKG="$PWD/benchmarks/mosaic_platinum1463"
WF="$PWD/workflow/scripts"
mkdir -p "$WORK"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC12240836.1/41586_2025_8922_MOESM12_ESM.xlsx -o "$WORK/ST10.xlsx"
curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hs1/liftOver/hs1ToHg38.over.chain.gz -o "$WORK/hs1ToHg38.over.chain.gz"
curl -fsSL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHs1.over.chain.gz -o "$WORK/hg38ToHs1.over.chain.gz"
python "$PKG/targets.py" --table "$WORK/ST10.xlsx" --chain "$WORK/hs1ToHg38.over.chain.gz" \
  --reverse-chain "$WORK/hg38ToHs1.over.chain.gz" --hs1 "$HS1" --grch38 "$REF" --out "$WORK"
for sample in 2189 2209 2188; do
  bam="$BAMS/$sample.v4.2.4.grc38.bam"
  bash "$WF/chromosome_bedcov.sh" "$bam" "$bam.bai" "$REF" "$REF.fai" "$WORK/$sample.bedcov.tsv"
done
python "$PKG/measure.py" --work "$WORK" --output "$WORK/results" --discovery "$PKG/discovery" \
  --reference "$REF" --child-bam "$BAMS/2189.v4.2.4.grc38.bam" \
  --father-bam "$BAMS/2209.v4.2.4.grc38.bam" --mother-bam "$BAMS/2188.v4.2.4.grc38.bam"
python "$PKG/evaluate.py" --directory "$WORK/results" --write
cmp "$WORK/results/per_site.tsv" "$PKG/per_site.tsv"
```

For an independent repeat of nomination, `discover.sh WORK REF CHILD_BAM JOINT_HC CHILD_DV_GVCF FATHER_DV_GVCF MOTHER_DV_GVCF` accepts the original joint and per-sample WGS inputs identified by checksum. Run the script from a fresh work directory containing the generated `regions.bed`, then omit `--discovery` when measuring. The public trio BAMs and supplied region-restricted VCFs suffice for repeating the scoring experiment. [Regional discovery commands](discover.sh) · [Header sanitization and record-hash check](pack_vcfs.py)
