# Parental call context in the GIAB 80× trio

Two read-level checks identify 14 of the 19 parental PASS candidates from the `6a171b8` z ≥ 5 genome replay. In the edited BAMs, the same checks identify one of 162 correctly assigned transmissions at this profile. The other 161 include 137/288 designed transmissions at 2–10% target parental VAF. Public long reads from the trio support the ALT allele in the expected parent at all five survivors. [Independent read counts and haplotypes](../long_reads/README.md) [Per-allele evidence for all 19](shortlist.tsv) · [Correct-parent sensitivity by target VAF and parent](spike_by_vaf.tsv)

## Depth and mapping-quality flags

In this historical comparison, unnormalized relative depth is usable carrier fragment depth divided by the mean at the same allele in the child and other parent. Values outside the inclusive 0.7–1.4 window are flagged. The MAPQ flag uses the median mapping quality of ALT-supporting carrier fragments after the caller's MAPQ ≥30 read filter. It flags medians below 50. The counts below use the PASS set from the indicated version. A true spike counts only when the caller assigned the designed transmitting parent. [Machine-readable counts](summary.json)

| Dataset and parental profile | Starting PASS | Relative depth flagged | ALT MAPQ flagged | Both flags | Either flag | Retained |
|---|---:|---:|---:|---:|---:|---:|
| Genome, historical `2610686` defaults | 1,366 | 392 | 463 | 118 | 737 | 629 |
| Genome, `6a171b8` z ≥ 5 plus 1.5× read-depth cap | 19 | 9 | 5 | 0 | 14 | 5 |
| Designed transmissions, `6a171b8` defaults | 271 | 1 | 3 | 0 | 4 | 267 |
| Designed transmissions, `6a171b8` z ≥ 5 plus depth cap | 162 | 0 | 1 | 0 | 1 | 161 |

At chr15:20–24 Mb, 117/160 historical default parental PASS alleles have discordant relative depth. The median carrier/relatives depth ratio across paternal PASS in this region is 1.63. Two of the five survivors lie here. At both sites the father's depth is about 1.75× the child's. His depth is 0.87× and 1.02× the mother's. Conversely, at the flagged paternal chr17:18,463,708 T>C, depth is 99 in the carrier, 87 in the child and 30 in the mother. Only the mother comparison is extreme. Requiring *both* individual-relative ratios to be normal and the ALT median MAPQ to be at least 50 leaves the three maternal alleles. Weight local comparisons using their denominators and segment context. These thresholds were assessed in one high-coverage trio. The selected spike-in regions may underrepresent repetitive sequence. [Alleles with both relative-specific ratios](shortlist.tsv)

| Surviving GRCh38 allele | Transmitting parent | Carrier ALT/DP |
|---|---|---:|
| chr6:86,795,249 T>C | Mother | 4/69 |
| chr9:11,995,503 T>C | Mother | 16/91 |
| chr11:25,714,191 A>T | Mother | 10/70 |
| chr15:20,258,914 C>T | Father | 18/98 |
| chr15:22,273,384 C>T | Father | 19/104 |

### Nearby parental candidates

We ran the frozen `6a171b8` caller on the original BAMs and discovery VCFs throughout the 150 bp on either side of every shortlisted allele. These windows contained 44 nominated alleles. All 19 center alleles reproduced the prior evidence columns exactly. Four have a PASS neighbor, eight have a same-parent PASS-or-REVIEW neighbor and nine have an either-parent PASS-or-REVIEW neighbor. The ninth is paternal chr15:22,239,651, 61 bp from maternal REVIEW chr15:22,239,712. The passing paternal chr5:51,331,884 has a same-parent REVIEW 6 bp away. All five survivors in the table lack either-parent neighbors. The spike design spaced positives at least 800 bp apart and cannot assess recall for genuinely clustered transmissions. [All local calls](reads/neighborhoods.tsv) · [Neighbors by position and tier](shortlist.tsv)

### Calibrating the absolute depth cap

The historical median fragment depth across nominated alleles was 66 in the father and 64 in the mother. Across all designed positive transmitting sites, the observed medians were 84 and 83. Among correctly assigned z ≥ 5 PASS spikes the medians were 87 and 89. Applying the 1.5× cap to the candidate medians gives limits of 99 and 96, compared with 115 and 114 usable fragments under the published coverage-QC read-depth calibration. Switching denominators retains 13/19 genome PASS and 107/288 low-VAF spike-ins, down from 138/288. This comparison holds the classifier and the z ≥ 5 gate fixed. [Per-arm sensitivity under both calibrations](spike_by_vaf.tsv)

## Maternal IGL depth and allelic imbalance

![GRCh38 IGL region. Maternal coverage falls below the other two samples across the shaded interval. Maternal allele fractions at child-heterozygous and father-reference SNVs form two groups.](igl_depth.png)

The shaded interval is GRCh38 chr22 [22,380,000, 22,890,000), using zero-based, half-open coordinates. The original BAMs give median base depths **70, 76 and 37** for HG002, HG003 and HG004. In the immediately adjacent 100 kb on each side, HG004 medians are **78 and 73**. Each base, including uncovered bases, enters its interval median once. In the child IGK interval on chr2 [88,850,000, 89,150,000), the corresponding trio medians are 6, 44 and 68. These measurements use samtools read depth with overlap suppression, base quality ≥20, MAPQ ≥30 and supplementary alignments excluded. Individual call metrics use the classifier's fragment counts. [Depth for all intervals and 10 kb bins](reads/bam_depth.tsv)

HG002 has its own depth loss over approximately chr22:22.76–22.91 Mb. Across those 15 consecutive 10 kb bins, its median base depths range from 39 to 49, compared with 72 in the preceding bin and 66 in the next bin. Shallow child depth lowers the mean of the two relatives and raises the apparent maternal depth ratio there. Whole-sample coverage normalization preserves this local effect. The maternal junctions in the long reads and the relative-specific denominators help distinguish the overlapping events. [10 kb depth measurements](reads/bam_depth.tsv) · [Maternal junction molecules](../long_reads/README.md)

The IGL block contains **59** maternal candidates at the `2610686` defaults, eight PASS and 51 REVIEW. Child VAF spans 36.9–61.9% while maternal VAF spans 3.3–17.6%. All three IGL alleles on the subsequent z ≥ 5 shortlist are inside this block and meet the relative-depth flag. To measure the pattern independently of mosaic nomination and maternal ALT thresholds, we also selected 134 biallelic SNVs where HG002 had a balanced 0/1 genotype and HG003 was 0/0 in the joint DeepVariant VCF. Each genotype required AD depth ≥20 and GQ ≥20, child ALT fraction 35–65% and at most one paternal ALT. We excluded duplicate-position records and counted fragments directly in the original BAMs, retaining sites with zero maternal ALT. Among the 75 sites with maternal ALT fraction below 25%, **188/2,893** maternal fragments carried ALT (6.50%). The other 59 sites were above 75%, with **2,357/2,358** ALT fragments. The child's overall fraction was 5,143/10,179 (50.5%). Pooling all maternal ALT alleles without distinguishing these two groups averages reference and alternate haplotype orientations. [All ascertained SNVs, including flanks](igl_transmission_proxies.tsv) · [Ascertainment and recount](measure_igl.py)

These data support a maternal cell-line rearrangement as a shared explanation for the 59 calls. Under a simple model with one copy everywhere and a second haplotype retained in fraction `r` of cells, the minor-allele fraction is `r / (1 + r)`. The 6.50% low group corresponds to loss of one haplotype in approximately 93% of cells, conditional on those alleles tagging the depleted haplotype, comparable mapping of both alleles and diploid starting dosage. The depth and allelic counts summarize the missing material. Independent public long reads also span junctions across the block. The cell-line DNA does not establish when the rearrangements occurred. [Long-read junction evidence](../long_reads/README.md) In NA12878 lymphoblastoid cells, Gibson and colleagues found extensive V(D)J-related sequence loss at IGL, and Rodriguez and colleagues documented the effect of such deletions on immunoglobulin genotypes in cell lines. Copy-neutral loss of heterozygosity would require a segment-level allelic-imbalance analysis. [Gibson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10041605/) · [Rodriguez et al.](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0261374)

## Reproduction

The benchmark GRCh38 FASTA matched the full sequence and expected chromosome length at IGK, IGH and IGL. The deposited report records the measured interval digests and FASTA index checksum. Run `python3 check_reference.py` for the offline check or supply `--reference "$FASTA"` to repeat the sequence measurement. [Reference fingerprints](ig_reference.json)

From this directory, verify the summary JSON, by-VAF table and shortlist directly from the packaged evidence with Python 3.9+.

```bash
python3 audit.py --check
```

To repeat the neighborhood, depth and IGL fragment measurements, use the indexed 80× trio BAMs, full joint VCFs, owning Mutect2 core VCFs and GRCh38 FASTA from the original benchmark. The measurements used pysam 0.21.0 and samtools 1.23. Run from this directory with `FASTA`, `BAM_DIR`, `DV_VCF`, `HC_VCF` and `MUTECT_DIR` set to those inputs. The archived input identifiers are available in the genome manifests. The script checks the classifier SHA-256, joint VCF digests, BAM sizes and index digests, reference index and the Mutect2 cores it reads. The IGL site selection uses the same BAM and joint VCF checks. [Genome inputs](../genome/followup_default/manifest.json) · [Read measurement checksums](reads/manifest.json)

```bash
scratch=$(mktemp -d)
git show 6a171b8:workflow/scripts/mosaic_snv.py > "$scratch/mosaic_snv.py"
python3 measure.py --classifier "$scratch/mosaic_snv.py" --bam-dir "$BAM_DIR" \
    --reference "$FASTA" --dv "$DV_VCF" --hc "$HC_VCF" --mutect-dir "$MUTECT_DIR" \
    --output "$scratch/reads"
python3 measure_igl.py --classifier "$scratch/mosaic_snv.py" --dv "$DV_VCF" \
    --bam-dir "$BAM_DIR" > "$scratch/igl_transmission_proxies.tsv"
diff -ru reads "$scratch/reads"
cmp igl_transmission_proxies.tsv "$scratch/igl_transmission_proxies.tsv"
```

Run `python3 plot_igl.py` with matplotlib to regenerate the figure.
