# Read-backed maternal transmission in HG002

At all three maternal shortlist sites, every Sequel II ALT molecule in HG004 and HG002 carries nearby alleles identifying the maternal chromosome transmitted to HG002. HG004 also has reference molecules on that chromosome. Chr9 shows the clearest Sequel II evidence for maternal mosaicism and transmission in this material. At chr6, the child also carries REF on the transmitted copy in 6/42 Sequel II and 4/14 Revio molecules, complicating a simple inherited-heterozygote interpretation. At chr11, some Revio and ONT molecules give conflicting or opposite assignments.

## Direct linkage through inherited markers

Marker selection used the original 80× GRCh38 joint DeepVariant/GLnexus and HaplotypeCaller VCFs. Within 25 kb on either side, both callers had to report the same biallelic SNV and trio genotypes, with GQ ≥30 and REF+ALT depth ≥20 for each person in each caller. Mother and child had to be heterozygous with ALT fraction 30–70%. Father had to be homozygous with ≥95% support. His genotype identifies which of the child’s two alleles came from the mother. A father homozygous for REF, for example, means the child's ALT at the marker came from the mother. Marker selection excluded the focal position, duplicate-position records, non-SNVs and failing FILTER values. Both genotype callers used the same Illumina reads. [All selected markers with GT, AD and GQ from both callers](markers.tsv)

We compared the 115 inherited marker alleles with the full archived `2610686` nomination table by chromosome, position, REF and ALT. Four chr11 marker alleles were nominated and all four were classified as inherited. The other 111 had no matching nomination. Thus none of the inherited markers used in this long-read assay coincided with a non-inherited nominee in that short-read run. [Exact matching marker alleles](nominated_transmission_markers.tsv)

For each high-quality focal molecule, we identified aligned bases at these markers **on the same primary read**. Focal and marker bases require BQ ≥20 and read MAPQ 30–254. A read with one or more informative markers gets a homolog assignment only if all observed informative marker alleles agree. Opposing votes yield a conflict and zero votes yield an unlinked read. A read contributes once per site. The same transmitted marker alleles identify the transmitted homolog in HG004 and the maternal homolog in HG002. Assignment uses no HP or PS labels and needs no correspondence between phase blocks, samples or sequencing datasets. [Focal molecule observations](../observations.tsv.gz) · [Bases and qualities at the markers for each molecule](marker_reads.tsv.gz)

| GRCh38 candidate | Informative SNVs | HG004 ALT and REF on transmitted homolog, Sequel II | HG002 ALT and REF on maternal homolog, Sequel II | Nearest marker and transmitted allele | ALT reads linking to nearest marker alone, HG004 / HG002 |
|---|---:|---:|---:|---|---:|
| chr6:86,795,249 T>C | 22 | 11 ALT, 22 REF | 36 ALT, 6 REF | chr6:86,793,624 C>T, T (1,625 bp upstream) | 10 / 32 |
| chr9:11,995,503 T>C | 35 | 17 ALT, 21 REF | 35 ALT, 0 REF | chr9:11,997,048 A>G, G (1,545 bp downstream) | 13 / 30 |
| chr11:25,714,191 A>T | 58 | 9 ALT, 11 REF | 24 ALT, 1 REF | chr11:25,713,910 T>A, A (281 bp upstream) | 9 / 21 |

These 37 maternal and 95 child Sequel II ALT molecules all had at least one marker and unanimous votes. The rightmost column counts only reads that reach the single nearest preselected SNV with sufficient quality. No Sequel II ALT read matched the opposite allele of these three nearest markers. [Counts across all markers](counts.tsv) · [Single nearest-marker control for every sample and platform](nearest.tsv)

- At chr6, the child carries REF on **6/42** Sequel II and **4/14** Revio REF-or-ALT molecules assigned to the transmitted maternal copy. Five of those six Sequel II REF molecules and all four Revio REF molecules carry agreeing maternal markers on *both sides* of the focal base. The repeat observation makes a uniformly ALT-bearing inherited copy a poor fit to these data. The measurements cannot resolve the origin of the REF reads. All four maternal and all ten child Revio ALT molecules have unanimous transmitted-marker votes. ONT has one such child molecule and no maternal ALT among eight usable reads. [Molecule counts including two-sided linkage](counts.tsv)
- At chr9, Sequel II gives the clearest contrast between parent and child. There are 17 ALT and 21 REF maternal molecules on the transmitted copy, versus 35 ALT and zero REF on that copy in the child. Revio has **0/28 maternal ALT** and 19/19 child ALT molecules with unanimous maternal-marker votes. ONT has three maternal ALT molecules, two with unanimous transmitted votes and one with conflicting votes. In the ONT child, seven of 15 ALT molecules have unanimous maternal votes, six have conflicting votes and two are unlinked. These are dataset-specific observations of the cell line. The DNA source, platform and sampling depth vary together.
- At chr11, Revio has three of four maternal ALT and 14 of 15 child ALT with unanimous transmitted votes. The fourth maternal ALT has one transmitted and eight opposite marker votes. The remaining child ALT has nine paternal votes and zero maternal. In ONT, one maternal ALT has 23 transmitted and one opposite vote, while the second has **47 opposite votes and zero transmitted**. All four child ONT ALT molecules have mixed votes. The dominant Sequel II pattern is clear, but the discordant reads limit the cross-platform inference. The assay cannot establish maternal VAF in uncultured tissue.

## Regional comparison with the maternal IGL rearrangement

We screened the frozen genome-wide **nominated alleles** within ±100 kb of each maternal survivor and each shortlisted IGL allele. The same rule was applied to the 510 kb IGL loss block (GRCh38 BED chr22 [22,380,000, 22,890,000)). All trio members required ≥20 usable fragments. Child ALT fraction was 30–70%, father had ≤1 ALT and ≤5% ALT, and mother had ≥2 ALT and ≤30% ALT. All fractions use original integer fragment counts. The focal row is included and the screen is independent of classification and tier. Overlapping windows are counted separately. [Regional denominators and counts](regional_counts.tsv) · [Qualifying alleles and per-sample counts](regional_alleles.tsv)

| Window | Qualifying / nominated rows |
|---|---:|
| ±100 kb at chr6:86,795,249 | 5 / 24 |
| ±100 kb at chr9:11,995,503 | 1 / 14 |
| ±100 kb at chr11:25,714,191 | 1 / 32 |
| ±100 kb at IGL chr22:22,384,187 | 3 / 729 |
| ±100 kb at IGL chr22:22,573,666 | 50 / 122 |
| ±100 kb at IGL chr22:22,707,986 | 5 / 118 |
| Full 510 kb IGL loss block | 58 / 294 |

The four additional chr6 rows form two pairs. Positions 86,809,966 and 86,809,993 are 27 bp apart and both have maternal ALT median MAPQ 40. Positions 86,890,920 and 86,890,922 are 2 bp apart and both have median MAPQ 60. At chr9 and chr11 the focal allele is the sole qualifying row. The genome-wide candidate table has no dense cluster like central IGL around any of the three survivors. Two width-matched windows over the known IGL event also contain few qualifying rows. Marker spacing and candidate ascertainment limit sensitivity to short, one-sided or poorly marked losses. The strict filter gives **50/122** in the central IGL window (chr22:22,573,666 ±100 kb). Widening child VAF to 25–75%, requiring at least one maternal ALT and removing the 20-fragment floor gives **61/122** in that same window. The father and maternal-VAF limits still apply, and all VAFs require positive depth. The corresponding full 510 kb IGL-block counts are 58/294 and 70/294. Relaxing only the depth floor gives 59/294. The independent depth measurements and junction-spanning molecules supply the evidence for structural loss at IGL. [IGL depth and allelic imbalance](../../context_audit/README.md) · [IGL junction evidence](../README.md)

## Reproduce

From this directory, the two commands below rebuild all counts from the packaged evidence using the Python standard library. The phase check revalidates the marker genotypes and requires exactly the qualifying maternal and child molecule IDs from the focal read ledger. The regional check re-reads the full archived nomination table.

```bash
python3 phase.py --check
python3 regional.py --check
```

To recollect the marker panel and long-read base observations, supply the two indexed 80× joint VCFs and the public long-read BAM slices generated by the parent directory's fetch script. Collection requires pysam. It checks the source VCF and BAM contents against the archived SHA-256 values and can write to an empty output directory.

```bash
python3 phase.py --collect --dv "$DV" --hc "$HC" --bam-dir "$BAM_DIR" --out "$OUT"
python3 phase.py --check --out "$OUT"
```
