# Independent long-read evidence for the five parental candidates

All five alleles that passed both the relative-depth and median ALT mapping-quality checks were observed in the child and assigned parent in at least two of three public sequencing datasets. For this count, a dataset supported an allele when it had at least two usable ALT molecules in the assigned parent, at least one in HG002, and no ALT in the other parent. This measures allele replication in GIAB reference material. Establishing transmitted mosaicism also requires distinguishing subclonal SNVs from allele-specific copy number or cell-line evolution. [Which five sites were tested](../context_audit/shortlist.tsv) · [Read counts in all three people](counts.tsv)

| GRCh38 allele | Assigned parent | 80× short reads | PacBio Revio | PacBio Sequel II | Oxford Nanopore ultralong |
|---|---|---:|---:|---:|---:|
| chr6:86,795,249 T>C | HG004 | 4/69 | 4/34 | 11/75 | 0/8 |
| chr9:11,995,503 T>C | HG004 | 16/91 | 0/28 | 17/67 | 3/54 |
| chr11:25,714,191 A>T | HG004 | 10/70 | 4/20 | 9/46 | 2/6 |
| chr15:20,258,914 C>T | HG003 | 18/98 | 9/44 | 23/104 | 16/74 |
| chr15:22,273,384 C>T | HG003 | 19/104 | 10/42 | 39/107 | 28/78 |

Cells show carrier ALT / usable molecules. At each site, the other parent had zero usable ALT molecules in all three long-read datasets. The chr9 maternal fraction varied particularly strongly across read sets. Library, DNA batch, alignment and coverage can affect the observed fraction. All five were selected using this trio, so confirmation here cannot estimate precision across the broad callset. [Per-molecule observations](observations.tsv.gz) · [Source files and indices](sources.tsv)

## Which maternal haplotype carries ALT?

At each maternal site, Sequel II molecules show both ALT and REF on the maternal chromosome copy that carries ALT. In the child, that copy carries mostly or exclusively ALT. The chr6 exception recurs across PacBio datasets and complicates a simple inherited-heterozygote interpretation. The counts below use primary molecules with MAPQ ≥30, known mapping quality and base quality ≥20. Within each person and dataset we selected the haplotype tag with the larger ALT count. A tie or zero tagged ALT leaves the comparison unavailable. Haplotype tag numbers are local to each person and dataset. [Counts for both tags and untagged reads](counts.tsv) · [Per-dataset comparisons](haplotype_comparison.tsv)

| Maternal allele | Mother ALT / REF on ALT-bearing tag | Child ALT / REF on ALT-bearing tag | Two-sided Fisher exact p |
|---|---:|---:|---:|
| chr6:86,795,249 T>C | 11 / 22 | 36 / 6 | 3.78 × 10⁻⁶ |
| chr9:11,995,503 T>C | 17 / 21 | 35 / 0 | 2.87 × 10⁻⁸ |
| chr11:25,714,191 A>T | 9 / 11 | 24 / 1 | 1.50 × 10⁻⁴ |

An independent phase check used nearby, parent-informative SNVs on the *same molecules* to identify the chromosome copy the mother transmitted. All 37 Sequel II maternal ALT molecules and all 95 child ALT molecules at the three sites linked to the transmitted maternal copy. Maternal REF molecules also linked to it at each site. This favors transmitted maternal mosaicism in the sampled GIAB material. The father's long reads had zero ALT at all three sites. The three maternal short-read depths were 0.92–1.06 times the mean of the two relatives at the same site, giving little indication of a large dosage change. In the same Sequel II data, HG004 had zero ALT out of 77 and 99 molecules at the two paternal chr15 sites. These controls argue against substantial child-DNA contamination. They do not measure tissue distribution or exclude low-level mixture. [Marker genotypes, physical linkage and per-site counts](transmission/README.md)

At chr6, 6/42 Sequel II and 4/14 Revio child molecules on the maternal chromosome carry REF. Agreeing markers flank the focal base on both sides in nine of these ten molecules. At chr9, Sequel II resolves a cleaner child haplotype (35 ALT, zero REF on the maternal copy), alongside 17 ALT and 21 REF in the mother. [Direct linkage by site and dataset](transmission/README.md)

Revio also shows depletion of ALT on the maternal ALT-bearing tag at chr11 (p = 0.0037) and gives a weaker difference at chr6 (p = 0.057). At chr11, one maternal ONT ALT molecule links to 47 alleles on the nontransmitted copy, and one Revio child ALT molecule links exclusively to paternal markers. At chr9, maternal VAF ranges from 0/28 in Revio through 3/54 (5.6%) in ONT and 16/91 (17.6%) in short reads to 17/67 (25.4%) in Sequel II. Library, DNA source and platform vary together. Read fractions and descriptive p values describe these selected samples. Nearby maternal low-VAF calls are sparse, but two of the three width-matched windows over the known IGL loss are also sparse. Short or poorly marked structural events remain possible. [Read-level discrepancies and regional controls](transmission/README.md)

## Paternal chr15 candidates

Both chr15 alleles have father/child short-read depth ratios of about 1.75. At chr15:22,273,384, every tagged paternal ALT molecule in each PacBio dataset was on one haplotype and every REF molecule was on the other (Revio 10 ALT and 32 REF, Sequel II 39 ALT and 68 REF). Haplotype labels can switch between datasets. This pattern favors a constitutive haplotype with unequal allelic dosage or representation over mosaicism at that site. At chr15:20,258,914, ALT and REF molecules shared a tagged paternal haplotype in both PacBio datasets. Both sites warrant copy-number assessment. The three maternal survivors pass the 0.7–1.4 depth comparison against each relative individually. [Individual-relative ratios](../context_audit/shortlist.tsv)

## Maternal IGL junctions

Two deletion-like junctions in HG004 span the same region where the short-read depth drops and the 59 maternal-mosaic calls accumulate. Both junction configurations were recovered in all three long-read datasets. Coordinates below are the modal pair of **0-based interbase endpoints** on GRCh38 chr22. Molecules with nearby aligned endpoints are grouped, and the file records the exact-pair counts separately.

| Modal interval | Length | HG004 Revio | HG004 Sequel II | HG004 ONT | HG002, all datasets | HG003, all datasets |
|---|---:|---:|---:|---:|---:|---:|
| [22,381,345, 22,899,617) | 518,272 bp | 8 | 14 | 26 | 0 | 1 Revio |
| [22,376,494, 22,904,989) | 528,495 bp | 1 | 11 | 5 | 0 | 0 |

All 65 maternal supporting molecules had a primary and supplementary alignment on the same strand, matching unclipped read length, MAPQ ≥30 on both alignments, query endpoints within 100 bp, and ≥500 aligned bases in each 1 kb flanking anchor window. The search also considered single-alignment long deletions. One paternal Revio molecule supported the first junction, with zero paternal support in the other two datasets. Junction evidence directly demonstrates large rearrangements in the sequenced maternal material. Their positions and the regional allele/depth pattern are consistent with immunoglobulin V–J rearrangement in the lymphoblastoid cell line. The assay cannot date the event or establish its distribution in uncultured tissues. The three shortlisted maternal IGL SNVs are included in the count tables as context controls. [Junctions by sample and dataset](igl_junction_counts.tsv) · [Support for each molecule](igl_junction_molecules.tsv) · [Depth and allelic imbalance](../context_audit/README.md)

## Reproduction

The sources are the public GRCh38 PacBio Revio, GIAB Sequel II and UCSC ultralong Oxford Nanopore trio alignments. The SNV assay counts primary, mapped, nonduplicate, QC-passing molecules at one-based REF/ALT sites, using MAPQ ≥30, a known mapping quality, and base quality ≥20. The table also gives strand for ALT molecules, REF and ALT counts on each available haplotype and counts without a usable tag, counts before the MAPQ gate at base quality ≥10, and low-MAPQ observations. Missing bases, reference skips, deletions and conflicting observations do not contribute to the SNV denominator. Sample IDs, site REF bases and contig lengths were checked against the GRCh38 reference. An independent samtools 1.23 mpileup with BAQ off reproduced all 72 dataset/sample/site count rows, including strand totals. [PacBio Revio directory](https://downloads.pacbcloud.com/public/revio/2022Q4/WGS-variant-pipeline-analysis/alignments/) · [GIAB source directories](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/) · [Exact URLs](sources.tsv)

From this directory, verify both summaries offline. To repeat the alignment extraction, use samtools with HTTPS support, curl, pysam and an indexed matching GRCh38 FASTA. The fetcher reads only the indexed SNV sites and two 50 kb junction windows. BAM slices stay outside the repository.

```bash
python3 count_reads.py --check
python3 igl_junctions.py --check
bash fetch_windows.sh "$WINDOWS"
python3 count_reads.py --bam-dir "$WINDOWS" --reference "$FASTA" --output "$OUT"
python3 igl_junctions.py --bam-dir "$WINDOWS" --output "$OUT"
```

The manifests record source-index digests for the SNV assay, input slice digests and output checksums. Alternate samtools versions can produce byte-different BAM compression. The deposited observation and anchor tables support an offline recount. [SNV manifest](manifest.json) · [Junction manifest](igl_junction_manifest.json) · [Aligned anchors](igl_anchors.tsv.gz)
