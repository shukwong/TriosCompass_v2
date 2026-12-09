# Autosomal mosaic SNVs in family trios

The parental transmission search looks for an allele the child inherited from a mosaic parent. The child’s reads should be consistent with a constitutional heterozygote (typically near 50% alternate), while the same allele has mosaic support in the father or mother and little or no support in the other parent. TriosCompass labels these candidates `paternal_mosaic` or `maternal_mosaic`. The reads measure the sampled tissues. They cannot determine the fraction of the parent’s eggs or sperm that carry the allele.

Set this section in the project's existing YAML configuration.

```yaml
mosaic:
  enable: true
  shard_bp: 10000000
  callable_mask: true
  error_rate: 0.001
  het_rho: 0.005
```

Use the same Snakemake profile, reference and sample manifest as the germline workflow. For example, from the repository directory with the project's profile configured:

```bash
snakemake mosaic_all --snakefile workflow/Snakefile --profile workflow/profiles/biowulf \
    --configfile /path/to/project.yaml
```

The default workflow also requests these outputs when enabled. The standalone target obtains the effective BAM or CRAM and sequencing QC for each child, father and mother from the existing pedigree and workflow. The reference FASTA and indexed alignments must use matching canonical autosome names and lengths. Each alignment must contain exactly the expected sample ID in its read groups.

## Discovery and classification

The child candidate generator runs single-sample GATK Mutect2 4.3 on canonical autosomes in 10 Mb cores with 100 bases of assembly padding. Each core owns its unpadded loci. The classifier also considers eligible child heterozygotes in the GLnexus DeepVariant and GATK family VCFs before the strict germline de novo filters. This supplies the transmitted-parent search as well as child candidate rescue. A parent called heterozygous with low alternate balance can qualify. Each eligible SNV allele is evaluated separately, including a single substitution represented with shared flanking bases in a multiallelic record. Eligibility uses the original allele index in GT and AD and the genomic coordinate of the substituted base. An explicit Mutect2 ALT depth of zero, or a child ALT/total AD above 0.50, prevents that allele from supplying a Mutect2 nomination. Either joint caller can still nominate it. A joint genotype that supports ordinary inheritance vetoes a Mutect2-only nomination. The evidence table records the two joint callers’ states and the raw Mutect2 status separately from the routes that nominated the allele. The workflow uses the chromosome-coverage QC gate introduced in commit `ac72568`.

Per candidate and family member, the module counts independent read templates after base-quality (20), known mapping quality (30–254) and alignment flag checks. SAM MAPQ 255 denotes unavailable mapping quality and is excluded from the fragment counts and phase evidence. Overlapping mates are reconciled. Distances to read ends exclude soft clips. A nearby marker on either mate can supply a phase observation for the same fragment, and conflicting marker bases on overlapping mates supply no phase evidence. Each joint caller with a complete diploid SNV genotype at the marker must support the same heterozygote with total AD ≥20 and ALT fraction 35–65%. At least one supporting caller must report GQ ≥20. A low or missing GQ in a second otherwise concordant call is allowed. The shard log warns when a joint VCF omits FORMAT/GQ, since that caller cannot supply the qualifying GQ vote. A called competing indel or complex allele overlapping the marker excludes it for that person. Missing genotypes and uncarried indels supply no opposing evidence. The per-sample `*_marker_pos` columns give the selected marker’s 1-based coordinate within 150 bp. A nearby marker can still yield uninformative phase if too few fragments link the alleles. The evidence table includes observed allele fraction with a Wilson interval, fragment direction, read-end, local alignment and nearby-marker phasing evidence where informative. The per-family VCF has FORMAT/AD for reference and alternate template counts, DP, other-allele count, AF, CI and forward/reverse alternate counts. Diploid genotypes are omitted in this mosaic evidence VCF.

A child or parental mosaic can qualify for PASS through a nearby phase marker. For each otherwise passing call, the classifier sets one person’s phase to uninformative and asks whether that same class still passes under the configured thresholds. The evidence records the people whose phase was necessary in `phase_required_roles`, together with each selected marker’s coordinate, REF and ALT. If a required marker exactly matches another nominated allele whose class is anything other than `inherited`, the call moves to REVIEW with `candidate_phase_marker_child`, `candidate_phase_marker_father` or `candidate_phase_marker_mother`. Measured phase still participates in vetoing potential mosaics. The dependency check only demotes existing PASS calls. A candidate already sent to REVIEW by a MAPQ floor retains its measured phase but has no PASS dependency to test. An ordinary inherited marker remains eligible. [GIAB dependency audit](benchmarks/mosaic_giab80x/replays/candidate_marker_audit/README.md)

The family gather checks adjacent shards before assigning final tiers, cluster flags and summary counts. In a standalone region, `phase_marker_outside_region_roles` identifies dependencies beyond the shard’s owned interval. Supply all adjacent shards for a final determination. The family summary identifies legacy evidence that lacks exact marker alleles and dependency information.

The classifier distinguishes child mosaic, paternal mosaic, maternal mosaic, constitutional de novo, inherited, artifact and unresolved. PASS requires 20–200 usable fragments in each member, at least four ALT fragments in the inferred carrier with forward and reverse support, plus read-context and allele-balance tests. A single ALT fragment in a parent does not establish parental origin. The configured per-fragment error probability and heterozygous overdispersion are model assumptions; they can be set from independent controls. The call's context, phase and tier remain important when interpreting apparent high-VAF mosaics or rare low-support variants. The original GIAB run produced 1,414 parental PASS candidates. Its regional spike-ins quantify sensitivity to transmitted alleles, and cannot establish the biological origin of those genome-wide calls. The nearest informative marker can support the phasing route at one locus, and the default balance threshold is applied per site without adjustment for the number of sites tested. Validate individual parental candidates independently before biological interpretation. [GIAB burden and threshold audit](benchmarks/mosaic_giab80x/audit/README.md)

## Optional PASS criteria

For child PASS, `min_child_alt` and `max_parental_alt` default to four child ALT fragments and at most one ALT fragment per parent. A child in a putative parental transmission also undergoes strand and read-context checks. Child ALT support confined to one strand, or concentrated at read ends or on noisy reads, sends an otherwise passing transmission to REVIEW.

Set `mosaic.min_child_alt_mapq: 50` to require a median mapping quality of at least 50 among the child’s ALT-supporting fragments for PASS. This applies to child mosaics and to the child in a paternal or maternal transmission. The setting defaults to `null`. Only fragments with known read MAPQ 30–254 enter the median. Every newly measured mosaic candidate has child ALT support, so a child floor from 0 through 30 yields the same tiers as disabling it. A median below the configured floor adds `child_alt_mapq_below_minimum` to the REVIEW reasons. The `child_alt_mapq_unavailable` reason covers reclassification of evidence that lacks a usable median, such as legacy tables. The threshold of 50 and the fixed child and carrier low-MAPQ flags were evaluated on HG002 HiSeq reads aligned with BWA-MEM 0.7.17. Check their behavior on your aligner and sequencing data before adopting the same cutoff. [Child MAPQ benchmark and results by VAF](benchmarks/mosaic_giab80x/replays/child_alt_mapq/README.md)

For an 80× low-VAF parental shortlist, the GIAB comparison favors requiring a parental imbalance z score of at least 5 plus a depth ceiling of 1.5 times that parent’s autosomal coverage-QC read-depth median. Leave the requirement for partial-haplotype support off. The caller still checks phase, including evidence for a complete parental haplotype. Set the following keys within the existing mosaic section. Child PASS uses its own settings. The score measures the ALT deficit from the 50% inherited-heterozygote expectation in units of the model’s depth-dependent standard deviation. With the default overdispersion of 0.005, a carrier needs at least 46 usable fragments at four ALT fragments to reach z ≥ 5, or 49 at five ALT fragments. For a carrier with a 30× coverage median, the 1.5× cap allows at most 45 local fragments, so no parental allele can meet both requirements. At a 32× median the cap allows 48, leaving only depths 46–48 at four ALT fragments. Genome-wide parental precision in HG002 remains unmeasured. [Current 80× genome-wide comparison](benchmarks/mosaic_giab80x/replays/current_genome/README.md) · [Independent blood-trio test](benchmarks/mosaic_platinum1463/README.md)

```yaml
mosaic:
  enable: true
  require_parent_phase: false
  max_parent_depth_ratio: 1.5
  min_parent_balance_z: 5
```

At `851b4d8` the one-caller GQ replay yielded 21 parental PASS candidates among 391 remeasured eligible alleles. The dependency check demotes five of those 21 and retains 16. Adding minimum **carrier** ALT median MAPQ 50 and the normalized mean-depth gate retained five. The pairwise gate with the same MAPQ threshold retained three. [Historical depth-gate comparison](benchmarks/mosaic_giab80x/replays/coverage_gates/README.md)

The threshold was selected on the HG002 trio. The archived `2610686` callset yielded 1,366 broad parental candidates and 21 with the z ≥ 5 profile. The all-caller GQ rule in `6a171b8` retained 19 genome-wide alleles in this profile. In the edited BAMs it recovered 138/288 simulated transmissions at 2–10% target VAF, versus 151/288 at default settings. It recovered none of the 96 at 35%. The former phase-required profile (depth cap plus z ≥ 3) recovered 22/288 at 2–10%. Only 322/1,366 default parental PASS calls had informative carrier phase. In a synthetic inherited-parent example, 19/76 ALT fragments and eight reference fragments on the ALT-linked haplotype produced apparent partial phase and passed the phase-required z ≥ 3 profile. The z ≥ 5 profile sent it to REVIEW. Neither a balance score nor a phase label establishes parental origin. [By-VAF results and genome-wide burden](benchmarks/mosaic_giab80x/replays/README.md) · [Third-haplotype regression](tests/test_mosaic_inherited_null.py)

The standard coverage reference is the median of the 22 autosomal mean read depths. For the father and mother it was 77.19 and 76.58, compared with median usable fragment depths of 66 and 64 across the nominated alleles. Applying the same 1.5× multiplier to the candidate-fragment medians gives caps of 99 and 96. It reduced recovery at 2–10% target VAF from 138 to 107 of 288 and retained 13 of the 19 shortlisted alleles. The nominated sites are a selected sample of the genome. Use the read-depth reference to reproduce the GIAB profile. The broad default remains available across depths and preserves sensitivity to higher-VAF transmissions. [Calibration on the two measurement scales](benchmarks/mosaic_giab80x/replays/context_audit/README.md) · [Configuration](config/README.md#nuclear-mosaic-snvs)

## Integrating existing calls

The default inputs are the locally generated child Mutect2 VCF, the GLnexus joint VCF and the pre-hard-filter GATK genotype VCF. To reuse a previous run, optional settings accept indexed bgzip VCF paths or templates:

```yaml
mosaic:
  enable: true
  mutect_vcf: "/archive/m2/{fam}/{shard}.vcf.gz"
  dv_vcf: "/archive/glnexus/{fam}.dv_combined.vcf.gz"
  hc_vcf: "/archive/gatk_genotype_gvcf_pb/{fam}.genotype_gvcf.g.vcf.gz"
```

A full autosomal Mutect2 VCF per child can also be supplied without `{shard}`. A precomputed shard must cover at least the core, in the same reference coordinates. The default first GRCh38 shard label is `chr1.1.10000000`. The two family VCFs normally cover whole chromosomes and should support flanking context for phasing. Input-read and assembly consistency remain the responsibility of the producer of external calls. In strict container execution, configure a `containers.mosaic` image with Python ≥3.9 and pysam or use the existing pysam-equipped `containers.whatshap` image. The native discovery and depth jobs use `containers.gatk4` and `containers.samtools`.

## Outputs and evaluation

Under the output directory, `mosaic/families/{fam}` is the prefix for these files.

| Suffix | Contents |
|---|---|
| `.evidence.tsv.gz` | All nominated and remeasured SNVs, including rejected and unresolved candidates |
| `.vcf.gz`, `.vcf.gz.tbi` | Indexed three-sample calls labeled PASS or REVIEW, annotated with origin, discovery source and reasons |
| `.transmitted_parental_mosaic.tsv` | List of final PASS SNVs with inferred paternal or maternal mosaic origin and the child, father and mother’s fragment evidence |
| `.transmitted_parental_mosaic.igv.html` | Interactive, offline pileups for the same list, with tracks in child, father, mother order |
| `.parent_fragment_depth.tsv` | Per-parent median usable fragment depth over all nominated autosomal alleles, including rejected alleles, and the number measured |
| `.summary.json` | Candidate counts by origin and tier, sample roles, effective inputs and model settings, and depth-eligible bases when requested |
| `.callable.bed.gz` | Optional trio coverage mask. Read depth 20–200 in every person with samtools depth quality filters and overlap suppression. Both the depth mask and candidate-specific counts exclude reads with unavailable mapping quality (MAPQ 255). Candidate-specific fragment counts also reconcile disagreeing mates. |

### Inspecting transmitted parental candidates in IGV

Open `mosaic/families/{fam}.transmitted_parental_mosaic.igv.html` in a browser and select a variant to inspect all three alignments. Compare the alternate reads in the child, the inferred mosaic parent and the other parent. The companion TSV lists the exact REF and ALT and each person’s measured support. Both outputs use the final family VCF after the phase-marker checks and all configured filters. Parental REVIEW candidates remain available in the family VCF.

Reports are generated by default when `mosaic.enable: true`. Set `mosaic.igv_report: false` to skip the HTML and its companion TSV. A family with no parental PASS calls gets an empty report and a TSV with column headers. The HTML embeds the local reference sequence and trio reads shown at each locus and opens without the original alignments or an internet connection. [igv-reports](https://github.com/igvteam/igv-reports)

For a worked 80× GIAB example, download and extract the report for the five paternal and seven maternal PASS candidates in the tuned HG002 run, then open the HTML. [HG002 report and TSV](benchmarks/mosaic_giab80x/replays/current_genome/z5_both50/GIAB.transmitted_parental_mosaic.igv.zip)

### Mosaic review annotations

* On child, paternal and maternal mosaic calls, `CHILD_LOW_ALT_MAPQ` flags a known child ALT median below 50 and `CHILD_ALT_MAPQ_UNAVAILABLE` flags a missing median. Both annotations use the same definitions at every configured threshold, including when gating is off. Read the child’s FORMAT/AMQ for the measured value.

* `PARENT_NORM_DP` reports three ratios after dividing each person’s local usable fragment depth by their own autosomal coverage-QC median. The denominators are the mean of the other two normalized depths, the child alone and the other parent alone. At site depths 60/30/30 in a trio sequenced to 60/30/30, all normalized ratios equal one. `PARENT_NORM_DP_CI` gives an approximate 95% sampling interval for the mean-based ratio under independent Poisson depths and fixed coverage medians. Segmental bias and uncertainty in the coverage medians are outside this interval. When broad reporting lacks a usable calibration for any trio member, normalized fields are unavailable. An enabled relative-depth gate requires positive finite medians for all three. `PARENT_REL_DP` and `PARENT_REL_DP_CI` preserve the raw ratios and interval used by the historical GIAB recipe.
* `PARENT_NORM_DEPTH_OUTLIER` flags a normalized mean-based ratio outside the inclusive 0.7–1.4 window. `PARENT_NORM_PAIR_OUTLIER` flags either individual-relative ratio outside it. Within `mosaic`, set `parent_relative_depth_mode: mean` or `pairwise` to send a flagged parental call to REVIEW. Use `mean_ci` or `pairwise_ci` to require that the *same* out-of-window ratio’s 95% interval also excludes 1. `PARENT_NORM_PAIR_CI` gives the child-comparison lower/upper limits followed by the opposite-parent lower/upper limits. The VCF outlier flags always report the point estimates. A PASS call can carry an outlier flag under an interval-aware mode when the matching interval includes 1. The two pairwise comparisons share a carrier, and either comparison can trigger REVIEW. The default is `"off"`. The standard workflow supplies chromosome coverage QC medians. To supply medians independently, set `trio_depth_table` to a TSV with `sample` and `autosomal_median_depth` covering all three people.
* `PARENT_LOW_ALT_MAPQ` flags median carrier ALT mapping quality below 50. `PARENT_ALT_MAPQ_UNAVAILABLE` identifies a missing median. FORMAT/AMQ and RMQ give per-person ALT and REF medians. Set `min_parent_alt_mapq: 50` to require a known carrier ALT median ≥50 for parental PASS. The carrier MAPQ floor and relative-depth gates default to disabled. Each enabled gate writes a reason for REVIEW to the evidence and VCF, and the family summary counts each reason. [Measured effects of the two depth rules](benchmarks/mosaic_giab80x/replays/coverage_gates/README.md)
* `PARENT_CLUSTER` marks parental PASS alleles with another parental PASS allele within 150 bp. `PARENT_NEARBY` includes both PASS and REVIEW as neighbors across either parent in this family. Both annotations span shard boundaries. A GRCh38 primary-assembly `IG_LOCUS` label identifies IGH, IGK or IGL only when its interval sequence and chromosome length verify. `IG_LOCUS_UNVERIFIED` marks overlap with expected coordinates on a mismatched contig. The report logs missing or mismatched loci and records the outcome for each locus in the summary.
* The evidence table’s per-person `*_marker_pos` is the chosen phase marker. `*_marker_vetoes` lists nearby rejected heterozygous proposals by position, caller and reason. The one-caller GQ rule restored all eight 35% spike-in PASS calls lost under the all-caller GQ rule. [Marker comparison and third-haplotype checks](benchmarks/mosaic_giab80x/replays/marker_gq_support/README.md)

At 60× child / 30× father / 30× mother, normal local depth can cross the fixed pairwise window even with comparable copy number. Under independent Poisson counts, conditional on 20–200 fragments in all three people, the pairwise flag probability falls from 22.84% to 6.69% with `pairwise_ci`. The corresponding mean probabilities are 8.85% and 3.60%. Real coverage bias, correlation and selection for other PASS criteria can change these rates. [Expected rates by coverage and measured GIAB tradeoffs](benchmarks/mosaic_giab80x/replays/coverage_gates/interval/README.md)

These annotations support review at the configured operating point. Consistent imbalance across nearby loci warrants looking at segment depth and allelic balance before interpreting a single allele as mosaic. A copy-neutral loss of heterozygosity can retain ordinary total depth and needs segment-level haplotype evidence. [GIAB regional and independent read evidence](benchmarks/mosaic_giab80x/replays/context_audit/README.md)

New VCFs write `SOURCE` and `REASON` as lists, and represent AF and its interval as missing when a sample has zero usable fragments. `M2STATUS` distinguishes a raw Mutect2 allele above the nomination cutoff from an eligible or absent allele. `M2FILTER` reports filter labels supplied by the upstream VCF. The native discovery command produces unfiltered Mutect2 records. Unresolved calls retain `REVIEW`, with `UNRESOLVED_CONFLICT` or `UNRESOLVED_DEPTH` as additional FILTER labels for those reasons. An independently nominated allele can carry `M2STATUS=zero_alt_support` if its raw Mutect2 record explicitly had zero alternate observations. The archived GIAB VCF retains the original representation.

For a repeatable child benchmark, score genome-wide output in the corresponding GIAB HG002 mosaic regions and use truth-set VAF for recall stratification. For transmitted-parent benchmarking, score a separate blinded spike-in test by transmitting parent and target VAF. Counts at known sites alone cannot establish discovery precision. [GIAB HG002 v1.1 mosaic SNVs](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/)

[80× HG002 trio benchmark, parental spike-in results and IGV evidence](benchmarks/mosaic_giab80x/README.md)
