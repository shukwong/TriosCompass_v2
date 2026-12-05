# Autosomal mosaic SNVs in family trios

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

Per candidate and family member, the module counts independent read templates after base-quality (20), mapping-quality (30) and alignment flag checks. Overlapping mates are reconciled. Distances to read ends exclude soft clips. A nearby marker on either mate can supply a phase observation for the same fragment, and conflicting marker bases on overlapping mates supply no phase evidence. Each joint caller with a complete diploid SNV genotype at the marker must support the same heterozygote with total AD ≥20, ALT fraction 35–65%, and GQ ≥20 when available. A called competing indel or complex allele overlapping the marker excludes it for that person. Missing genotypes and uncarried indels supply no opposing evidence. The per-sample `*_marker_pos` columns give the selected marker’s 1-based coordinate within 150 bp. A nearby marker can still yield uninformative phase if too few fragments link the alleles. The evidence table includes observed allele fraction with a Wilson interval, fragment direction, read-end, local alignment and nearby-marker phasing evidence where informative. The per-family VCF has FORMAT/AD for reference and alternate template counts, DP, other-allele count, AF, CI and forward/reverse alternate counts. Diploid genotypes are omitted in this mosaic evidence VCF.

The classifier distinguishes child mosaic, paternal mosaic, maternal mosaic, constitutional de novo, inherited, artifact and unresolved. PASS requires 20–200 usable fragments in each member, at least four ALT fragments in the inferred carrier with forward and reverse support, plus read-context and allele-balance tests. A single ALT fragment in a parent does not establish parental origin. The configured per-fragment error probability and heterozygous overdispersion are model assumptions; they can be set from independent controls. The call's context, phase and tier remain important when interpreting apparent high-VAF mosaics or rare low-support variants. The original GIAB run produced 1,414 parental PASS candidates. Its regional spike-ins quantify sensitivity to transmitted alleles, and cannot establish the biological origin of those genome-wide calls. The nearest informative marker can support the phasing route at one locus, and the default balance threshold is applied per site without adjustment for the number of sites tested. Validate individual parental candidates independently before biological interpretation. [GIAB burden and threshold audit](benchmarks/mosaic_giab80x/audit/README.md)

## Optional PASS criteria

For child PASS, `min_child_alt` and `max_parental_alt` default to four child ALT fragments and at most one ALT fragment per parent. A child in a putative parental transmission also undergoes strand and read-context checks. Child ALT support confined to one strand, or concentrated at read ends or on noisy reads, sends an otherwise passing transmission to REVIEW.

For an 80× low-VAF parental shortlist, the GIAB comparison favors requiring a parental imbalance z score of at least 5 plus a depth ceiling of 1.5 times that parent’s autosomal coverage-QC read-depth median. Leave the requirement for partial-haplotype support off. The caller still checks phase, including evidence for a complete parental haplotype. Set the following keys within the existing mosaic section. Child PASS uses its own settings. The score measures the ALT deficit from the 50% inherited-heterozygote expectation in units of the model’s depth-dependent standard deviation. Selection on this single trio does not establish a genome-wide error rate.

```yaml
mosaic:
  enable: true
  require_parent_phase: false
  max_parent_depth_ratio: 1.5
  min_parent_balance_z: 5
```

The threshold was selected on the HG002 trio. The archived `2610686` callset yielded 1,366 broad parental candidates and 21 with the z ≥ 5 profile. Applying the revised marker rules to every genome-wide allele that could pass this profile retained 19. In the edited BAMs it recovered 138/288 simulated transmissions at 2–10% target VAF, versus 151/288 at default settings. It recovered none of the 96 at 35%. The former phase-required profile (depth cap plus z ≥ 3) recovered 22/288 at 2–10%. Only 322/1,366 default parental PASS calls had informative carrier phase. In a synthetic inherited-parent example, 19/76 ALT fragments and eight reference fragments on the ALT-linked haplotype produced apparent partial phase and passed the phase-required z ≥ 3 profile. The z ≥ 5 profile sent it to REVIEW. Neither a balance score nor a phase label establishes parental origin. [By-VAF results and genome-wide burden](benchmarks/mosaic_giab80x/replays/README.md) · [Third-haplotype regression](tests/test_mosaic_inherited_null.py)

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
| `.parent_fragment_depth.tsv` | Per-parent median usable fragment depth over all nominated autosomal alleles, including rejected alleles, and the number measured |
| `.summary.json` | Candidate counts by origin and tier, sample roles, effective inputs and model settings, and depth-eligible bases when requested |
| `.callable.bed.gz` | Optional trio coverage mask. Read depth 20–200 in every person with samtools depth quality filters and overlap suppression. Candidate-specific molecule counts may differ for disagreeing mates and other complex read contexts. |

### Parental review annotations

* `PARENT_REL_DP` gives three usable fragment-depth ratios for the transmitting parent. The denominators are the mean of the other two family members, the child alone and the other parent alone, in that order. `PARENT_DEPTH_OUTLIER` flags a first ratio outside the inclusive interval 0.7–1.4. The other two ratios identify an unusually shallow relative. `PARENT_REL_DP_CI` gives a 95% sampling interval for the first ratio under independent Poisson depths. Coverage bias and correlated depths within a copy-number segment can exceed this sampling uncertainty.
* `PARENT_LOW_ALT_MAPQ` flags median carrier ALT mapping quality below 50. FORMAT/AMQ and RMQ expose per-person median mapping qualities of ALT and REF fragments. Both alleles can have poor mapping. A dot marks an unavailable measurement.
* `PARENT_CLUSTER` marks parental PASS alleles with another parental PASS allele within 150 bp. `PARENT_NEARBY` includes both PASS and REVIEW as neighbors across either parent in this family. Both annotations span shard boundaries. A GRCh38 primary-assembly `IG_LOCUS` label identifies IGH, IGK or IGL only when that interval’s reference sequence is verified.
* The evidence table’s per-person `*_marker_pos` is the chosen phase marker. `*_marker_vetoes` lists nearby rejected heterozygous proposals by position, caller and reason. At all eight 35% spike-ins that lost PASS when stricter marker voting was introduced, the original carrier marker had DeepVariant/GLnexus GQ below 20. [Genotype evidence and veto examples](benchmarks/mosaic_giab80x/replays/marker_veto_audit/README.md)

These annotations support review at the configured operating point. Consistent imbalance across nearby loci warrants looking at segment depth and allelic balance before interpreting a single allele as mosaic. A copy-neutral loss of heterozygosity can retain ordinary total depth and needs segment-level haplotype evidence. [GIAB regional and independent read evidence](benchmarks/mosaic_giab80x/replays/context_audit/README.md)

New VCFs write `SOURCE` and `REASON` as lists, and represent AF and its interval as missing when a sample has zero usable fragments. `M2STATUS` distinguishes a raw Mutect2 allele above the nomination cutoff from an eligible or absent allele. `M2FILTER` reports filter labels supplied by the upstream VCF. The native discovery command produces unfiltered Mutect2 records. Unresolved calls retain `REVIEW`, with `UNRESOLVED_CONFLICT` or `UNRESOLVED_DEPTH` as additional FILTER labels for those reasons. An independently nominated allele can carry `M2STATUS=zero_alt_support` if its raw Mutect2 record explicitly had zero alternate observations. The archived GIAB VCF retains the original representation.

For a repeatable child benchmark, score genome-wide output in the corresponding GIAB HG002 mosaic regions and use truth-set VAF for recall stratification. For transmitted-parent benchmarking, score a separate blinded spike-in test by transmitting parent and target VAF. Counts at known sites alone cannot establish discovery precision. [GIAB HG002 v1.1 mosaic SNVs](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/)

[80× HG002 trio benchmark, parental spike-in results and IGV evidence](benchmarks/mosaic_giab80x/README.md)
