# Integrated trio structural variants

Use this experimental analysis to test structural variants (SVs) from Manta, Smoove and RUFUS against the same three alignments. Each pedigree has one father, one mother and one child. Run a sibling as a separate trio with its own family ID and output folder. The published SV routes remain available and the integration is off by default.

## Use the existing TriosCompass configuration

If your trio already runs through Snakemake, keep your dataset YAML, PEP, sample CSV, PED directory and scheduler profile. Enable the following section in your dataset YAML or in [config/config.yaml](config/config.yaml). Merge settings into existing sections so each YAML key occurs only once.

```yaml
sv_integration:
  enable: true
```

Verify that `dnSV.exclude_bed` points to the Smoove exclusion BED and RUFUS is available in your environment or configured container. The integration schedules the three discovery callers automatically. Leave `dnSV.enable` and `rufus.enable` off unless you also want their separate legacy outputs.

## Check and run

From the repository root, activate the environment from [environment.yaml](environment.yaml). Use the same command for a dry run and submission, removing only `--dry-run` once the job plan looks right. The Biowulf profile submits jobs on the second command.

```bash
snakemake sv_integration_all --profile workflow/profiles/biowulf --configfile config/my_trio.yaml --dry-run
snakemake sv_integration_all --profile workflow/profiles/biowulf --configfile config/my_trio.yaml
```

Replace `config/my_trio.yaml` with your existing dataset YAML. If you edited the defaults in `config/config.yaml` directly, omit `--configfile config/my_trio.yaml`. The profile already specifies `workflow/Snakefile`. For a different site profile, keep your usual profile, Snakefile and working directory.

| Goal | Snakemake target | Settings in addition to `sv_integration.enable: true` |
| --- | --- | --- |
| Integrated SVs only | `sv_integration_all` | No small-variant intervals needed |
| Small variants and integrated SVs | `all` | Set `call_dnm.interval` |
| Also include STRs | `all` | Set `dnSTR.enable: true`, `dnSTR.hipstr.ref_panel` and `dnSTR.dup_reg` |
| Also compare with the published joint SV workflow | `all` | Set `dnSV.enable: true` and `dnSV.GraphTyper2+smoove.enable: true` |

The separate joint Manta and Slivar route uses `dnSV.enable` and `dnSV.Manta.enable`. Use `rufus.enable` for standalone RUFUS outputs. Selecting multiple routes reuses their shared discovery jobs.

## Configure a new trio

Snakemake merges a dataset YAML selected with `--configfile` over the defaults in `config/config.yaml`. For example, a BAM project could save the following as `config/my_trio.yaml`. Replace the example paths with your own. Use an absolute path to an indexed GRCh38 FASTA with BWA indexes.

```yaml
pepfile: /project/my_trio/bam_pep.yaml
ped_dir: /project/my_trio/ped
output_dir: /project/my_trio/output
ref:
  sequence: /project/ref/Homo_sapiens_assembly38.fasta
fastq_input:
  enable: false
dnSV:
  exclude_bed: /project/ref/exclude.cnvnator_100bp.GRCh38.20170403.bed
rufus:
  executable: /project/tools/RUFUS/runRufus.sh
sv_integration:
  enable: true
```

1. **Choose the PEP and CSV for your input type.** Copy the matching templates below. Set `pepfile` in the dataset YAML and `sample_table` in the PEP. Keep the PEP's sample-name derivation. The PEP may keep its current name, including `fastq_pep.yaml`.
2. **Fill in the sample CSV.** Use the same `SAMPLE_ID` values in the pedigree and alignments. A prealigned BAM needs a current BAI or CSI. Integrated coverage QC and the SV callers use the same source index. If a BAM symlink changes, an older index beside the link is accepted only if it points to the target’s own index. For FASTQs, use a unique sample, flowcell and lane combination for every read pair.
3. **Set up the pedigree.** Copy [FAMILY.ped](config/example_ped/FAMILY.ped) into `ped_dir`. Name it after the family ID, for example `FAM01.ped` for `FAM01`. Each file contains exactly one trio. A second child gets a separate trio analysis with a distinct family ID.

| Input | `fastq_input.enable` | PEP and sample CSV templates |
| --- | --- | --- |
| Indexed BAMs | `false` | [example_bam_pep.yaml](config/example_bam_pep.yaml) and [example_bam.csv](config/example_bam.csv), one row per sample |
| Paired FASTQs | `true` | [rerf_fastq_pep.yaml](config/rerf_fastq_pep.yaml) and [example_fastq.csv](config/example_fastq.csv), one row per lane |

A relative `pepfile` starts at the repository root. A relative `sample_table` starts beside its PEP. Relative read, alignment, pedigree, reference and output paths start at the Snakemake working directory. For FASTQs use the default `pepschema` or the absolute path to [rerf_fastq_schema.yaml](workflow/schemas/rerf_fastq_schema.yaml).

## Runtime and regional testing

See [the runtime and RUFUS notes](config/README.md#portable-v110-migration) for deployment settings. Use the existing RUFUS container configuration in place of a host executable if appropriate. The mixed profile uses [the integration environment](workflow/envs/sv-integration.yaml) for the three new rules. Container-only deployments must set `containers.sv_integration` to an image with Python, pysam, SURVIVOR and GraphTyper2 on PATH, alongside the discovery and QC images.

To test a region, add `regions` to the existing `sv_integration` block. Intervals are inclusive and must be nonoverlapping. **This limits GraphTyper2 by normalized start coordinate. Discovery and catalog building still run genome-wide.** Include enough flanking sequence for nearby alleles.

```yaml
sv_integration:
  enable: true
  regions: ["chr22:20350000-20370000"]
  max_distance: 100
  min_gq: 20
```

The default empty region list genotypes represented autosomes in reference order. The genotype rule requests two threads, 32,000 MB and 4,320 minutes by default. Change `threads`, `mem_mb` and `runtime_minutes` under `sv_integration` to suit the site. Discovery, especially RUFUS, has separate resource settings. These defaults have not been benchmarked on a complete genome with the combined catalog.

## Read the results

Open **`<output_dir>/sv_integration/FAM01/report.tsv`**, substituting your family ID. Start with `classification`, then inspect `aggregate_pattern`, `review_reasons`, `callers` and the per-sample evidence. All paths below are relative to the same family directory.

| File | How to use it |
| --- | --- |
| `alleles.tsv` | Trace each allele to the original caller, sample or trio, VCF line, record ID, position and FILTER. Check `reason` for unhandled records. |
| `sites.vcf.gz` and `.tbi` | Inspect the exact sites given to GraphTyper2. No discovery genotypes are copied. |
| `calls.vcf.gz` and `.tbi` | Inspect GraphTyper2's aggregate, breakpoint and coverage records for all three samples. |
| `report.tsv` | One row per catalog entry with site filters and GT, GQ, FT and AD for each model and role. |
| `candidates.vcf` | Only qualifying AGGREGATED records. VCF ID joins to `allele_id` in the report. A header-only VCF is valid. |

A **DE_NOVO_CANDIDATE** has a heterozygous child and two reference parents. The required models agree on all three genotypes. Every evaluated site and sample filter passes, GQ is at least 20 by default, allele depths support the genotype, and neither parent has alternate breakpoint reads. The aggregate summarizes model evidence. It does not add an independent vote. Coverage AD values are depth-based estimates and do not count as observed breakpoint reads.

| SV class | Required evidence in addition to AGGREGATED |
| --- | --- |
| DEL | BREAKPOINT and COVERAGE |
| DUP | BREAKPOINT1, BREAKPOINT2 and COVERAGE |
| INS, INV | BREAKPOINT1 and BREAKPOINT2 |

`REVIEW` includes discordance, failing filters, missing calls, unresolved representations and ambiguous identities. `REFERENCE`, `PARENT_ONLY` and `FAMILY_SHARED` describe concordant, passing evidence. `NOT_TESTED` marks ready sites outside a requested subset. The aggregate pattern alone is insufficient to declare a de novo event. Examine candidates in a read viewer and validate independently. These are conservative research filters with unmeasured sensitivity and specificity.

When checking a `REVIEW` row, look at `review_reasons` before interpreting the genotypes.

- `INVALID_SITE` can appear even when all required models passed. An additional malformed record may describe this allele. For example, if a record lacks `SVLEN` and its endpoint matches only the 135 bp chr22 deletion, only that deletion is flagged. If its endpoint and length point to two different deletions, both go to review.
- `ALLELE_MISMATCH` includes a conflicting mate chromosome (`CHR2`) or inversion orientation. For inversions, `STRANDS=++:5,--:0` supports only the `++` junction. Malformed or entirely zero counts go to review.

## How the workflow preserves competing alleles

1. **Discover separately.** Read the three original per-sample Manta diploid SV VCFs before SVimmer, the trio Smoove genotyped VCF before de novo filtering and the trio RUFUS VCF. A RUFUS child-versus-parent discovery becomes a candidate for genotyping regardless of its discovery label.
2. **Normalize.** Verify the reference, trim redundant sequence and left-align simple precise indels across equivalent sequence. Use chr1 through chr22 and a 50 bp minimum. Collapse equivalent alleles only. Keep distinct endpoints, insertion sequences and inversion junctions separate. Unresolved insertions, complex replacements, breakends, nonautosomal calls and conflicting metadata remain available for review. Small sequence variants are outside this analysis.
3. **Group nearby records.** Run SURVIVOR with a default 100 bp distance, type and strand matching, and minimum caller support of one. Size filtering happens before the merge. Recover membership from source IDs and coordinates. An unassigned allele gets its own cluster. `cluster_id` groups related changes for review. `n_callers` counts distinct callers for that specific allele. An averaged length from a merged record never replaces an actual allele.
4. **Genotype the trio together.** GraphTyper2 sees the full normalized catalog and all three BAMs for each region. Match output by chromosome, position, type, absolute length and endpoint, allowing insertion endpoint conventions. When available, `OLD_VARIANT_ID` must agree with the catalog. Sequence, endpoint, type or model contradictions go to review. An ambiguous match cannot become a candidate.

For example, the GIAB chr22 interval contained 12 genotypable alleles. The 135 bp and 297 bp deletions share an anchor. The 831 bp deletion has a different start. All three were genotyped together.

| GRCh38 VCF POS–END on chr22 | Length | Aggregate father / mother / child | Why the record went to review |
| --- | ---: | --- | --- |
| 20360441–20360576 | 135 bp | `0/0  0/0  0/1` | Failed paternal FT, parental breakpoint support and disagreement between models |
| 20360441–20360738 | 297 bp | `0/1  0/1  0/1` | Failed parental FT and model disagreement |
| 20360156–20360987 | 831 bp | `0/0  0/0  0/0` | Failed site filters |

In the same regional check, Manta, Smoove and RUFUS all detected a 107 bp deletion at chr17 POS 53340464, END 53340571. It passed as a candidate with child breakpoint AD `32,26` and parental AD `67,0` and `54,0`. This example demonstrates filtering behavior in one trio. It does not establish biological truth or measure caller accuracy.

## Extend or test the analysis

[The integration rules](workflow/rules/dnSV_integration.smk) connect [catalog construction](workflow/scripts/sv_catalog.py), [joint genotyping](workflow/scripts/sv_genotype.py) and [evidence assessment](workflow/scripts/sv_evidence.py). To add a discovery source, declare the unfiltered input, validate its sample convention, normalize it into the existing allele model, and register it in the caller list used by the SURVIVOR projection. Add fixtures for equivalent calls, close alternatives, missing samples and unsupported records. Keep discovery metadata separate from the evidence used to assign inheritance.

Run the regression tests with the Snakemake controller dependencies and pysam installed. The RUFUS tests also use samtools.

```bash
cd tests
python -m unittest test_sv_catalog test_sv_genotype test_sv_evidence test_sv_integration_workflow test_rufus test_alignment_indexes
```
