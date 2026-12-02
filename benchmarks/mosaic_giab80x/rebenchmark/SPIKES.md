# Replaying the transmitted-parent spike-ins

The experiment selected 600 sites across eight 750 kb GRCh38 autosomal intervals in the original HG002 (child), HG003 (father) and HG004 (mother) 80× data. The generator selects transmitted, parent-informative SNVs from the original trio GLnexus joint DeepVariant VCF. The child and one parent must be balanced heterozygotes and the other parent homozygous reference. It uses a fixed seed of 921476, at least 800 bp between selected sites and 1 kb of alignment padding around each interval.

There are 48 simulated transmissions per parent at each target VAF of 2%, 5%, 10%, 20% and 35%. For most scenarios a new allele is introduced on templates carrying the original alternate haplotype. Bernoulli sampling of parental templates determines realized VAF. A template is identified by read group and query name, so overlapping mates undergo the same edit. The 120 controls include ordinary transmissions, constitutional child de novos, a one-fragment parental error, low-level parental trace signal and child-only mosaicism. The edit preserves the existing read alignments. These regional tests evaluate detection and parent assignment after alignment.

## Run the replay

Start in this directory with Python 3.9+ and pysam available. Supply the three original coordinate-sorted, indexed BAMs and their original indexed joint DeepVariant VCF (GLnexus). The VCF must contain sample GT, AD and GQ fields. Use the matching GRCh38 reference FASTA, with a FASTA index and sequence dictionary. The original read-group and VCF sample names were `HG002_NA24385_son`, `HG003_NA24149_father` and `HG004_NA24143_mother`. If names differ, pass the corresponding `--child-id`, `--father-id` and `--mother-id` to the generator. Exact sites and numerical results depend on the exact input reads, names and VCF.

Set `CHILD_BAM`, `FATHER_BAM`, `MOTHER_BAM`, `TRIO_DV_VCF` and `REFERENCE_FASTA` to the input paths. Set `SPIKE_RUN` to a new writable run directory. The original analysis used samtools 1.19, GATK 4.3.0.0, DeepVariant 1.6.1 (WGS), GLnexus 1.4.1 and bcftools 1.19. Make the corresponding commands available on the execution path, including the DeepVariant `run_deepvariant` wrapper. If using a wrapper around a container, mount the reference, run and temporary directories at the same paths inside the container. The regional calls use six cores and the original per-role jobs requested 18 GB RAM with 20 GB of scratch.

```bash
python3 spike_generate.py --child-bam "$CHILD_BAM" --father-bam "$FATHER_BAM" \
    --mother-bam "$MOTHER_BAM" --source-vcf "$TRIO_DV_VCF" --output-dir "$SPIKE_RUN"
bash spike_call.sh "$REFERENCE_FASTA" "$SPIKE_RUN"
```

The generator writes edited alignment slices, `blocks.bed`, `truth.tsv` and `generation.json`. The calling script rebuilds alignment tags, reruns HaplotypeCaller and DeepVariant for each person, genotypes the family with GATK and GLnexus, and runs child Mutect2. It processes the full eight regions without passing the truth positions to a caller or the trio classifier. Only the final scoring step reads spike labels. The scorer checks realized fragment counts directly against the edited BAMs and counts all expected sites, including missed calls. The outputs include `by_target_vaf.tsv`, `by_observed_vaf.tsv`, `controls.tsv` and `per_site.tsv` under the run directory.

To score a completed run again using the existing BAMs, classifications and truth, run:

```bash
python3 spike_score.py "$SPIKE_RUN" --output-dir "$SPIKE_RUN/rescored"
```
