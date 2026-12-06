# mtDNA workflow: reviewer overview

Start here for the **idea, flowchart, tools and validation evidence** behind the optional mitochondrial module. For exact inputs, configuration, thresholds and outputs, continue to [the method and usage guide](MTDNA.md).

## What the module is trying to do

The module calls mitochondrial variants in each sample, measures heteroplasmy (the fraction of usable fragments supporting an allele), and assembles evidence across a mother–father–child trio. It separates **variant discovery**, **technical QC**, and **biological interpretation** so that a strong-looking call cannot silently become a validated child-only event.

This separation matters because the mitochondrial genome is circular, allele fractions need not resemble diploid nuclear genotypes, and nuclear mitochondrial sequences (NUMTs) can resemble mtDNA reads. A missing maternal VCF record is not evidence that the mother has no supporting reads. The family stage therefore counts every candidate in every family member and retains uncertainty and filtering reasons.

The module is disabled by default. In BAM mode, it starts from the workflow's effective indexed BAM/CRAM alignments; FASTQs go through the upstream workflow first. An alternative evidence mode accepts prepared counts and independently reviewed QC. `mtdna_all` runs the enabled mitochondrial targets without running nuclear variant calling.

## Flowchart

Snakemake orchestrates the module. Follow the blue stages once per sample, then the QC or actual-trio branch. The SMaHT branch is a separate evaluation of the per-sample caller; benchmark truth never enters discovery. The diagram shows the default BAM route; imported evidence enters downstream evidence/interpretation instead.

```mermaid
flowchart TD
    A["Indexed BAM/CRAM + matching reference<br/>One sample at a time"] --> B["Extract mtDNA read pairs; estimate nuclear depth<br/>Python / pysam"]
    B --> C["Align to rCRS and an 8,000-base shifted reference<br/>BWA-MEM + samtools"]
    C --> D["Discover candidate variants<br/>GATK Mutect2 mitochondrial mode<br/>Assembly BQ ≥10"]
    D --> E["Learn orientation model; apply artifact and NUMT filters<br/>GATK LearnReadOrientationModel<br/>FilterMutectCalls + NuMTFilterTool"]
    E --> F["Default second pass: build a sample SNV reference<br/>Repeat alignment, calling and filtering once"]
    F --> G["Return to rCRS coordinates; combine candidates<br/>Custom Python + bcftools reference check"]

    G --> Q["Sample QC and final fragment evidence<br/>Python / pysam / SciPy<br/>MQ ≥20; final BQ ≥30"]
    Q --> N["Compare BQ20 versus BQ30 support and VAF<br/>Descriptive QC; does not change calls"]
    N --> R["QC report<br/>HTML + TSV + JSON + MultiQC content"]

    G --> T["Actual trios: union candidates across family<br/>Force-count each allele in all three members"]
    P["PED + independent background / reviewed QC"] -.-> T
    T --> U["Trio interpretation and biological reporting tiers<br/>Custom Python + SciPy"]
    U --> V["Family VCF / TSV + cohort summaries"]
    U -. "family summary" .-> R

    G -. "SMaHT mixture only" .-> K["Separate benchmark<br/>bcftools norm + custom Python evaluator"]
    H["SMaHT truth VCF<br/>Evaluation only"] --> K
    K --> L["TP / FP / FN; precision and recall<br/>Separate discovery, PASS and VAF tiers"]
    L -. "optional benchmark section" .-> R
    X["Optional external comparison results<br/>HG002 / HPRC or NA12878 trio / MitoRS"] -. "reporting only" .-> R

    classDef input fill:#eef2f6,stroke:#64748b,color:#0f172a;
    classDef calling fill:#e7f0ff,stroke:#2563eb,color:#0f172a;
    classDef qc fill:#e4f5ed,stroke:#16835b,color:#0f172a;
    classDef trio fill:#f0eafa,stroke:#8052b8,color:#0f172a;
    classDef validation fill:#fff2dc,stroke:#bd7c10,color:#0f172a;
    class A,P,H input;
    class B,C,D,E,F,G calling;
    class Q,N,R qc;
    class T,U,V trio;
    class K,L,X validation;
```

## Tools and design choices

| Stage / tools | Purpose and current behavior |
|---|---|
| **Python / pysam** | Validate reference/sample compatibility, extract complete primary nonduplicate mitochondrial pairs, retain nuclear-mate evidence separately, and estimate mtDNA copy number using sampled autosomal depth. |
| **BWA-MEM + samtools** | Align, sort and index against rCRS and an 8,000-base shifted reference. Each alignment owns a defined region so the circular boundary is covered without counting it twice. |
| **GATK Mutect2** | Discover candidates in mitochondrial mode. Assembly uses **BQ10**; this is distinct from the quality required for final measurements. |
| **LearnReadOrientationModel, FilterMutectCalls, NuMTFilterTool** | Apply orientation, strand/artifact and conservative NUMT controls. Caller minimum AF is **0**; biological frequency tiers remain separate. |
| **Sample SNV reference, then one second pass** | Use passing near-homoplasmic SNVs to reduce reference mismatch. The reference keeps rCRS coordinates and length; indels are not inserted. Candidates retain source/pass provenance. |
| **Python / pysam / SciPy** | Count fragment evidence with overlap handling, using default **MQ20/BQ30**. The **BQ20 versus BQ30 comparison is descriptive QC** and does not change passing calls. |
| **HTML / TSV / JSON and MultiQC** | Report depth, breadth, copy-number estimates, read retention, duplicate/nuclear-mate fractions and allele-specific bias evidence. Unperformed contamination, identity, haplogroup and other required assessments remain `UNKNOWN`. |
| **bcftools + custom evaluator** | Normalize and compare saved calls with external truth in a separate benchmark. Discovery, caller PASS and measured-VAF tiers are scored separately. |

Pinned tool versions are in [workflow/envs/mtdna.yaml](workflow/envs/mtdna.yaml). The [workflow rules](workflow/rules/mtdna.smk), [caller](workflow/scripts/mtdna_call.py), [fragment counting](workflow/scripts/mtdna_pileup.py), [family analysis](workflow/scripts/mtdna.py) and [QC report renderer](workflow/scripts/mtdna_qc_report.py) are the main implementation entry points.

## What the trio branch can conclude

The family branch combines candidates across all three members and force-counts each allele in all three. It reports maternal sharing/transmission evidence, child-only candidates, uncertainty and QC reasons. Qualified child-only endpoints additionally require independent background/calibration and reviewed QC; raw BAM evidence does not manufacture these assessments. A child-only blood finding does not establish germline origin, and father–child sharing is not labeled paternal mitochondrial transmission.

Default biological tiers include 0.5% internal discovery, 1% reportable heteroplasmy and 3% child-only candidates, subject to their other evidence/QC requirements. These are configurable analysis gates, **not validated detection limits**. Candidate emission, caller PASS, measured allele fraction and biological reporting are different stages. See [thresholds and interpretation](MTDNA.md#thresholds-and-interpretation) for the complete contract.

## What has been tested

| Evidence | Main result / scope | Read next |
|---|---|---|
| **GIAB HG002/HG003/HG004** | Engineering validation of the BAM-to-evidence workflow on public trio WGS. It does not establish trio-classification accuracy. | [GIAB validation](MTDNA_VALIDATION.md) |
| **SMaHT HAPMAP6 six-donor mixture** | Current caller-PASS SNVs: **92 TP / 9 FP / 20 FN**, precision **91.09%**, recall **82.14%**, against 112 evaluable truth SNVs. This is a per-sample development-mixture benchmark. | [Before/after sensitivity results](MTDNA_SENSITIVITY_RESULTS.md), [remaining misses and QC tradeoffs](MTDNA_REFINEMENT_RESULTS.md), [benchmark methods and original baseline](MTDNA_BENCHMARK.md) |
| **HG002 / HPRC consensus** | All 12 consensus SNVs match the saved caller-PASS calls. This used the earlier HG002 calling settings; the six published heteroplasmies were not resolved as a matching validation set. | [HPRC comparison](MTDNA_HPRC_COMPARISON.md) |
| **NA12878/NA12891/NA12892 / MitoRS** | 49/52 published SNV sample-alleles pass, including both separately Sanger-supported positives. This is cross-assay agreement; MitoRS is not an exhaustive truth set. | [Trio comparison](MTDNA_NA12878_MITORS.md), [raw-data discrepancy review](MTDNA_MITORS_SITE_REVIEW.md) |
| **NA12892:1529 and NUMT filtering** | Linked sequence evidence favors mtDNA over two tested reference NUMTs, but origin remains uncertain. Relaxing the production NUMT filter would change SMaHT from 92 TP / 9 FP to **95 TP / 12 FP**, so it was not adopted. | [NUMT origin and filter review](MTDNA_NUMT_ORIGIN_REVIEW.md) |

The assembly-BQ10 correction and expanded QC are implemented. The pooled-filter experiment, lower-quality measurement proposals and NUMT relaxation are **diagnostics, not adopted production defaults**. Indel comparisons remain exploratory. Independent trio accuracy, clinical sensitivity, a genome-wide callable denominator, and complete contamination/identity/NUMT assays have not been established.

## Suggested review order

1. Read this overview and flowchart for the design and its boundaries.
2. Read [MTDNA.md](MTDNA.md) for the executable interface, QC contract and outputs.
3. Read [SMaHT sensitivity results](MTDNA_SENSITIVITY_RESULTS.md) and [refinement results](MTDNA_REFINEMENT_RESULTS.md) for measured gains and precision costs.
4. Use the comparison/investigation documents above for individual evidence questions, then inspect the linked code and [mtDNA tests](tests/).

The summaries, method documents and source code are in this GitHub branch. Detailed run-artifact links beginning `/vf/` or `/data/` require access to the analysis filesystem; they are not public GitHub downloads. Statements such as “no push performed” in dated measured reports describe their original completion state. The branch was subsequently published on December 6, 2026. The preserved scientific results were not rewritten for publication.
