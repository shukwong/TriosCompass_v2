# Mosaic SNV benchmark in the 80× GIAB trio

## Fresh genome-wide results with the current mosaic caller

The `f0e15ba` caller remeasured all 739,719 nominated alleles from the HG002/HG003/HG004 80× BAMs across all 22 autosomes. We reused the original Mutect2, DeepVariant/GLnexus and HaplotypeCaller discovery VCFs, rebuilt the coverage mask, and reran family gathering and the phase-marker check. All three profiles called 79 of the 85 GIAB child mosaic SNVs PASS and the other six REVIEW. [Full profiles, per-VAF scores and allele-level results](replays/current_genome/README.md)

**Which child calls count?** The default run produced 1,134 child PASS calls across all autosomes. Of these, 892 lay outside the GIAB mosaic benchmark regions. All 242 inside had sufficient coverage in the trio. Of those, 55 had an observed child variant allele fraction (VAF) below 5%, leaving **187 scored calls**. The scored child PASS and precision columns use calls inside both the GIAB regions and the trio coverage mask at 5–30% observed child VAF. The parental columns count candidates across all autosomes because GIAB provides mosaic truth for the child only. [Per-call scoring flags](replays/current_genome/default/child/child_queries.tsv.gz)

| Profile | Scored child PASS | Child TP | Child FP | Child precision | Paternal PASS, all autosomes | Maternal PASS, all autosomes |
|---|---:|---:|---:|---:|---:|---:|
| Default | 187 | 79 | 108 | 42.2% | 655 | 521 |
| Parental z ≥ 5 and 1.5× depth cap | 187 | 79 | 108 | 42.2% | 8 | 8 |
| Same z and cap plus child and carrier ALT MAPQ ≥50 | 119 | 79 | 40 | 66.4% | 5 | 7 |

**Inspect the 12 transmitted parental candidates.** Download the IGV report ZIP, extract it and open the HTML in a browser. Selecting a row displays the same SNV in HG002 (child), HG003 (father) and HG004 (mother). The report contains all five paternal and seven maternal PASS candidates from the final row above. For example, at chr6:86,795,249 T>C, the child has 32/67 ALT fragments, the mother has 4/69 and the father has 0/63. [Download the offline report and TSV](replays/current_genome/z5_both50/GIAB.transmitted_parental_mosaic.igv.zip) · [View the candidate table](replays/current_genome/z5_both50/GIAB.transmitted_parental_mosaic.tsv)

**Why do so many child candidates fall outside the GIAB regions?** Only 7.3% of bases with usable trio coverage lie outside the benchmark, but the default caller found about 47 times as many candidates per callable megabase there as inside. Of the 358 outside calls moved to REVIEW by the child mapping-quality floor, 356 overlap low-mappability sequence, a segmental duplication or a tandem repeat. In the centromeric bands of chromosome 1 alone, 95 outside calls passed by default and just three passed with the floor. That pattern is consistent with short reads aligning to the wrong copy of a sequence. The fraction of true mosaics outside the benchmark remains unknown. [Regional counts and individual alleles](replays/current_genome/README.md#where-do-the-excluded-child-calls-fall)

Among parental calls, 36 alleles gained PASS and 226 lost it, bringing the total from 1,366 to 1,176. Of the 226 losses, 171 now carry a REVIEW reason identifying another nominated candidate as their required phase marker. On these 1,176 current broad parental calls, applying MAPQ ≥50 to the child retains 813, applying it to the carrier retains 818, and requiring it in both retains 801. Seventeen fail only the child floor and 12 only the carrier floor. The archived counts are given separately below. [Exact alleles gaining or losing PASS](replays/current_genome/pass_changes.tsv.gz) · [Default family VCF](replays/current_genome/default/GIAB.vcf.gz)

On the fresh default family VCF, requiring child ALT MAPQ ≥50 and at least five child ALT fragments retained 92 scored calls, of which 78 matched truth (84.8%). Also requiring zero parental ALT fragments retained 82 scored calls, of which 77 matched truth (93.9%). [Direct VCF filter and sample order](../../config/README.md#nuclear-mosaic-snvs) · [Current child operating points by observed VAF](replays/current_genome/count_profiles.tsv)

## Threshold transfer to an independent blood trio

In the CEPH 1463 blood trio, broad calling recovered 8 of 16 published child postzygotic SNVs at PASS and another four at REVIEW. Five of six reported paternal or maternal transmissions could be mapped unambiguously to GRCh38. Broad calling assigned one to the correct parent at REVIEW and none at PASS. The frozen 80× settings gave the same recovery. The production depth medians in both parents were about 29×, making the z ≥ 5 requirement incompatible with the 1.5× depth cap. These positive sites and 127 germline controls provide a targeted test of transfer to lower-depth blood WGS. The five assessable transmissions had published carrier HiFi VAFs of 25.7–46.9%, leaving no low-VAF parental positives in this trio assessment. Performance in a second trio at 80× remains open. [Allele-level results by origin and VAF](../mosaic_platinum1463/README.md) · [Published pedigree variants](https://doi.org/10.1038/s41586-025-08922-2)

## Historical MAPQ comparison on the `2610686` genome

The optional `min_child_alt_mapq: 50` floor applies to the child’s ALT fragments in both child mosaics and parental transmissions. In the archived genome-wide `2610686` replay, it retained all 79 GIAB truth PASS calls and moved 68 of the 108 scored false positives to REVIEW. The same GIAB regions, trio callability requirement and observed VAF range define scored child PASS below. The recall denominator is all 85 GIAB truth SNVs. [Per-allele evidence checks, precision and recall by VAF](replays/child_alt_mapq/README.md)

| Child settings on the archived genome | Scored child PASS | TP | FP | Precision | Truth PASS |
|---|---:|---:|---:|---:|---:|
| Default | 187 | 79 | 108 | 42.2% | 79/85 |
| Default plus child ALT MAPQ ≥50 | 119 | 79 | 40 | 66.4% | 79/85 |
| ≥5 child ALT fragments and child ALT MAPQ ≥50, default parental counts | 92 | 78 | 14 | 84.8% | 78/85 |
| ≥5 child ALT fragments, zero ALT in either parent | 93 | 77 | 16 | 82.8% | 77/85 |
| Same count criteria plus child ALT MAPQ ≥50 | 82 | 77 | 5 | 93.9% | 77/85 |

Most scored errors that survive the floor alone are at low VAF. In the 5–<10% observed VAF bin, 13 of the 48 surviving calls match truth (27.1%). In the 10–<20% bin, 64 of 69 match (92.8%). In the 20–30% bin, both surviving calls match. The threshold was selected on this trio. [Precision denominators and Wilson intervals](replays/child_alt_mapq/precision_by_vaf.tsv)

The current caller and family reporter remeasured the neighborhoods of all 85 truth alleles and all 108 previously scored false positives from the original alignments, with the floor off and at 50. The paired calls reproduced all 79 true-positive PASS and the same 68 false-positive demotions. All 12 false positives overlapping known germline alleles moved to REVIEW, as did 56 of the other 96. [Paired allele-level calls and family VCFs](replays/child_alt_mapq/live/README.md)

Of the 40 false positives that survived the child floor, 26 had exactly four ALT fragments, compared with one of the 79 true positives. Requiring five child fragments retained 78 true positives and 14 false positives with the default parental counts. A median ALT base quality below 30 and a Mutect2-only nomination each overlapped with these low-count calls. [Per-site quality and nomination evidence](replays/child_alt_mapq/residual_features.tsv)

The broad archived parental PASS count was 1,366 with both floors off, 896 with the child floor alone, 903 with the carrier floor alone and 878 with both. Twenty-five alleles failed only the child floor and 18 failed only the carrier floor. These are changes in candidate burden on real trio reads. Genome-wide parental truth labels are unavailable for HG002. [Counts by parent](replays/child_alt_mapq/broad_parent_mapq.tsv) · [43 discordant alleles and paired MAPQ values](replays/child_alt_mapq/broad_parent_discordant.tsv)

## Marker and short-read validation

Applied to the **child in a proposed parental transmission**, the floor retains 12 of the 16 guarded z ≥ 5 candidates (five paternal, seven maternal). At chr12:22,995 the child ALT median is 43 and the father’s is 60, so only the child fails a MAPQ floor of 50. Among the 480 designed transmissions, correct-parent PASS falls from 279 to 276 at broad settings and from 162 to 161 at z ≥ 5. The broad losses are one paternal 5% spike and one maternal spike each at 20% and 35% target VAF. The paternal 5% spike accounts for the z ≥ 5 loss. All remain in REVIEW. [All 16 candidates](replays/child_alt_mapq/live/parent_z5.tsv) · [Counts by parent and target VAF](replays/child_alt_mapq/live/spikes_by_vaf.tsv)

**Five of the 21 parental z ≥ 5 calls relied on another candidate for their child phase.** The two paternal chr5 pairs (51,331,878/884 and 54,199,364/378) and paternal chr21:13,871,423 now receive REVIEW. Recounting the original BAMs and nominations in the marker windows of all 21 previously passing alleles leaves **16 parental PASS** (eight maternal, eight paternal) in the archived genome screen. In the eight edited spike-in regions, the check preserved all **279/480** broad correct-parent PASS and **162/480** z ≥ 5 PASS, including all eight 35% calls restored by the one-caller GQ rule. The necessary marker at one restored paternal spike was itself nominated but classified as an ordinary inherited heterozygote (36/64 paternal ALT fragments). [Exact marker identities, historical audit and by-VAF results](replays/candidate_marker_audit/README.md)

| Parental profile after checking marker independence | Genome PASS in the screen | Correct-parent PASS at 2–10% target VAF | Correct-parent PASS at all target VAFs |
|---|---:|---:|---:|
| z ≥ 5 and 1.5× absolute depth cap | 16 | 138/288 | 162/480 |
| Normalized mean depth and ALT MAPQ ≥50, with or without interval requirement | 5 | 137/288 | 161/480 |
| Normalized pairwise depth and ALT MAPQ ≥50 | 3 | 130/288 | 153/480 |
| Normalized pairwise depth and ALT MAPQ ≥50, with interval requirement | 3 | 131/288 | 154/480 |

The MAPQ floor in these parental depth comparisons applies to the **carrier**. Each depth/MAPQ row adds its criteria to the z ≥ 5 profile. The interval-aware modes require the same ratio to fall outside 0.7–1.4 and its 95% interval to exclude 1. Under independent Poisson sampling at 60×/30×/30× (child/father/mother), the conditional probability of a depth flag is 8.85% for the fixed mean rule and 3.60% for its interval-aware version. Pairwise probabilities are 22.84% and 6.69%, respectively. These are model probabilities among sites with 20–200 fragments in each person. [Null model, empirical depth-only results and GIAB exceptions](replays/coverage_gates/interval/README.md)

The pairwise rule retains the three maternal alleles on chr6, chr9 and chr11. It sends both paternal chr15 alleles to REVIEW because the child has low depth relative to the father at those sites. At chr15:20,258,914, long reads still show ALT on only part of a paternal haplotype. The optional gates write a REVIEW reason and leave the broader results available. [Per-parent counts at 2%, 5%, 10%, 20% and 35% VAF](replays/coverage_gates/README.md) · [Direct regional family VCF and summary](replays/coverage_gates/live/results/)

The child regression remeasured the ±150 bp neighborhoods of all 85 published HG002 mosaic truth SNVs with the broad caller. All 85 were nominated. Before and after the dependency check, 79 received child PASS and six received child REVIEW. The 79 PASS calls each retained enough evidence when child phase was set to uninformative. This targeted replay measures recall at truth sites and cannot estimate genome-wide child precision. [Allele-level results and recall by reference VAF](replays/candidate_marker_audit/child_truth/README.md)

**Read-backed transmission supports maternal mosaicism in the sequenced GIAB material.** At the three maternal sites, independent flanking markers link all 37 maternal and 95 child Sequel II ALT molecules to the transmitted maternal chromosome. The mother also has REF molecules on that chromosome at every site. The child carries REF on the transmitted chr6 copy in 6/42 Sequel II and 4/14 Revio molecules. This complicates a straightforward inherited-heterozygote explanation at chr6. Chr9 shows the clearest Sequel II contrast (35 ALT / 0 REF in the child and 17 / 21 in the mother on the transmitted copy), but Revio has 0/28 maternal ALT. Some chr11 Revio and ONT reads have discordant linkage. These data do not establish the fraction in uncultured maternal tissues or genome-wide precision. [REF and ALT counts on both haplotypes](replays/long_reads/README.md) · [Independent inheritance markers and regional controls](replays/long_reads/transmission/README.md)

### Original genome-wide benchmark (`74c5a93`)

The original 80× run had 187 scored child PASS calls, of which 79 matched GIAB truth (42.2% precision). Six more of the 85 truth SNVs received REVIEW. The sequenced reads overlap the Illumina data used to establish the child truth set, which can inflate apparent recall. Across all autosomes, 793 paternal and 621 maternal candidates passed. [Original child scores and genome-wide counts](child/child_score_summary.json)

**Parental PASS has a high candidate burden and unmeasured genome-wide precision.** In the 480 simulated transmissions, 279 received correct-parent PASS and 412 received correct-parent PASS or REVIEW. In the unedited trio, the median VAF of the 1,414 parental PASS calls was 25.9%, and 1,034 fell outside the GIAB child benchmark regions. These calls need independent evidence before being used as parental mosaic findings. The figures in this original benchmark subsection come from commit `74c5a93`. [Genome-wide counts](child/genome_wide_burdens.tsv) · [Callset audit](audit/README.md)

![Child recall by reference VAF and maternal and paternal recall by target VAF, with 95% Wilson intervals](performance_by_vaf.png)

## Child detection by VAF

Recall uses the reference VAF estimated independently of the Illumina reads under test, pooling alternate and total counts from Duplex, BGI, Element and PacBio. Precision uses the child fragment VAF measured by TriosCompass. A true variant can fall in different bins under these two measurements. [All 85 truth alleles](child/child_per_truth.tsv) · [Recall and confidence intervals](child/child_recall_by_vaf.tsv) · [Recall using the published all-platform VAF](child/child_recall_published_vaf.tsv)

| VAF | PASS recall by reference VAF | PASS precision by observed VAF |
|---|---:|---:|
| <5% | 2/2 | Outside the scoring range |
| 5–<10% | 31/35 (88.6%) | 13/103 (12.6%) |
| 10–<20% | 46/47 (97.9%) | 64/80 (80.0%) |
| 20–30% | 0/1 | 2/4 (50.0%) |

All 85 truth sites passed the trio coverage mask. Precision used exact chromosome, position, REF and ALT matches in the 2,446,228,093 bases shared by the GIAB v1.1 mosaic BED and the trio coverage mask. Of 108 unmatched PASS calls, 90 had observed VAF below 10% and 12 matched known HG002 germline alleles. Including REVIEW captured all 85 truth sites. Of these, 81 fell in the observed 5–30% range, yielding 81/3,237 (2.5%) precision at that operating point. The outer recall bins have only two and one observations, respectively. [All child queries with scoring flags](child/child_queries.tsv.gz) · [Precision and confidence intervals](child/child_precision_by_vaf.tsv) · [Genome-wide counts](child/genome_wide_burdens.tsv) · [Run totals](child/child_score_summary.json)

### Child PASS threshold sensitivity

A single alternate fragment in either parent was present at 70/108 unmatched and 1/79 matched child PASS sites in the scoring range. The original classifier permits that pattern. At its default error rate (0.001), four alternate fragments already satisfy the error-likelihood threshold throughout the PASS depth range of 20–200. The following retrospective filters apply to the archived PASS calls. Precision uses scored queries, while recall keeps all 85 GIAB truth alleles in the denominator. The same trio was used to compare the filters, so choosing a deployment threshold requires independent data. [Reproducible audit](audit/README.md)

| Retrospective child rule | Matched / unmatched scored calls | Precision | PASS recall |
|---|---:|---:|---:|
| Archived PASS | 79 / 108 | 42.2% | 79/85 |
| At least 5 child ALT fragments | 78 / 54 | 59.1% | 78/85 |
| Zero ALT fragments in both parents | 78 / 38 | 67.2% | 78/85 |
| Zero in both parents and at least 5 in the child | 77 / 16 | 82.8% | 77/85 |
| Zero in both parents and at least 6 in the child | 74 / 6 | 92.5% | 74/85 |

## Transmitted parental mosaics

The spike-in tested whether TriosCompass could identify which parent transmitted a mosaic allele. We simulated a low or intermediate VAF in one parent, a heterozygous child carrying the same allele, and little or no support in the other parent. Editing copies of the 80× GIAB alignments gave us a known transmitting parent at each positive site.

![Child Mutect2 and joint trio calls converge on fragment counting and classification (left). The GIAB parental test edits inherited sites, reruns discovery across eight regions, and scores calls against the held-out labels (right).](../../img/trio_mosaic_workflow.png)

[Download the workflow diagram as a vector PDF](../../img/trio_mosaic_workflow.pdf)

### How the spike-ins were made and scored

1. **Select a known transmission.** Across eight 750 kb autosomal regions (6 Mb total), we selected sites where HG002 and exactly one parent were heterozygous. The other parent had zero alternate reads in the joint genotype. This identified the parent who contributed the original alternate allele. [Test regions](parental/blocks.bed)
2. **Edit real fragments to simulate mosaic transmission.** We chose a new alternate base. In the child, we replaced the original alternate base with the new one on every fragment carrying it, preserving the child’s heterozygous pattern. In the transmitting parent, we gave a sampled subset of those fragments the new base and changed the remainder to reference. The sampling probability was the target parental VAF divided by that parent’s original alternate fraction. A fixed seed (921476) made the choices reproducible. Overlapping mates received the same edit, the original alignments and base qualities were preserved, and the other parent’s reads were kept as sequenced. The target VAF is an expectation, so observed fractions vary by site. [Spike-in design and replay instructions](rebenchmark/SPIKES.md)
3. **Rediscover the alleles and score the transmitting parent.** We reran child Mutect2, trio DeepVariant/GLnexus and GATK HaplotypeCaller across the full eight regions. The callers and the trio classifier did not receive the spike-in coordinates or labels. The scorer then recounted observed VAF from the edited alignments and required an exact match on chromosome, position, reference base, alternate base and parent. All designed positives, including missed sites, counted toward the recall denominator. [Spike-in truth](parental/truth.tsv) · [Allele-level outcomes](parental/per_site.tsv)

The read edits preserve each sample’s original mapping qualities. Of the 449 designed transmissions with a measured ALT median in both the child and the carrier, 448 had equal medians. At the remaining site, the 2% paternal spike at chr5:65,406,575 T>G, the child median was 43.5 and the father’s was 45. Across the other 31 designs, 22 had no carrier ALT fragments and nine were never nominated. These blocks therefore give little information about a floor that fails only in the child, although that pattern does occur in the unedited trio. [Paired MAPQ values for all 480 designs](replays/child_alt_mapq/live/spike_mapq_pairs.tsv)

**Worked paternal example.** At GRCh38 `chr1:35,205,756`, the original inherited allele was G→A. We replaced A with C in the child and targeted 10% C in the father. After editing, C was present in **6/70 paternal fragments (8.6%)**, **36/64 child fragments (56.25%)**, and **0/81 maternal fragments**. DeepVariant and HaplotypeCaller nominated G→C. The raw child Mutect2 VCF also contained G→C (AD 27 reference, 37 alternate). Its 37/64 alternate fraction exceeded the 0.50 cutoff for a Mutect2 nomination, so the archived source field lists only the two joint callers. TriosCompass recounted the trio and assigned **paternal mosaic, PASS**. [Per-site fragment counts and discovery sources](parental/per_site.tsv)

### Recovery by parental VAF in the original `74c5a93` run

Each parent contributed 48 simulated transmissions at each target VAF, for 480 positives. The table counts sites assigned to the correct parent.

| Target parental VAF | Maternal PASS | Paternal PASS | Maternal PASS or REVIEW | Paternal PASS or REVIEW |
|---|---:|---:|---:|---:|
| 2% | 4/48 | 2/48 | 23/48 | 23/48 |
| 5% | 24/48 | 32/48 | 44/48 | 45/48 |
| 10% | 43/48 | 46/48 | 48/48 | 48/48 |
| 20% | 44/48 | 48/48 | 47/48 | 48/48 |
| 35% | 21/48 | 15/48 | 44/48 | 42/48 |

Across the 480 positives, 279 received correct-parent PASS and 412 received correct-parent PASS or REVIEW. None was assigned to the opposite parent. One 2% paternal transmission received child REVIEW. PASS recall was highest at 10–20%. At the 2% target, 21 of 96 sites had zero usable alternate fragments in the transmitting parent. At 35%, 49 of 96 sites received correct-parent REVIEW solely because parental allele balance approached ordinary heterozygosity, and nine of the 96 never reached the classifier. [Target VAFs and confidence intervals](parental/by_target_vaf.tsv) · [Measured VAF bins](parental/by_observed_vaf.tsv) · [Per-site review reasons](parental/per_site.tsv)

The 120 controls comprised 24 sites each for ordinary inheritance, a constitutional child de novo variant, one erroneous parental fragment, trace parental signal, and child-only mosaicism. None received a maternal or paternal mosaic call at PASS or REVIEW. In particular, all 24 single-fragment errors received unresolved REVIEW. Of the 24 balanced ordinary-inheritance controls, 23 were screened out before classification. Across these eight regions the caller also produced two parental PASS and 49 parental REVIEW calls at alleles outside the 600 designed sites. Their truth status is unknown. The 120 designed controls therefore give limited evidence about genome-wide false positives. The `fda649c` regional replay reproduced all 600 site outcomes and the same two PASS and 49 REVIEW calls outside the designed alleles. The subsequent default replay produced two and 50, respectively. [Raw evidence and independent verification](replays/regions/README.md) [Control outcomes](parental/controls.tsv) · [All calls in the test regions](parental/all_region_calls.tsv) · [Regional replay](rebenchmark/SPIKES.md#validation-of-the-revised-classifier)

### Interpreting the genome-wide parental calls

Only seven of the 1,414 parental PASS calls had a carrier VAF below 10%. Across all parental PASS calls, 901 had a standardized deficit from heterozygous balance of 3 ≤ z < 4, 305 had z ≥ 4, and 208 passed at z < 3 through the phasing rule. The 305 highest-z calls had median carrier depth 117. Across all z ranges, 162 parental PASS calls fell in chr15:20–24 Mb, including 128 of the 305 with z ≥ 4. The concentration and high depth warrant examination for duplication or copy-number effects. No cause was established for any individual call. [Regional counts and depth by z](audit/README.md)

For illustration, under a beta-binomial inherited-heterozygote model with 80 clean fragments per person, a balanced heterozygous child, reference-only other parent and no phase marker, the default classifier assigns parental PASS with probability 0.00147 per tested site. Across the 181 integer depths from 20× through 200×, this conditional probability peaks at 0.001704 at 44× and exceeds 0.0015 at 11 depths. This calculation omits discovery, phasing and mapping artifacts. [Exact null calculation](../../tests/test_mosaic_inherited_null.py)

The archived VCF also contains 427,382 unresolved REVIEW records, including 295,371 with conflicting trio evidence and 131,899 with insufficient or extreme depth. [Callset audit](audit/README.md)

For scale, deep sequencing of blood and sperm found 2–5 transmitted parental mosaics per family among targeted de novo candidates in five other trios. Seven of 20 were detectable only in sperm. If the GIAB trio contained at most five true transmitted mosaics and all five were called, at most 5/1,414 (0.35%) of its parental PASS calls would be true. That ceiling depends on the assumed count. The five families, tissue types and ascertainment do not establish a biological ceiling for the GIAB cell-line trio. [Lecoquierre et al., 2025](https://doi.org/10.1371/journal.pgen.1011651)

In the `6a171b8` shortlist, four of 19 had another parental PASS within 150 bp. Including either parent’s REVIEW neighbors identified nine of 19. At chr5:51,331,884 the father’s second call just six bases away was in REVIEW. Distances were checked by remeasuring the complete ±150 bp neighborhoods. The spike-in design placed edited sites at least 800 bp apart. [Allele-level neighbor and depth table](replays/context_audit/shortlist.tsv)

### Immunoglobulin loci in the GIAB cell lines

In the maternal IGL block (GRCh38 chr22, BED 22,380,000–22,890,000), the median per-base read depth was 37 in HG004, 70 in HG002 and 76 in HG003. Maternal depth was 78 and 73 in the adjacent 100 kb flanks. There were 59 maternal-mosaic calls in the block at `2610686` (8 PASS and 51 REVIEW), and three of the 19 current shortlisted alleles fall in IGL. Across independent PacBio and Oxford Nanopore data, 65 maternal molecules spanned two deletion-like junctions of about 518 and 528 kb. Neither junction had child support, and one paternal Revio molecule supported the first. These structural events provide a shared explanation for the maternal calls in the block. The corresponding child IGK interval also shows a depth loss. [Window definitions, counts and allele fractions](replays/context_audit/README.md) · [Independent long-read evidence](replays/long_reads/README.md)

The GIAB DNA came from lymphoblastoid cell lines. V(D)J rearrangements can remove immunoglobulin sequence on a subset of haplotypes in this material. Gibson and colleagues directly observed large IGL rearrangements in the NA12878 cell line. A depth and allele-balance pattern can suggest a rearrangement in the sampled material. Establishing its presence in germ cells would require independent tissue evidence. [NIST reference material](https://tsapps.nist.gov/srmext/certificates/8392.pdf) · [Gibson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10041605/) · [Limitations of lymphoblastoid IG references](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0261374)

## Comparison with external HG002 calls

We scored 16 deposited VCFs from seven submitting groups under the same truth, region and observed-VAF rules. For example, the 300× Illumina DRAGEN mosaic-only submission recovered 85/85 truth sites and matched GIAB at 85/118 queries in the scored VAF range. Several submissions use the same reads or different quality cutoffs, and the participating groups helped refine the GIAB reference. Depth, library, DNA batch and submitted filters affect comparisons. HG003 and HG004 serve as controls in the external trio workflows, which predict mosaicism in the child. [Daniels et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13069850/) · [VCF and index download URLs and MD5 digests](external/downloads.tsv) · [Results by submission](external/comparison.tsv) · [External recall](external/recall_by_reference_vaf.tsv) · [External precision](external/precision_by_observed_vaf.tsv) · [Allele-by-allele overlap](external/allele_overlap.tsv) · [Reproduce the external VCF comparison](rebenchmark/EXTERNAL.md)

Behera et al. ran DRAGEN on their own 80× HG002 downsampling and reported 83/85. Each of the two missed loci in their Supplementary Figure S1 overlaps one GIAB truth SNV. Combining those two identities with the authors’ total gives a reconstruction of recall on all 85 positives. TriosCompass PASS and DRAGEN shared 77. Both DRAGEN misses received TriosCompass PASS. The other six DRAGEN detections received TriosCompass REVIEW. Calculating 80× DRAGEN precision under our rules would require the full set of its genome-wide predictions. [Study](https://doi.org/10.64898/2026.02.03.26345450) · [Authors’ original Supplementary Figure S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12889792.1/media-1.docx) · [Authors’ Supplementary Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12889792.1/media-2.xlsx) · [Two figure-matched alleles](external/figure_s1_misses.tsv) · [Reconstructed truth-site comparison](external/reconstructed_truth.tsv)

The IGV screenshots below show the child, father and mother from the TriosCompass 80× alignments. In the chromosome 3 REVIEW, the child had 35/96 alternate fragments (36.5%) and the only flag was allele balance. The independent GIAB measurement was 1,212/5,185 (23.4%). Four other REVIEW sites had only two or three supporting fragments. The chromosome 14 site had nine, all on one strand.

| Comparison | GRCh38 loci in our trio |
|---|---|
| TriosCompass PASS, DRAGEN missed | [chr7:153,197,322 G→A](external/igv/chr7_153197322.png) · [chr11:123,398,707 C→A](external/igv/chr11_123398707.png) |
| DRAGEN detected, TriosCompass REVIEW | [Six-site overview](external/igv/child_overview.png) · [chr2:178,057,258 A→G](external/igv/chr2_178057258.png) · [chr3:21,601,448 G→C](external/igv/chr3_21601448.png) · [chr4:90,522,330 C→G](external/igv/chr4_90522330.png) · [chr9:86,642,440 T→C](external/igv/chr9_86642440.png) · [chr14:87,057,840 G→C](external/igv/chr14_87057840.png) · [chr16:59,931,558 C→A](external/igv/chr16_59931558.png) |

## Inputs and reproduction

The benchmark used unedited GIAB reference DNA from HG002 (child), HG003 (father) and HG004 (mother). The public NIST HiSeq 300× Ashkenazi trio series supplies the source FASTQs and checksums. The archived BAM headers identify 4, 5 and 4 flowcells, respectively. BWA-MEM 0.7.17 aligned the prepared reads to the Broad GRCh38 reference, followed by duplicate marking and per-sample merging. Sambamba 1.0 sampled those merged alignments with seed 123, retaining 98.08% for the child, 93.05% for the father and 89.96% for the mother. These fractions apply to the selected flowcells. Other 80× subsets can give different allele counts. The source material overlaps the Illumina data used in GIAB truth discovery. Sequencing other cell-line batches or tissues can change measured mosaic VAFs. [Selected flowcells and sampling parameters](inputs.tsv) · [NIST FASTQ index with read-pair checksums](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data_indexes/AshkenazimTrio/sequence.index.AJtrio_Illumina300X_wgs_07292015_updated) · [GIAB mosaic truth, regions and checksums](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/mosaic_v1.10/GRCh38/SNV/)

The evaluation covered all 22 autosomes in 300 nonoverlapping 10 Mb cores with 100 bp of discovery padding. Child discovery used GATK 4.3.0.0 Mutect2, with joint DeepVariant/GLnexus and HaplotypeCaller genotypes as additional candidate sources. Thresholds were fixed before scoring. The coverage mask required 20–200 reads in each trio member. Classifying candidates used a minimum base quality of 20 and mapping quality of 30 and counted one observation per read group and fragment name. The genome-wide run remeasured 721,755 candidate alleles. The three-sample VCF contains the complete PASS and REVIEW callset. Only the local reference path in the VCF header was shortened to its filename. [Complete callset](callset/GIAB.vcf.gz) · [Tabix index](callset/GIAB.vcf.gz.tbi) · [Trio callable regions](callset/GIAB.callable.bed.gz)

From the repository root, run the following to verify the recorded results.

```bash
python3 benchmarks/mosaic_giab80x/verify.py
```

[Verification script](verify.py) · [Genome-wide child rerun](rebenchmark/README.md) · [Maternal and paternal spike-in reruns](rebenchmark/SPIKES.md) · [Pipeline configuration](../../MOSAIC.md)


### Getting the code without the large benchmark files

The repository tracks about 131 MB (decimal) of GIAB benchmark files at `6a171b8`. For a code-only checkout of this branch, GitHub supports a partial clone and sparse checkout. The following commands defer benchmark blobs until you request their paths.

```bash
git clone --filter=blob:none --no-checkout --single-branch --branch feat/trio-mosaic-snv-giab80x https://github.com/shukwong/TriosCompass_v2.git
cd TriosCompass_v2
git sparse-checkout set --no-cone '/*' '!/benchmarks/mosaic_giab80x/'
git checkout feat/trio-mosaic-snv-giab80x
```

The historical VCFs, evidence and reconstruction patches of at least 1 MiB have a version-pinned SHA-256 inventory. From a checkout containing the full benchmark, run `sha256sum -c large-files-6a171b8.sha256` in this directory. The individual replay manifests also cover their smaller products. These hashes can accompany the large assets in a future data release. Moving them later leaves the blobs in earlier Git commits. [Large files at 6a171b8](large-files-6a171b8.sha256)
