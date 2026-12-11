### Call JIGV
rule call_JIGV:
    input:
        bam=get_bams_by_family,
        ped = config["ped_dir"]+"/{fam}.ped",
        ref=genome,
        sites= output_dir +"/GATK_DV/D_and_G.{fam}.dnm.vcf.gz"
    output:
        html= report(
            output_dir +"/call_JIGV/{fam}.JIGV.html",
            caption="../report/JIGV.rst",
            category="De novo mutations",
            subcategory="Visulization",
            labels={
                "Family": "{fam}",
                "Desc": "JIGV snapshots",
                "File type": "html",
            }
        )
    benchmark:
        output_dir +"/benchmark/call_JIGV/{fam}.tsv"
    params: 
        proband=lambda w: [person.id for person in families[w.fam] if families[w.fam].get_father(person) ][0]
    container: tc_container("jigv", "docker://chrisamiller/jigv:0.1.10")
    shell: """
        # jigv is at / in chrisamiller/jigv:0.1.10
        /jigv  \
            --fasta {input.ref:q} \
            --sample {params.proband:q} \
            --ped {input.ped:q} \
            --sites {input.sites:q} \
            {input.bam:q} > {output.html:q}
    """

optional_output.append(expand(output_dir + "/call_JIGV/{fam}.JIGV.html", fam=fam_ids))

_review_sites = config["JIGV"].get("review_sites_template")
if _review_sites:
    if not isinstance(_review_sites, str) or "{fam}" not in _review_sites:
        raise ValueError("JIGV.review_sites_template must be a VCF path containing {fam}")
    use rule call_JIGV as call_calibration_JIGV with:
        input:
            bam=get_bams_by_family,
            ped=config["ped_dir"] + "/{fam}.ped",
            ref=genome,
            sites=_review_sites
        output:
            html=output_dir + "/calibration_JIGV/{fam}.html"
        benchmark:
            output_dir + "/benchmark/calibration_JIGV/{fam}.tsv"
