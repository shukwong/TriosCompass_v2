import sys

sys.path.insert(0, os.path.dirname(workflow.source_path("../scripts/dnm_filter.py")))
from dnm_filter import dnm_expression

rule call_dnm_dv: 
    input: 
        vcf = output_dir +"/glnexus/{fam}.dv_combined.vcf.gz",
        ped = config["ped_dir"]+"/{fam}.ped",
        interval= config["call_dnm"]["interval"]
    output:
        vcf= output_dir +"/slivar/DV_{fam}.dnm.vcf",
        tmp = temp(output_dir +"/slivar/DV_{fam}.tmp.vcf.gz"),
        gz = output_dir +"/slivar/DV_{fam}.dnm.vcf.gz"
    benchmark:
        output_dir +"/benchmark/slivar/DV_{fam}.tsv"
    params:
        expression=dnm_expression(config["call_dnm"], "dv")
    conda: "../envs/slivar.yaml"
    container: tc_container("slivar")
    shell: """
        
        slivar expr  \
            --vcf {input.vcf} \
            --ped  {input.ped} \
            --pass-only \
            --out-vcf {output.vcf} \
            --trio {params.expression:q}
        bgzip -c {output.vcf} > {output.tmp}
        tabix {output.tmp}
        bcftools view -R {input.interval} {output.tmp} -O z -o {output.gz}
        tabix {output.gz}
    """

### Call dnm from gatk
use rule  call_dnm_dv as call_dnm_gatk with:
    input: 
        vcf=output_dir+"/gatk_cgp/{fam}.cgp_norm.vcf.gz",
        ped = config["ped_dir"]+"/{fam}.ped",
        interval= config["call_dnm"]["interval"]
    output: 
       vcf= output_dir +"/slivar/GATK_{fam}.dnm.vcf",
       tmp = temp(output_dir +"/slivar/GATK_{fam}.tmp.vcf.gz"),
       gz = output_dir +"/slivar/GATK_{fam}.dnm.vcf.gz"
    params:
        expression=dnm_expression(config["call_dnm"], "hc")
    benchmark:
        output_dir +"/benchmark/slivar/GATK_{fam}.tsv"

rule merge_DV_GATK:
    input: 
        DV=output_dir +"/slivar/DV_{fam}.dnm.vcf.gz",
        GATK=output_dir +"/slivar/GATK_{fam}.dnm.vcf.gz"
    output:
        gz=output_dir +"/GATK_DV/{fam}.merge.dnm.vcf.gz",
        tbi=output_dir +"/GATK_DV/{fam}.merge.dnm.vcf.gz.tbi",
        both=output_dir +"/GATK_DV/D_and_G.{fam}.dnm.vcf.gz",
        one=output_dir +"/GATK_DV/D_or_G.{fam}.dnm.vcf.gz"
    conda: "../envs/bcftools.yaml"
    container: tc_container("bcftools")
    shell: """
        bcftools merge --force-samples --threads 2 -m none {input.DV} {input.GATK} -Oz -o {output.gz}
        tabix {output.gz}
        bcftools filter -i "N_MISSING == 0" -Oz -o {output.both} {output.gz}
        bcftools filter -i "N_MISSING > 0" -Oz -o {output.one} {output.gz}
        tabix {output.both}
        tabix {output.one}
    """

### generate vcf file of the proband
rule dnm_vcf:
    input: output_dir +"/GATK_DV/D_and_G.{fam}.dnm.vcf.gz"
    output: 
        report(
            output_dir +"/dnm_vcf/{fam}.dnm.vcf.gz",
            caption="../report/dnm.rst",
            category="De novo mutations",
            subcategory="Prediction",
            labels={
                "Family": "{fam}",
                "File type": "VCF.gz",
                "Desc": "DNMs"
            }
        )
    conda: "../envs/bcftools.yaml"
    container: tc_container("bcftools")
    params: 
        proband = lambda w: CHILD_DICT[w.fam]
    shell: """
        bcftools view -s {params.proband} {input} | bcftools annotate -x ID  -I +"%CHROM:%POS:%REF:%ALT" -Oz -o {output}
        tabix -p vcf {output}
    """

rule dnm_vcf_summary:
    container: tc_container("utility")
    input:
        expand(output_dir +"/dnm_vcf/{fam}.dnm.vcf.gz", fam=fam_ids)
    output:
        report(
            output_dir + "/dnm_vcf_summary/DNM_summary.txt",
            category="De novo mutations",
            subcategory="Summary",
            labels={
                "Desc": "Count of DNMs",    
                "File type": "txt",
            }
        )
    shell: """
        (echo -e "TrioID\tDNM_Cnt" && ls {input} | parallel --jobs {threads} 'id=$(basename {{/}} .dnm.vcf.gz);cnt=$(zgrep -v "^#" {{}} |wc -l); echo -e "$id\t$cnt" ')  > {output}
    """