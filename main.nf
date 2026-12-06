nextflow.enable.dsl=2

params.ref_fa = "/mnt/c/clinical_germline_pipeline/ref/chr4.fa"
params.clinvar_vcf = "/mnt/c/clinical_germline_pipeline/ref/clinvar_htt_chr4.vcf.gz"
params.region = "chr4:3074000-3246000"
params.outdir = "/mnt/c/clinical_germline_pipeline/results"

process FASTP_QC {
    tag "$sample"
    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(sample), path(r1), path(r2)

    output:
    tuple val(sample), path("${sample}_R1.trim.fq.gz"), path("${sample}_R2.trim.fq.gz"), path("${sample}_fastp.json"), path("${sample}_fastp.html")

    script:
    """
    fastp -i ${r1} -I ${r2} \
      -o ${sample}_R1.trim.fq.gz -O ${sample}_R2.trim.fq.gz \
      --json ${sample}_fastp.json --html ${sample}_fastp.html \
      --thread ${task.cpus}
    """
}

process ALIGN_AND_CALL {
    tag "$sample"
    publishDir "${params.outdir}/vcf", mode: 'copy'

    input:
    tuple val(sample), path(r1), path(r2), path(qc_json), path(qc_html)
    path ref_fa
    path ref_idx_files

    output:
    tuple val(sample), path("${sample}.htt.filtered.vcf.gz"), path("${sample}.htt.filtered.vcf.gz.tbi")

    script:
    """
    bwa mem -t ${task.cpus} -R "@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA" ${ref_fa} ${r1} ${r2} \
      | samtools sort -@ ${task.cpus} -O bam -o ${sample}.sorted.bam -
    samtools index ${sample}.sorted.bam

    bcftools mpileup -Ou -f ${ref_fa} -r ${params.region} -a FORMAT/DP,DP ${sample}.sorted.bam \
      | bcftools call -mv -Ou \
      | bcftools norm -m -any -f ${ref_fa} -Ou \
      | bcftools filter -i 'QUAL>=20 && INFO/DP>=5' -Oz -o ${sample}.htt.filtered.vcf.gz

    tabix -p vcf ${sample}.htt.filtered.vcf.gz
    """
}

process ANNOTATE_AND_TRIAGE {
    tag "$sample"
    publishDir "${params.outdir}/annotated", mode: 'copy'

    input:
    tuple val(sample), path(vcf_gz), path(vcf_tbi)
    path clinvar_vcf
    path clinvar_tbi
    path triage_script

    output:
    tuple val(sample), path("${sample}.htt.clinvar.vcf"), path("${sample}.htt.triage.tsv")

    script:
    """
    bcftools annotate \
      -a ${clinvar_vcf} \
      -c INFO/CLNSIG,INFO/CLNDN,INFO/GENEINFO,INFO/RS \
      -Ov -o ${sample}.htt.clinvar.vcf \
      ${vcf_gz}

    python3 ${triage_script} ${sample} ${sample}.htt.clinvar.vcf ${sample}.htt.triage.tsv
    """
}

workflow {
    samples_ch = Channel.of(
        tuple("normal", file("/mnt/c/clinical_germline_pipeline/data/normal_R1.fastq.gz"), file("/mnt/c/clinical_germline_pipeline/data/normal_R2.fastq.gz")),
        tuple("disease", file("/mnt/c/clinical_germline_pipeline/data/disease_R1.fastq.gz"), file("/mnt/c/clinical_germline_pipeline/data/disease_R2.fastq.gz"))
    )

    ref_file = file(params.ref_fa)
    ref_idx = files("${params.ref_fa}.{fai,amb,ann,bwt,pac,sa}")
    clinvar_file = file(params.clinvar_vcf)
    clinvar_idx = file("${params.clinvar_vcf}.tbi")
    triage_py = file("/mnt/c/clinical_germline_pipeline/scripts/clinical_report.py")

    qc_out = FASTP_QC(samples_ch)
    vcf_out = ALIGN_AND_CALL(qc_out, ref_file, ref_idx)
    ANNOTATE_AND_TRIAGE(vcf_out, clinvar_file, clinvar_idx, triage_py)
}
