process COLLATE_FASTQ {
    tag "${meta.ID}"
    label 'cpu_2'
    label "mem_${params.large_data ? 10 : 1}"
    label "time_queue_from_${params.large_data ? 'week' : 'normal'}"

    conda 'bioconda::samtools=1.17'
    container 'quay.io/biocontainers/samtools:1.17--hd87286a_2'

    publishDir path: { if ("${params.save_method}" == "nested") "${params.outdir}/${meta.ID}/${params.raw_reads_output_dir}/" else "${params.outdir}/${params.raw_reads_output_dir}/" } , enabled: params.save_fastqs, mode: 'copy', overwrite: true, pattern: "*_1.fastq.gz"
    publishDir path: { if ("${params.save_method}" == "nested") "${params.outdir}/${meta.ID}/${params.raw_reads_output_dir}/" else "${params.outdir}/${params.raw_reads_output_dir}/" } , enabled: params.save_fastqs, mode: 'copy', overwrite: true, pattern: "*_2.fastq.gz"


    input:
    tuple val(meta), path(cram)

    output:
    tuple val(meta), path(forward_fastq), path(reverse_fastq), emit: fastq_channel
    path(cram), emit: files_to_remove

    script:
    forward_fastq = "${meta.ID}${params.raw_reads_suffix}_1.fastq.gz"
    reverse_fastq = "${meta.ID}${params.raw_reads_suffix}_2.fastq.gz"

    """
    samtools collate -O \
    -f ${cram} \
    -@ ${task.cpus} \
    |
    samtools fastq -N \
        -1 ${forward_fastq} \
        -2 ${reverse_fastq} \
        -@ ${task.cpus}
    """
}
