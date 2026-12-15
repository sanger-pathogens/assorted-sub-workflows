process BOWTIE2_HOST_REMOVAL {
    tag "${meta.ID}"
    label 'cpu_8'
    label 'mem_10'
    label 'time_queue_from_normal'

    container 'ghcr.io/wtsi-npg/p4:0.48.5'

    publishDir "${params.outdir}/${meta.ID}/host_removal/", pattern: "*{.bowtie2.log,_host_removal_stats.csv}", mode: 'copy', overwrite: true, enabled: params.save_individual_reports

    input:
    tuple val(meta), path(read_1), path(read_2)

    output:
    tuple val(meta), path("${meta.ID}_hostfree_1.fastq.gz"), path("${meta.ID}_hostfree_2.fastq.gz"), path("${meta.ID}_host_removal_stats.csv"), emit: reads
    path("${meta.ID}_host_removal_stats.csv"), emit: stats
    path("${meta.ID}.bowtie2.log"), emit: log

    script:
    def processing_script = "${projectDir}/assorted-sub-workflows/preprocessing_qc/bin/host_removal.py"
    """
    python3 ${processing_script} interleave ${read_1} ${read_2} \\
    | bowtie2 -p ${task.cpus} --local --very-sensitive-local --reorder -x ${params.host_bowtie2_index} -U - 2> ${meta.ID}.bowtie2.log \\
    | python3 ${processing_script} mark-mates \\
    | samtools fixmate -u - - \\
    | samtools fastq -f 12 -N -0 /dev/null -s /dev/null -c 4 -@ 2 \\
        -1 ${meta.ID}_hostfree_1.fastq.gz -2 ${meta.ID}_hostfree_2.fastq.gz -
    cat ${meta.ID}.bowtie2.log >&2

    python3 ${processing_script} stats ${meta.ID} ${meta.ID}.bowtie2.log ${meta.ID}_hostfree_1.fastq.gz > ${meta.ID}_host_removal_stats.csv
    """
}
