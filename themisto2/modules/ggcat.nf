include { species_outdir; index_outdir } from './publish_paths.nf'

process GGCAT {
    tag "${meta.ID}"
    label "cpu_${params.cpu_ggcat}"
    label "mem_${params.mem_ggcat}"
    label 'time_queue_from_normal'

    if (!params.temp_dir || params.temp_dir.startsWith("/tmp")) {
        label 'request_temp'
    }
    scratch true

    container "quay.io/biocontainers/ggcat:2.2.0--hf1b6044_0"

    publishDir mode: 'copy', path: "${index_outdir(meta, 'ggcat')}", enabled: params.publish_intermediate

    input:
    tuple val(meta), path(file_colours_input)

    output:
    tuple val(meta), path(unitigs_fna), emit: unitigs

    script:
    def temp_dir = params.temp_dir ? "${params.temp_dir}/ggcat/${meta.ID}" : "ggcat_temp"
    unitigs_fna = "unitigs-k${params.colour_index_kmer_size}.fna"
    // Provide memory target 10% lower than LSF job suggested by Jarno
    def mem_gb = (task.memory.toGiga() * 0.9).toInteger()
    def links_flag = meta.stage == 'candidate' ? '-e' : ''
    """
    mkdir -p ${temp_dir}
    ggcat build \\
        --input-lists ${file_colours_input} \\
        --output-file ${unitigs_fna} \\
        --min-multiplicity 1 \\
        --kmer-length ${params.colour_index_kmer_size} \\
        --temp-dir ${temp_dir} \\
        --threads-count ${task.cpus} \\
        --memory ${mem_gb} \\
        --prefer-memory \\
        ${links_flag}
    """
}
