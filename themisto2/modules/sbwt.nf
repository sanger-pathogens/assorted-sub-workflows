include { species_outdir; index_outdir } from './publish_paths.nf'

process SBWT_BUILD {
    tag "${meta.ID}"
    label "cpu_${params.cpu_sbwt}"
    label "mem_${params.mem_sbwt}"
    label 'time_queue_from_normal'

    if (!params.temp_dir || params.temp_dir.startsWith("/tmp")) {
        label 'request_temp'
    }
    scratch true

    container 'quay.io/sangerpathogens/sbwt-rs-cli:0.2.0-25f33b7'

    publishDir mode: 'copy', path: "${index_outdir(meta, 'sbwt/build')}", enabled: params.publish_intermediate

    input:
    tuple val(meta), path(unitigs_fna)

    output:
    tuple val(meta), path(sbwt_index), path(lcs_index), emit: index

    script:
    sbwt_index   = "unitigs-k${params.colour_index_kmer_size}.sbwt"
    lcs_index    = "unitigs-k${params.colour_index_kmer_size}.lcs"

    def temp_dir = params.temp_dir ? "${params.temp_dir}/sbwt/${meta.ID}" : "sbwt_temp"

    // Provide memory target 10% lower than LSF job suggested by Jarno
    def mem_gb = (task.memory.toGiga() * 0.9).toInteger()

    // -l is required for the .lcs output declared above (else "Missing output file(s)").
    """
    mkdir -p ${temp_dir}
    sbwt build \\
        -i ${unitigs_fna} \\
        -o unitigs-k${params.colour_index_kmer_size} \\
        -r \\
        -l \\
        -k ${params.colour_index_kmer_size} \\
        -m ${mem_gb} \\
        -t ${task.cpus} \\
        --temp-dir ${temp_dir}
    """
}

process SBWT_CHECK {
    tag "${meta.ID}"
    label 'cpu_4'
    label 'mem_2'
    label 'time_30m'

    container "/data/pam/installs/packages/sbwt-rs-cli/bug_fix_setdiff_commit_f93d92_2026.08.04.13.38.59/sbwt-rs-cli-0.4.2-f93d92c/image/sbwt-rs-cli_bug_fix_setdiff_commit_f93d92_2026.08.04.13.38.59.sif"

    // Validates the index and passes the same file on, so there's nothing to publish.
    // Exits 0 either way and reports the result in SBWT_CHECK_RESULT (PASS/FAIL), so the
    // calling subworkflow can log it: nextflow-commons' default error strategy would
    // otherwise ignore a failed check and silently drop everything downstream of it.
    // Out-of-memory/time kills still come through as task failures and are retried.

    input:
    tuple val(meta), path(sbwt_index)

    output:
    tuple val(meta), path(sbwt_index), env(SBWT_CHECK_RESULT), emit: index

    script:
    """
    if sbwt check -i ${sbwt_index} -t ${task.cpus}; then
        SBWT_CHECK_RESULT=PASS
    else
        SBWT_CHECK_RESULT=FAIL
    fi
    """
}

process SBWT_DUMP_UNITIGS {
    tag "${meta.ID}"
    label 'cpu_4'
    label 'mem_2'
    label 'time_30m'

    container "/data/pam/installs/packages/sbwt-rs-cli/bug_fix_setdiff_commit_f93d92_2026.08.04.13.38.59/sbwt-rs-cli-0.4.2-f93d92c/image/sbwt-rs-cli_bug_fix_setdiff_commit_f93d92_2026.08.04.13.38.59.sif"

    publishDir mode: 'copy', path: "${index_outdir(meta, 'sbwt/dump_unitigs')}", enabled: params.publish_intermediate

    input:
    tuple val(meta), path(sbwt_index)

    output:
    tuple val(meta), path(unitigs_fasta), emit: unitigs

    script:
    unitigs_fasta = "${meta.ID}_unitigs.fasta"
    """
    sbwt dump-unitigs -i ${sbwt_index} -o ${unitigs_fasta} -t ${task.cpus} -v
    """
}
