process SYLPH_SKETCH {
    tag "${meta.ID}"
    label 'cpu_1'
    label 'mem_1'
    label 'time_queue_from_small'

    publishDir "${params.outdir}/${meta.ID}/sylph/", pattern: "*.sylsp", mode: 'copy', overwrite: true, enabled: params.save_sylph_sketches

    container 'quay.io/biocontainers/sylph:1.0.0--hb42e459_0'

    input:
    tuple val(meta), path(read_1), path(read_2)

    output:
    tuple val(meta), path("${meta.ID}.paired.sylsp"), emit: sketch

    script:
    """
    sylph sketch -t ${task.cpus} -1 ${read_1} -2 ${read_2} -k ${params.sylph_k} -S ${meta.ID} -d ./
    """
}

process SYLPH_PROFILE {
    tag "batch_${batch_index}"
    label 'cpu_8'
    label 'mem_32'
    label 'time_queue_from_normal'

    publishDir params.outdir, saveAs: { filename -> "${filename - ~/_sylph_profile\.tsv$/}/sylph/${filename}" }, pattern: "*_sylph_profile.tsv", mode: 'copy', overwrite: true, enabled: params.save_individual_reports

    container 'quay.io/biocontainers/sylph:1.0.0--hb42e459_0'

    input:
    tuple val(batch_index), path(sketches)

    output:
    tuple val(batch_index), path("batch_${batch_index}.tsv"), emit: batch_report
    path("*_sylph_profile.tsv"), optional: true, emit: sylph_reports

    script:
    def estimate_unknown = params.sylph_estimate_unknown ? (params.sylph_read_seq_id ? "-u --read-seq-id ${params.sylph_read_seq_id}" : "-u") : ""
    """
    sylph profile -t ${task.cpus} -k ${params.sylph_k} ${estimate_unknown} \\
        -o batch_${batch_index}.tsv ${sketches} ${params.sylph_db} \\
        ${params.sylph_profile_options}

    # rows are sorted by sample (first column, the sketch name given by -S)
    awk -F'\\t' 'NR==1 {header=\$0; next}
                \$1 != sample {if (out) close(out); sample=\$1; out=sample"_sylph_profile.tsv"; print header > out}
                {print > out}' batch_${batch_index}.tsv
    """
}

process SYLPH_QUERY {
    tag "${meta.ID}"
    label 'cpu_2'
    label 'mem_20'
    label 'time_queue_from_small'

    publishDir "${params.outdir}/${meta.ID}/sylph/", pattern: "*.tsv", mode: 'copy', overwrite: true

    container 'quay.io/biocontainers/sylph:1.0.0--hb42e459_0'

    input:
    tuple val(meta), path(sketch)

    output:
    tuple val(meta), path("${meta.ID}_sylph_profile.tsv"), emit: sylph_report

    script:
    """
    sylph query ${sketch} ${params.sylph_db} -t ${task.cpus} -o ${meta.ID}_sylph_profile.tsv
    """
}

process SYLPHTAX_TAXPROF {
    tag "${key instanceof Map ? key.ID : "batch_${key}"}"
    label 'cpu_1'
    label 'mem_2'
    label 'time_queue_from_small'

    publishDir params.outdir, saveAs: { filename -> "${file(filename).baseName}/sylph/${filename}" }, pattern: "*.sylphmpa", mode: 'copy', overwrite: true, enabled: params.save_individual_reports

    container 'quay.io/biocontainers/sylph-tax:1.9.2--pyhdfd78af_0'

    // key is a sample meta for one sample's report, or a batch index for a batch report,
    // in which case sylph-tax writes one <sample>.sylphmpa per sample in the batch
    input:
    tuple val(key), path(sylph_report), path(sylph_tax_metadata)

    output:
    tuple val(key), path("*.sylphmpa"), emit: sylphtax_mpa_report

    script:
    """
    sylph-tax taxprof "${sylph_report}" -t "${sylph_tax_metadata}"
    """
}
