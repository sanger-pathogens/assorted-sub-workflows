def grade(value, warn, fail, higher_is_bad = false) {
    if (higher_is_bad) {
        return value > fail ? "FAIL" : value > warn ? "WARN" : "PASS"
    }
    return value < fail ? "FAIL" : value < warn ? "WARN" : "PASS"
}

def fastp_qc(fastp_json) {
    """
    This function parses the fastp JSON report and returns a map of QC metrics directly from a channel
    It allows us to avoid having to parse the JSON in the main workflow, which would require a separate process
    and ingest it directly into the meta map for the sample.
    """
    def report = new groovy.json.JsonSlurper().parse(fastp_json.toFile())
    def before = report.summary.before_filtering
    def after = report.summary.after_filtering
    def filtering = report.filtering_result
    def pct_kept = before.total_reads ? 100 * after.total_reads / before.total_reads : 0
    def qc = [
        reads_before: before.total_reads,
        reads_after: after.total_reads,
        pct_reads_kept: String.format("%.2f", pct_kept as double),
        bases_before: before.total_bases,
        bases_after: after.total_bases,
        q30_rate_before: before.q30_rate,
        q30_rate_after: after.q30_rate,
        gc_content_before: before.gc_content,
        gc_content_after: after.gc_content,
        duplication_rate: report.duplication?.rate,
        low_quality_reads_filtered: filtering.low_quality_reads,
        too_many_N_reads_filtered: filtering.too_many_N_reads,
        too_short_reads_filtered: filtering.too_short_reads,
        adapter_trimmed_reads: report.adapter_cutting?.adapter_trimmed_reads ?: 0,
    ]
    ["read1", "read2"].each { read ->
        def curves = report["${read}_after_filtering".toString()]
        def grades
        if (curves == null) {
            grades = ["NA", "NA", "NA"]
        } else if (!curves.quality_curves.mean || !curves.content_curves.N) {
            // no reads left after filtering
            grades = ["FAIL", "FAIL", "FAIL"]
        } else {
            def qual = curves.quality_curves.mean
            grades = [
                grade(qual.min(), 25, 20),
                grade(qual.sum() / qual.size(), 27, 20),
                grade(curves.content_curves.N.max(), 0.05, 0.20, true),
            ]
        }
        qc["${read}_per_base_quality".toString()] = grades[0]
        qc["${read}_per_seq_quality".toString()] = grades[1]
        qc["${read}_per_base_N".toString()] = grades[2]
    }
    return qc
}

process FASTP {
    tag "${meta.ID}"
    label 'cpu_4'
    label 'mem_4'
    label 'time_queue_from_normal'

    container 'quay.io/biocontainers/fastp:0.23.4--hadf994f_2'

    publishDir path: { if ("${params.save_method}" == "nested") "${params.outdir}/${meta.ID}/${params.preprocessing_output_dir}/" else "${params.outdir}/${params.preprocessing_output_dir}/" }, pattern: "*.fastq.gz", mode: 'copy', overwrite: true, enabled: params.publish_clean_reads
    publishDir "${params.outdir}/${meta.ID}/fastp/", pattern: "*.fastp.{json,html}", mode: 'copy', overwrite: true, enabled: params.save_individual_reports

    input:
    tuple val(meta), path(read_1), path(read_2)

    output:
    tuple val(meta), path("${preproc_read_stem}_1.fastq.gz"), path("${preproc_read_stem}_2.fastq.gz"), path("${meta.ID}.fastp.json"), emit: reads
    path("${meta.ID}.fastp.json"), emit: json
    path("${meta.ID}.fastp.html"), emit: html

    script:
    preproc_read_stem = "${meta.ID}${params.preproc_read_suffix}"

    def poly_g = params.fastp_trim_poly_g ? "-g" : "-G"
    """
    fastp -w ${task.cpus} \\
        --in1 ${read_1} \\
        --in2 ${read_2} \\
        --out1 ${preproc_read_stem}_1.fastq.gz \\
        --out2 ${preproc_read_stem}_2.fastq.gz \\
        ${params.fastp_options} \\
        ${poly_g} \\
        --json ${meta.ID}.fastp.json \\
        --html ${meta.ID}.fastp.html
    """
}
