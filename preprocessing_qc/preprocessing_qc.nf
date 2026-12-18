#!/usr/bin/env nextflow
include { BOWTIE2_HOST_REMOVAL } from './modules/host_removal.nf'
include { FASTP
          fastp_qc             } from './modules/fastp.nf'
include { TAXO_PROFILE         } from '../taxo_profile/taxo_profile.nf'
include { sylph_qc             } from './modules/pass_or_fail.nf'
include { MULTIQC              } from '../reporting/modules/multiqc.nf'

// a CSV header line and one row of the sample's meta values (NA where missing), for collectFile(keepHeader: true, skip: 1)
def csv_lines(meta, columns) {
    def values = columns.collect { column -> meta[column] == null ? "NA" : meta[column] }
    ([ "sample_id" ] + columns).join(",") + "\n" + ([ meta.ID ] + values).join(",") + "\n"
}

def prefixed_columns(meta, prefix, remove_columns = []) {
    def columns = meta.keySet().findAll { column -> column.startsWith(prefix) } as List
    (columns as Set - remove_columns as Set) as List
}

//switch is banned :(
def needs_host_removal(meta) {
    if (params.host_removal == "all") {
        return true
    }
    if (params.host_removal == "none") {
        return false
    }
    // "auto": reads from iRODS have already been through NPG's human read removal
    return meta.input_source != "IRODS"
}


workflow PREPROCESSING_QC {
    take:
    reads_ch // meta, read_1, read_2

    main:
    // items are [meta, read_1, read_2] (paired) or [meta, reads] (ONT), so only meta is read here
    reads_ch.branch{ reads ->
        // PUBLIC_PAIRED: paired reads from ENA (see MIXED_INPUT), QC'd like Illumina
        illumina: reads[0].Platform in ["ILLUMINA", "PUBLIC_PAIRED"]

        ONT: reads[0].Platform == "ONT"

        other: true
    }
    | set { reads_ch }

    // only Illumina reads are QC'd for now, so pass everything else through
    reads_ch.ONT
    | mix(reads_ch.other)
    | set { not_qcd_ch }

    not_qcd_ch.subscribe { reads ->
        log.info "${reads[0].ID}: passed through without QC, as only Illumina reads are QC'd (Platform: ${reads[0].Platform})"
    }

    QC_ILLUMINA(reads_ch.illumina)

    emit:
    preprocessed_reads_ch = QC_ILLUMINA.out.preprocessed_reads_ch.mix(not_qcd_ch)
    fastp_stats = QC_ILLUMINA.out.fastp_stats
    sylph_stats = QC_ILLUMINA.out.sylph_stats
    host_removal_stats = QC_ILLUMINA.out.host_removal_stats
    sylph_report = QC_ILLUMINA.out.sylph_report
    sylphtax_mpa_report = QC_ILLUMINA.out.sylphtax_mpa_report
    multiqc_report = QC_ILLUMINA.out.multiqc_report
    qc_summary = QC_ILLUMINA.out.qc_summary
}

workflow QC_ILLUMINA {
    /*
    -----------------------------------------------------------------
    QC of paired short reads:
    bowtie2 human read removal (see host_removal) -> fastp trimming -> sylph taxonomic profiling
    -----------------------------------------------------------------
    */

    take:
    reads_ch // meta, read_1, read_2

    main:

    def qc_passfail_columns = [ "fastp_read1_per_base_quality",
                                "fastp_read1_per_seq_quality",
                                "fastp_read1_per_base_N",
                                "fastp_read2_per_base_quality",
                                "fastp_read2_per_seq_quality",
                                "fastp_read2_per_base_N",
                                "sylph_taxonomy"
                              ]
    
    if (params.preprocessing_qc) {
        if (!(params.host_removal in ["auto", "all", "none"])) {
            error "--host_removal must be one of auto, all or none (got '${params.host_removal}')"
        }

        reads_ch.branch { meta, read_1, read_2 ->
            host_removal: needs_host_removal(meta)
            no_host_removal: true
        }
        | set { reads_by_host_removal_ch }

        BOWTIE2_HOST_REMOVAL(reads_by_host_removal_ch.host_removal)

        BOWTIE2_HOST_REMOVAL.out.stats
        | collectFile(name: "host_removal_statistics.csv", keepHeader: true, skip: 1, sort: true, storeDir: "${params.outdir}/preprocessing_summary_stats")
        | set { host_removal_stats }

        // add the host removal counts to the meta as host_reads_in, host_reads_aligned_human, host_reads_kept, host_pct_removed
        BOWTIE2_HOST_REMOVAL.out.reads
        | map { meta, read_1, read_2, stats ->
            def counts = stats.splitCsv(header: true)[0].findAll { column, value -> column != "sample_id" }
            [ meta + counts.collectEntries { column, value -> [ "host_${column}".toString(), value ] }, read_1, read_2 ]
        }
        | mix(reads_by_host_removal_ch.no_host_removal)
        | FASTP

        FASTP.out.reads
        | map { meta, read_1, read_2, fastp_json ->
            [ meta + fastp_qc(fastp_json).collectEntries { column, value -> [ "fastp_${column}".toString(), value ] }, read_1, read_2 ]
        }
        | set { fastp_reads_ch }

        fastp_reads_ch
        | map { meta, read_1, read_2 -> csv_lines(meta, prefixed_columns(meta, "fastp_", qc_passfail_columns)) }
        | collectFile(name: "fastp_statistics.csv", keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/preprocessing_summary_stats")
        | set { fastp_stats }

        if (params.sylph_profile) {
            TAXO_PROFILE(fastp_reads_ch)
            sylph_report = TAXO_PROFILE.out.sylph_report
            sylphtax_mpa_report = TAXO_PROFILE.out.sylphtax_mpa_report

            // add the sylph summary to the meta, joining on the sample ID; a sample without a profile (e.g. no reads left after QC) gets NA
            fastp_reads_ch
            | map { meta, read_1, read_2 -> [ meta.ID, meta, read_1, read_2 ] }
            | join(sylphtax_mpa_report.map { meta, report -> [ meta.ID, report ] }, remainder: true)
            | map { id, meta, read_1, read_2, report ->
                [ meta + sylph_qc(report).collectEntries { column, value -> [ "sylph_${column}".toString(), value ] }, read_1, read_2 ]
            }
            | set { preprocessed_reads_ch }

            preprocessed_reads_ch
            | map { meta, read_1, read_2 -> csv_lines(meta, prefixed_columns(meta, "sylph_", qc_passfail_columns)) }
            | collectFile(name: "sylph_statistics.csv", keepHeader: true, skip: 1, sort: true,
                          storeDir: "${params.outdir}/preprocessing_summary_stats")
            | set { sylph_stats }

        } else {

            sylph_report = Channel.empty()
            sylphtax_mpa_report = Channel.empty()
            sylph_stats = Channel.empty()
            preprocessed_reads_ch = fastp_reads_ch

        }

        if (params.qc_multiqc_report) {
            BOWTIE2_HOST_REMOVAL.out.log
            | mix(FASTP.out.json)
            | mix(sylphtax_mpa_report.map { meta, report -> report })
            | collect
            | set { multiqc_input }

            MULTIQC(multiqc_input, file(params.qc_multiqc_config, checkIfExists: true), params.qc_report_name)
            multiqc_report = MULTIQC.out.report
        } else {
            multiqc_report = Channel.empty()
        }

        // one row per sample from its meta otherwise just NA if it failed for some reason (e.g. no reads left after QC)

        preprocessed_reads_ch
        | map { meta, read_1, read_2 -> csv_lines(meta, qc_passfail_columns) }
        | collectFile(name: "sample_pass_fail_qc_summary.csv", keepHeader: true, skip: 1, sort: true,
                      storeDir: "${params.outdir}/qc_pass_fail_summary")
        | set { qc_summary }

    } else {
        preprocessed_reads_ch = reads_ch
        fastp_stats = Channel.empty()
        sylph_stats = Channel.empty()
        host_removal_stats = Channel.empty()
        sylph_report = Channel.empty()
        sylphtax_mpa_report = Channel.empty()
        multiqc_report = Channel.empty()
        qc_summary = Channel.empty()
    }

    emit:
    preprocessed_reads_ch
    fastp_stats
    sylph_stats
    host_removal_stats
    sylph_report
    sylphtax_mpa_report
    multiqc_report
    qc_summary
}
