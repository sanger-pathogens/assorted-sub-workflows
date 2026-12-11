include { COLOUR_MAPPING      } from '../modules/colour_mapping.nf'
include { GGCAT               } from '../modules/ggcat.nf'
include { SBWT_BUILD;
          SBWT_CHECK;
          SBWT_DUMP_UNITIGS   } from '../modules/sbwt.nf'
include { THEMISTO2_BUILD;
          THEMISTO2_STATS;
          THEMISTO2_EXPORT    } from '../modules/themisto2.nf'
include { validate_parameters } from '../modules/validate_parameters.nf'
include { CHECKPOINT_FASTA;
          CHECKPOINT_THEMISTO } from '../modules/checkpoint.nf'

workflow BUILD_COLOUR_INDEX {
    take:
    assembly_metadata  // [[ID: some_group], path(metadata_csv), path(assembly_list)]

    main:
    validate_parameters()

    COLOUR_MAPPING(assembly_metadata)

    GGCAT(COLOUR_MAPPING.out.file_colours)

    SBWT_BUILD(GGCAT.out.unitigs)

    SBWT_BUILD.out.index
    | map { meta, sbwt, lcs -> [meta, sbwt] }
    | set { sbwt_only }

    SBWT_CHECK(sbwt_only)

    // Pass or fail goes to .nextflow.log; a failed index goes no further.
    SBWT_CHECK.out.index
    | filter { meta, sbwt, result ->
        if (result == 'PASS') {
            log.info("SBWT index check passed: ${meta.ID}")
            return true
        }
        log.warn("SBWT index check FAILED: ${meta.ID} -- skipping everything downstream.")
        false
    }
    | map { meta, sbwt, result -> [meta, sbwt] }
    | set { sbwt_checked }

    sbwt_checked
    | join(SBWT_BUILD.out.index.map { meta, sbwt, lcs -> [meta, lcs] })
    | set { checked_index }

    COLOUR_MAPPING.out.file_colours
    | join(checked_index)
    | set { themisto_build_input }

    THEMISTO2_BUILD(themisto_build_input)

    if (params.checkpoint) {
        // Checkpoint only: both strands of every unitig (the index is built with -r).
        SBWT_DUMP_UNITIGS(sbwt_checked)

        THEMISTO2_STATS(THEMISTO2_BUILD.out.index)

        THEMISTO2_EXPORT(THEMISTO2_STATS.out.index)

        THEMISTO2_EXPORT.out.unitigs
        | join(THEMISTO2_EXPORT.out.colour_sets)
        | join(THEMISTO2_EXPORT.out.metadata)
        | join(COLOUR_MAPPING.out.label_mapping)
        | set { export }

        // Stage names and their order in the report live in checkpoint.nf (checkpoint_steps()).
        Channel.empty()
        | mix( COLOUR_MAPPING.out.file_colours.map  { meta, f -> [meta, 'colourfile', 'colourfile', f] } )
        | mix( GGCAT.out.unitigs.map                { meta, f -> [meta, 'ggcat_unitigs', 'fasta', f] } )
        | mix( SBWT_DUMP_UNITIGS.out.unitigs.map    { meta, f -> [meta, 'sbwt_unitigs', 'fasta', f] } )
        | mix( THEMISTO2_EXPORT.out.unitigs.map     { meta, f -> [meta, 'export_unitigs', 'fasta', f] } )
        | set { fasta_checkpoint_inputs }

        THEMISTO2_STATS.out.stats.map { meta, f -> [meta, 'themisto_index', f] }
        | set { themisto_checkpoint_inputs }

        CHECKPOINT_FASTA(fasta_checkpoint_inputs)
        CHECKPOINT_THEMISTO(themisto_checkpoint_inputs)

        CHECKPOINT_FASTA.out.row.mix(CHECKPOINT_THEMISTO.out.row)
        | set { checkpoints }
    } else {
        //TODO Better way to have optional workflow output
        Channel.empty()
        | set { export }
        Channel.empty()
        | set { checkpoints }
    }

    emit:
    sbwt_index  = checked_index
    export      = export
    checkpoints = checkpoints
}
