def validate_parameters() {
    def errors = 0

    if (!params.group_label) {
        log.error("No --group_label specified. Please specify the metadata column to use as the group label.")
        errors += 1
    }
    if (!params.sample_col) {
        log.error("No --sample_col specified. Please specify the metadata column holding the sample identifiers.")
        errors += 1
    }
    if (!params.metadata) {
        log.error("No value supplied to --metadata specified. Please specify a path to a CSV file containing metadata to use for index building.")
        errors += 1
    } else if (!file(params.metadata).isFile()) {
        log.error("Value supplied to --metadata is not a file. Please specify a path to a CSV file containing metadata to use for index building.")
        errors += 1
    }

    if (errors > 0) {
        throw new Exception("${errors} error(s) detected in input parameters. See above for details.")
    }
}
