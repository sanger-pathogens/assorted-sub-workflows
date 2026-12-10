
workflow JOIN_CSV {
    take:
    table_1     // channel: CSV path
    table_2     // channel: CSV path
    sep_1       // val: separator for the table_1
    sep_2       // val: separator for the table_2
    key_1       // val: join column in table_1
    key_2       // val: join column in table_2
    out_name    // val: output file name

    main:
    left  = table_1.splitCsv(header: true, sep: sep_1).map { row -> [row[key_1], row] }
    right = table_2.splitCsv(header: true, sep: sep_2).map { row -> [row[key_2], row] }

    joined = left
        .join(right)                                          // inner join on key
        .map { id, a, b -> a + b.findAll { k, v -> k != key_2 } }   // merge, drop duplicate key column

    header = joined.first().map { row -> row.keySet().join(',') }
    lines  = joined.map { row -> row.values().join(',') }

    csv = header.concat(lines)
        .collectFile(name: out_name, newLine: true, sort: 'index', storeDir: "${params.outdir}/")

    emit:
    csv
}