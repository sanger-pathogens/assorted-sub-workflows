// rows whose most specific clade is at this rank, e.g. "s" for d__...|s__X but not d__...|s__X|t__Y
def at_rank(rows, rank) {
    rows.findAll { row -> row[0].tokenize("|")[-1].startsWith("${rank}__") }
}

// the row with the highest relative abundance at this rank, or null
def top_at_rank(rows, rank) {
    at_rank(rows, rank).max { row -> row[1] as BigDecimal }
}

// summary of a sylph-tax MetaPhlAn-style profile; mpa_report is null when sylph gave no profile, which gives NA everywhere
def sylph_qc(mpa_report) {
    def qc = [
        pct_reads_classified: "NA",
        species_count: "NA",
        top_genus: "NA",
        top_genus_abundance: "NA",
        top_species: "NA",
        top_species_abundance: "NA",
        taxonomy: "NA",
    ]
    if (mpa_report == null) {
        return qc
    }
    // columns: clade_name, relative_abundance, sequence_abundance, ...
    def rows = mpa_report.readLines()
        .findAll { line -> line && !line.startsWith("#") && !line.startsWith("clade_name") }
        .collect { line -> line.split("\t") }
    def genus = top_at_rank(rows, "g")
    def species = top_at_rank(rows, "s")
    // no genus/species detected: treat as 0% so the sample fails
    def genus_abundance = genus ? genus[1] as BigDecimal : 0
    def species_abundance = species ? species[1] as BigDecimal : 0
    def pct_classified = at_rank(rows, "d").collect { row -> row[2] as BigDecimal }.sum(0)

    qc.pct_reads_classified = String.format("%.2f", pct_classified as double)
    qc.species_count = at_rank(rows, "s").size()
    qc.top_genus = genus ? genus[0].tokenize("|")[-1] - "g__" : "NA"
    qc.top_genus_abundance = genus ? genus[1] : "NA"
    qc.top_species = species ? species[0].tokenize("|")[-1] - "s__" : "NA"
    qc.top_species_abundance = species ? species[1] : "NA"
    qc.taxonomy = genus_abundance < (params.genus_abundance_threshold as BigDecimal)
        || species_abundance < (params.species_abundance_threshold as BigDecimal) ? "FAIL" : "PASS"
    return qc
}
