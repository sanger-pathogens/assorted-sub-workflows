# QC workflow

QC for paired short reads (`Platform` `ILLUMINA` or `PUBLIC_PAIRED`). Other platforms pass through unchanged.

> [!NOTE] > `PUBLIC_PAIRED` reads are currently treated as Illumina (we do not have anything special for other platforms at the moment). Because they do not come from iRODS, they always go through human read removal with `--host_removal auto`.

1. **Human read removal** (bowtie2): matched to NPG's production method, using the NPG P4 container and NPG's
   T2T-CHM13v2.0 index. Each read is aligned single-end with `--local --very-sensitive-local`, and a pair is kept
   only if neither mate aligns. With `--host_removal auto` (default) it runs on every sample except reads from
   iRODS, which NPG has already depleted. This relies on `meta.input_source`, which `MIXED_INPUT` sets.
2. **fastp**: quality trimming uses a sliding window of 4 with a minimum avaerage quality of 20. It crops reads a 151 bp and retains reads with a minimum length of 70 plus it is optional to use forced polyG tail trimming.
3. **sylph**: taxonomic profiling with [taxo_profile](../taxo_profile/README.md) (`--sylph_profile`). Alpha
   diversity is off here (`--calculate_alpha_diverity false`).
4. **MultiQC**: one report across all samples of the bowtie2 human alignment rates, fastp trimming and sylph-tax
   profiles (`--qc_multiqc_report`, default on). It is made once every sample has finished and produces a gzipped directory of summaries as well as an html report.

The fastp step replaces the [preprocessing](../preprocessing/README.md) subworkflow (Trimmomatic, BMTagger)
for pipelines using this QC. The previous QC workflow (FastQC, Kraken2/Bracken, pass/fail report) is kept in
[legacy_qc](../legacy_qc/README.md).

## Usage

```groovy
include { QC } from './assorted-sub-workflows/preprocessing_qc/preprocessing_qc.nf'

MIXED_INPUT()
| QC
```

and in `nextflow.config`:

```groovy
includeConfig "./assorted-sub-workflows/preprocessing_qc/preprocessing_qc.config"
```

## Outputs

```
<outdir>/
  preprocessed_fastqs/                  # QC'd reads (inside <ID>/ with --save_method nested)
    <ID>_preprocessed_{1,2}.fastq.gz
  <ID>/                                 # if --save_individual_reports
    host_removal/<ID>.bowtie2.log       # bowtie2 alignment summary (if host removal ran)
    host_removal/<ID>_host_removal_stats.csv
    fastp/<ID>.fastp.{json,html}
    sylph/<ID>_sylph_profile.tsv        # sylph profile (no file if sylph found nothing)
    sylph/<ID>.sylphmpa                 # sylph-tax MetaPhlAn-style profile
  preprocessing_summary_stats/
    fastp_statistics.csv                # the fastp_ meta fields, per sample
    sylph_statistics.csv                # the sylph_ meta fields, per sample (if --sylph_profile)
    host_removal_statistics.csv         # reads in, aligned to human and kept, per sample (if any ran)
  qc_pass_fail_summary/
    sample_pass_fail_qc_summary.csv     # one row per sample: the QC fields below, NA where a step did not run
  multiqc/
    <date>-qc_report.html               # MultiQC report across all samples (if --qc_multiqc_report)
    <date>-qc_report_data.tar.gz        # MultiQC raw data in a zipped tar archive
```

Emits: `preprocessed_reads_ch` (`[meta, read_1, read_2]`, plus any non-Illumina items unchanged), `fastp_stats`, `sylph_stats`,
`host_removal_stats`, `sylph_report` and `sylphtax_mpa_report` (both `[meta, file]`), `multiqc_report` and `qc_summary`.

Each QC step adds its results to the meta of `preprocessed_reads_ch`, so they are emitted only once sylph has
finished for every sample:

| Step         | Meta fields                                                                                                                                                                                                                                                                                                                                            |
| ------------ | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Host removal | `host_reads_in`, `host_reads_aligned_human`, `host_reads_kept`, `host_pct_removed` (if it ran)                                                                                                                                                                                                                                                         |
| fastp        | every field `fastp_qc()` in [modules/fastp.nf](modules/fastp.nf) returns, prefixed `fastp_`: read and base counts, Q30, GC, duplication, filtered reads, and PASS/WARN/FAIL grades `fastp_read{1,2}_per_base_quality`, `fastp_read{1,2}_per_seq_quality`, `fastp_read{1,2}_per_base_N`                                                                 |
| sylph        | every field `sylph_qc()` in [modules/pass_or_fail.nf](modules/pass_or_fail.nf) returns, prefixed `sylph_`: percent of reads classified, species count, top genus and species with their relative abundance, and `sylph_taxonomy`: PASS/FAIL against `--genus_abundance_threshold` and `--species_abundance_threshold`. All NA if sylph gave no profile |

## Parameters

| Parameter                         | Default                         | Description                                                                                                                                                                                                                                        |
| --------------------------------- | ------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `--preprocessing_qc`              | `true`                          | Run reads preprocessing (human read removal with Bowtie2 + reads quality trimming and filtering with fastp) and QC (fastp reads quality report + Sylph taxonomy profiling). When false, reads pass through unchanged and the QC outputs are empty. |
| `--host_removal`                  | `auto`                          | `auto` (all but reads pulled from Sanger iRODS), `all` or `none`.                                                                                                                                                                                  |
| `--host_bowtie2_index`            | NPG T2T-CHM13v2.0               | bowtie2 index of the human reference genome.                                                                                                                                                                                                       |
| `--fastp_options`                 | see `qc.config`                 | Options passed to fastp.                                                                                                                                                                                                                           |
| `--fastp_trim_poly_g`             | `true`                          | Force polyG trimming (`-g`); false disables it (`-G`).                                                                                                                                                                                             |
| `--save_individual_reports`       | `false`                         | Publish per-sample bowtie2, fastp and sylph reports.                                                                                                                                                                                               |
| `--publish_clean_reads`           | `true`                          | Publish QC'd reads.                                                                                                                                                                                                                                |
| `--sylph_profile`                 | `true`                          | Run sylph profiling; other sylph options are in [taxo_profile](../taxo_profile/README.md).                                                                                                                                                         |
| `--qc_multiqc_report`             | `true`                          | Make one MultiQC report of bowtie2, fastp and sylph-tax results across all samples.                                                                                                                                                                |
| `--qc_report_name`                | `qc_report`                     | MultiQC report name (`<date>-<qc_report_name>.html`).                                                                                                                                                                                              |
| `--qc_multiqc_config`             | `qc/assets/multiqc_config.yaml` | MultiQC config for the report (sample naming, section order).                                                                                                                                                                                      |

## Containers

| Software         | Version | Container                                        |
| ---------------- | ------- | ------------------------------------------------ |
| bowtie2 (NPG P4) | 2.5.4   | `ghcr.io/wtsi-npg/p4:0.48.5`                     |
| fastp            | 0.23.4  | `quay.io/biocontainers/fastp:0.23.4--hadf994f_2` |
