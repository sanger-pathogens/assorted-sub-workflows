#!/usr/bin/env python3
"""Helpers for BOWTIE2_HOST_REMOVAL (modules/host_removal.nf).

bowtie2 aligns each mate on its own (-U), so a pair is only kept when neither
mate aligns to the host. The mates go in as one interleaved stream named
<name>/1 and <name>/2, and the SAM records are then marked as paired again so
samtools can write the pairs back out.

  interleave R1 R2         interleaved FASTQ with /1 and /2 names, to stdout
  mark-mates               SAM from stdin to stdout, paired flags set from the /1 or /2 name suffix
  stats ID LOG HOSTFREE_R1 one-row CSV of read counts, to stdout
"""
import argparse
import gzip
import re
import sys

FLAG_PAIRED_FIRST = 0x1 | 0x40
FLAG_PAIRED_SECOND = 0x1 | 0x80


def open_fastq(path):
    with open(path, "rb") as handle:
        is_gzip = handle.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rb") if is_gzip else open(path, "rb")


def fastq_records(path):
    with open_fastq(path) as lines:
        yield from zip(lines, lines, lines, lines)


def interleave(read_1, read_2):
    """Take two FASTQ files and write an interleaved stream to stdout, with /1 and /2 suffixes."""
    out = sys.stdout.buffer
    for (header, seq_1, _, qual_1), (_, seq_2, _, qual_2) in zip(
        fastq_records(read_1), fastq_records(read_2), strict=True
    ):
        name = header.split()[0].removesuffix(b"/1")
        out.write(b"%s/1\n%s+\n%s%s/2\n%s+\n%s" % (name, seq_1, qual_1, name, seq_2, qual_2))


def mark_mates():
    """Mark paired mates in SAM records."""
    for line in sys.stdin:
        if line.startswith("@"):
            sys.stdout.write(line)
            continue
        fields = line.split("\t")
        name, mate = fields[0][:-2], fields[0][-2:]
        if mate in ("/1", "/2"):
            fields[0] = name
            fields[1] = str(int(fields[1]) | (FLAG_PAIRED_FIRST if mate == "/1" else FLAG_PAIRED_SECOND))
        sys.stdout.write("\t".join(fields))


def stats(sample_id, bowtie2_log, hostfree_read_1):
    """bowtie2's summary starts with "<n> reads; of these:" and has one line per alignment outcome."""
    with open(bowtie2_log) as handle:
        log = handle.read()
    reads_in = int(log.split()[0])
    aligned = sum(int(count) for count in re.findall(r"^\s*(\d+) \(.*\) aligned (?:exactly 1 time|>1 times)$", log, re.M))
    with open_fastq(hostfree_read_1) as lines:
        reads_kept = sum(1 for _ in lines) // 4 * 2
    pct_removed = 100 * (reads_in - reads_kept) / reads_in if reads_in else 0
    print("sample_id,reads_in,reads_aligned_human,reads_kept,pct_removed")
    print(f"{sample_id},{reads_in},{aligned},{reads_kept},{pct_removed:.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    command = commands.add_parser("interleave")
    command.add_argument("read_1")
    command.add_argument("read_2")
    commands.add_parser("mark-mates")
    command = commands.add_parser("stats")
    command.add_argument("sample_id")
    command.add_argument("bowtie2_log")
    command.add_argument("hostfree_read_1")
    args = parser.parse_args()

    if args.command == "interleave":
        interleave(args.read_1, args.read_2)
    elif args.command == "mark-mates":
        mark_mates()
    else:
        stats(args.sample_id, args.bowtie2_log, args.hostfree_read_1)


if __name__ == "__main__":
    main()
