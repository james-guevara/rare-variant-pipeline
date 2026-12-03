#!/usr/bin/env python3
"""Pick one consequence per fastVEP allele record, per gene first.

Within each gene, Ensembl VEP's default --pick_allele hierarchy chooses the transcript (MANE Select, MANE Plus
Clinical, canonical, APPRIS, TSL, biotype, CCDS, consequence rank, length). Across genes, the most severe of those
per-gene picks wins, with the same hierarchy as tie-break. Picking across all transcripts at once let a neighbouring
gene's up/downstream consequence (better APPRIS/TSL) hide a coding consequence, e.g. POGZ C-terminal variants
reported as PSMB4 downstream_gene_variant.
"""

import argparse
import csv
import gzip
import re
import sys
from collections import Counter
from pathlib import Path


CSQ_FORMAT = re.compile(r'Format: ([^"]+)')
LOF_CONSEQUENCES = {
    "frameshift_variant",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
}


def open_text(path):
    if str(path) == "-":
        return sys.stdin
    return gzip.open(str(path), "rt") if path.suffix == ".gz" else path.open()


def bare_transcript(value):
    return value.split(".", 1)[0]


def iter_csq_records(path):
    """Yield one VCF record and its decoded CSQ rows without retaining the VCF."""
    fields = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##INFO=<ID=CSQ"):
                match = CSQ_FORMAT.search(line)
                if not match:
                    raise ValueError("Could not parse CSQ schema in {}".format(path))
                fields = match.group(1).split("|")
                continue
            if line.startswith("#"):
                continue
            if fields is None:
                raise ValueError("No CSQ schema found before records in {}".format(path))

            columns = line.rstrip("\n").split("\t")
            csq_value = next(
                (value[4:] for value in columns[7].split(";")
                 if value.startswith("CSQ=")),
                None,
            )
            if csq_value is None:
                continue

            fixed = {
                "record_id": columns[2],
                "CHROM": columns[0],
                "POS": columns[1],
                "REF": columns[3],
                "ALT": columns[4],
            }
            rows = []
            for value in csq_value.split(","):
                parts = value.split("|")
                parts.extend([""] * (len(fields) - len(parts)))
                row = dict(zip(fields, parts))
                row.update(fixed)
                rows.append(row)
            yield fixed["record_id"], rows


def load_table(path, key):
    with path.open(newline="") as handle:
        return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}


def integer(value, default):
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def picker_key(row, priority, ranks):
    transcript = bare_transcript(row.get("Feature", ""))
    meta = priority.get(transcript, {})
    return (
        0 if integer(meta.get("mane_select"), 0) else 1,
        0 if integer(meta.get("mane_plus_clinical"), 0) else 1,
        0 if integer(meta.get("canonical"), 0) else 1,
        integer(meta.get("appris"), 100),
        integer(meta.get("tsl"), 100),
        0 if integer(meta.get("protein_coding"), 0) else 1,
        0 if integer(meta.get("ccds"), 0) else 1,
        consequence_rank(row, ranks),
        integer(meta.get("length"), 0),
        integer(meta.get("ensembl"), 1),
        integer(meta.get("refseq"), 1),
    )


def consequence_rank(row, ranks):
    return min((ranks.get(term, 1000) for term in row.get("Consequence", "").split("&")), default=1000)


def pick_record(rows, priority, ranks):
    """Return (selected row, per-gene picks in first-seen gene order)."""
    by_gene = {}
    for row in rows:
        by_gene.setdefault(row.get("Gene", ""), []).append(row)
    per_gene = [min(group, key=lambda r: picker_key(r, priority, ranks)) for group in by_gene.values()]
    selected = min(per_gene, key=lambda r: (consequence_rank(r, ranks), picker_key(r, priority, ranks)))
    return selected, per_gene


def consequence_terms(row):
    return set(filter(None, row.get("Consequence", "").split("&")))


def alternate_lof_rows(rows, selected):
    """Return protein-coding LoF consequences when the picked row is missense."""
    if "missense_variant" not in consequence_terms(selected):
        return []
    selected_transcript = bare_transcript(selected.get("Feature", ""))
    return [
        row for row in rows
        if bare_transcript(row.get("Feature", "")) != selected_transcript
        and row.get("BIOTYPE", "") == "protein_coding"
        and consequence_terms(row) & LOF_CONSEQUENCES
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fastvep", required=True, type=Path)
    parser.add_argument("--transcript-priority", required=True, type=Path)
    parser.add_argument("--consequence-ranks", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument(
        "--alternate-lof-output",
        type=Path,
        help=("Audit-only table of alternate-transcript LoF consequences for "
              "alleles whose picked consequence is missense"),
    )
    parser.add_argument(
        "--by-gene-output",
        type=Path,
        help="Optional table with one picked row per allele record and gene",
    )
    parser.add_argument("--vep-oracle", type=Path)
    args = parser.parse_args()

    priority = load_table(args.transcript_priority, "transcript_id")
    rank_rows = load_table(args.consequence_ranks, "consequence")
    ranks = {key: int(value["rank"]) for key, value in rank_rows.items()}

    fields = [
        "record_id", "CHROM", "POS", "REF", "ALT", "Feature", "Gene",
        "SYMBOL", "BIOTYPE", "Consequence", "EXON", "INTRON",
        "CDS_position", "Protein_position", "HGVS_OFFSET", "MANE_SELECT",
        "MANE_PLUS_CLINICAL", "CANONICAL", "TSL", "APPRIS", "CCDS",
    ]
    oracle = None
    if args.vep_oracle:
        oracle = {
            record_id: bare_transcript(rows[0].get("Feature", ""))
            for record_id, rows in iter_csq_records(args.vep_oracle)
        }

    record_count = 0
    alternate_lof_count = 0
    differences = []
    alternate_handle = (
        args.alternate_lof_output.open("w", newline="")
        if args.alternate_lof_output else None
    )
    by_gene_handle = args.by_gene_output.open("w", newline="") if args.by_gene_output else None
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        alternate_fields = fields + ["selected_Feature", "selected_Consequence"]
        alternate_writer = None
        if alternate_handle:
            alternate_writer = csv.DictWriter(
                alternate_handle, fieldnames=alternate_fields,
                delimiter="\t", lineterminator="\n",
            )
            alternate_writer.writeheader()
        by_gene_writer = None
        if by_gene_handle:
            by_gene_writer = csv.DictWriter(by_gene_handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
            by_gene_writer.writeheader()
        for record_id, rows in iter_csq_records(args.fastvep):
            row, per_gene = pick_record(rows, priority, ranks)
            writer.writerow({field: row.get(field, "") for field in fields})
            if by_gene_writer:
                for gene_row in per_gene:
                    by_gene_writer.writerow({field: gene_row.get(field, "") for field in fields})
            record_count += 1
            if alternate_writer:
                for alternate in alternate_lof_rows(rows, row):
                    output_row = {field: alternate.get(field, "") for field in fields}
                    output_row["selected_Feature"] = row.get("Feature", "")
                    output_row["selected_Consequence"] = row.get("Consequence", "")
                    alternate_writer.writerow(output_row)
                    alternate_lof_count += 1
            if oracle is not None:
                expected_transcript = oracle.get(record_id, "")
                actual_transcript = bare_transcript(row.get("Feature", ""))
                if actual_transcript != expected_transcript:
                    differences.append((record_id, expected_transcript, actual_transcript))

    if alternate_handle:
        alternate_handle.close()
    if by_gene_handle:
        by_gene_handle.close()
    print("records={:,}".format(record_count))
    if args.alternate_lof_output:
        print("alternate_lof_rows={:,}".format(alternate_lof_count))
    if args.vep_oracle:
        print(
            "transcript_match={:,}/{:,} ({:.1%})".format(
                record_count - len(differences), record_count,
                (record_count - len(differences)) / record_count,
            )
        )
        counts = Counter((expected, actual) for _, expected, actual in differences)
        for (expected, actual), count in counts.most_common(20):
            print("difference\t{}\t{}\t{}".format(count, expected, actual))
        mismatch_path = args.output.with_suffix(".transcript-mismatches.tsv")
        with mismatch_path.open("w") as handle:
            handle.write("record_id\tvep_transcript\tfastvep_picked_transcript\n")
            for row in differences:
                handle.write("\t".join(row) + "\n")
        print("transcript_mismatches={}".format(mismatch_path))


if __name__ == "__main__":
    main()
