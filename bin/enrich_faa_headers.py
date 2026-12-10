#!/usr/bin/env python3
"""Append informative eggNOG annotations to protein FASTA headers."""
import argparse
import csv
import re
import sys


UNINFORMATIVE = {
    "",
    "-",
    "na",
    "n/a",
    "none",
    "null",
    "unknown",
    "uncharacterized",
    "uncharacterised",
    "hypothetical",
    "hypothetical protein",
    "unnamed protein",
}


def informative(value):
    """Return a normalized value unless it is null, empty, or uninformative."""
    value = re.sub(r"\s+", " ", (value or "").strip())
    return "" if value.lower() in UNINFORMATIVE else value


def first_og(value):
    """Return the leftmost OG name from an eggNOG_OGs list."""
    value = informative(value)
    if not value:
        return ""
    return informative(value.split(",", 1)[0].split("@", 1)[0])


def read_annotations(path):
    annotations = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"gene_id", "Description", "Preferred_name", "eggNOG_OGs"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: {path} lacks column(s): {', '.join(sorted(missing))}")
        for row in reader:
            gene_id = (row.get("gene_id") or "").strip()
            if gene_id:
                annotations[gene_id] = (
                    informative(row.get("Description")),
                    informative(row.get("Preferred_name")),
                    first_og(row.get("eggNOG_OGs")),
                )
    return annotations


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("faa")
    parser.add_argument("annotations")
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()

    annotations = read_annotations(args.annotations)
    enriched = tagged = 0
    with open(args.faa) as source, open(args.output, "w") as destination:
        for line in source:
            if not line.startswith(">"):
                destination.write(line)
                continue

            enriched += 1
            header = line.rstrip("\r\n")
            gene_id = header[1:].split(None, 1)[0]
            function, name, og = annotations.get(gene_id, ("", "", ""))
            tags = []
            if function:
                tags.append(f"function={function}")
            if name:
                tags.append(f"name={name}")
            if og:
                tags.append(f"eggnog={og}")
            if tags:
                header += " " + " ".join(tags)
                tagged += 1
            destination.write(header + "\n")

    print(f"{args.faa}: {tagged}/{enriched} headers enriched", file=sys.stderr)


if __name__ == "__main__":
    main()
