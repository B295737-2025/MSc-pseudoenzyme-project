#!/usr/bin/env python3
"""Score the CPSF73 catalytic-network-equivalent sites in all final v2 pseudos.

This script reads the existing final combined MSA and sequence mapping only. It
does not run alignment, trimming, phylogeny, or similarity-search software.
"""

from __future__ import annotations

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
RESULT = ROOT / "results/final_phylogeny/v2"
MSA = RESULT / "final_curated_overall_v2.mafft.fasta"
MAPPING = ROOT / "data/metadata/final_curated_sequence_mapping_v2.tsv"
SUMMARY_OUT = RESULT / "final_pseudo_catalytic_network_scores_v2.tsv"
LONG_OUT = RESULT / "final_pseudo_catalytic_network_long_v2.tsv"

REFERENCE_ORIGINAL_ID = "Q9UKF6"
SITES = [
    ("H71", 71, "H"),
    ("H73", 73, "H"),
    ("D75", 75, "D"),
    ("H76", 76, "H"),
    ("H158", 158, "H"),
    ("D179", 179, "D"),
    ("E204", 204, "E"),
    ("H396", 396, "H"),
    ("H418", 418, "H"),
]
EXPECTED_PATTERN = "HHDHHDEHH"
GAPS = {"-", "."}
STATUSES = [
    "poor_alignment_or_fragment",
    "complete_catalytic_signature",
    "partial_catalytic_signature",
    "disrupted_catalytic_signature",
]

SUMMARY_FIELDS = [
    "analysis_id",
    "original_id",
    "species_full",
    "H71",
    "H73",
    "D75",
    "H76",
    "H158",
    "D179",
    "E204",
    "H396",
    "H418",
    "pattern",
    "exact_match_count",
    "conservative_match_count",
    "gap_count",
    "network_status",
    "notes",
]

LONG_FIELDS = [
    "analysis_id",
    "original_id",
    "species_full",
    "reference_analysis_id",
    "reference_original_id",
    "site",
    "reference_position",
    "expected_residue",
    "msa_column_1based",
    "observed_residue",
    "exact_match",
    "conservative_match",
    "gap_at_site",
    "network_status",
    "notes",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, delimiter="\t", fieldnames=fields, lineterminator="\n", extrasaction="raise"
        )
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                if current in records:
                    raise ValueError(f"Duplicate FASTA ID: {current}")
                records[current] = []
            elif current is None:
                raise ValueError("Sequence content occurs before the first FASTA header")
            else:
                records[current].append("".join(line.split()).upper())
    output = {key: "".join(value) for key, value in records.items()}
    if not output:
        raise ValueError("No MSA records found")
    lengths = {len(sequence) for sequence in output.values()}
    if len(lengths) != 1:
        raise ValueError(f"MSA records have unequal lengths: {sorted(lengths)}")
    return output


def reference_columns(sequence: str) -> tuple[dict[str, int], str]:
    wanted = {position: (label, expected) for label, position, expected in SITES}
    columns: dict[str, int] = {}
    observed_reference: dict[str, str] = {}
    ungapped_position = 0
    for column, residue in enumerate(sequence):
        if residue in GAPS:
            continue
        ungapped_position += 1
        if ungapped_position in wanted:
            label, _ = wanted[ungapped_position]
            columns[label] = column
            observed_reference[label] = residue
    missing = [label for label, _, _ in SITES if label not in columns]
    if missing:
        raise ValueError("Reference sites not mapped: " + ", ".join(missing))
    pattern = "".join(observed_reference[label] for label, _, _ in SITES)
    if pattern != EXPECTED_PATTERN:
        raise ValueError(
            f"Reference nine-site pattern mismatch: expected {EXPECTED_PATTERN}, observed {pattern}"
        )
    return columns, pattern


def conservative_compatible(observed: str, expected: str) -> bool:
    if observed in GAPS:
        return False
    if expected == "H":
        return observed == "H"
    if expected in {"D", "E"}:
        return observed in {"D", "E"}
    return observed == expected


def classify(exact: int, conservative: int, gaps: int) -> str:
    if gaps >= 3:
        return "poor_alignment_or_fragment"
    if conservative == 9 and exact >= 7:
        return "complete_catalytic_signature"
    if conservative >= 5:
        return "partial_catalytic_signature"
    return "disrupted_catalytic_signature"


def main() -> int:
    if SUMMARY_OUT.exists() or LONG_OUT.exists():
        existing = [str(path) for path in (SUMMARY_OUT, LONG_OUT) if path.exists()]
        raise FileExistsError("Refusing to overwrite existing outputs: " + ", ".join(existing))
    for path in (MSA, MAPPING):
        if not path.exists():
            raise FileNotFoundError(f"Missing required input: {path}")

    source_hashes = {MSA: sha256(MSA), MAPPING: sha256(MAPPING)}
    alignment = read_fasta(MSA)
    mapping_rows = read_tsv(MAPPING)
    if len(mapping_rows) != len({row["analysis_id"] for row in mapping_rows}):
        raise ValueError("Mapping table contains duplicate analysis_id values")
    mapping = {row["analysis_id"]: row for row in mapping_rows}
    if set(mapping) != set(alignment):
        raise ValueError(
            "MSA/mapping ID mismatch: "
            f"missing_in_mapping={sorted(set(alignment) - set(mapping))}; "
            f"missing_in_msa={sorted(set(mapping) - set(alignment))}"
        )

    pseudo_rows = [row for row in mapping_rows if row["branch"].strip().lower() == "pseudo"]
    if len(pseudo_rows) != 42:
        raise ValueError(f"Expected exactly 42 pseudo mapping rows, found {len(pseudo_rows)}")
    pseudo_ids = [row["analysis_id"] for row in pseudo_rows]
    if len(pseudo_ids) != len(set(pseudo_ids)):
        raise ValueError("Pseudo mapping rows contain duplicate analysis_id values")

    reference_matches = [
        row for row in mapping_rows
        if row["original_id"] == REFERENCE_ORIGINAL_ID
        and row["branch"].strip().lower() == "active"
    ]
    if len(reference_matches) != 1:
        raise ValueError(
            f"Expected one active reference with original_id={REFERENCE_ORIGINAL_ID}; "
            f"found {len(reference_matches)}"
        )
    reference_analysis_id = reference_matches[0]["analysis_id"]
    columns, reference_pattern = reference_columns(alignment[reference_analysis_id])

    summary_rows: list[dict[str, object]] = []
    long_rows: list[dict[str, object]] = []
    status_counts: Counter[str] = Counter()
    site_counts: dict[str, Counter[str]] = defaultdict(Counter)

    for meta in pseudo_rows:
        analysis_id = meta["analysis_id"]
        sequence = alignment[analysis_id]
        residues = {
            label: sequence[columns[label]] for label, _, _ in SITES
        }
        exact = sum(residues[label] == expected for label, _, expected in SITES)
        conservative = sum(
            conservative_compatible(residues[label], expected)
            for label, _, expected in SITES
        )
        gaps = sum(residues[label] in GAPS for label, _, _ in SITES)
        status = classify(exact, conservative, gaps)
        status_counts[status] += 1
        pattern = "".join(residues[label] for label, _, _ in SITES)
        notes = (
            "One or more target columns are gaps; gaps indicate alignment/fragment uncertainty "
            "and are not interpreted as true residue loss."
            if gaps
            else "Catalytic-equivalent pattern only; not standalone evidence of activity or orthology."
        )
        summary_rows.append({
            "analysis_id": analysis_id,
            "original_id": meta["original_id"],
            "species_full": meta["species_full"],
            **residues,
            "pattern": pattern,
            "exact_match_count": exact,
            "conservative_match_count": conservative,
            "gap_count": gaps,
            "network_status": status,
            "notes": notes,
        })
        for label, position, expected in SITES:
            observed = residues[label]
            exact_match = observed == expected
            conservative_match = conservative_compatible(observed, expected)
            is_gap = observed in GAPS
            site_counts[label]["exact"] += int(exact_match)
            site_counts[label]["conservative"] += int(conservative_match)
            site_counts[label]["gap"] += int(is_gap)
            long_rows.append({
                "analysis_id": analysis_id,
                "original_id": meta["original_id"],
                "species_full": meta["species_full"],
                "reference_analysis_id": reference_analysis_id,
                "reference_original_id": REFERENCE_ORIGINAL_ID,
                "site": label,
                "reference_position": position,
                "expected_residue": expected,
                "msa_column_1based": columns[label] + 1,
                "observed_residue": observed,
                "exact_match": "yes" if exact_match else "no",
                "conservative_match": "yes" if conservative_match else "no",
                "gap_at_site": "yes" if is_gap else "no",
                "network_status": status,
                "notes": (
                    "Gap is alignment/fragment uncertainty; not interpreted as true residue loss."
                    if is_gap else
                    "D/E interchange is the only non-exact conservative category; expected H requires H."
                ),
            })

    if len(summary_rows) != 42:
        raise ValueError(f"Summary pre-write row count is {len(summary_rows)}, expected 42")
    if len(long_rows) != 42 * 9:
        raise ValueError(f"Long pre-write row count is {len(long_rows)}, expected 378")
    if len({row["analysis_id"] for row in summary_rows}) != 42:
        raise ValueError("Summary analysis_id values are not unique")

    write_tsv(SUMMARY_OUT, SUMMARY_FIELDS, summary_rows)
    write_tsv(LONG_OUT, LONG_FIELDS, long_rows)

    summary_check = read_tsv(SUMMARY_OUT)
    long_check = read_tsv(LONG_OUT)
    if len(summary_check) != 42 or len(long_check) != 378:
        raise ValueError(
            f"Post-write row-count QC failed: summary={len(summary_check)}, long={len(long_check)}"
        )
    if len({row["analysis_id"] for row in summary_check}) != 42:
        raise ValueError("Post-write summary analysis_id uniqueness QC failed")
    if any(sha256(path) != digest for path, digest in source_hashes.items()):
        raise ValueError("An input MSA or mapping SHA-256 changed")

    print(f"reference_analysis_id\t{reference_analysis_id}")
    print(f"reference_original_id\t{REFERENCE_ORIGINAL_ID}")
    print(f"reference_pattern\t{reference_pattern}")
    print(
        "reference_columns_1based\t"
        + ",".join(f"{label}:{columns[label] + 1}" for label, _, _ in SITES)
    )
    print(f"pseudo_sequences\t{len(summary_rows)}")
    print(f"summary_rows\t{len(summary_check)}")
    print(f"long_rows\t{len(long_check)}")
    for status in STATUSES:
        print(f"network_status\t{status}\t{status_counts[status]}")
    for label, _, _ in SITES:
        counts = site_counts[label]
        print(
            f"site_counts\t{label}\texact={counts['exact']}\t"
            f"conservative={counts['conservative']}\tgap={counts['gap']}"
        )
    print(f"msa_sha256_unchanged\t{sha256(MSA) == source_hashes[MSA]}")
    print(f"mapping_sha256_unchanged\t{sha256(MAPPING) == source_hashes[MAPPING]}")
    print(f"summary_output\t{SUMMARY_OUT}")
    print(f"long_output\t{LONG_OUT}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (FileExistsError, FileNotFoundError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(2)
