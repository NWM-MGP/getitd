#!/usr/bin/env python3
"""Build a getITD reference sequence and annotation table for FLT3 exons 14-15.

Reproduces the approach in getITD's anno/log.txt (one row per reference
base with genomic, CDS and protein coordinates plus Kayser domain labels)
without ANNOVAR, for any UCSC genome build and an adjustable intronic
padding suitable for hybrid capture reads.

Transcript structure and sequence come from the UCSC REST API.

Outputs (named from --out-prefix):
    <prefix>_reference.txt  single-line sequence in FLT3 transcript
                            orientation, for getITD -reference
    <prefix>_anno.tsv       annotation table, for getITD -anno
"""
from __future__ import annotations

import argparse
import json
import urllib.request
from dataclasses import dataclass
from pathlib import Path

UCSC_API = "https://api.genome.ucsc.edu/getData"
CHROM = "chr13"
TRANSCRIPT = "NM_004119"  # FLT3 RefSeq transcript used by the original anno
FIRST_EXON = 14
LAST_EXON = 15
EXPECTED_FIRST_CDS_POS = 1705  # c. position of the first base of exon 14
EXTRA_ROWS = 2  # annotation rows beyond the reference's 3' end
SPLICE_SITE_BP = 2  # ANNOVAR's default splicing window

# Kayser domain boundaries by protein position, copied from anno/log.txt
DOMAINS: list[tuple[int, int, str]] = [
    (572, 578, "JMD_bindingMotif"),
    (579, 592, "JMD_switchMotif"),
    (593, 603, "JMD_zipperMotif"),
    (604, 609, "JMD_hingeRegion"),
    (610, 615, "TKD1_beta1Sheet"),
    (616, 623, "TKD1_nucleotideBindingLoop"),
    (624, 630, "TKD1_beta2sheet"),
    (631, 943, "TKD1_3primeOfBeta2Sheet"),
]

HEADER = ["amplicon_bp", "region", "chr13_bp", "transcript_bp", "protein_as"]
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


@dataclass(frozen=True)
class Transcript:
    """Transcript model in UCSC coordinates (0-based, half-open)."""

    strand: str
    cds_start: int
    cds_end: int
    exons: list[tuple[int, int]]  # (start, end), in transcript order


def fetch_json(endpoint: str, **params: str | int) -> dict:
    query = ";".join(f"{key}={value}" for key, value in params.items())
    url = f"{UCSC_API}/{endpoint}?{query}"
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)


def parse_coords(value: str | list[int]) -> list[int]:
    """UCSC returns exonStarts/exonEnds as '1,2,3,' strings."""
    if isinstance(value, list):
        return [int(x) for x in value]
    return [int(x) for x in value.rstrip(",").split(",")]


def fetch_transcript(build: str) -> Transcript:
    data = fetch_json("track", genome=build, track="refGene", chrom=CHROM)
    matches = [
        row for row in data["refGene"]
        if row["name"] == TRANSCRIPT and row["chrom"] == CHROM
    ]
    if len(matches) != 1:
        raise SystemExit(
            f"Expected 1 {TRANSCRIPT} record on {CHROM} in {build}, "
            f"found {len(matches)}"
        )
    row = matches[0]
    exons = list(zip(parse_coords(row["exonStarts"]), parse_coords(row["exonEnds"])))
    if row["strand"] == "-":
        exons.reverse()
    return Transcript(row["strand"], int(row["cdsStart"]), int(row["cdsEnd"]), exons)


def fetch_sequence(build: str, start: int, end: int) -> str:
    """Plus-strand sequence of [start, end), 0-based half-open."""
    data = fetch_json("sequence", genome=build, chrom=CHROM, start=start, end=end)
    return data["dna"].upper()


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def reference_window(tx: Transcript, padding_5p: int, padding_3p: int) -> tuple[int, int]:
    """Genomic [start, end) spanning the target exons plus padding.

    Padding is given in transcript orientation (5' = upstream of the first
    target exon, 3' = downstream of the last). On the minus strand the
    transcript's 5' end is at the higher genomic coordinate, so the two
    paddings swap genomic sides.
    """
    targets = tx.exons[FIRST_EXON - 1 : LAST_EXON]
    low = min(s for s, _ in targets)
    high = max(e for _, e in targets)
    if tx.strand == "+":
        return low - padding_5p, high + padding_3p
    return low - padding_3p, high + padding_5p


def transcript_order_positions(tx: Transcript, start: int, end: int) -> list[int]:
    """0-based genomic positions in transcript order.

    Includes EXTRA_ROWS positions past the 3' end of the window: getITD
    can annotate insert coordinates up to len(REF) + 2 (see getITD
    commits fc092c1 and 2a3d953, which hand-added these rows).
    """
    if tx.strand == "+":
        return list(range(start, end + EXTRA_ROWS))
    return list(range(end - 1, start - 1 - EXTRA_ROWS, -1))


def cds_positions(tx: Transcript) -> dict[int, int]:
    """Map 0-based genomic position -> 1-based c. position."""
    coding: list[int] = []
    for exon_start, exon_end in tx.exons:
        bases = range(exon_start, exon_end)
        if tx.strand == "-":
            bases = reversed(bases)
        coding.extend(p for p in bases if tx.cds_start <= p < tx.cds_end)
    return {pos: i for i, pos in enumerate(coding, start=1)}


def distance_to_exon(pos: int, exon: tuple[int, int]) -> int:
    exon_start, exon_end = exon
    if pos < exon_start:
        return exon_start - pos
    return pos - (exon_end - 1)


def region_label(tx: Transcript, pos: int) -> str:
    """exonN or intronN; intron bases within SPLICE_SITE_BP of an exon get
    _spliceDonor/_spliceAcceptor, matching ANNOVAR's 'splicing' calls."""
    for number, (exon_start, exon_end) in enumerate(tx.exons, start=1):
        if exon_start <= pos < exon_end:
            return f"exon{number}"
    for number, (first, second) in enumerate(zip(tx.exons, tx.exons[1:]), start=1):
        intron_start = min(first[1], second[1])
        intron_end = max(first[0], second[0])
        if intron_start <= pos < intron_end:
            if distance_to_exon(pos, first) <= SPLICE_SITE_BP:
                return f"intron{number}_spliceDonor"
            if distance_to_exon(pos, second) <= SPLICE_SITE_BP:
                return f"intron{number}_spliceAcceptor"
            return f"intron{number}"
    return "outside_transcript"


def domain_suffix(protein_pos: int) -> str:
    for low, high, name in DOMAINS:
        if low <= protein_pos <= high:
            return f"_{name}"
    return ""


def build_rows(tx: Transcript, start: int, end: int) -> list[list[str]]:
    cds = cds_positions(tx)
    rows: list[list[str]] = []
    positions = transcript_order_positions(tx, start, end)
    for amplicon_bp, pos in enumerate(positions, start=1):
        region = region_label(tx, pos)
        c_pos = cds.get(pos)
        if c_pos is None:
            transcript_bp = protein_as = "."
        else:
            protein = (c_pos - 1) // 3 + 1
            region += domain_suffix(protein)
            transcript_bp, protein_as = str(c_pos), str(protein)
        rows.append([str(amplicon_bp), region, str(pos + 1), transcript_bp, protein_as])
    return rows


def check_sanity(tx: Transcript, reference: str, rows: list[list[str]]) -> None:
    if len(tx.exons) < LAST_EXON:
        raise SystemExit(f"{TRANSCRIPT} has only {len(tx.exons)} exons")
    if len(rows) != len(reference) + EXTRA_ROWS:
        raise SystemExit(f"Annotation must have len(reference) + {EXTRA_ROWS} rows")
    exon_start, exon_end = tx.exons[FIRST_EXON - 1]
    first_exon_base = exon_end - 1 if tx.strand == "-" else exon_start
    first_cds = cds_positions(tx).get(first_exon_base)
    if first_cds != EXPECTED_FIRST_CDS_POS:
        raise SystemExit(
            f"Exon {FIRST_EXON} starts at c.{first_cds}, "
            f"expected c.{EXPECTED_FIRST_CDS_POS}; check the transcript model"
        )


def write_outputs(prefix: Path, reference: str, rows: list[list[str]]) -> None:
    prefix.parent.mkdir(parents=True, exist_ok=True)
    Path(f"{prefix}_reference.txt").write_text(reference + "\n")
    with open(f"{prefix}_anno.tsv", "w") as handle:
        for row in [HEADER, *rows]:
            handle.write("\t".join(row) + "\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--build", default="hg38",
        help="UCSC genome build name (default: hg38)",
    )
    parser.add_argument(
        "--padding", type=int, default=150,
        help="intronic bp added on both sides of exons 14-15; about one "
             "read length, or merged-read length if merging pairs (default: 150)",
    )
    parser.add_argument(
        "--padding-5p", type=int, default=None,
        help="intron 13 bp before exon 14, in transcript orientation "
             "(default: --padding)",
    )
    parser.add_argument(
        "--padding-3p", type=int, default=None,
        help="intron 15 bp after exon 15, in transcript orientation "
             "(default: --padding)",
    )
    parser.add_argument(
        "--out-prefix", type=Path, default=None,
        help="output path prefix (default: flt3_<build>_pad<5p>-<3p>)",
    )
    args = parser.parse_args()
    if args.padding_5p is None:
        args.padding_5p = args.padding
    if args.padding_3p is None:
        args.padding_3p = args.padding
    if args.padding_5p < 0 or args.padding_3p < 0:
        parser.error("padding must be >= 0")
    if args.out_prefix is None:
        args.out_prefix = Path(
            f"flt3_{args.build}_pad{args.padding_5p}-{args.padding_3p}"
        )
    return args


def main() -> None:
    args = parse_args()
    tx = fetch_transcript(args.build)
    start, end = reference_window(tx, args.padding_5p, args.padding_3p)
    plus_strand = fetch_sequence(args.build, start, end)
    reference = plus_strand if tx.strand == "+" else reverse_complement(plus_strand)
    rows = build_rows(tx, start, end)
    check_sanity(tx, reference, rows)
    write_outputs(args.out_prefix, reference, rows)
    print(
        f"{args.build} {CHROM}:{start + 1}-{end} ({tx.strand} strand), "
        f"{len(reference)} bp reference, {len(rows)} annotation rows "
        f"-> {args.out_prefix}_reference.txt, {args.out_prefix}_anno.tsv"
    )


if __name__ == "__main__":
    main()
