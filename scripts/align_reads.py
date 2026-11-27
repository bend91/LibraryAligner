#!/usr/bin/env python3
"""Align Nanopore reads against a part library and assign part variants per read.

Reads (FASTA or FASTQ, gzipped OK) are mapped with mappy (minimap2) onto every
part variant sequence in the reference FASTA. Each read receives one variant
call per part position (or '.' if no alignment passes the thresholds), based
on alignment identity and fraction of the part covered.

Part naming convention in the reference FASTA: the first token of each header
must be <PartName><Index><Variant>, e.g.  >Part1A   >Part2B   >Part10C
"PartName" may be any alphanumeric word; <Index> is the digits at the end of
the part name and defines the fixed order of parts in the construct.

Output: a TSV with one row per read, one column per part, plus summary flags.
"""

import argparse
import gzip
import io
import json
import re
import sys
from collections import defaultdict

try:
    import mappy
except ImportError:
    sys.exit("mappy is required: pip install mappy (https://github.com/lh3/minimap2)")

HEADER_RE = re.compile(r"^(?P<name>.+?)(?P<index>\d+)(?P<variant>\S+)")
HARD_MAX_PARTS = 200


def open_maybe_gzip(path):
    with open(path, "rb") as probe:
        magic = probe.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def read_fasta(path):
    name, chunks = None, []
    with open_maybe_gzip(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks).upper()


def read_fastx(path):
    with open_maybe_gzip(path) as fh:
        name, seq = None, []
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">") or line.startswith("@"):
                if name is not None:
                    yield name, "".join(seq).upper()
                name, seq = line[1:].split()[0], []
            elif not line.startswith("+"):
                seq.append(line.strip())
        if name is not None:
            yield name, "".join(seq).upper()


def load_parts(fasta_path):
    parts = {}
    for header, seq in read_fasta(fasta_path):
        m = HEADER_RE.match(header)
        if not m or not m.group("variant"):
            sys.exit(
                f"ERROR: header '{header}' does not match <PartName><Index><Variant> "
                f"(e.g. Part1A). Rename the part or fix the header."
            )
        part = m.group("name") + m.group("index")
        variant = m.group("variant")
        if part in parts and variant in parts[part]:
            sys.exit(f"ERROR: duplicate part/variant '{part}{variant}' in reference")
        parts.setdefault(part, {})[variant] = seq
    if not parts:
        sys.exit("ERROR: no sequences parsed from reference FASTA")
    return parts


def resolve_order(parts, order_arg):
    if order_arg:
        order = [p.strip() for p in order_arg.split(",") if p.strip()]
        unknown = [p for p in order if p not in parts]
        if unknown:
            sys.exit(f"ERROR: --order lists unknown parts: {', '.join(unknown)}")
        missing = sorted(set(parts) - set(order))
        if missing:
            sys.exit(f"ERROR: --order omits parts found in FASTA: {', '.join(missing)}")
        return order
    def idx(part):
        m = re.search(r"(\d+)$", part)
        return int(m.group(1)) if m else -1
    order = sorted(parts, key=idx)
    idxs = [idx(p) for p in order]
    if len(set(idxs)) != len(idxs) or -1 in idxs:
        sys.exit(
            "ERROR: could not infer a unique part order from names "
            f"({', '.join(order)}). Pass --order Part1,Part2,... explicitly."
        )
    return order


def alignment_score(aln):
    ident = aln.mlen / aln.blen if aln.blen else 0.0
    return ident


def assign_read(seq, aligner, part_order, part_of, part_lengths, min_identity, min_coverage, min_mapq):
    calls = {}
    for aln in aligner.map(seq):
        if not aln.is_primary or aln.mapq < min_mapq or aln.blen == 0:
            continue
        identity = aln.mlen / aln.blen
        ref_name = aln.ctg
        coverage = (aln.r_en - aln.r_st) / part_lengths[ref_name]
        if identity < min_identity or coverage < min_coverage:
            continue
        part = part_of[ref_name]
        variant = ref_name[len(part):]
        score = (identity, coverage)
        if part not in calls or score > calls[part][0]:
            calls[part] = (score, variant)
    return {p: calls[p][1] for p in part_order if p in calls}, calls


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("reads", help="Nanopore reads (FASTA/FASTQ, plain or .gz)")
    ap.add_argument("parts_fasta", help="Reference FASTA of part variants")
    ap.add_argument("out_tsv", help="Output TSV of per-read part assignments")
    ap.add_argument("--order", default=None,
                    help="Comma-separated part names in construct order "
                         "(default: inferred from trailing digits in names)")
    ap.add_argument("--min-identity", type=float, default=0.80,
                    help="Min alignment identity to accept a part call (default 0.80)")
    ap.add_argument("--min-coverage", type=float, default=0.80,
                    help="Min fraction of the part that must align (default 0.80)")
    ap.add_argument("--min-mapq", type=int, default=5,
                    help="Min mapping quality (default 5)")
    ap.add_argument("--stats-json", default=None,
                    help="Optional path for run statistics in JSON")
    args = ap.parse_args()

    parts = load_parts(args.parts_fasta)
    order = resolve_order(parts, args.order)
    part_of = {f"{p}{v}": p for p in order for v in parts[p]}
    part_lengths = {f"{p}{v}": len(s) for p in order for v, s in parts[p].items()}
    n_variants = sum(len(v) for v in parts.values())
    if len(order) > HARD_MAX_PARTS:
        sys.exit(f"ERROR: {len(order)} parts is more than the supported {HARD_MAX_PARTS}")

    aligner = mappy.Aligner(args.parts_fasta, preset="map-ont", best_n=10)
    if not aligner:
        sys.exit(f"ERROR: failed to build minimap2 index from {args.parts_fasta}")

    n_reads = n_assigned_any = n_full = 0
    len_dist = []
    with open(args.out_tsv, "w") as out:
        out.write("read_id\tread_length\t" + "\t".join(order) +
                  "\tn_parts_called\tfull_construct\n")
        for rid, seq in read_fastx(args.reads):
            n_reads += 1
            len_dist.append(len(seq))
            calls, _ = assign_read(seq, aligner, order, part_of, part_lengths,
                                   args.min_identity, args.min_coverage, args.min_mapq)
            n_assigned_any += bool(calls)
            is_full = len(calls) == len(order)
            n_full += is_full
            out.write("\t".join([rid, str(len(seq))] +
                                [calls.get(p, ".") for p in order] +
                                [str(len(calls)), "1" if is_full else "0"]) + "\n")

    if args.stats_json:
        stats = {
            "reads": n_reads,
            "reads_with_any_part_call": n_assigned_any,
            "reads_with_full_construct": n_full,
            "parts_in_order": order,
            "variants_per_part": {p: len(parts[p]) for p in order},
            "reference_variant_sequences": n_variants,
        }
        with open(args.stats_json, "w") as fh:
            json.dump(stats, fh, indent=2)
    print(f"[align_reads] {n_reads} reads -> {args.out_tsv} "
          f"({n_assigned_any} with >=1 part call, {n_full} full-construct)",
          file=sys.stderr)


if __name__ == "__main__":
    main()
