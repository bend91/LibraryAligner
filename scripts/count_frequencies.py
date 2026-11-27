#!/usr/bin/env python3
"""Compute part and part-combination frequencies from per-read assignments.

Input is the TSV produced by align_reads.py. Outputs (in --outdir):

  part_frequencies.csv        per part position: count and frequency of each
                              variant, plus reads with no accepted call
  full_construct_frequencies.csv
                              frequencies of complete Part1-...-PartN combos
  pairwise_combinations.csv   frequencies of every variant pair across all
                              part-position pairs (reads where both are called)
  custom_combinations.csv     frequencies of combos listed in --combos
  unassigned_reads.txt        read ids with fewer than --min-parts calls

Combinations are always reported in construct order (e.g. Part1A>Part3B).
"""

import argparse
import csv
import itertools
import re
import sys
from collections import Counter, defaultdict


def read_assignments(tsv_path):
    with open(tsv_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        part_order = [c for c in reader.fieldnames
                      if c not in ("read_id", "read_length", "n_parts_called",
                                   "full_construct")]
        rows = list(reader)
    return part_order, rows


def fmt_combo(calls, parts):
    return ">".join(f"{p}{calls[p]}" for p in parts)


def write_freq_csv(path, counter, total, header_extra=()):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(list(header_extra) + ["combination", "count", "frequency"])
        for combo, count in sorted(counter.items(), key=lambda kv: (-kv[1], kv[0])):
            w.writerow(list(header_extra) + [combo, count,
                                             f"{count / total:.6f}" if total else ""])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("assignments_tsv", help="TSV from align_reads.py")
    ap.add_argument("--outdir", default="counts", help="Output directory (default: counts)")
    ap.add_argument("--min-parts", type=int, default=1,
                    help="Min called parts for a read to count as assigned (default 1)")
    ap.add_argument("--combos", default=None,
                    help="Optional file of custom combinations, one per line, "
                         "comma-separated part names, e.g. 'Part1,Part3,Part5'")
    args = ap.parse_args()

    part_order, rows = read_assignments(args.assignments_tsv)
    if not part_order:
        sys.exit("ERROR: no part columns found in assignments TSV")

    per_part = {p: Counter() for p in part_order}
    full = Counter()
    pairwise = {}
    custom = Counter()
    unassigned = []
    n_rows = 0

    for pair in itertools.combinations(range(len(part_order)), 2):
        pairwise[pair] = Counter()

    if args.combos:
        with open(args.combos) as fh:
            combo_specs = []
            for line in fh:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                names = [x.strip() for x in line.split(",") if x.strip()]
                bad = [n for n in names if n not in part_order]
                if bad:
                    sys.exit(f"ERROR: --combos lists unknown parts: {', '.join(bad)}")
                combo_specs.append(names)
    else:
        combo_specs = []

    for row in rows:
        n_rows += 1
        calls = {p: row[p] for p in part_order if row[p] != "."}
        for p, v in calls.items():
            per_part[p][v] += 1
        if len(calls) < args.min_parts:
            unassigned.append(row["read_id"])
            continue
        if len(calls) == len(part_order):
            full[fmt_combo(calls, part_order)] += 1
        for pair in pairwise:
            pa, pb = part_order[pair[0]], part_order[pair[1]]
            if pa in calls and pb in calls:
                pairwise[pair][f"{pa}{calls[pa]}>{pb}{calls[pb]}"] += 1
        for names in combo_specs:
            if all(n in calls for n in names):
                custom[fmt_combo(calls, names)] += 1

    import os
    os.makedirs(args.outdir, exist_ok=True)

    with open(f"{args.outdir}/part_frequencies.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["part", "variant", "count", "frequency",
                    "reads_with_no_call"])
        for p in part_order:
            called = sum(per_part[p].values())
            no_call = n_rows - called
            for v, count in sorted(per_part[p].items(),
                                   key=lambda kv: (-kv[1], kv[0])):
                w.writerow([p, v, count, f"{count / called:.6f}" if called else ""])
            w.writerow([p, ".", "", "", no_call])

    write_freq_csv(f"{args.outdir}/full_construct_frequencies.csv", full,
                   sum(full.values()))
    with open(f"{args.outdir}/pairwise_combinations.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["part_a", "part_b", "combination", "count", "frequency",
                    "reads_with_both_called"])
        for pair in sorted(pairwise):
            pa, pb = part_order[pair[0]], part_order[pair[1]]
            both = sum(pairwise[pair].values())
            for combo, count in sorted(pairwise[pair].items(),
                                       key=lambda kv: (-kv[1], kv[0])):
                w.writerow([pa, pb, combo, count,
                            f"{count / both:.6f}" if both else "", both])

    if combo_specs:
        total_custom = sum(custom.values())
        with open(f"{args.outdir}/custom_combinations.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["parts", "combination", "count", "frequency"])
            for combo, count in sorted(custom.items(), key=lambda kv: (-kv[1], kv[0])):
                part_names = combo.split(">")
                names = [re.match(r"^(.*?\d+)", n).group(1) for n in part_names]
                w.writerow([",".join(names), combo, count,
                            f"{count / total_custom:.6f}" if total_custom else ""])

    with open(f"{args.outdir}/unassigned_reads.txt", "w") as fh:
        fh.write("\n".join(unassigned) + ("\n" if unassigned else ""))

    print(f"[count_frequencies] {n_rows} reads: "
          f"{sum(full.values())} full-construct, "
          f"{len(unassigned)} below --min-parts={args.min_parts}; "
          f"results in {args.outdir}/", file=sys.stderr)


if __name__ == "__main__":
    main()
