#!/usr/bin/env python3
"""Generate synthetic test data: a part library and Nanopore-like reads.

Creates library.fasta with parts Part1(A,B), Part2(A,B,C), Part3(A,B),
Part4(A,B,C), Part5(A,B), samples true combinations at known frequencies,
and emits full-length noisy reads (subs/indels), partial reads, and junk
reads. Writes truth.tsv with the true combination of every simulated read.
"""

import argparse
import random

RNG = random.Random(42)
BASES = "ACGT"
VARIANT_SIZES = {"Part1": 600, "Part2": 450, "Part3": 700, "Part4": 500, "Part5": 650}
VARIANTS = {
    "Part1": ["A", "B"],
    "Part2": ["A", "B", "C"],
    "Part3": ["A", "B"],
    "Part4": ["A", "B", "C"],
    "Part5": ["A", "B"],
}
COMBO_WEIGHTS = {
    "A-A-A-A-A": 40, "A-B-A-B-A": 25, "B-A-B-C-B": 15, "B-B-A-C-A": 10,
    "A-A-B-B-B": 6, "B-C-A-B-A": 3, "A-C-B-A-B": 1,
}


def random_seq(n):
    return "".join(RNG.choice(BASES) for _ in range(n))


def mutate(seq, rate=0.05):
    out = []
    for b in seq:
        r = RNG.random()
        if r < rate * 0.85:
            out.append(RNG.choice([c for c in BASES if c != b]))
        elif r < rate * 0.95:
            continue
        elif r < rate:
            out.append(b)
            out.append(RNG.choice(BASES))
        else:
            out.append(b)
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--n-reads", type=int, default=2000)
    args = ap.parse_args()

    part_seqs = {}
    with open(f"{args.outdir}/library.fasta", "w") as lib:
        for part, sizes in VARIANT_SIZES.items():
            ref = random_seq(sizes)
            for i, v in enumerate(VARIANTS[part]):
                # variants: v1 = ref, others carry real divergent mutations
                seq = ref if i == 0 else mutate(ref, rate=0.12)
                part_seqs[f"{part}{v}"] = seq
                lib.write(f">{part}{v} synthetic\n")
                for j in range(0, len(seq), 80):
                    lib.write(seq[j:j + 80] + "\n")

    combos = list(COMBO_WEIGHTS)
    weights = [COMBO_WEIGHTS[c] for c in combos]
    with open(f"{args.outdir}/reads.fastq", "w") as fq, \
         open(f"{args.outdir}/truth.tsv", "w") as truth:
        truth.write("read_id\ttrue_combo\ttype\n")
        for i in range(args.n_reads):
            r = RNG.random()
            if r < 0.05:
                combo = None
                kind = "junk"
                seq = random_seq(RNG.randint(800, 3000))
            elif r < 0.15:
                kind = "partial"
                combo = RNG.choices(combos, weights)[0]
                start = RNG.randint(0, 4)
                stop = start + RNG.randint(1, 4)
                parts = list(zip(VARIANT_SIZES, combo.split("-")))[start:stop]
                seq = "".join(part_seqs[f"{p}{v}"] for p, v in parts)
            else:
                kind = "full"
                combo = RNG.choices(combos, weights)[0]
                seq = "".join(part_seqs[f"{p}{v}"]
                              for p, v in zip(VARIANT_SIZES, combo.split("-")))
            if kind != "junk":
                seq = mutate(seq)
            if RNG.random() < 0.3:  # truncate some reads like real ONT data
                seq = seq[:RNG.randint(int(len(seq) * 0.55), len(seq))]
            fq.write(f"@read_{i:05d}\n{seq}\n+\n{'I' * len(seq)}\n")
            truth.write(f"read_{i:05d}\t{combo or '-'}\t{kind}\n")

    with open(f"{args.outdir}/combos.txt", "w") as fh:
        fh.write("Part1,Part3,Part5\nPart2,Part4\n")
    print(f"wrote library.fasta, reads.fastq ({args.n_reads} reads), "
          f"truth.tsv, combos.txt to {args.outdir}")


if __name__ == "__main__":
    main()
