# Nanopore Part-Library Pipeline

Counts the frequency of each **part variant** and each **part combination** in
Nanopore long-read sequencing data, given a reference library of defined parts.

For a library where constructs are always assembled in a fixed order, e.g.

```
Part1A-Part2A-Part3B-Part4C-Part5A
```

the pipeline tells you:

- how often each variant of each part occurs (`Part1A` vs `Part1B`, ...),
- how often each **full construct combination** occurs
  (`Part1A>Part2A>Part3B>Part4C>Part5A`),
- how often any **subset combinations** occur (all pairs by default, plus any
  custom combinations you specify, e.g. `Part1,Part3,Part5`).

## How it works

1. Reads are aligned with [minimap2](https://github.com/lh3/minimap2) in ONT
   mode (via its Python bindings `mappy`) against a reference FASTA containing
   every part **variant** as a separate sequence.
2. For each read, every part whose alignment passes identity + coverage
   thresholds is called. A read therefore yields a combination like
   `Part1=A, Part2=A, Part3=B, ...` (missing parts are allowed for truncated
   reads).
3. Frequencies are tallied from the per-read calls.

## Requirements

- Python 3.8+
- `mappy` (installed automatically by `pipeline.sh` if missing:
  `pip install mappy`)

## Reference library format

Each header's first token must be `<PartName><Index><Variant>`, e.g.

```
>Part1A
ACGT...
>Part1B
ACGT...
>Part2A
ACGT...
```

- The digits at the end of the part name (`Part1`, `Part2`, ...) define the
  fixed part order. If your names don't sort unambiguously this way, pass the
  order explicitly with `--order Part1,Part2,Part3,Part4,Part5`.
- Variants can be any suffix: `A`, `B`, `2`, `short`, etc.
- Reverse-complemented or truncated reads are handled by the aligner.

## Usage

```bash
./pipeline.sh <reads.fa|fq|.gz> <parts.fasta> <outdir> [align options -- count options]
```

```bash
# basic run
./pipeline.sh runs/demo.fastq.gz library.fasta results

# stricter alignment, count only reads covering >=4 parts, custom combos
./pipeline.sh runs/demo.fastq.gz library.fasta results \
    --min-identity 0.85 -- --min-parts 4 --combos combos.txt
```

`combos.txt` lists custom combinations, one per line:

```
Part1,Part3,Part5
Part2,Part4
```

### Options

Alignment (before `--`):

| Option | Default | Meaning |
|---|---|---|
| `--order` | from names | Comma-separated part order |
| `--min-identity` | 0.80 | Min alignment identity to accept a part call |
| `--min-coverage` | 0.80 | Min fraction of the part that must align |
| `--min-mapq` | 5 | Min mapping quality |

Counting (after `--`):

| Option | Default | Meaning |
|---|---|---|
| `--min-parts` | 1 | Min parts a read must call to count as assigned |
| `--combos` | — | File of custom combination definitions |

You can also run the stages directly:

```bash
python3 scripts/align_reads.py reads.fastq library.fasta assignments.tsv --stats-json stats.json
python3 scripts/count_frequencies.py assignments.tsv --outdir counts --combos combos.txt
```

## Output

```
results/
├── assignments.tsv                     one row per read: variant per part
├── alignment_stats.json                read/assignment summary
└── counts/
    ├── part_frequencies.csv            count + frequency per part variant
    ├── full_construct_frequencies.csv  complete Part1..PartN combos
    ├── pairwise_combinations.csv       every variant pair (Part1×Part2, ...)
    ├── custom_combinations.csv         combos from --combos, if given
    └── unassigned_reads.txt            reads with no/few accepted calls
```

Combination strings use `>` as the separator in construct order, e.g.
`Part1A>Part2A>Part3B>Part4C>Part5A`. Frequencies in
`full_construct_frequencies.csv` are relative to reads with a full-construct
call; pairwise frequencies are relative to reads where both parts were called.

## Test

Generates a synthetic library (12 variants) and 2000 noisy Nanopore-like reads
with known ground truth, then verifies the pipeline recovers every assignment:

```bash
mkdir -p test/data && python3 test/make_test_data.py --outdir test/data
./pipeline.sh test/data/reads.fastq test/data/library.fasta test/results \
    -- --combos test/data/combos.txt
```

On the simulated data the pipeline assigns 100% of reads correctly and
reproduces the spiked-in combination frequencies.
