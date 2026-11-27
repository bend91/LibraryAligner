#!/usr/bin/env bash
# Nanopore part-library pipeline: align reads to part variants and count
# per-part and per-combination frequencies.
#
# Usage:
#   ./pipeline.sh <reads.fa|fq|gz> <parts.fasta> <outdir> [align opts -- count opts]
#
# Examples:
#   ./pipeline.sh runs/demo.fastq.gz library.fasta results
#   ./pipeline.sh runs/demo.fastq.gz library.fasta results \
#       --min-identity 0.85 -- --min-parts 4 --combos combos.txt
#
# Options before "--" go to the alignment step; options after "--" go to the
# counting step. See README.md for all options.

set -euo pipefail

if [[ $# -lt 3 ]]; then
    sed -n '2,8p' "$0" | sed 's/^# \{0,1\}//'
    exit 1
fi

READS="$1"
PARTS="$2"
OUTDIR="$3"
shift 3

ALIGN_ARGS=()
COUNT_ARGS=()
current=ALIGN_ARGS
for arg in "$@"; do
    if [[ "$arg" == "--" ]]; then
        current=COUNT_ARGS
    else
        declare -n target="$current"
        target+=("$arg")
    fi
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OUTDIR"

command -v python3 >/dev/null || { echo "ERROR: python3 not found" >&2; exit 1; }
python3 -c "import mappy" 2>/dev/null || {
    echo "mappy not found; installing via pip..." >&2
    python3 -m pip install mappy >&2
}

for f in "$READS" "$PARTS"; do
    [[ -f "$f" ]] || { echo "ERROR: file not found: $f" >&2; exit 1; }
done

echo "==> [1/2] Aligning reads to part library"
python3 "$SCRIPT_DIR/scripts/align_reads.py" \
    "$READS" "$PARTS" "$OUTDIR/assignments.tsv" \
    --stats-json "$OUTDIR/alignment_stats.json" \
    ${ALIGN_ARGS[@]+"${ALIGN_ARGS[@]}"}

echo "==> [2/2] Counting frequencies"
python3 "$SCRIPT_DIR/scripts/count_frequencies.py" \
    "$OUTDIR/assignments.tsv" \
    --outdir "$OUTDIR/counts" \
    ${COUNT_ARGS[@]+"${COUNT_ARGS[@]}"}

echo "==> Done. See:"
echo "    $OUTDIR/counts/part_frequencies.csv"
echo "    $OUTDIR/counts/full_construct_frequencies.csv"
echo "    $OUTDIR/counts/pairwise_combinations.csv"
echo "    $OUTDIR/assignments.tsv (per-read calls)"
