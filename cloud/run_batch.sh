#!/usr/bin/env bash
# Assemble one batch of the pilot on this machine and export its graphs.
#
#   cloud/run_batch.sh 2                          # batch 2 of research/pilot-batches
#   cloud/run_batch.sh 2 s3://my-bucket/algae     # and copy each finished graph to S3
#   cloud/run_batch.sh only SRR37784535           # single jobs by name
#
# Run it inside tmux or with nohup: it takes hours. It can be stopped (Ctrl+C) or the machine
# reclaimed at any time; the same command carries on, redoing only the interrupted step.
# With a bucket, graphs already uploaded survive the machine: after a spot interruption, start a
# new machine, run setup_cloud.sh and this command again, and finished jobs are skipped
# (their graphs are found in the bucket).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
CFG="$ROOT/cloud/cloud.toml"
[ -f "$CFG" ] || { echo "no $CFG: run cloud/setup_cloud.sh first" >&2; exit 2; }
DATA="$(python3 -c "import tomllib,sys;print(tomllib.load(open(sys.argv[1],'rb'))['paths']['data'])" "$CFG")"
GRAPHS="$DATA/graphs"

if [ "${1:-}" = only ]; then
  shift; jobs=(); dest=""
  for a in "$@"; do case "$a" in s3://*) dest="$a";; *) jobs+=("$a");; esac; done
  label="only"
else
  batch="${1:?batch number}"; dest="${2:-}"; label="batch $batch"
  # the job list of this batch, from the batch plan (the same list the PC command uses)
  mapfile -t jobs < <(python3 "$ROOT/research/pilot-batches/batches.py" --batch "$batch" --out /dev/null \
                      | awk '/pilot_runner run /{sub(/.*--only /,""); gsub(/ /,"\n"); print}')
  if [ "${#jobs[@]}" -eq 0 ]; then jobs=(); slice=(--slice E); else slice=(); fi
  # batch 12 is assembled under a 3 Gbp cap (see research/pilot-batches/README.md)
  if [ "$batch" = 12 ] && ! grep -q '^cap_gbp = 3' "$CFG"; then
    echo "batch 12 needs cap_gbp = 3 in $CFG (and in the PC's pilot.toml when importing)" >&2; exit 2
  fi
fi

sel=(); [ "${#jobs[@]}" -gt 0 ] && sel=(--only "${jobs[@]}") || sel=("${slice[@]}")
mkdir -p "$GRAPHS"

upload() {
  [ -n "$dest" ] || return 0
  # the manifest goes last: a job folder in the bucket with graph.json is complete
  aws s3 sync "$GRAPHS" "$dest/graphs" --exclude "*.partial/*" --exclude "*/graph.json" --only-show-errors
  aws s3 sync "$GRAPHS" "$dest/graphs" --exclude "*" --include "*/graph.json" --only-show-errors
  aws s3 cp "$DATA/pilot_summary.tsv" "$dest/cloud_summary_$(hostname).tsv" --only-show-errors || true
}

if [ -n "$dest" ]; then
  # graphs finished by an earlier machine: fetch their manifests so those jobs are skipped
  aws s3 sync "$dest/graphs" "$GRAPHS" --exclude "*" --include "*/graph.json" --only-show-errors || true
  ( while sleep 600; do upload; done ) &
  uploader=$!; trap 'kill $uploader 2>/dev/null || true' EXIT
fi

cd "$ROOT/pilot_runner"
echo "$label: ${#jobs[@]} jobs -> $GRAPHS ${dest:+and $dest/graphs}"
rc=0
PYTHONPATH=src python3 -m pilot_runner run --config "$CFG" --until assemble "${sel[@]}" || rc=$?
upload
PYTHONPATH=src python3 -m pilot_runner status --config "$CFG" "${sel[@]}" | tail -n +1
echo "runner exit code $rc. Exported graphs: $(find "$GRAPHS" -name graph.json | wc -l)"
exit $rc
