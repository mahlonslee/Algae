#!/usr/bin/env bash
# One-time setup of a rented Ubuntu 24.04 machine for assembly only. Run as a user with sudo:
#
#   curl -fsSL https://raw.githubusercontent.com/mahlonslee/Algae/<branch>/cloud/setup_cloud.sh | bash -s -- <branch>
#
# or clone the repo first and run cloud/setup_cloud.sh. It installs the build tools and
# sra-tools, clones this repo to /work/Algae, builds bm-graph from mag-research-algae/, puts the
# scratch folders on the fastest local disk it finds, and writes cloud/cloud.toml.
# Safe to run again. About 10 minutes.
set -euo pipefail

BRANCH="${1:-claude/project-thread-7tac4o}"
REPO_URL="https://github.com/mahlonslee/Algae"
WORK=/work
SCRATCH="${SCRATCH:-/scratch}"

sudo apt-get update -y
sudo apt-get install -y build-essential git curl python3 libdeflate-dev zlib1g-dev sra-toolkit awscli 2>/dev/null \
  || sudo apt-get install -y build-essential git curl python3 libdeflate-dev zlib1g-dev sra-toolkit

if ! command -v cargo >/dev/null; then
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
fi
# shellcheck disable=SC1091
source "$HOME/.cargo/env"

sudo mkdir -p "$WORK" && sudo chown "$USER" "$WORK"
if [ -d "$WORK/Algae/.git" ]; then
  git -C "$WORK/Algae" fetch origin "$BRANCH" && git -C "$WORK/Algae" checkout -q FETCH_HEAD
else
  git clone --depth 1 --branch "$BRANCH" "$REPO_URL" "$WORK/Algae"
fi

# Scratch: an instance-store NVMe disk if the machine has an unused one, else the root disk.
if ! mountpoint -q "$SCRATCH"; then
  sudo mkdir -p "$SCRATCH"
  disk="$(lsblk -dno NAME,TYPE,MOUNTPOINT | awk '$2=="disk" && $3=="" {print $1}' | while read -r d; do
            [ -z "$(lsblk -no MOUNTPOINT "/dev/$d" | tr -d '[:space:]')" ] && echo "$d"; done | head -1 || true)"
  if [ -n "${disk:-}" ] && [ "${USE_LOCAL_DISK:-yes}" = yes ]; then
    echo "formatting /dev/$disk as scratch"
    sudo mkfs.ext4 -q -F "/dev/$disk" && sudo mount "/dev/$disk" "$SCRATCH"
  fi
fi
sudo chown "$USER" "$SCRATCH"
mkdir -p "$SCRATCH/work" "$SCRATCH/data"

cargo build --release --manifest-path "$WORK/Algae/mag-research-algae/crates/bm-graph/Cargo.toml"
"$WORK/Algae/mag-research-algae/crates/bm-graph/target/release/bm-graph" --out /dev/null 2>&1 | head -1 || true

cores="$(lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l)"
cfg="$WORK/Algae/cloud/cloud.toml"
[ -f "$cfg" ] || sed -e "s#^threads = .*#threads = $cores#" \
                     -e "s#'/scratch/#'$SCRATCH/#" "$WORK/Algae/cloud/cloud.example.toml" > "$cfg"

# sra-tools: no prompts, and no charges for requester-pays copies
vdb-config --accept-aws-charges no --accept-gcp-charges no >/dev/null 2>&1 || true

cd "$WORK/Algae/pilot_runner"
PYTHONPATH=src python3 -m pilot_runner plan --config "$cfg" --slice E | head -8
echo
echo "Ready. $cores cores, $(free -g | awk '/Mem:/{print $2}') GB RAM, $(df -BG --output=avail "$SCRATCH" | tail -1 | tr -d ' ') free on $SCRATCH."
echo "Next: cloud/run_batch.sh <batch number> [s3://bucket/prefix]"
