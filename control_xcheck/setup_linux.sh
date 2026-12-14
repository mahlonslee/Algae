#!/usr/bin/env bash
# Install the cross-check tools on any x86-64 Linux machine (a GitHub runner, a cloud VM, WSL),
# without root, in three conda environments under $XC_HOME (default ~/xc):
#   cq: compleasm 0.2.10, skani 0.4.0, NCBI datasets    ek: EukCC 2.3.1 (Python 3.10)
#   ti: Tiara 1.0.3 (needs Python 3.8)
# and download the EukCC 2 database (several GB, from EBI). compleasm fetches its BUSCO lineage
# sets itself on first use into $XC_HOME/busco.
# Writes $XC_HOME/xc.env; `source` it before `python -m control_xcheck run`.
# Needs network access to github.com, conda.anaconda.org, ftp.ebi.ac.uk, busco-data.ezlab.org,
# ftp.ncbi.nlm.nih.gov and api.ncbi.nlm.nih.gov.
set -euo pipefail

XC_HOME=${XC_HOME:-$HOME/xc}
mkdir -p "$XC_HOME/busco" "$XC_HOME/db"
cd "$XC_HOME"
export MAMBA_ROOT_PREFIX="$XC_HOME/mamba"

if [ ! -x ./micromamba ]; then
  curl -fsSL -o micromamba https://github.com/mamba-org/micromamba-releases/releases/download/2.3.3-0/micromamba-linux-64
  chmod +x micromamba
fi

mk() {  # name, packages...  One at a time: they share the package cache.
  local name=$1; shift
  [ -f "$MAMBA_ROOT_PREFIX/envs/$name/.xc_ok" ] && return 0
  rm -rf "$MAMBA_ROOT_PREFIX/envs/$name"          # a half-made environment from a failed run
  ./micromamba create -y -q -n "$name" -c conda-forge -c bioconda "$@"
  touch "$MAMBA_ROOT_PREFIX/envs/$name/.xc_ok"
}
mk cq "compleasm=0.2.10" "skani=0.4.0" ncbi-datasets-cli
mk ek "eukcc=2.3.1" "python=3.10"
mk ti "tiara=1.0.3" "python=3.8"

E="$MAMBA_ROOT_PREFIX/envs"
# EukCC 2 database. EBI's server sometimes refuses HTTPS from cloud machines (GitHub runners
# included), so plain HTTP and FTP are tried too. Without the database the check still runs,
# with EukCC left out of the report.
EUKCC_DB_URL=${EUKCC_DB_URL:-$("$E/ek/bin/eukcc" download_db -h | tr -d ' \n' | grep -o 'https://ftp[^]]*tar\.gz' | head -1)}
EUKCC_DB_URL=${EUKCC_DB_URL:-https://ftp.ebi.ac.uk/pub/databases/metagenomics/eukcc/eukcc2_db_ver_2026-11.tar.gz}
# EUKCC_DB_TARBALL: an already-downloaded tarball to use instead (the CI cache);
# EUKCC_DB_SKIP_DOWNLOAD=1: do not download at all.
if [ -z "$(ls -d "$XC_HOME"/db/eukcc2_db_ver_*/ 2>/dev/null)" ] && [ -n "${EUKCC_DB_TARBALL:-}" ]; then
  tar -xzf "$EUKCC_DB_TARBALL" -C "$XC_HOME/db"
fi
if [ -z "$(ls -d "$XC_HOME"/db/eukcc2_db_ver_*/ 2>/dev/null)" ] && [ -z "${EUKCC_DB_SKIP_DOWNLOAD:-}" ]; then
  path=${EUKCC_DB_URL#*://}
  for url in "https://$path" "http://$path" "ftp://$path"; do
    echo "EukCC database: trying $url"
    if curl -fL -sS --retry 4 --retry-delay 20 --retry-all-errors --connect-timeout 30 -C - \
         -o "$XC_HOME/db/eukcc_db.tar.gz" "$url"; then
      tar -xzf "$XC_HOME/db/eukcc_db.tar.gz" -C "$XC_HOME/db" && rm -f "$XC_HOME/db/eukcc_db.tar.gz"
      break
    fi
  done
fi
DB=$(ls -d "$XC_HOME"/db/eukcc2_db_ver_*/ 2>/dev/null | head -1 || true)
DB=${DB%/}
[ -n "$DB" ] || echo "WARNING: no EukCC database (EBI unreachable); the check will run without EukCC"

cat > xc.env <<EOF
export XC_COMPLEASM="$E/cq/bin/compleasm"
export XC_SKANI="$E/cq/bin/skani"
export XC_DATASETS="$E/cq/bin/datasets"
export XC_TIARA="$E/ti/bin/tiara"
export XC_EUKCC="$E/ek/bin/eukcc"
export EUKCC2_DB="$DB"
export XC_BUSCO_LIB="$XC_HOME/busco"
# compleasm and EukCC call their helpers (miniprot, hmmsearch, metaeuk, epa-ng, ...) from PATH
export PATH="$E/cq/bin:$E/ek/bin:\$PATH"
EOF
echo "tools ready; run: source $XC_HOME/xc.env"
