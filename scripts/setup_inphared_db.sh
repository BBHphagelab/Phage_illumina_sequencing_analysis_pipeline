#!/usr/bin/env bash
# setup_inphared_db.sh -- One-shot installer for the INPHARED phage BLAST DB.
# Run ONCE on a login node (needs internet). Default install ~/databases/inphared.
# Pass a path as $1 to override. Re-running is safe (skips if output exists).
# Project: https://github.com/RyanCook94/inphared
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "${SCRIPT_DIR}/config.sh"
source "${SCRIPT_DIR}/common.sh"

TARGET_DIR="${1:-${INPHARED_DEFAULT_DIR:-${HOME}/databases/inphared}}"
mkdir -p "${TARGET_DIR}"
cd "${TARGET_DIR}"

FASTA="${TARGET_DIR}/inphared.fa"
DB_PREFIX="${TARGET_DIR}/inphared"

step_banner "Installing INPHARED phage BLAST DB into ${TARGET_DIR}"

load_modules_blast
require_tool makeblastdb

if   command -v curl &>/dev/null; then DL="curl -L --fail -o"
elif command -v wget &>/dev/null; then DL="wget -O"
else die "Neither curl nor wget found. Cannot download INPHARED."
fi

# INPHARED publishes DATED release files only -- there is no "latest" alias.
# Canonical S3 pattern:
#   https://millardlab-inphared.s3.climb.ac.uk/<DATE>_genomes_excluding_refseq.fa.gz
# where <DATE> is e.g. 14Apr2025, 5Sep2025, etc. Find the most recent dated
# release on https://github.com/RyanCook94/inphared and override via
# INPHARED_URL=... if you want a newer one. Bump DEFAULT_URL every few months.
# See TROUBLESHOOTING.md, "[INPUT] setup_inphared_db.sh: latest URL is fictional".
DEFAULT_URL="https://millardlab-inphared.s3.climb.ac.uk/14Apr2025_genomes_excluding_refseq.fa.gz"
URL="${INPHARED_URL:-${DEFAULT_URL}}"

GZ="${TARGET_DIR}/inphared.fa.gz"

if [[ -s "${FASTA}" ]]; then
    log "INPHARED fasta already present (${FASTA}). Skipping download."
    log "  Delete the file to force a refresh."
else
    log "Downloading INPHARED from: ${URL}"
    log "  Target: ${GZ}  (~3-5 GB compressed)"
    if ! ${DL} "${GZ}" "${URL}"; then
        rm -f "${GZ}"
        die "Download failed.
         Check that ${URL} is reachable, or set INPHARED_URL to an
         alternative dated release. You can also download manually,
         place the file at ${GZ} and rerun this script."
    fi
    [[ -s "${GZ}" ]] || die "Downloaded file is empty: ${GZ}"

    log "Decompressing ${GZ}..."
    gunzip -kf "${GZ}"
    if [[ ! -s "${FASTA}" ]]; then
        # Some mirrors ship a different inner filename; rename it.
        found=$(ls "${TARGET_DIR}"/*.fa 2>/dev/null | head -1 || true)
        if [[ -n "${found}" && "${found}" != "${FASTA}" ]]; then
            mv "${found}" "${FASTA}"
        fi
    fi
    [[ -s "${FASTA}" ]] || die "Decompression did not yield ${FASTA}."
    rm -f "${GZ}"
fi

NREC=$(grep -c '^>' "${FASTA}" || true)
log "INPHARED fasta ready: ${FASTA} (${NREC} sequences)"

if [[ -s "${DB_PREFIX}.nhr" || -s "${DB_PREFIX}.nin" ]]; then
    log "BLAST nucleotide DB already built at ${DB_PREFIX}.* -- skipping."
else
    log "Running makeblastdb -dbtype nucl -in ${FASTA}..."
    makeblastdb \
        -dbtype nucl \
        -in     "${FASTA}" \
        -out    "${DB_PREFIX}" \
        -title  "INPHARED phage genomes (excluding RefSeq)"
fi

log ""
log "INPHARED setup complete."
log "  Fasta:   ${FASTA}"
log "  BLAST:   ${DB_PREFIX}.nhr / .nin / .nsq"
log ""
log "Pipeline auto-resolves it via resolve_blast_db() -> ${INPHARED_DEFAULT_DIR}/inphared.fa"
log "Override at run time with --blast-db /path/to/another.fa"
