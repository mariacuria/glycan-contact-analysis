#!/usr/bin/env bash
# scripts/extract/downloader.sh
#
# Downloads a named source defined in config.json.
#
# Usage:
#   downloader.sh --config <path/to/config.json> --source <source_key>
#
# Example:
#   downloader.sh --config ../../config.json --source glygen_germline_mutations

set -euo pipefail

# ── Helpers ────────────────────────────────────────────────────────────────────

usage() {
  echo "Usage: $0 --config <config.json> --source <source_key>" >&2
  exit 1
}

log()  { echo "[downloader] $*"; }
err()  { echo "[downloader] ERROR: $*" >&2; }

require_cmd() {
  command -v "$1" &>/dev/null || { err "'$1' is required but not installed."; exit 1; }
}

# ── Argument parsing ────────────────────────────────────────────────────────────

CONFIG_FILE=""
SOURCE_KEY=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG_FILE="$2"; shift 2 ;;
    --source) SOURCE_KEY="$2"; shift 2 ;;
    -h|--help) usage ;;
    *) err "Unknown argument: $1"; usage ;;
  esac
done

[[ -z "$CONFIG_FILE" ]] && { err "--config is required"; usage; }
[[ -z "$SOURCE_KEY"  ]] && { err "--source is required";  usage; }
[[ -f "$CONFIG_FILE" ]] || { err "Config file not found: $CONFIG_FILE"; exit 1; }

# ── Dependency checks ───────────────────────────────────────────────────────────

require_cmd jq
require_cmd curl

# ── Read config ─────────────────────────────────────────────────────────────────

SOURCE_URL=$(jq -r --arg key "$SOURCE_KEY" \
  '.sources[$key].url // empty' "$CONFIG_FILE")
FILENAME=$(jq -r --arg key "$SOURCE_KEY" \
  '.sources[$key].filename // empty' "$CONFIG_FILE")
OUTPUT_DIR=$(jq -r --arg key "$SOURCE_KEY" \
  '.sources[$key].output_dir // .paths.raw_data // "data/raw"' "$CONFIG_FILE")

[[ -z "$SOURCE_URL" ]] && { err "Source '$SOURCE_KEY' not found in $CONFIG_FILE"; exit 1; }
[[ -z "$FILENAME"   ]] && { err "No filename defined for source '$SOURCE_KEY'"; exit 1; }

# Resolve output_dir relative to the config file's directory
CONFIG_DIR="$(cd "$(dirname "$CONFIG_FILE")" && pwd)"
OUTPUT_DIR="${CONFIG_DIR}/${OUTPUT_DIR}"
OUTPUT_PATH="${OUTPUT_DIR}/${FILENAME}"

# ── Download ────────────────────────────────────────────────────────────────────

mkdir -p "$OUTPUT_DIR"

log "Source  : $SOURCE_KEY"
log "URL     : $SOURCE_URL"
log "Output  : $OUTPUT_PATH"

curl \
  --fail \
  --show-error \
  --location \
  --progress-bar \
  --output "$OUTPUT_PATH" \
  "$SOURCE_URL"

log "Done → $OUTPUT_PATH"