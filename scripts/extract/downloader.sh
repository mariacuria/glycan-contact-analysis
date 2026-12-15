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

# ── Size check ──────────────────────────────────────────────────────────────────

format_bytes() {
  local bytes=$1
  local unit value
  if   (( bytes >= 1073741824 )); then unit="GB"; value=$(( bytes * 10 / 1073741824 ))
  elif (( bytes >= 1048576    )); then unit="MB"; value=$(( bytes * 10 / 1048576    ))
  elif (( bytes >= 1024       )); then unit="KB"; value=$(( bytes * 10 / 1024       ))
  else printf "%d B" "$bytes"; return
  fi
  printf "%d.%d %s" $(( value / 10 )) $(( value % 10 )) "$unit"
}

get_remote_size() {
  curl \
    --silent \
    --fail \
    --location \
    --head \
    --write-out '%header{content-length}' \
    --output /dev/null \
    "$1"
}

REMOTE_SIZE=$(get_remote_size "$SOURCE_URL")
RESUME_AT=""

if [[ -n "$REMOTE_SIZE" && "$REMOTE_SIZE" =~ ^[0-9]+$ ]]; then
  log "Remote size: $(format_bytes "$REMOTE_SIZE")"

  if [[ -f "$OUTPUT_PATH" ]]; then
    LOCAL_SIZE=$(stat -c%s "$OUTPUT_PATH" 2>/dev/null || stat -f%z "$OUTPUT_PATH")
    if [[ "$LOCAL_SIZE" == "$REMOTE_SIZE" ]]; then
      log "File already up to date, skipping."
      exit 0
    elif (( LOCAL_SIZE < REMOTE_SIZE )); then
      log "Partial file found ($(format_bytes "$LOCAL_SIZE") of $(format_bytes "$REMOTE_SIZE")), resuming."
      RESUME_AT="-"          # tells curl to resume from current file size
    else
      log "Local file is larger than remote — re-downloading from scratch."
      rm -f "$OUTPUT_PATH"
    fi
  fi
else
  log "Warning: server did not return Content-Length, proceeding without size check."
fi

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
  --retry 5 \
  --retry-delay 10 \
  --retry-max-time 3600 \
  --connect-timeout 30 \
  ${RESUME_AT:+--continue-at "$RESUME_AT"} \
  --output "$OUTPUT_PATH" \
  "$SOURCE_URL"

log "Done → $OUTPUT_PATH"