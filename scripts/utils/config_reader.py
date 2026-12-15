# scripts/utils/config_reader.py
"""
Reads source entries from a JSON config file.
"""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

logger = logging.getLogger(__name__)


def read_source_config(
    config_path: Path, source_key: str
) -> tuple[str, str, Path]:
    """
    Parse config_path and return (url, filename, output_dir) for source_key.

    output_dir resolution order:
      1. sources.<key>.output_dir
      2. paths.raw_data
      3. "data/raw" (default)

    The returned output_dir is an absolute path resolved relative to the directory that contains config_path.

    Exits with a logged error on any of:
      - JSON parse failure
      - missing source key
      - missing url or filename fields
    """
    try:
        config = json.loads(config_path.read_text())
    except (OSError, json.JSONDecodeError):
        logger.exception("Failed to read config file: %s", config_path)
        sys.exit(1)

    sources: dict = config.get("sources", {})
    if source_key not in sources:
        logger.error("Source '%s' not found in %s", source_key, config_path)
        sys.exit(1)

    entry = sources[source_key]
    url: str = entry.get("url", "").strip()
    filename: str = entry.get("filename", "").strip()
    raw_output_dir: str = (
        entry.get("output_dir")
        or config.get("paths", {}).get("raw_data")
        or "data/raw"
    )

    if not url:
        logger.error("No 'url' defined for source '%s'", source_key)
        sys.exit(1)
    if not filename:
        logger.error("No 'filename' defined for source '%s'", source_key)
        sys.exit(1)

    output_dir = config_path.parent / raw_output_dir
    return url, filename, output_dir