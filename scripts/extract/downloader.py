# scripts/extract/downloader.py
"""
Downloads a named source defined in config.json.

Public API
----------
run(config_path, source_key)
    Entry point called by main.py.
"""

from __future__ import annotations

import logging
import sys
from pathlib import Path

import requests
from tqdm import tqdm

from ..utils.config_reader import read_source_config
from ..utils.http_helpers import (
    CONNECT_TIMEOUT,
    READ_TIMEOUT,
    build_session,
    format_bytes,
    get_remote_size,
)

logger = logging.getLogger(__name__)

CHUNK_SIZE = 1024 * 1024    # 1 MiB per streaming chunk

# ── Core logic ─────────────────────────────────────────────────────────────────


def download(
    session: requests.Session,
    url: str,
    output_path: Path,
    remote_size: int | None,
) -> None:
    """
    Download *url* to *output_path*, resuming from a partial file when possible.

    Skip / resume behaviour
    -----------------------
    - local size == remote size  → already up to date, skip
    - local size < remote size   → resume from byte offset via ``Range`` header
    - local size > remote size   → delete local copy and re-download
    - remote_size is ``None``    → download without size checks
    """
    resume_at = 0

    if remote_size is not None:
        logger.info("Remote size: %s", format_bytes(remote_size))

        if output_path.exists():
            local_size = output_path.stat().st_size

            if local_size == remote_size:
                logger.info("File already up to date, skipping.")
                return

            if local_size < remote_size:
                logger.info(
                    "Partial file found (%s of %s), resuming.",
                    format_bytes(local_size),
                    format_bytes(remote_size),
                )
                resume_at = local_size
            else:
                logger.info(
                    "Local file is larger than remote — re-downloading from scratch."
                )
                output_path.unlink()
    else:
        logger.warning(
            "Server did not return Content-Length, proceeding without size check."
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)

    headers: dict[str, str] = {}
    write_mode = "ab" if resume_at else "wb"
    if resume_at:
        headers["Range"] = f"bytes={resume_at}-"

    logger.info("URL     : %s", url)
    logger.info("Output  : %s", output_path)

    try:
        resp = session.get(
            url,
            headers=headers,
            stream=True,
            timeout=(CONNECT_TIMEOUT, READ_TIMEOUT),
        )
        resp.raise_for_status()

        bar_total = (remote_size - resume_at) if remote_size is not None else None

        with (
            output_path.open(write_mode) as fh,
            tqdm(
                total=bar_total,
                initial=resume_at if remote_size else 0,
                unit="B",
                unit_scale=True,
                unit_divisor=1024,
                desc=output_path.name,
            ) as bar,
        ):
            for chunk in resp.iter_content(chunk_size=CHUNK_SIZE):
                fh.write(chunk)
                bar.update(len(chunk))

    except requests.RequestException:
        logger.exception("Download failed for %s", url)
        sys.exit(1)

    logger.info("Done → %s", output_path)


# ── Public API ─────────────────────────────────────────────────────────────────


def run(config_path: Path, source_key: str) -> None:
    """
    Download *source_key* as defined in *config_path*.

    Raises ``SystemExit`` on unrecoverable errors (missing config, bad source,
    network failure).
    """
    if not config_path.is_file():
        logger.error("Config file not found: %s", config_path)
        sys.exit(1)

    logger.info("Source  : %s", source_key)

    url, filename, output_dir = read_source_config(config_path.resolve(), source_key)
    output_path = output_dir / filename

    session = build_session()
    remote_size = get_remote_size(session, url)
    download(session, url, output_path, remote_size)