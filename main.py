# main.py
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config.json"
DOWNLOADER = ROOT / "scripts" / "extract" / "downloader.sh"


def download_source(source_key: str) -> None:
    """Run downloader.sh for a named source from config.json."""
    try:
        subprocess.run(
            [
                "bash", str(DOWNLOADER),
                "--config", str(CONFIG),
                "--source", source_key,
            ],
            check=True,
            text=True,
        )
    except subprocess.CalledProcessError as e:
        raise RuntimeError(
            f"downloader.sh failed for source '{source_key}' (exit {e.returncode})"
        ) from e


if __name__ == "__main__":
    download_source("glygen_germline_mutations")