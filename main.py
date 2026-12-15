# main.py
from pathlib import Path

from scripts.utils.logger import configure
from scripts.extract.downloader import run

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config.json"

configure()


def download_source(source_key: str) -> None:
    """Download a named source from config.json."""
    run(CONFIG, source_key)


if __name__ == "__main__":
    download_source("glygen_germline_mutations")