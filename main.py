# main.py
import json

from pathlib import Path

from scripts.utils.logger import configure
from scripts.extract.downloader import run

ROOT = Path(__file__).resolve().parent
CONFIG = ROOT / "config.json"
if not CONFIG.is_file():
    logger.error("Config file not found: %s", CONFIG)
    sys.exit(1)
config = json.loads(CONFIG.read_text())

configure()


def download_sources() -> None:
    for source_key in config["sources"]:
        run(config, source_key, ROOT)


if __name__ == "__main__":
    download_sources()