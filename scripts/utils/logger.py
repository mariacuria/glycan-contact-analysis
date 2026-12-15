# scripts/utils/logger.py
"""
Root-logger configuration.

Call ``configure()`` once at program startup (in main.py) before any other
module creates a logger.  Every ``logging.getLogger(__name__)`` call in the
package then inherits the handlers and format set here.
"""

import logging
from datetime import datetime
from pathlib import Path


def configure(log_dir: Path = Path("logs"), prefix: str = "downloader") -> None:
    """
    Attach a timestamped file handler and a console handler to the root logger.

    Parameters
    ----------
    log_dir:
        Directory where log files are written.  Created if absent.
    prefix:
        Stem prefix for the log file name, e.g. ``"downloader"`` →
        ``logs/downloader_20260101_120000.log``.
    """
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"{prefix}_{datetime.now().strftime('%Y%m%d_%H%M%S')}.log"

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        handlers=[
            logging.FileHandler(log_file),
            logging.StreamHandler(),
        ],
    )