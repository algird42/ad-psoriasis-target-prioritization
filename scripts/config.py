"""Project paths. The data directory (large downloaded inputs, never committed) is taken from the
environment variable ADPRIO_DATA, else from `data_dir:` in config.yaml at the repository root
(copy config.example.yaml to config.yaml and edit)."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _data_dir():
    if os.environ.get("ADPRIO_DATA"):
        return Path(os.environ["ADPRIO_DATA"])
    cfg = ROOT / "config.yaml"
    if cfg.exists():
        for line in cfg.read_text().splitlines():
            if line.strip().startswith("data_dir:"):
                return Path(line.split(":", 1)[1].strip().strip("'\"")).expanduser()
    raise SystemExit("Set ADPRIO_DATA or data_dir in config.yaml (see config.example.yaml)")


DATA_DIR = _data_dir()
