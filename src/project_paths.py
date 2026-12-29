"""Paths shared by the repository and self-contained, flat analysis snapshots."""
from pathlib import Path

SOURCE = Path(__file__).resolve().parent
# A frozen snapshot contains its own configs and runs independently of the checkout.
ROOT = SOURCE.parent if SOURCE.name == "src" and not (SOURCE / "configs").is_dir() else SOURCE
