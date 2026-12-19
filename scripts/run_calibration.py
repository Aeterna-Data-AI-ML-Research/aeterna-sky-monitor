#!/usr/bin/env python3
"""Run the v2026.4 true E2E January 2027 DS calibration suite offline."""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("ROMAN_NETWORK_DISABLED", "1")
os.environ.setdefault("PYTHONHASHSEED", "20261220")
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(key, "1")
sys.path.insert(0, str(ROOT / "src"))

from roman_calibration import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
