"""Output location shared by the standalone reproduction scripts."""
import os
from pathlib import Path

OUTPUT_ROOT = Path(
    os.environ.get("FORECAST_OUTPUT_ROOT", Path(__file__).resolve().parents[1])
).resolve()
