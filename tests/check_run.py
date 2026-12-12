"""Compare a fresh primary 2026 run to the published aggregate metrics."""
import sys
from pathlib import Path

import pandas as pd
from scripts.repeat import DEST, read_run

if __name__ == "__main__":
    actual = read_run(Path(sys.argv[1])).sort_values("model").reset_index(drop=True)
    reference = pd.read_csv(DEST / "repeat.csv").query("cohort=='primary' and seed==2026")
    expected = reference[actual.columns].sort_values("model").reset_index(drop=True)
    pd.testing.assert_frame_equal(actual, expected, rtol=1e-6, atol=1e-7)
