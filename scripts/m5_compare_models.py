"""Paired bootstrap: same config, same 320 edges, two model runs.

Usage: python scripts/m5_compare_models.py [--base m5] [--new m5_ultra_think] [--n-boot 2000]
Output: results/<new>/vs_<base>.csv
"""

import argparse

import numpy as np
import pandas as pd
from m5_stats import metrics

from kggc.utils import RESULTS_DIR


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="m5")
    ap.add_argument("--new", default="m5_ultra_think")
    ap.add_argument("--n-boot", type=int, default=2000)
    args = ap.parse_args()

    def load(d, c):
        f = pd.read_csv(RESULTS_DIR / d / f"verdicts_{c}.csv")
        return f.sort_values("variation_id").reset_index(drop=True)

    rng = np.random.default_rng(0)
    rows, idx = [], None
    for c in ("b0", "b", "c", "d"):
        a, b = load(args.base, c), load(args.new, c)
        assert (a["variation_id"] == b["variation_id"]).all()
        y, p, q = a["truth"].to_numpy(), a["verdict"].to_numpy(), b["verdict"].to_numpy()
        if idx is None:
            idx = [rng.integers(0, len(y), len(y)) for _ in range(args.n_boot)]
        for m in ("accuracy", "macro_f1"):
            v = [metrics(y[i], q[i])[m] - metrics(y[i], p[i])[m] for i in idx]
            lo, hi = np.quantile(v, [0.025, 0.975])
            rows.append(
                {
                    "config": c,
                    "metric": m,
                    "delta": metrics(y, q)[m] - metrics(y, p)[m],
                    "lo": lo,
                    "hi": hi,
                }
            )
    out = RESULTS_DIR / args.new / f"vs_{args.base}.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(pd.DataFrame(rows).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
