"""Compute ROR per drug-event-year and measure how stable the signal is.

Writes results/ror_by_year.csv.gz, results/pair_stability.csv, results/summary.json.
"""
import sys, json, argparse, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np, pandas as pd
from ror import cells, ror, ci, MIN_CASES

THRESHOLDS = [3, 10, 30, 100]


def load(path):
    df = pd.read_csv(path)
    # Events outside the year's top-500 global list have no denominator, so the
    # 2x2 table cannot be completed. They are dropped, not imputed.
    dropped = df.n_event.isna().sum()
    df = df.dropna(subset=["n_event"]).copy()
    df["n_event"] = df.n_event.astype(int)
    print(f"dropped {dropped:,} rows with no year-level event count")
    return df


def add_ror(df):
    a, b, c, d = cells(df.a, df.n_drug, df.n_event, df.N)
    df = df.assign(b=b, c=c, d=d)
    df = df[(df[["a", "b", "c", "d"]] > 0).all(axis=1)].copy()
    df["ror"] = ror(df.a, df.b, df.c, df.d)
    lo, hi = ci(df.a, df.b, df.c, df.d)
    df["lo"], df["hi"] = lo, hi
    df["signal"] = (df.lo > 1) & (df.a >= MIN_CASES)
    return df


def stability(df, n_years):
    g = df.groupby(["drug", "event"]).agg(
        years=("year", "nunique"), n_sig=("signal", "sum"),
        a_min=("a", "min"), a_med=("a", "median"),
        ror_min=("ror", "min"), ror_max=("ror", "max")).reset_index()
    full = g[g.years == n_years].copy()
    # A pair "flips" if the standard rule calls it a signal in at least one
    # year and not a signal in at least one other year.
    full["flip"] = (full.n_sig > 0) & (full.n_sig < n_years)
    full["ror_fold_range"] = full.ror_max / full.ror_min
    return full


def main(raw, outdir):
    out = pathlib.Path(outdir); out.mkdir(parents=True, exist_ok=True)
    df = add_ror(load(raw))
    n_years = df.year.nunique()
    full = stability(df, n_years)
    ever = full[full.n_sig > 0]

    df.to_csv(out / "ror_by_year.csv.gz", index=False, compression="gzip")
    full.sort_values(["drug", "event"]).to_csv(out / "pair_stability.csv", index=False)

    s = {"years": f"{df.year.min()}-{df.year.max()}",
         "drugs": int(df.drug.nunique()),
         "analysed_rows": int(len(df)),
         "pairs_all_years": int(len(full)),
         "pairs_ever_signal": int(len(ever)),
         "pairs_flipped": int(full.flip.sum()),
         "pct_flipped": round(100 * full.flip.sum() / len(ever), 1),
         "median_fold_range": round(float(full.ror_fold_range.median()), 2)}
    for t in THRESHOLDS:
        e = ever[ever.a_min >= t]
        s[f"flip_pct_amin{t}"] = round(100 * float(e.flip.mean()), 1)
        s[f"n_amin{t}"] = int(len(e))
        s[f"median_fold_amin{t}"] = round(
            float(full[full.a_min >= t].ror_fold_range.median()), 2)
    json.dump(s, open(out / "summary.json", "w"), indent=2)
    print(json.dumps(s, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--raw", default="data/faers_counts_raw.csv.gz")
    p.add_argument("--outdir", default="results")
    a = p.parse_args(); main(a.raw, a.outdir)
