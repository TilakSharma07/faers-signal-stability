"""Two-panel figure: signal instability across report years."""
import argparse, pathlib
import pandas as pd, matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator, FixedLocator, FixedFormatter

EXAMPLES = [("cyclosporine", "INCORRECT DOSE ADMINISTERED"),
            ("metformin", "EXPOSURE DURING PREGNANCY"),
            ("gabapentin", "EMOTIONAL DISTRESS"),
            ("latanoprost", "PAIN IN EXTREMITY"),
            ("isoniazid", "DRUG INEFFECTIVE"),
            ("tacrolimus", "ALOPECIA")]
THRESHOLDS = [3, 10, 30, 100]


def main(by_year, pairs, out):
    df = pd.read_csv(by_year)
    full = pd.read_csv(pairs)
    ever = full[full.n_sig > 0]
    cols = plt.get_cmap("tab10").colors

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1),
                             gridspec_kw={"width_ratios": [1.45, 1]})
    ax = axes[0]
    for i, (dg, ev) in enumerate(EXAMPLES):
        s = df[(df.drug == dg) & (df.event == ev)].sort_values("year")
        ax.plot(s.year, s.ror, "-o", ms=3, lw=1.2, color=cols[i],
                label=f"{dg} / {ev.lower()}")
    ax.axhline(1, color="0.25", lw=1.0, ls="--", zorder=0)
    ax.set_yscale("log")
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator([0.2, 0.5, 1, 2, 5]))
    ax.yaxis.set_major_formatter(FixedFormatter(["0.2", "0.5", "1", "2", "5"]))
    ax.set_ylabel("Reporting odds ratio"); ax.set_xlabel("FAERS report year")
    ax.set_title("The same drug-event pair moves across the\n"
                 "signal threshold from year to year")
    ax.margins(0.04)
    ax.annotate("ROR = 1: no disproportionality", xy=(df.year.max() + 0.3, 1),
                xytext=(-2, 4), textcoords="offset points", ha="right",
                va="bottom", fontsize=6, color="0.3")
    ax.legend(frameon=False, fontsize=5.4, loc="lower center", ncol=2,
              handlelength=1.2, columnspacing=0.7, borderpad=0.1,
              labelspacing=0.25)

    ax = axes[1]
    pc = [100 * ever[ever.a_min >= t].flip.mean() for t in THRESHOLDS]
    ns = [len(ever[ever.a_min >= t]) for t in THRESHOLDS]
    ax.plot(range(len(THRESHOLDS)), pc, "-o", ms=5, lw=1.6, color="#B2182B")
    for i, (p, n) in enumerate(zip(pc, ns)):
        ax.annotate(f"{p:.0f}%\nn={n}", (i, p), textcoords="offset points",
                    xytext=(0, 10), ha="center", fontsize=6)
    ax.set_xticks(range(len(THRESHOLDS)))
    ax.set_xticklabels([f"\u2265{t}" for t in THRESHOLDS])
    ax.set_xlabel("Minimum reports per year for the pair")
    ax.set_ylabel("Pairs whose signal flips (%)")
    ax.set_ylim(0, 80); ax.margins(x=0.14)
    ax.set_title("Restricting to well-populated pairs\n"
                 "reduces flipping but does not remove it")

    fig.tight_layout()
    pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--by-year", default="results/ror_by_year.csv.gz")
    p.add_argument("--pairs", default="results/pair_stability.csv")
    p.add_argument("--out", default="results/signal_stability.png")
    a = p.parse_args(); main(a.by_year, a.pairs, a.out)
