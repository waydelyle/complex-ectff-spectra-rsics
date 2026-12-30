#!/usr/bin/env python3
"""Generate Figure 1 (FIG_spectrum_frontier.png) directly from data/master_catalog.csv."""
import csv
import os
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUT = Path(__file__).resolve().parent / "FIG_spectrum_frontier.png"


def load_census():
    with (DATA / "master_catalog.csv").open(newline="") as f:
        return {(int(r["D"]), int(r["N"]), int(r["k"])) for r in csv.DictReader(f)}


def build_rows(novel):
    complete_pairs = [(5, 2), (6, 3), (7, 3), (8, 4)]
    extra_unresolved = {
        (6, 2): set(range(31, 36)),
        (7, 2): set(range(38, 48)) | {49},
        (8, 2): set(range(46, 65)),
        (8, 3): set(range(59, 64)),
    }
    lower_threshold = {(5, 2): 4, (7, 3): 4, (7, 2): 6, (8, 3): 4}
    rows = []
    for d, k in complete_pairs + list(extra_unresolved):
        before = lower_threshold.get((d, k), (d + k - 1) // k)
        impossible = {n for n in range(2, d * d + 1) if n < before or (d % 2 == 1 and n == d * d - 1)}
        unresolved = extra_unresolved.get((d, k), set())
        novel_ns = {n for dd, n, kk in novel if (dd, kk) == (d, k)}
        known = set(range(2, d * d + 1)) - impossible - unresolved - novel_ns
        assert not (novel_ns & impossible) and not (novel_ns & unresolved)
        rows.append((d, k, novel_ns, known, unresolved, impossible))
    return rows


def main():
    novel = load_census()
    rows = build_rows(novel)
    with tempfile.TemporaryDirectory() as tmp:
        os.environ.update(MPLCONFIGDIR=tmp, MPLBACKEND="Agg", XDG_CACHE_HOME=tmp)
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch

        palette = ["#006d72", "#9ccee2", "#e9a443", "#42475a"]
        fig, ax = plt.subplots(figsize=(10.4, 3.45))
        fig.subplots_adjust(left=0.092, right=0.985, bottom=0.19, top=0.80)
        labels = []
        for y, (d, k, novel_ns, known, unresolved, impossible) in enumerate(rows):
            labels.append(f"({d}, {k})")
            for n in range(2, d * d + 1):
                idx = 0 if n in novel_ns else 1 if n in known else 2 if n in unresolved else 3
                ax.add_patch(plt.Rectangle((n - 0.46, y - 0.38), 0.92, 0.76, facecolor=palette[idx]))
            ax.plot([d * (d + 1) / 2 + 0.5] * 2, [y - 0.49, y + 0.49], color="#171b26", lw=1.25)

        ax.set(
            yticks=range(len(labels)),
            yticklabels=labels,
            xticks=[2, 4] + list(range(8, 65, 4)),
            xlim=(1.35, 64.65),
            ylim=(len(labels) - 0.45, -0.55),
        )
        ax.tick_params(length=0, labelsize=9, pad=5)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.set_xlabel("Number of subspaces  N", fontsize=10)
        ax.text(-0.050, 1.05, "(D, k)", ha="center", transform=ax.transAxes, fontsize=10)
        handles = [
            Patch(color=palette[0], label="New in census"),
            Patch(color=palette[1], label="Previously known"),
            Patch(color=palette[2], label="Unresolved"),
            Patch(color=palette[3], label="Impossible"),
            Line2D(
                [0],
                [0],
                color="#171b26",
                marker="|",
                linestyle="None",
                markersize=11,
                markeredgewidth=1.6,
                label="Real simplex bound",
            ),
        ]
        ax.legend(
            handles=handles,
            ncols=5,
            loc="lower left",
            bbox_to_anchor=(0.0, 1.02),
            frameon=False,
            fontsize=8.8,
            columnspacing=1.2,
            handlelength=1.4,
        )
        fig.savefig(OUT, dpi=200)
        plt.close(fig)
    print(f"Wrote {OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
