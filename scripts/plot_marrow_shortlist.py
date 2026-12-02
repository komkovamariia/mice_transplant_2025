"""Draw the paired internal and external TRB selection coordinates in Figure 13."""
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from evaluate_marrow_transfer import SHARE, RETENTION
from plot_eq7_manuscript import configure_style


def draw(table, destination):
    genes = table.loc[table.selected_internal | table.selected_external].sort_values("v_gene")
    y = np.arange(len(genes))
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(7.1, 5.45))
    fig.subplots_adjust(left=.12, right=.985, bottom=.225, top=.99, wspace=.28)
    groups = [("internal", "#69168d", "o", "Internal marrow study", -.12),
              ("external", "#ff8266", "s", "External marrow comparison", .12)]
    for ax, coord, cutoff, label, panel in zip(
        axes, ["share", "retention"], [SHARE, RETENTION],
        ["Initial share (%)", "Retention after subtraction (%)"], "ab"
    ):
        ax.axvline(cutoff, color="black", ls="--", lw=.85)
        for group, color, marker, _, offset in groups:
            ax.scatter(genes[f"{coord}_{group}"], y + offset, color=color, marker=marker, s=22, zorder=3)
        ax.set(yticks=y, yticklabels=genes.v_gene, xlabel=label, ylim=(len(y)-.45,-.55))
        ax.grid(axis="x", color="#ebe6eb", lw=.5)
        ax.text(.5, -.245, f"({panel})", transform=ax.transAxes, ha="center")
    handles = [Line2D([], [], linestyle="", marker=marker, color=color, label=label, markersize=5)
               for _, color, marker, label, _ in groups]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.50,.066), frameon=False, ncol=2)
    fig.savefig(destination,dpi=300,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("coordinates",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    configure_style()
    draw(pd.read_csv(args.coordinates),args.output)
