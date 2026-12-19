"""Synthetic count example for Figure 1. This script reads no study data."""
from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerLine2D

# Each row is a separate artificial parent population of 1,000 CD8+ cells.
# In each panel the triple contains positive A, positive B, and double positive.
# The A and B markers follow the order in each panel heading.
N = 1000
EXAMPLES = (
    ("Navios", "X", (880, 840, 790), (80, 180, 30)),
    ("Navios", "Y", (500, 700, 370), (200, 290, 150)),
    ("CytoFLEX LX", "X", (870, 810, 750), (100, 180, 40)),
    ("CytoFLEX LX", "Y", (500, 700, 350), (210, 310, 160)),
)


def frequencies(a, b, joint):
    """Return illustrative, minimum and maximum double-positive percentages."""
    lower, upper = max(0, a + b - N), min(a, b)
    if not (0 <= lower <= joint <= upper <= N):
        raise ValueError("Impossible synthetic counts")
    return tuple(100 * count / N for count in (joint, lower, upper))


def draw(output_path):
    """Write the labeled, two-panel worked example to a PDF filename."""
    ink, muted, grid = "#172f42", "#516474", "#d9e2e8"
    styles = {"X": ("#00766f", "o"), "Y": ("#b65013", "s")}
    settings = {"font.family": "DejaVu Sans", "font.size": 8.5,
                "text.color": ink, "pdf.fonttype": 42, "pdf.compression": 8,
                "savefig.bbox": None, "axes.axisbelow": True}
    with mpl.rc_context(settings):
        fig = Figure(figsize=(6.56, 2.73), facecolor="white")
        FigureCanvasAgg(fig)
        fig.text(.012, .925, "Synthetic example", weight="bold", size=10.5)
        fig.text(.988, .925, "Double-positive cells (% of 1,000 CD8⁺ cells)",
                 ha="right", size=9.5)
        fig.add_artist(Line2D([.012, .988], [.88, .88], transform=fig.transFigure,
                              lw=.85, color=ink))
        for i, (x0, label, xmax, step) in enumerate([
                (.196, "A   CD27⁺ CD28⁺", 100, 20),
                (.614, "B   CD57⁺ PD-1⁺", 25, 5)]):
            ax = fig.add_axes([x0, .265, .246, .46])
            ax.set(xlim=(-.025*xmax, 1.025*xmax), ylim=(-.5, 3.5),
                   xticks=range(0, xmax+1, step), yticks=[])
            ax.tick_params(axis="x", colors=muted, labelsize=8, length=0, pad=4)
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.grid(axis="x", lw=.65, color=grid)
            fig.text(x0, .786, label, size=9.6, weight="bold")
            fig.text(x0+.314, .785, "Joint [range]", size=8.1, color=muted,
                     ha="center")
            for r, row in enumerate(EXAMPLES):
                instrument, specimen = row[:2]
                joint, lo, hi = frequencies(*row[2+i])
                color, symbol = styles[specimen]
                y = 3-r
                ax.plot([lo, hi], [y, y], marker="|", ms=8, mew=1.05,
                        color=color, lw=1.85, solid_capstyle="butt", zorder=2)
                ax.plot(joint, y, marker=symbol, ms=5.5, mew=.55,
                        markeredgecolor="white", color=color, zorder=3)
                ax.text(1.164, y, f"{joint:g}", color=ink, weight="bold",
                        transform=ax.get_yaxis_transform(), ha="right", va="center")
                ax.text(1.19, y, f"[{lo:g}–{hi:g}]", color=ink,
                        transform=ax.get_yaxis_transform(), va="center")
                if i == 0:
                    ax.text(-.1, y, specimen, color=color, weight="bold",
                            transform=ax.get_yaxis_transform(), ha="center", va="center")
                    if specimen == "X":
                        ax.text(-.21, y-.5, instrument, ha="right", va="center",
                                transform=ax.get_yaxis_transform(), size=8.4)
        fig.add_artist(Line2D([.012, .988], [.495, .495], transform=fig.transFigure,
                              lw=.8, color=grid))
        handles = [Line2D([], [], color=c, marker=m, ms=5, ls="",
                          label="Specimen "+name) for name, (c, m) in styles.items()]
        handles.append(Line2D([], [], color=ink, lw=1.6, marker="|", ms=7,
                              label="Compatible range from separate counts"))
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5, .025),
                   numpoints=1, handler_map={handles[-1]: HandlerLine2D(numpoints=2)},
                   ncol=3, frameon=False, fontsize=8.4,
                   handlelength=1.9, handletextpad=.55, columnspacing=1.5)
        fig.savefig(output_path, format="pdf",
                    metadata={"Title": "Synthetic example of coexpression bounds",
                              "CreationDate": None, "ModDate": None})


if __name__ == "__main__":
    draw(Path("fig1_examples.pdf"))
