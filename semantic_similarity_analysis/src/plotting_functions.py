import os

import matplotlib.pyplot as plt
import matplotlib
import numpy as np

# plotting variables
fontsizes = [12, 10, 8]

colorblindfr = {
    "main": ["#56b3e9", "#e0d316", "#0072b2", "#e69d00", "#cc79a7"],
    "additional": ["#EC681E", "#009e74", "#000000"],
}
colors_palette = colorblindfr["main"]


def setup_matplotlib():
    matplotlib.use("pdf")
    matplotlib.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Arial",
                "DejaVu Sans",
                "Liberation Sans",
                "Bitstream Vera Sans",
                "sans-serif",
            ],
        }
    )


def set_plot_fontsizes(
    ax,
    x_label="",
    y_label="",
    title=None,
    legend=False,
    legend_title=None,
    remove_spines=True,
):
    setup_matplotlib()
    ax.set_xlabel(x_label, size=fontsizes[1])
    ax.set_ylabel(y_label, size=fontsizes[1])
    ax.tick_params(axis="both", labelsize=fontsizes[2])
    if remove_spines:
        # Remove top and right spines
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        # Make the remaining spines thinner
        for spine in ["left", "bottom"]:
            ax.spines[spine].set_linewidth(1)

    if title is not None:
        ax.set_title(title, fontsize=fontsizes[0])
    if legend and legend_title is not None:
        ax.legend(
            fontsize=fontsizes[2],
            title=legend_title,
            title_fontsize=fontsizes[2],
            frameon=False,
        )
    elif legend:
        ax.legend(
            fontsize=fontsizes[2],
            frameon=False,
        )
    return ax


def rand_jitter(arr, stdev=0.05):
    return arr + np.random.randn(len(arr)) * stdev


def save_plot(fig, plots_dir, name, data=None):
    """Save a figure as both PDF and PNG into plots_dir, plus (optionally) the
    source data behind it as f"{name}_data.csv" alongside the plot files."""
    os.makedirs(plots_dir, exist_ok=True)
    fig.savefig(f"{plots_dir}/{name}.pdf", bbox_inches="tight")
    fig.savefig(f"{plots_dir}/{name}.png", dpi=300, bbox_inches="tight")
    if data is not None:
        data.to_csv(f"{plots_dir}/{name}_data.csv", index=False)
