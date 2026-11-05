import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, MaxNLocator

# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

PALETTE = ["#E8185D", "#2C6FB7", "#F2A007", "#2E9E63", "#7A3FA0", "#555555"]

STYLE = {
    "font.size": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.edgecolor": "#333333",
    "axes.labelcolor": "#333333",
    "xtick.color": "#333333",
    "ytick.color": "#333333",
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 4,
    "ytick.major.size": 4,
    "axes.linewidth": 0.8,
    "legend.frameon": False,
    "legend.fontsize": 8,
}



def _style_axis(ax, offset=6, trim=True):
    """Remove top/right borders and style the axes."""

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.spines["left"].set_position(("outward", offset))
    ax.spines["bottom"].set_position(("outward", offset))

    if trim:
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()

        ax.spines["bottom"].set_bounds(
            min(xlim), max(xlim)
        )

        ax.spines["left"].set_bounds(
            min(ylim), max(ylim)
        )


def _panel_label(ax, text):
    """Small label in the top-left corner, e.g. 'a) DENV-1'."""
    ax.text(0.0, 1.06, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=10, color="#333333")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _to_frame(y, columns=None):
    """Turn a Series / array / DataFrame into a DataFrame of the chosen columns."""
    if hasattr(y, "columns"):
        return y[list(columns)] if columns is not None else y
    if isinstance(y, pd.Series):
        return y.to_frame(name=y.name if y.name is not None else "value")
    arr = np.asarray(y)
    if arr.ndim == 2:
        return pd.DataFrame(arr, columns=columns)
    return pd.DataFrame({"value": arr})


def _colors_for(cols, color):
    """One colour per column: the same colour for all, or the palette."""
    if color is not None:
        return {c: color for c in cols}
    return {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(cols)}


def _set_ticks(ax, xtick_step=None, max_xticks=6):
    if xtick_step is not None:
        ax.xaxis.set_major_locator(MultipleLocator(xtick_step))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(nbins=max_xticks))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))


# Plot kinds that use x (time) on the x-axis vs. ones that show distributions
X_KINDS = {"line", "step", "scatter", "bar"}
DIST_KINDS = {"hist", "box"}


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def plot_time_series(x, y, columns=None, kind="line", color=None, lwd=1.0,
                     xlabel=None, ylabel=None, title=None, xlim=None, ylim=None,
                     legend=True, save=False, show=False, figsize=None,
                     window=None, n_panels=1, separate=False, ncols=1,
                     xtick_step=None, max_xticks=6,
                     bins=50, alpha=None, s=8, threshold=None):
    """
    Plot any data in any style, in a clean journal-figure look.

    kind       : "line", "step", "scatter", "bar"  (x on the x-axis)
                 "hist", "box"                   (distribution of y; x ignored)
    columns    : which columns of y to plot (default: all)
    color      : one colour for everything; default palette starts pink
    title      : label in the top-left corner, e.g. "a) DENV-1"
    save       : file path to save the figure to (the folder must exist)

    Layout
    separate   : True -> each column gets its own panel, labelled a), b), c) ...
    ncols      : number of panel columns when separate=True
    n_panels   : split the x range into this many stacked panels (when separate=False)
    window     : (start, end) in x units -> plot only that slice of x

    Ticks
    xtick_step : a tick every N units
    max_xticks : otherwise use up to this many ticks
    """
    if kind not in X_KINDS | DIST_KINDS:
        raise ValueError("kind must be one of {}".format(sorted(X_KINDS | DIST_KINDS)))

    df = _to_frame(y, columns).reset_index(drop=True)
    cols = list(df.columns)
    colors = _colors_for(cols, color)
    x = pd.Series(np.arange(len(df)) if x is None else np.asarray(x))

    # Keep only the requested slice of x
    if window is not None:
        mask = ((x >= window[0]) & (x <= window[1])).to_numpy()
        x, df = x[mask].reset_index(drop=True), df[mask].reset_index(drop=True)

    # ---- Work out the panels: (columns in it, x range, label) ----
    letters = "abcdefghijklmnopqrstuvwxyz"
    panels = []
    if separate:
        for i, c in enumerate(cols):
            panels.append(([c], None, "{}) {}".format(letters[i % 26], c)))
    elif kind in X_KINDS and n_panels > 1:
        lo, hi = x.min(), x.max()
        for i in range(n_panels):
            a = lo + (hi - lo) * i / n_panels
            b = lo + (hi - lo) * (i + 1) / n_panels
            panels.append((cols, (a, b), "{})".format(letters[i % 26])))
    else:
        panels.append((cols, None, title))

    n = len(panels)
    ncols = max(1, min(ncols, n))
    nrows = int(np.ceil(n / ncols))
    if figsize is None:
        figsize = (5.0 * ncols, 2.4 * nrows + 0.3)

    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(nrows, ncols, figsize=figsize, squeeze=False)
        axes = axes.ravel()

        for ax, (pcols, xrange, label) in zip(axes, panels):
            # -------- Distribution plots --------
            if kind in DIST_KINDS:
                data = [df[c].dropna().to_numpy() for c in pcols]
                if kind == "hist":
                    for c, d in zip(pcols, data):
                        ax.hist(d, bins=bins, color=colors[c], label=c,
                                alpha=alpha if alpha is not None else (1 if len(pcols) == 1 else 0.6))
                    ax.xaxis.set_major_locator(MaxNLocator(nbins=max_xticks))
                elif kind == "box":
                    parts = ax.boxplot(data, patch_artist=True, widths=0.5,
                                       medianprops=dict(color="#333333"))
                    for patch, c in zip(parts["boxes"], pcols):
                        patch.set_facecolor(colors[c])
                        patch.set_alpha(alpha if alpha is not None else 0.8)
                    ax.set_xticks(range(1, len(pcols) + 1))
                    ax.set_xticklabels(pcols)
                ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
                if ylim:
                    ax.set_ylim(ylim)

            # -------- x-axis plots --------
            else:
                if xrange is None:
                    lo, hi = x.min(), x.max()
                else:
                    lo, hi = xrange
                m = ((x >= lo) & (x <= hi)).to_numpy()
                xi = x[m]

                ux = np.sort(xi.unique())
                if len(ux) > 1:
                    bar_width = np.median(np.diff(ux)) * 0.8
                else:
                    bar_width = 0.8

                for c in pcols:
                    yi = df.loc[m, c]
                    clr = colors[c]
                    if kind == "line":
                        ax.plot(xi, yi, linewidth=lwd, color=clr, label=c)
                    elif kind == "step":
                        ax.step(xi, yi, linewidth=lwd, color=clr, label=c, where="post")
                    elif kind == "scatter":
                        ax.scatter(xi, yi, s=s, color=clr, label=c, linewidths=0,
                                   alpha=alpha if alpha is not None else 0.8)
                    elif kind == "bar":
                        ax.bar(xi, yi, width=bar_width, color=clr, label=c,
                               alpha=alpha if alpha is not None else 0.9)

                if threshold is not None:
                    ax.axhline(
                        y=threshold,
                        color="black",
                        linestyle=":",
                        linewidth=1.2,
                        label=f"Threshold = {threshold}"
                    )

                ax.set_xlim(xlim if xlim else (lo, hi))
                if ylim:
                    ax.set_ylim(ylim)
                _set_ticks(ax, xtick_step, max_xticks)

            if legend and kind != "box":
                handles, labels = ax.get_legend_handles_labels()

                if handles:
                    ax.legend(loc="upper right")
            if label:
                _panel_label(ax, label)
            if ylabel:
                ax.set_ylabel(ylabel)
            if xlabel:
                ax.set_xlabel(xlabel)
            _style_axis(ax, trim=kind != "box")

        # Hide unused grid cells
        for ax in axes[n:]:
            ax.set_visible(False)

        if title and n > 1:
            fig.suptitle(title, x=0.02, ha="left", fontsize=11)

        fig.tight_layout()

    if save:
        fig.savefig(save, dpi=300, bbox_inches="tight")
        print("Saved {}".format(save))
    if show:
        plt.show()
    return fig


if __name__ == "__main__":
    # Example
    data = pd.read_csv(
        "experiments/lr_4_5_splits_predictions.csv"
    )

    y_cols = ["D_t"]

    one = data[data["model"] == 49]

    x = one["time"]
    y = one[y_cols]

    plot_time_series(
        x=x,
        y=y,
        kind="line",
        threshold=0.5,
        xlabel="Time",
        ylabel="D_t",
        title="D_t across model 49",
        lwd=0.8,
        figsize=(8, 4),
        show=True,
        save="experiments/plot_D_t_for_49.png"
    )

    # One series, styled like the reference figure
    # plot_time_series(x, one["signature_1"], kind="line", title="a) signature_1",
    #                  xlabel="Time", ylabel="Value", show=True)

    # # Every column in its own labelled panel: a) signature_0, b) signature_1, ...
    # plot_time_series(x, y, kind="line", separate=True, ncols=2,
    #                  xlabel="Time", ylabel="Value", show=True)

    # # A tick every 500 days
    # plot_time_series(x, y, kind="line", xtick_step=500,
    #                  title="a)", xlabel="Time", show=True)

    # # Same style for the other kinds
    # plot_time_series(x, y, kind="scatter", window=(0, 2000), xlabel="Time", show=True)

    # # Distributions can use all simulations together
    # plot_time_series(None, data[y_cols], kind="hist", separate=True, ncols=2,
    #                  xlabel="Value", show=True)
    # plot_time_series(None, data[y_cols], kind="box", title="a) Box plot", show=True)