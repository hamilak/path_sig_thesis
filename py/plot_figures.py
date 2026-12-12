import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, MaxNLocator
from pathlib import Path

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
        print("Showing figure...")
        plt.show()
    return fig


def _draw_auc_panel(
    ax,
    data,
    panel_label,
    color,
    series_label,
    threshold=0.7,
    xtick_step=500,
    ytick_step=0.1,
    ylim=(0.1, 1.0),
):
    x = data["time"]
    y = data["pooled_auc"]

    ax.plot(x, y, color=color, linewidth=1.2, label=series_label)

    above = y > threshold
    if above.any():
        first_idx = np.flatnonzero(above.to_numpy())[0]
        crossing_time = x.iloc[first_idx]
        ax.axvline(
            x=crossing_time,
            color=color,
            linestyle=":",
            linewidth=1.1,
            label=f"AUC > {threshold} at t = {crossing_time}",
        )

    ax.axhline(
        y=0.5,
        color="black",
        linestyle="--",
        linewidth=1.1,
        label="Baseline = 0.5",
    )

    _panel_label(ax, panel_label)
    ax.set_xlabel("Time")
    ax.set_ylabel("AUC")

    if ylim is not None:
        ax.set_ylim(ylim)
    if xtick_step is not None:
        ax.xaxis.set_major_locator(MultipleLocator(xtick_step))
    if ytick_step is not None:
        ax.yaxis.set_major_locator(MultipleLocator(ytick_step))

    ax.legend(loc="best")
    _style_axis(ax)


def plot_auc(
    folder="./experiments",
    figures_folder="./figures",
    depth=4,
    window_sizes=None,
    xtick_step=500,
    ytick_step=0.1,
    ylim=(0.1, 1.0),
    threshold=0.7,
):
    folder = Path(folder)
    figures_folder = Path(figures_folder)
    figures_folder.mkdir(parents=True, exist_ok=True)

    if window_sizes is None:
        raise ValueError("window_sizes must be provided")

    dataset_info = {
        "normal": ("Normal", "#E8185D"),
        "concave": ("Concave", "#2C6FB7"),
        "convex": ("Convex", "#F2A007"),
        "covar": ("Covariates", "#2E9E63"),
    }
    letters = "abcdefghijklmnopqrstuvwxyz"

    auc_files = list(folder.glob("*_auc_by_time.csv"))
    by_window = {}

    for file in auc_files:
        name = file.stem.replace("_auc_by_time", "")
        dataset_name = next(
            (key for key in ["concave", "convex", "covar"] if f"-{key}" in name),
            "normal",
        )
        for window_size in window_sizes:
            if name.endswith(f"_w{window_size}"):
                by_window.setdefault(window_size, {})[dataset_name] = pd.read_csv(file)
                break

    # 1. One figure per window (4 panels = 4 data types)
    for window_size in window_sizes:
        datasets = by_window.get(window_size, {})
        if not datasets:
            print(f"No AUC data found for window {window_size}")
            continue

        with plt.rc_context(STYLE):
            fig, axes = plt.subplots(2, 2, figsize=(10, 6))
            axes = axes.ravel()

            for idx, (ax, (dataset_name, (label, color))) in enumerate(
                zip(axes, dataset_info.items())
            ):
                if dataset_name not in datasets:
                    print(f"Warning: {label} missing for window {window_size}")
                    ax.set_visible(False)
                    continue

                _draw_auc_panel(
                    ax=ax,
                    data=datasets[dataset_name],
                    panel_label=f"{letters[idx]}) {label}",
                    color=color,
                    series_label=label,
                    threshold=threshold,
                    xtick_step=xtick_step,
                    ytick_step=ytick_step,
                    ylim=ylim,
                )

            fig.suptitle(
                f"AUC over time (window = {window_size})",
                x=0.02,
                ha="left",
                fontsize=11,
            )
            fig.tight_layout()

            save_name = figures_folder / f"fig_{depth}_w{window_size}_auc.png"
            fig.savefig(save_name, dpi=300, bbox_inches="tight")
            print(f"Saved: {save_name}")
            plt.close(fig)

    # 2. One figure per data type (panels = all window sizes)
    n_win = len(window_sizes)
    ncols = 2 if n_win > 1 else 1
    nrows = int(np.ceil(n_win / ncols))
    win_figsize = (5.0 * ncols, 3.0 * nrows + 0.4)

    for dataset_name, (label, color) in dataset_info.items():
        available_windows = [
            w for w in window_sizes if dataset_name in by_window.get(w, {})
        ]
        if not available_windows:
            print(f"No AUC data found for dataset {label}")
            continue

        with plt.rc_context(STYLE):
            fig, axes = plt.subplots(nrows, ncols, figsize=win_figsize, squeeze=False)
            axes = axes.ravel()

            for idx, (ax, window_size) in enumerate(zip(axes, window_sizes)):
                if dataset_name not in by_window.get(window_size, {}):
                    print(f"Warning: window {window_size} missing for {label}")
                    ax.set_visible(False)
                    continue

                _draw_auc_panel(
                    ax=ax,
                    data=by_window[window_size][dataset_name],
                    panel_label=f"{letters[idx]}) Window = {window_size}",
                    color=color,
                    series_label=f"w = {window_size}",
                    threshold=threshold,
                    xtick_step=xtick_step,
                    ytick_step=ytick_step,
                    ylim=ylim,
                )

            for ax in axes[n_win:]:
                ax.set_visible(False)

            fig.suptitle(
                f"AUC over time ({label})",
                x=0.02,
                ha="left",
                fontsize=11,
            )
            fig.tight_layout()

            save_name = figures_folder / f"fig_{depth}_{dataset_name}_auc.png"
            fig.savefig(save_name, dpi=300, bbox_inches="tight")
            print(f"Saved: {save_name}")
            plt.close(fig)

    print("All AUC figures saved.")

def plot_auc_by_time(
    x,
    pooled_auc,
    # mean_auc,
    xlabel="Time",
    ylabel="AUC",
    title=None,
    baseline=0.5,
    threshold=0.7,
    lwd=1.2,
    xlim=None,
    ylim=(0, 1),
    figsize=(8, 4),
    xtick_step=500,
    save=False,
    show=False,
):
    with plt.rc_context(STYLE):

        fig, ax = plt.subplots(figsize=figsize)

        # Pooled AUC
        ax.plot(
            x,
            pooled_auc,
            color="#2C6FB7",
            linewidth=lwd,
            label="Pooled AUC"
        )

        # # Mean AUC
        # ax.plot(
        #     x,
        #     mean_auc,
        #     color="#E67E22",
        #     linewidth=lwd,
        #     label="Mean AUC"
        # )

        # Baseline
        ax.axhline(
            y=baseline,
            color="#E8185D",
            linestyle="--",
            linewidth=1.1,
            label=f"Baseline = {baseline}"
        )

        # First pooled AUC crossing
        above_pooled = pooled_auc > threshold

        if above_pooled.any():
            first_idx = np.argmax(above_pooled.to_numpy())
            crossing_time = x.iloc[first_idx]

            ax.axvline(
                x=crossing_time,
                color="#2C6FB7",
                linestyle=":",
                linewidth=1.2,
                label=f"Pooled AUC > {threshold}: {crossing_time}"
            )

        # # First mean AUC crossing
        # above_mean = mean_auc > threshold

        # if above_mean.any():
        #     first_idx = np.argmax(above_mean.to_numpy())
        #     crossing_time = x.iloc[first_idx]

        #     ax.axvline(
        #         x=crossing_time,
        #         color="#E67E22",
        #         linestyle=":",
        #         linewidth=1.2,
        #         label=f"Mean AUC > {threshold}: {crossing_time}"
        #     )

        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)

        if title:
            _panel_label(ax, title)

        if xlim:
            ax.set_xlim(xlim)

        if ylim:
            ax.set_ylim(ylim)

        _set_ticks(ax, xtick_step=xtick_step)

        ax.legend(loc="best")

        _style_axis(ax)

        fig.tight_layout()

        if save:
            fig.savefig(save, dpi=300, bbox_inches="tight")
            print(f"Saved {save}")

        if show:
            plt.show()

        return fig

if __name__ == "__main__":
    # Example
    data_e = pd.read_csv(
            "./data/backup-01-14/data_15.csv"
    )
    data = pd.read_csv(
            "./data/backup-01-14/data_7000.csv"
        )
    
    print("read data")
    print(data_e.head(5))

    y = data_e["I"].cumsum()
    y_non_e = data["I"].cumsum()

    print("plotting")

    plot_time_series(
        x=data["time"],
        y=y_non_e,
        kind="line",
        color="#E8185D",
        xlabel="Time",
        ylabel="Incidence",
        lwd=1.2,
        save="non-emerging.png",
    )

    plot_time_series(
        x=data_e["time"],
        y=y,
        kind="line",
        color="#2C6FB7",
        xlabel="Time",
        ylabel="Incidence",
        lwd=1.2,
        save="emerging.png", 
    )

    plot_time_series(
            x=data["time"],
            y=data["R0"],
            kind="line",
            color="#E8185D",
            xlabel="Time",
            ylabel="Incidence",
            lwd=1.2,
            ylim=(0, 1),
            save="non-emergingR0.png",
        )
    
    plot_time_series(
        x=data_e["time"],
        y=data_e["R0"],
        kind="line",
        color="#2C6FB7",
        xlabel="Time",
        ylabel="Incidence",
        lwd=1.2,
        save="emergingR0.png", 
    )