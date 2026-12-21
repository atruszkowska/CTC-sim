import os
import numpy as np
import matplotlib.pyplot as plt

dt = 0.001
t_min = 3.0
res_dir = "results"
out_dir = "time_series"

# Using the distinct color schemes from boxplots.py for 1 vs 2 cells
main_colors = {1: "#800610", 2: "#0B3C5D"}
pale_colors = {1: "#E63946", 2: "#1F77B4"}

plt.rcParams.update({
    "font.size": 18,
    "axes.labelsize": 18,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 18,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
})


def get_realization_timeseries(filepath):
    """Returns a list of (tv, mean_vx) tuples for t >= t_min for each realization."""
    data = np.atleast_2d(np.loadtxt(filepath))
    realizations = data[:, 3].astype(int)
    series_list = []

    for r in np.unique(realizations):
        data_r = data[realizations == r]
        unique_steps = np.unique(data_r[:, 2])
        mean_vx = []

        for i in range(len(unique_steps) - 1):
            s1, s2 = unique_steps[i], unique_steps[i + 1]
            current = data_r[data_r[:, 2] == s1]
            next_step = data_r[data_r[:, 2] == s2]

            vx_cells = (next_step[:, 0] - current[:, 0]) / ((s2 - s1) * dt)
            mean_vx.append(np.mean(vx_cells))

        tv = unique_steps[1:] * dt
        mean_vx = np.array(mean_vx)

        # Keep only data from t >= 3.0 s
        mask = tv >= t_min
        if np.any(mask):
            series_list.append((tv[mask], mean_vx[mask]))

    return series_list


# Group all realization time series by (dPdL, prob, Ncells)
grouped_series = {}

for filename in os.listdir(res_dir):
    if not filename.startswith("results_") or not filename.endswith(".txt"):
        continue

    stem = os.path.splitext(filename)[0]

    try:
        name, Ncells_str, dPdL_str, prob_str = stem.rsplit("_", 3)
        Ncells = int(Ncells_str)
        dPdL = float(dPdL_str)
        prob = float(prob_str)
    except ValueError:
        continue

    if Ncells not in [1, 2]:
        continue

    filepath = os.path.join(res_dir, filename)
    series_list = get_realization_timeseries(filepath)

    if not series_list:
        continue

    key = (dPdL, prob, Ncells)
    if key not in grouped_series:
        grouped_series[key] = []

    grouped_series[key].extend(series_list)


# Generate and save one time-series plot per (dPdL, prob, Ncells) dataset
for (dPdL, prob, Ncells), all_series in sorted(grouped_series.items()):
    fig, ax = plt.subplots(figsize=(9, 6))

    # Plot individual realizations from 3s onward
    for tv, vx in all_series:
        ax.plot(
            tv,
            vx,
            color=pale_colors[Ncells],
            alpha=0.6,
            linewidth=1.2,
        )

    ax.set_xlabel("Time (s)")
    ax.set_ylabel(r"Instantaneous $x$-velocity (m/s)")
    ax.set_title(
        rf"$dP/dL = {dPdL:.2e}$, $p = {prob:.2f}$ ({Ncells} cell{'s' if Ncells > 1 else ''})",
        fontsize=16,
    )

    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    base_name = f"timeseries_N{Ncells}_dPdL_{dPdL:.2e}_prob_{prob:.2f}"
    fig.savefig(os.path.join(out_dir, f"{base_name}.svg"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, f"{base_name}.png"), dpi=600, bbox_inches="tight")

    plt.close(fig)

print(f"Saved {len(grouped_series)} time-series plots to '{out_dir}/'.")
