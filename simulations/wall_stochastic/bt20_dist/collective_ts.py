import os
import numpy as np
import matplotlib.pyplot as plt

dt = 0.001
t_min = 3.0
res_dir = "results"
out_dir = "collective_time_series"
os.makedirs(out_dir, exist_ok=True)

# Indices of the 3 realizations to plot, their line styles, and their colors
realization_indices = [0, 1, 2]
line_styles = ["-", "--", "-."]  # solid, dashed, dash-dot (use ":" for dotted)
line_colors = ["#800610", "#1F77B4", "#2A9D8F"]  # distinct colors per realization

# Axis limits (set to None for automatic scaling on either bound)
x_limits = (3.0, 120.0)
y_limits = (None, None)

plt.rcParams.update({
    "font.size": 18,
    "axes.labelsize": 18,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 14,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
})


def get_realization_timeseries(filepath):
    """Returns a list of (r, tv, mean_vx) tuples for t >= t_min for each realization."""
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
            series_list.append((r, tv[mask], mean_vx[mask]))

    return series_list


# Group all realization time series by (dPdL, prob, gauss_std, Ncells)
grouped_series = {}

for filename in sorted(os.listdir(res_dir)):
    if not filename.startswith("results_") or not filename.endswith(".txt"):
        continue

    stem = os.path.splitext(filename)[0]
    parts = stem.split("_")

    try:
        if len(parts) == 4:
            # results_Ncells_dPdL_prob (inside bt20_prob)
            _, Ncells_str, dPdL_str, prob_str = parts
            gauss_std = None
        elif len(parts) == 5:
            # results_Ncells_dPdL_prob_std (inside bt20_dist)
            _, Ncells_str, dPdL_str, prob_str, std_str = parts
            gauss_std = float(std_str)
        else:
            continue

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

    key = (dPdL, prob, gauss_std, Ncells)
    if key not in grouped_series:
        grouped_series[key] = []

    grouped_series[key].extend(series_list)


# Generate and save one collective time-series plot per dataset
for (dPdL, prob, gauss_std, Ncells), all_series in sorted(
    grouped_series.items(), key=lambda item: (item[0][0], item[0][1], item[0][2] or 0.0, item[0][3])
):
    fig, ax = plt.subplots(figsize=(9, 6))

    for idx, ls, color in zip(realization_indices, line_styles, line_colors):
        if idx >= len(all_series):
            continue
        r, tv, vx = all_series[idx]
        ax.plot(
            tv,
            vx,
            color=color,
            linestyle=ls,
            linewidth=1.5,
            label=f"Realization {r}",
        )

    ax.set_xlim(x_limits)
    ax.set_ylim(y_limits)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(r"Instantaneous $x$-velocity (m/s)")

    std_title = f", $\\sigma = {gauss_std:.2f}$" if gauss_std is not None else ""
    ax.set_title(
        rf"$dP/dL = {dPdL:.2e}$, $p = {prob:.2f}${std_title} ({Ncells} cell{'s' if Ncells > 1 else ''})",
        fontsize=16,
    )
    ax.legend(frameon=False)

    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    std_suffix = f"_std_{gauss_std:.2f}" if gauss_std is not None else ""
    base_name = f"timeseries_N{Ncells}_dPdL_{dPdL:.2e}_prob_{prob:.2f}{std_suffix}"
    fig.savefig(os.path.join(out_dir, f"{base_name}.svg"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, f"{base_name}.png"), dpi=600, bbox_inches="tight")

    plt.close(fig)

print(f"Saved {len(grouped_series)} time-series plots to '{out_dir}/'.")
