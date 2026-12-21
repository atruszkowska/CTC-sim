import os
import numpy as np
import matplotlib.pyplot as plt

# --- User Settings ---
target_dPdL = 1333.3
target_realizations = [1, 5, 10]          # Change to the 3 realization IDs you want
line_styles = ["-", "--", "-."]           # solid, dashed, dash-dot (use ":" for dotted)
realization_colors = ["#800610", "#1F77B4", "#2A9D8F"]

x_min = 0.0              # X-axis lower limit (s)
x_max = 35.0             # X-axis upper limit (s)
y_min = 0             # Y-axis lower limit (µm/s), or None for auto
y_max = 14	             # Y-axis upper limit (µm/s), or None for auto
t_avg_min = 3.0          # Start time for computing the steady-state average velocity
dt = 0.001
res_dir = "results"
out_dir = "collective_time_series"
os.makedirs(out_dir, exist_ok=True)
save_only = True         # Set to False if you also want plt.show()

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


def get_single_realization(filepath, realization_id):
    """Extracts full (tv, mean_vx) in m/s for a specific realization ID."""
    data = np.atleast_2d(np.loadtxt(filepath))
    realizations = data[:, 3].astype(int)

    if realization_id not in realizations:
        return None, np.unique(realizations)

    data_r = data[realizations == realization_id]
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

    return (tv, mean_vx), np.unique(realizations)


# Collect matching datasets keyed by (dPdL, prob, gauss_std, Ncells) -> {r: [(tv, vx), ...]}
matched_datasets = {}

for filename in sorted(os.listdir(res_dir)):
    if not filename.startswith("results_") or not filename.endswith(".txt"):
        continue

    stem = os.path.splitext(filename)[0]

    try:
        name, Ncells_str, dPdL_str, prob_str, std_str = stem.rsplit("_", 4)
        Ncells = int(Ncells_str)
        dPdL = float(dPdL_str)
        prob = float(prob_str)
        gauss_std = float(std_str)
    except ValueError:
        continue

    if Ncells not in [1, 2] or not np.isclose(dPdL, target_dPdL, rtol=1e-2):
        continue

    filepath = os.path.join(res_dir, filename)
    key = (dPdL, prob, gauss_std, Ncells)

    for r in target_realizations:
        result, available_r = get_single_realization(filepath, r)
        if result is None:
            print(
                f"Realization {r} not found in {filename}. "
                f"Available IDs: {available_r}"
            )
            continue
        matched_datasets.setdefault(key, {}).setdefault(r, []).append(result)


# Plot and print average velocity after 3s for each (prob, gauss_std, Ncells) combination
for (dPdL, prob, gauss_std, Ncells), r_dict in sorted(matched_datasets.items()):
    fig, ax = plt.subplots(figsize=(9, 6))

    for r, ls, color in zip(target_realizations, line_styles, realization_colors):
        if r not in r_dict:
            continue

        series_list = r_dict[r]
        steady_vx = np.concatenate([
            vx[tv >= t_avg_min] for tv, vx in series_list if np.any(tv >= t_avg_min)
        ])

        if len(steady_vx) > 0:
            print(
                f"dP/dL = {dPdL:.2e}, prob = {prob:.2f}, std = {gauss_std:.2f}, Ncells = {Ncells}, r = {r} | "
                f"t >= {t_avg_min}s: mean = {np.mean(steady_vx)*1e6:.3f} µm/s, "
                f"std = {np.std(steady_vx)*1e6:.3f} µm/s"
            )

        for idx, (tv, vx) in enumerate(series_list):
            plot_mask = (tv >= x_min) & (tv <= x_max)
            if not np.any(plot_mask):
                continue

            label = (
                f"Realization {r}"
                if len(series_list) == 1
                else f"Realization {r} (file {idx + 1})"
            )
            ax.plot(
                tv[plot_mask],
                vx[plot_mask] * 1e6,
                color=color,
                linestyle=ls,
                linewidth=1.5,
                label=label,
            )

    ax.set_xlim(x_min, x_max)
    ax.set_ylim(y_min, y_max)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")
    ax.set_title(
        rf"$dP/dL = {dPdL:.2e}$, $p = {prob:.2f}$, $\sigma = {gauss_std:.2f}$ ({Ncells} cell{'s' if Ncells > 1 else ''})",
        fontsize=16,
    )

    ax.legend(frameon=False)
    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()

    r_tag = "_".join(map(str, target_realizations))
    base_name = (
        f"timeseries_N{Ncells}_dPdL_{dPdL:.2e}_prob_{prob:.2f}_std_{gauss_std:.2f}_r{r_tag}"
    )
    fig.savefig(os.path.join(out_dir, f"{base_name}.svg"), bbox_inches="tight")
    fig.savefig(os.path.join(out_dir, f"{base_name}.png"), dpi=600, bbox_inches="tight")

    if save_only:
        plt.close(fig)
    else:
        plt.show()

print(
    f"Saved {len(matched_datasets)} plots for dP/dL = {target_dPdL}, "
    f"realizations {target_realizations} to '{out_dir}/'."
)
