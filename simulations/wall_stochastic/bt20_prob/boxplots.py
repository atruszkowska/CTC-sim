
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

dt = 0.001
t_min = 3.0
res_dir = "results"

# Boxplot colors
face_colors = {1: "#E63946", 2: "#1F77B4"}
edge_colors = {1: "#800610", 2: "#0B3C5D"}

plt.rcParams.update({
    "font.size": 18,
    "axes.labelsize": 18,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 16,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
})


def calculate_velocities(filepath):
    data = np.atleast_2d(np.loadtxt(filepath))

    realizations = data[:, 3].astype(int)
    velocities = []

    for r in np.unique(realizations):
        data_r = data[realizations == r]
        unique_steps = np.unique(data_r[:, 2])

        mean_vx = []

        for i in range(len(unique_steps) - 1):
            s1, s2 = unique_steps[i], unique_steps[i + 1]

            current = data_r[data_r[:, 2] == s1]
            next_step = data_r[data_r[:, 2] == s2]

            vx_cells = (next_step[:, 0] - current[:, 0]) / (
                (s2 - s1) * dt
            )
            mean_vx.append(np.mean(vx_cells))

        tv = unique_steps[1:] * dt
        mean_vx = np.array(mean_vx)

        velocities.extend(mean_vx[tv >= t_min])

    return np.array(velocities)


# Organize data by pressure gradient, probability, and cell number
boxplot_data = {}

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
    vx = calculate_velocities(filepath)

    if len(vx) == 0:
        continue

    key = (dPdL, prob, Ncells)

    if key not in boxplot_data:
        boxplot_data[key] = []

    boxplot_data[key].append(vx)

# Generate one figure for each pressure gradient
dPdL_values = sorted(set(key[0] for key in boxplot_data))

for dPdL in dPdL_values:

    probabilities = sorted(
        set(key[1] for key in boxplot_data if key[0] == dPdL)
    )

    plot_data = []
    positions = []
    colors = []
    edgecolors = []

    for i, prob in enumerate(probabilities):
        for j, Ncells in enumerate([1, 2]):

            key = (dPdL, prob, Ncells)

            if key not in boxplot_data:
                continue

            vx = np.concatenate(boxplot_data[key]) * 1e6

            plot_data.append(vx)

            # Place the two cell-number boxplots side by side
            position = i + (-0.2 if Ncells == 1 else 0.2)
            positions.append(position)

            colors.append(face_colors[Ncells])
            edgecolors.append(edge_colors[Ncells])

            print(
                f"dP/dL = {dPdL:.2e}, "
                f"prob = {prob:.2f}, Ncells = {Ncells}: "
                f"mean = {np.mean(vx):.3f} µm/s, "
                f"std = {np.std(vx):.3f} µm/s"
            )

    if not plot_data:
        continue

    fig, ax = plt.subplots(figsize=(10, 6))

    bp = ax.boxplot(
        plot_data,
        positions=positions,
        widths=0.32,
        patch_artist=True,
    )

    # Style individual boxplots
    for i in range(len(plot_data)):
        bp["boxes"][i].set_facecolor(colors[i])
        bp["boxes"][i].set_edgecolor(edgecolors[i])
        bp["boxes"][i].set_linewidth(1.5)
        bp["boxes"][i].set_alpha(0.75)

        bp["medians"][i].set_color(edgecolors[i])
        bp["medians"][i].set_linewidth(2.5)

        for j in [2 * i, 2 * i + 1]:
            bp["whiskers"][j].set_color(edgecolors[i])
            bp["whiskers"][j].set_linewidth(1.5)
            bp["caps"][j].set_color(edgecolors[i])
            bp["caps"][j].set_linewidth(1.5)

        bp["fliers"][i].set_marker("o")
        bp["fliers"][i].set_markerfacecolor(colors[i])
        bp["fliers"][i].set_markeredgecolor(edgecolors[i])
        bp["fliers"][i].set_markersize(4)
        bp["fliers"][i].set_alpha(0.5)

    ax.set_xticks(range(len(probabilities)))
    ax.set_xticklabels([f"{p:.2f}" for p in probabilities])

    ax.set_xlabel("Probability")
    ax.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")

    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    legend_handles = [
        Patch(
            facecolor=face_colors[1],
            edgecolor=edge_colors[1],
            label="1 cell",
            alpha=0.75,
        ),
        Patch(
            facecolor=face_colors[2],
            edgecolor=edge_colors[2],
            label="2 cells",
            alpha=0.75,
        ),
    ]

    ax.legend(handles=legend_handles, frameon=False)

    fig.tight_layout()

    output_name = f"velocity_boxplot_dPdL_{dPdL:.2e}"

    fig.savefig(f"{output_name}.svg", bbox_inches="tight")
    fig.savefig(f"{output_name}.pdf", bbox_inches="tight")
    fig.savefig(f"{output_name}.png", dpi=600, bbox_inches="tight")

    plt.show()

