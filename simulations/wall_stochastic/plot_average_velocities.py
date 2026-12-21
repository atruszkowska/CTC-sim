import os
import numpy as np
import matplotlib.pyplot as plt

dt = 0.001
t_min = 3.0
target_dPdL = 1.33e3  # Matches 1.33e+03 / 1333.3

prob_dir = os.path.join("bt20_prob", "results")
dist_dir = os.path.join("bt20_dist", "results")

# Colors by cell count (matching earlier scripts)
cell_colors = {1: "#E63946", 2: "#1F77B4"}

# Distinct line styles and markers for grayscale legibility across bonding probabilities
style_cycle = [
    ("-", "o"),    # solid + circle
    ("--", "s"),   # dashed + square
    ("-.", "^"),   # dash-dot + triangle
    (":", "D"),    # dotted + diamond
]

plt.rcParams.update({
    "font.size": 18,
    "axes.labelsize": 18,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 14,
    "axes.linewidth": 1.2,
    "lines.linewidth": 2.0,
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


# Collect velocities keyed by (Ncells, prob, gauss_std)
velocity_data = {}

# 1. Constant-property runs from bt20_prob (gauss_std = 0.0)
for filename in sorted(os.listdir(prob_dir)):
    if not filename.startswith("results_") or not filename.endswith(".txt"):
        continue

    stem = os.path.splitext(filename)[0]
    try:
        name, Ncells_str, dPdL_str, prob_str = stem.rsplit("_", 3)
        Ncells = int(Ncells_str)
        dPdL = float(dPdL_str)
        prob = float(prob_str)
        gauss_std = 0.0
    except ValueError:
        continue

    if Ncells not in [1, 2] or not np.isclose(dPdL, target_dPdL, rtol=1e-2):
        continue

    vx = calculate_velocities(os.path.join(prob_dir, filename))
    if len(vx) == 0:
        continue

    velocity_data.setdefault((Ncells, prob, gauss_std), []).append(vx)

# 2. Gaussian-distributed runs from bt20_dist
for filename in sorted(os.listdir(dist_dir)):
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

    vx = calculate_velocities(os.path.join(dist_dir, filename))
    if len(vx) == 0:
        continue

    velocity_data.setdefault((Ncells, prob, gauss_std), []).append(vx)


# Print summary statistics for ALL cases (including prob = 0)
mean_velocities = {}

for (Ncells, prob, gauss_std), vx_list in sorted(velocity_data.items()):
    vx_um = np.concatenate(vx_list) * 1e6
    mean_v = np.mean(vx_um)
    std_v = np.std(vx_um)
    mean_velocities[(Ncells, prob, gauss_std)] = mean_v

    src = "bt20_prob" if np.isclose(gauss_std, 0.0) else "bt20_dist"
    print(
        f"[{src}] Ncells = {Ncells}, prob = {prob:.2f}, std = {gauss_std:.2f} | "
        f"mean = {mean_v:.3f} µm/s, std = {std_v:.3f} µm/s"
    )


# Plot line series with Gaussian std on x-axis, one line per (Ncells, prob) excluding prob = 0
nonzero_keys = [k for k in mean_velocities if not np.isclose(k[1], 0.0)]

if nonzero_keys:
    all_probs = sorted(set(k[1] for k in nonzero_keys))
    all_stds = sorted(set(k[2] for k in nonzero_keys))

    fig, ax = plt.subplots(figsize=(10, 6.5))

    for Ncells in [1, 2]:
        for idx, p in enumerate(all_probs):
            pts = sorted(
                (s, mean_velocities[(Ncells, p, s)])
                for s in all_stds
                if (Ncells, p, s) in mean_velocities
            )
            if not pts:
                continue

            xs, ys = zip(*pts)
            ls, marker = style_cycle[idx % len(style_cycle)]
            cell_label = f"{Ncells} cell{'s' if Ncells > 1 else ''}"

            ax.plot(
                xs,
                ys,
                linestyle=ls,
                marker=marker,
                markersize=8,
                markerfacecolor="white" if Ncells == 2 else cell_colors[Ncells],
                markeredgecolor=cell_colors[Ncells],
                markeredgewidth=1.8,
                color=cell_colors[Ncells],
                label=f"{cell_label}, $p={p:.2f}$",
            )

    ax.set_xticks(all_stds)
    ax.set_xticklabels([f"{s:.2f}" for s in all_stds])
    ax.set_xlabel(r"Gaussian property $\sigma$")
    ax.set_ylabel(r"Mean $x$-velocity ($\mu\mathrm{m/s}$)")

    # Restrict visible axis ranges (replace with your desired min/max)
    ax.set_xlim(-0.01, 0.21)   # e.g., slight padding around [0.00, 0.20]
    ax.set_ylim(2, 3.8)        # e.g., y-axis from 0 to 150 µm/s

    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(frameon=False, ncol=2)

    fig.tight_layout()

    output_name = f"mean_velocity_vs_std_dPdL_{target_dPdL:.2e}"
    fig.savefig(f"{output_name}.svg", bbox_inches="tight")
    fig.savefig(f"{output_name}.pdf", bbox_inches="tight")
    fig.savefig(f"{output_name}.png", dpi=600, bbox_inches="tight")

    plt.show()
