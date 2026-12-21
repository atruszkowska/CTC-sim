import os
import matplotlib.pyplot as plt
import numpy as np

dt = 0.001
t_min = 3.0
Np_values = [1, 2, 3, 4, 5]

# Subdirectories and x-axis labels
subdirs = ["bt20_parametric", "co_culture", "mcf7"]
labels = ["BT-20 Parametric", "Co-culture", "MCF-7"]

# Color palette along red, purple, and blue tones
face_colors = ["#E63946", "#8E44AD", "#1F77B4"]  # Red, Purple, Blue
edge_colors = ["#800610", "#4A148C", "#0B3C5D"]  # Dark outlines / medians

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
    "font.sans-serif": ["Arial"],  # or "Helvetica", "DejaVu Sans", etc.
})

boxplot_data = []

# Process subdirectories in order: bt20_parametric, co_culture, mcf7
for subdir in subdirs:
  subdir_vx_list = []

  # Aggregate velocity data across Np = 1, 2, 3, 4, 5
  for Np in Np_values:
    filepath = os.path.join(subdir, f"results_{Np}.txt")
    data = np.loadtxt(filepath)

    realizations = data[:, 3].astype(int)
    velocities = {}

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
      velocities[r] = (tv, np.array(mean_vx))

    # Collect velocities after t >= 3.0 s
    filtered_vx = np.concatenate(
        [vx[tv >= t_min] for tv, vx in velocities.values()]
    )
    subdir_vx_list.append(filtered_vx)

  # Combine all Np=1..5 data into a single array for this case
  combined_vx = np.concatenate(subdir_vx_list)

  print(f"{labels[len(boxplot_data)]}: mean = {np.mean(combined_vx)*1e6:.3f} µm/s, "
      f"std = {np.std(combined_vx)*1e6:.3f} µm/s") 

  boxplot_data.append(combined_vx)

# Convert velocities from m/s to µm/s
boxplot_data = [data * 1e6 for data in boxplot_data]

# Create single figure with 3 boxplots
fig_box, ax_box = plt.subplots(figsize=(9, 6))

bp = ax_box.boxplot(
    boxplot_data,
    patch_artist=True,
    labels=labels,
)

# Apply red, purple, and blue color palette individually to each boxplot
for i in range(len(subdirs)):
  # Box fill and border
  bp["boxes"][i].set_facecolor(face_colors[i])
  bp["boxes"][i].set_edgecolor(edge_colors[i])
  bp["boxes"][i].set_linewidth(1.5)
  bp["boxes"][i].set_alpha(0.75)

  # Median line
  bp["medians"][i].set_color(edge_colors[i])
  bp["medians"][i].set_linewidth(2.5)

  # Whiskers and caps (2 per boxplot)
  for j in range(2 * i, 2 * i + 2):
    bp["whiskers"][j].set_color(edge_colors[i])
    bp["whiskers"][j].set_linewidth(1.5)
    bp["caps"][j].set_color(edge_colors[i])
    bp["caps"][j].set_linewidth(1.5)

  # Outliers
  bp["fliers"][i].set_marker("o")
  bp["fliers"][i].set_markerfacecolor(face_colors[i])
  bp["fliers"][i].set_markeredgecolor(edge_colors[i])
  bp["fliers"][i].set_markersize(4)
  bp["fliers"][i].set_alpha(0.5)

ax_box.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")
ax_box.set_xticklabels(["BT20", "Co-culture", "MCF7"])
ax_box.tick_params(direction="in", length=5, width=1.2)
ax_box.spines["top"].set_visible(False)
ax_box.spines["right"].set_visible(False)
ax_box.set_ylim(-10, 60)

fig_box.tight_layout()

# Save output in SVG, PDF, and high-res PNG
fig_box.savefig("velocity_boxplot_comparison_all_Np.svg", bbox_inches="tight")
fig_box.savefig("velocity_boxplot_comparison_all_Np.pdf", bbox_inches="tight")
fig_box.savefig("velocity_boxplot_comparison_all_Np.png", dpi=600, bbox_inches="tight")

plt.show()
