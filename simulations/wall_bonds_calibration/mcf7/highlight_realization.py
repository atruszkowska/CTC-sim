import matplotlib.pyplot as plt
import numpy as np

dt = 0.001

# Manually set which realization ID to highlight for each Np case
highlight_realizations = {
    1: 50,  # Realization ID for Np=1
    2: 96,  # Realization ID for Np=2
    3: 63,  # Realization ID for Np=3
    4: 6,  # Realization ID for Np=4
    5: 77,  # Realization ID for Np=5
}

color = "#9E3B50"       # Bold burgundy
pale_color = "#DDBFC6"  # Pale dusty rose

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

boxplot_data = []

for Np in range(1, 6):
  data = np.loadtxt(f"results_{Np}.txt")

  x = data[:, 0]
  steps = data[:, 2]
  realizations = data[:, 3].astype(int)

  velocities = {}

  for r in np.unique(realizations):
    mask = realizations == r
    data_r = data[mask]

    unique_steps = np.unique(data_r[:, 2])
    mean_vx = []

    for i in range(len(unique_steps) - 1):
      current = data_r[data_r[:, 2] == unique_steps[i]]
      next_step = data_r[data_r[:, 2] == unique_steps[i + 1]]

      # Cell-by-cell displacement between consecutive steps
      vx_cells = (next_step[:, 0] - current[:, 0]) / (
          (unique_steps[i + 1] - unique_steps[i]) * dt
      )

      # Average cell velocities for this realization
      mean_vx.append(np.mean(vx_cells))

    # Velocity assigned to interval endpoints, converted to µm/s (1e6)
    tv = unique_steps[1:] * dt
    velocities[r] = (tv, np.array(mean_vx) * 1e6)

  all_velocities = np.concatenate(
      [vx[tv >= 3.0] for tv, vx in velocities.values()]
  )

  print(
      f"Np={Np}: mean velocity = {np.mean(all_velocities):.4f} µm/s, standard"
      f" deviation = {np.std(all_velocities):.4f} µm/s"
  )

  # Prints the realization with the largest spike after t >= 3s to the terminal
  r_max = max(
      velocities,
      key=lambda r: np.max(np.abs(velocities[r][1][velocities[r][0] >= 3.0])),
  )
  print(f"Np={Np}: largest spike after 3s in realization {r_max}")

  fig, ax = plt.subplots(figsize=(9, 6))

  # Get the user-defined target realization for this Np
  r_target = highlight_realizations.get(Np, 0)

  # 1. Plot pale lines for non-highlighted realizations
  for r, (tv, vx) in velocities.items():
    if r != r_target:
      ax.plot(tv, vx, color=pale_color, alpha=0.75, linewidth=1.2)

  # 2. Boldly plot ONLY the manually selected realization on top
  if r_target in velocities:
    tv_target, vx_target = velocities[r_target]
    ax.plot(
        tv_target,
        vx_target,
        color=color,
        linewidth=2.5,
        label=f"Realization {r_target}",
    )

  boxplot_data.append(
      np.concatenate([vx[tv >= 3.0] for tv, vx in velocities.values()])
  )

  ax.set_xlabel("Time (s)")
  ax.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")
  ax.set_xlim(0, 120)
  ax.set_ylim(-5, 100)  # Scaled limits in µm/s
  ax.legend(frameon=False)
  ax.tick_params(direction="in", length=5, width=1.2)
  ax.spines["top"].set_visible(False)
  ax.spines["right"].set_visible(False)

  fig.tight_layout()
  fig.savefig(f"instantaneous_velocity_{Np}.svg", bbox_inches="tight")
  fig.savefig(f"instantaneous_velocity_{Np}.png", dpi=600, bbox_inches="tight")

# Summary Boxplot
fig_box, ax_box = plt.subplots(figsize=(9, 6))

bp = ax_box.boxplot(
    boxplot_data,
    patch_artist=True,
    labels=[f"Np = {Np}" for Np in range(1, 6)],
    boxprops=dict(facecolor=pale_color, color=color, linewidth=1.5),
    medianprops=dict(color=color, linewidth=2.5),
    whiskerprops=dict(color=color, linewidth=1.5),
    capprops=dict(color=color, linewidth=1.5),
    flierprops=dict(
        marker="o",
        markerfacecolor=color,
        markeredgecolor=color,
        markersize=4,
        alpha=0.5,
    ),
)

ax_box.set_xlabel("Number of particles (Np)")
ax_box.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")
ax_box.tick_params(direction="in", length=5, width=1.2)
ax_box.spines["top"].set_visible(False)
ax_box.spines["right"].set_visible(False)

fig_box.tight_layout()
fig_box.savefig("velocity_boxplot.pdf", bbox_inches="tight")
fig_box.savefig("velocity_boxplot.png", dpi=600, bbox_inches="tight")

plt.show()
