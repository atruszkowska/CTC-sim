import os
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np

dt = 0.001
cell_radius = 8.51e-6  # Particle cell radius in meters
target_time = 0  # Target time in seconds

# User-defined axis limits
user_xlim = (0, 2.5e-4)
user_ylim = (0, 4.5e-5)

# Color palette
color = "#301437"
pale_color = "#c7bac9"

plt.rcParams.update({
    "font.size": 16,
    "axes.labelsize": 16,
    "xtick.labelsize": 14,
    "ytick.labelsize": 14,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
})

# Adjust figure size to match data aspect ratio (4:1 ratio)
if user_xlim is not None and user_ylim is not None:
  dx = user_xlim[1] - user_xlim[0]
  dy = user_ylim[1] - user_ylim[0]
  fig_h = 3.5
  fig_w = fig_h * (dx / dy) + 1.2
  fig_size = (fig_w, fig_h)
else:
  fig_size = (6, 6)

for Np in range(1, 6):
  data = np.loadtxt(f"results_{Np}.txt")

  realizations = data[:, 3].astype(int)
  target_r = np.unique(realizations)[0]
  data_r = data[realizations == target_r]

  target_step = target_time / dt
  unique_steps = np.unique(data_r[:, 2])
  closest_step = unique_steps[np.argmin(np.abs(unique_steps - target_step))]

  past_data = data_r[data_r[:, 2] <= closest_step]
  current_data = data_r[data_r[:, 2] == closest_step]

  # Dynamic limits fallback calculations
  x_min = data_r[:, 0].min() - cell_radius
  x_max = data_r[:, 0].max() + cell_radius
  y_min = data_r[:, 1].min() - cell_radius
  y_max = data_r[:, 1].max() + cell_radius

  x_pad = max((x_max - x_min) * 0.1, cell_radius * 2)
  y_pad = max((y_max - y_min) * 0.1, cell_radius * 2)

  fig, ax = plt.subplots(figsize=fig_size)

  # Plot particle trajectory trails
  for p in range(Np):
    p_history = past_data[p::Np]
    ax.plot(
        p_history[:, 0],
        p_history[:, 1],
        color=pale_color,
        alpha=0.6,
        linewidth=1.2,
    )

  # Draw cell circles at positions
  for p in range(min(Np, len(current_data))):
    circle = Circle(
        (current_data[p, 0], current_data[p, 1]),
        radius=cell_radius,
        facecolor=color,
        edgecolor="none",
        zorder=3,
    )
    ax.add_patch(circle)

  # 1. Set explicit limits
  xlims = user_xlim if user_xlim is not None else (x_min - x_pad, x_max + x_pad)
  ylims = user_ylim if user_ylim is not None else (y_min - y_pad, y_max + y_pad)

  ax.set_xlim(xlims)
  ax.set_ylim(ylims)
  ax.set_aspect("equal", adjustable="box")

  # 2. FORCE TICKS TO END EXACTLY AT THE Y-LIMIT (4 evenly spaced ticks)
  ax.set_yticks(np.linspace(ylims[0], ylims[1], 4))
  ax.set_xticks(np.linspace(xlims[0], xlims[1], 5))

  ax.ticklabel_format(style="sci", scilimits=(0, 0), useMathText=True)

  ax.set_xlabel("x (m)")
  ax.set_ylabel("y (m)")
  # Added pad=12 to give title breathing room above the top y-tick / scientific notation label
  ax.set_title(f"Particle Positions ($N_p = {Np}$)", pad=12)

  ax.spines["top"].set_visible(False)
  ax.spines["right"].set_visible(False)

  # Display actual snapshot time
  actual_time = closest_step * dt
  ax.text(
      0.03,
      0.85,
      f"Time: {actual_time:.3f} s",
      transform=ax.transAxes,
      fontsize=15,
  )

  fig.tight_layout()

  svg_filename = f"particle_positions_Np_{Np}_{target_time}s.svg"
  fig.savefig(svg_filename, format="svg", bbox_inches="tight")
  plt.close(fig)
  print(f"Saved SVG: {svg_filename}")
