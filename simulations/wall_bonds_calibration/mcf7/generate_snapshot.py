import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator

dt = 0.001
cell_radius = 8.51e-6  # Particle cell radius in meters
target_time = 60.0     # Target time in seconds

# Color palette
color = "#9E3B50"       # Bold burgundy
pale_color = "#DDBFC6"  # Pale dusty rose

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
})

for Np in range(1, 6):
    data = np.loadtxt(f"results_{Np}.txt")

    realizations = data[:, 3].astype(int)
    target_r = np.unique(realizations)[0]
    data_r = data[realizations == target_r]

    # Find the step closest to target_time (60s)
    target_step = target_time / dt
    unique_steps = np.unique(data_r[:, 2])
    closest_step = unique_steps[np.argmin(np.abs(unique_steps - target_step))]

    # Extract historical trajectory data and snapshot data directly
    past_data = data_r[data_r[:, 2] <= closest_step]
    current_data = data_r[data_r[:, 2] == closest_step]

    # Dynamic limits fit tightly around cell boundaries
    x_min = data_r[:, 0].min() - cell_radius
    x_max = data_r[:, 0].max() + cell_radius
    y_min = data_r[:, 1].min() - cell_radius
    y_max = data_r[:, 1].max() + cell_radius

    # 10% padding around data range
    x_pad = max((x_max - x_min) * 0.1, cell_radius * 2)
    y_pad = max((y_max - y_min) * 0.1, cell_radius * 2)

    fig, ax = plt.subplots(figsize=(6, 6))

    ax.set_xlim(x_min - x_pad, x_max + x_pad)
    ax.set_ylim(y_min - y_pad, y_max + y_pad)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(f"Particle Positions ($N_p = {Np}$)")

    # Limit maximum ticks to prevent overlap on small physical scales
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.ticklabel_format(style="sci", scilimits=(0, 0), useMathText=True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Plot particle trajectory trails up to ~60s
    for p in range(Np):
        p_history = past_data[p::Np]
        ax.plot(p_history[:, 0], p_history[:, 1], color=pale_color, alpha=0.6, linewidth=1.2)

    # Draw cell circles at positions at ~60s
    for p in range(min(Np, len(current_data))):
        circle = Circle(
            (current_data[p, 0], current_data[p, 1]),
            radius=cell_radius,
            facecolor=color,
            edgecolor="none",
            zorder=3
        )
        ax.add_patch(circle)

    # Display actual snapshot time
    actual_time = closest_step * dt
    ax.text(0.05, 0.92, f"Time: {actual_time:.3f} s", transform=ax.transAxes, fontsize=11)

    # Save SVG
    svg_filename = f"particle_positions_Np_{Np}_60s.svg"
    fig.savefig(svg_filename, format="svg", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved SVG: {svg_filename}")
