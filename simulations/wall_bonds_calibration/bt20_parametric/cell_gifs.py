import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
from matplotlib.animation import FuncAnimation, PillowWriter

dt = 0.001
cell_radius = 8.51e-6  # Particle cell radius in meters

# Color palette
color = "#301437"
pale_color = "#c7bac9"

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
})

# Controls animation speed and smoothness
stride = 5   # Process every 5th step (smaller stride = smoother steps)
fps = 8      # Frames per second (lower fps = slower playback)

for Np in range(1, 6):
    data = np.loadtxt(f"results_{Np}.txt")

    realizations = data[:, 3].astype(int)
    target_r = np.unique(realizations)[0]
    data_r = data[realizations == target_r]

    unique_steps = np.unique(data_r[:, 2])
    animated_steps = unique_steps[::stride]

    # Dynamic limits fit tightly around the actual cell boundaries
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

    # Instantiate cell circles to true physical size
    circles = [
        Circle((0, 0), radius=cell_radius, facecolor=color, edgecolor="none", zorder=3)
        for _ in range(Np)
    ]
    for circle in circles:
        ax.add_patch(circle)

    # Particle trajectory lines
    trails = [
        ax.plot([], [], color=pale_color, alpha=0.6, linewidth=1.2)[0]
        for _ in range(Np)
    ]

    time_text = ax.text(0.05, 0.92, "", transform=ax.transAxes, fontsize=11)

    def update(frame_idx):
        s = animated_steps[frame_idx]
        current = data_r[data_r[:, 2] == s]

        # Update circle positions for each cell
        for p in range(min(Np, len(current))):
            circles[p].center = (current[p, 0], current[p, 1])

        # Update trajectory trails
        past_data = data_r[data_r[:, 2] <= s]
        for p in range(Np):
            p_history = past_data[p::Np]
            trails[p].set_data(p_history[:, 0], p_history[:, 1])

        time_text.set_text(f"Time: {s * dt:.3f} s")
        return circles + trails + [time_text]

    anim = FuncAnimation(
        fig,
        update,
        frames=len(animated_steps),
        interval=1000 // fps,
        blit=True
    )

    gif_filename = f"particle_positions_Np_{Np}.gif"
    anim.save(gif_filename, writer=PillowWriter(fps=fps))
    plt.close(fig)
    print(f"Saved: {gif_filename}")
