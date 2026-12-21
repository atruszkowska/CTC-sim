import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import MaxNLocator
from matplotlib.collections import LineCollection
from matplotlib.animation import FuncAnimation, PillowWriter

dt = 0.001
cell_radius = 8.51e-6  # Particle cell radius in meters
y_wall = 0.0           # Y-position of the wall
target_r = 1           # Target realization index (realization 1)

# ==========================================
# VISUAL STYLING & COLOR PALETTE
# ==========================================
color = "#301437"              # Particle face color
pale_color = "#c7bac9"         # Particle trajectory trail color

# Cell-Cell Bond Style (Solid Line)
cell_bond_color = "#D55E00"    # High-visibility vermillion/red
cell_bond_linewidth = 2.5
cell_bond_linestyle = "-"

# Wall Bond Style (Prominent Dashed Line)
wall_bond_color = "#0072B2"    # High-visibility cobalt blue
wall_bond_linewidth = 2.5
wall_bond_linestyle = "--"

# Animation parameters
stride = 5   # Process every 5th step
fps = 8      # Frames per second
# ==========================================

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 12,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "axes.linewidth": 1.2,
    "lines.linewidth": 1.2,
})


def load_cell_bonds(filename, target_r):
    """Loads cell-cell bonds for the specified realization."""
    bonds_by_step = {}
    try:
        with open(filename, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                pair_str, step_str, r_str = parts[0], parts[1], parts[2]
                if int(r_str) != target_r:
                    continue
                s = int(step_str)
                p1, p2 = map(int, pair_str.split("-"))
                if s not in bonds_by_step:
                    bonds_by_step[s] = []
                bonds_by_step[s].append((p1, p2))
    except FileNotFoundError:
        print(f"Warning: File {filename} not found.")
    return bonds_by_step


def load_wall_bonds(filename, target_r):
    """Loads wall bonds for the specified realization."""
    wall_bonds_by_step = {}
    try:
        with open(filename, "r") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split()
                if len(parts) < 3:
                    continue
                pair_str, step_str, r_str = parts[0], parts[1], parts[2]
                if int(r_str) != target_r:
                    continue
                s = int(step_str)
                p_id = int(pair_str.split("-")[0])
                if s not in wall_bonds_by_step:
                    wall_bonds_by_step[s] = []
                wall_bonds_by_step[s].append(p_id)
    except FileNotFoundError:
        print(f"Warning: File {filename} not found.")
    return wall_bonds_by_step


for Np in range(1, 6):
    data = np.loadtxt(f"results_{Np}.txt")

    realizations = data[:, 3].astype(int)
    if target_r in realizations:
        data_r = data[realizations == target_r]
    else:
        actual_r = np.unique(realizations)[0]
        data_r = data[realizations == actual_r]
        print(f"Np={Np}: Realization {target_r} not found, using realization {actual_r}")

    cell_bonds = load_cell_bonds(f"bonds_{Np}.txt", target_r)
    wall_bonds = load_wall_bonds(f"wall_bonds_{Np}.txt", target_r)

    unique_steps = np.unique(data_r[:, 2])
    animated_steps = unique_steps[::stride]

    x_min = data_r[:, 0].min() - cell_radius
    x_max = data_r[:, 0].max() + cell_radius
    y_min = min(data_r[:, 1].min() - cell_radius, y_wall)
    y_max = max(data_r[:, 1].max() + cell_radius, y_wall)

    x_pad = max((x_max - x_min) * 0.1, cell_radius * 2)
    y_pad = max((y_max - y_min) * 0.1, cell_radius * 2)

    fig, ax = plt.subplots(figsize=(6, 6))

    ax.set_xlim(x_min - x_pad, x_max + x_pad)
    ax.set_ylim(y_min - y_pad, y_max + y_pad)
    ax.set_aspect("equal", adjustable="box")

    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_title(f"Particle & Bond Dynamics ($N_p = {Np}$)")

    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.ticklabel_format(style="sci", scilimits=(0, 0), useMathText=True)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Solid wall reference line
    ax.axhline(y_wall, color="#333333", linestyle="-", linewidth=1.5, zorder=1)

    # Line collections for cell-cell and wall bonds
    cell_bond_coll = LineCollection(
        [],
        colors=cell_bond_color,
        linewidths=cell_bond_linewidth,
        linestyle=cell_bond_linestyle,
        zorder=3
    )
    wall_bond_coll = LineCollection(
        [],
        colors=wall_bond_color,
        linewidths=wall_bond_linewidth,
        linestyle=wall_bond_linestyle,
        zorder=3
    )
    ax.add_collection(cell_bond_coll)
    ax.add_collection(wall_bond_coll)

    # Particle circles
    circles = [
        Circle((0, 0), radius=cell_radius, facecolor=color, edgecolor="none", zorder=4)
        for _ in range(Np)
    ]
    for circle in circles:
        ax.add_patch(circle)

    # Trajectory trails
    trails = [
        ax.plot([], [], color=pale_color, alpha=0.6, linewidth=1.2, zorder=2)[0]
        for _ in range(Np)
    ]

    time_text = ax.text(0.05, 0.92, "", transform=ax.transAxes, fontsize=11)

    def update(frame_idx):
        s = animated_steps[frame_idx]
        current = data_r[data_r[:, 2] == s]

        pos_dict = {}
        for p in range(min(Np, len(current))):
            pos_dict[p] = (current[p, 0], current[p, 1])
            circles[p].center = pos_dict[p]

        # Update cell-cell bonds
        cell_segs = []
        if s in cell_bonds:
            for p1, p2 in cell_bonds[s]:
                if p1 in pos_dict and p2 in pos_dict:
                    cell_segs.append([pos_dict[p1], pos_dict[p2]])
        cell_bond_coll.set_segments(cell_segs)

        # Update wall bonds
        wall_segs = []
        if s in wall_bonds:
            for p in wall_bonds[s]:
                if p in pos_dict:
                    x_p, y_p = pos_dict[p]
                    wall_segs.append([(x_p, y_p), (x_p, y_wall)])
        wall_bond_coll.set_segments(wall_segs)

        # Update trajectory history
        past_data = data_r[data_r[:, 2] <= s]
        for p in range(Np):
            p_history = past_data[p::Np]
            trails[p].set_data(p_history[:, 0], p_history[:, 1])

        time_text.set_text(f"Time: {s * dt:.3f} s")
        return circles + trails + [cell_bond_coll, wall_bond_coll, time_text]

    anim = FuncAnimation(
        fig,
        update,
        frames=len(animated_steps),
        interval=1000 // fps,
        blit=True
    )

    gif_filename = f"particle_bonds_Np_{Np}.gif"
    anim.save(gif_filename, writer=PillowWriter(fps=fps))
    plt.close(fig)
    print(f"Saved: {gif_filename}")
