import numpy as np
import matplotlib.pyplot as plt

dt = 0.001 

# Manual y-axis limits in µm/s for time-series plots: set to (ymin, ymax) or None for auto-scaling
# (Converted from your original -1e-5, 8e-5 m/s)
Y_LIM_TS = (-20, 100)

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
    "font.sans-serif": ["Arial"],  # or "Helvetica", "DejaVu Sans", etc.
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

            # Cell-by-cell displacement between consecutive steps (converted to µm/s)
            vx_cells = (
                (next_step[:, 0] - current[:, 0]) * 1e6
            ) / ((unique_steps[i + 1] - unique_steps[i]) * dt)

            # Average cell velocities for this realization
            mean_vx.append(np.mean(vx_cells))

        # Velocity assigned to the endpoint of each interval
        tv = unique_steps[1:] * dt
        velocities[r] = (tv, np.array(mean_vx))

    all_velocities = np.concatenate([
        vx[tv >= 3] for tv, vx in velocities.values()
    ])
    
    # Highest and lowest across the entire simulation window (t > 0)
    full_velocities = np.concatenate([vx for _, vx in velocities.values()])

    print(
        f"Np={Np}: "
        f"mean velocity = {np.mean(all_velocities):.6e} µm/s, "
        f"standard deviation = {np.std(all_velocities):.6e} µm/s, "
        f"min = {np.min(full_velocities):.6e} µm/s (steady-state: {np.min(all_velocities):.6e}), "
        f"max = {np.max(full_velocities):.6e} µm/s (steady-state: {np.max(all_velocities):.6e})"
    )

    r_max = max(
        velocities,
        key=lambda r: np.max(np.abs(velocities[r][1]))
    )
    print(f"Np={Np}: largest spike in realization {r_max}")

    fig, ax = plt.subplots(figsize=(9, 6))

    for tv, vx in velocities.values():
        ax.plot(
            tv, vx,
            color=pale_color,
            alpha=0.75,
            linewidth=1.2
        )

    boxplot_data.append(np.concatenate([
        vx[tv >= 3.0]
        for tv, vx in velocities.values()
    ]))

    # Average across realizations over their common time interval
    t_min = max(tv.min() for tv, vx in velocities.values())
    t_max = min(tv.max() for tv, vx in velocities.values())

    reference_t = next(iter(velocities.values()))[0]
    t_avg = reference_t[
        (reference_t >= t_min) & (reference_t <= t_max)
    ]

    vx_avg = np.mean([
        np.interp(t_avg, tv, vx)
        for tv, vx in velocities.values()
    ], axis=0)

    ax.plot(
        t_avg, vx_avg,
        color=color,
        linewidth=3.0,
        label="Average"
    )

    ax.set_xlabel("Time (s)")
    ax.set_ylabel(r"Instantaneous $x$-velocity ($\mu\mathrm{m/s}$)")
    ax.set_xlim(0, 120)
    if Y_LIM_TS is not None:
        ax.set_ylim(Y_LIM_TS)
    ax.legend(frameon=False)
    ax.tick_params(direction="in", length=5, width=1.2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.tight_layout()
    fig.savefig(
        f"instantaneous_velocity_{Np}.svg",
        bbox_inches="tight"
    )
    fig.savefig(
        f"instantaneous_velocity_{Np}.png",
        dpi=600,
        bbox_inches="tight"
    )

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
        alpha=0.5
    )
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
