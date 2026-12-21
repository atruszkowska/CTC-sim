#!/usr/bin/env python3
import sys
import numpy as np

Np = int(sys.argv[1])
cell_radius = float(sys.argv[2])
coordinates = np.loadtxt("template_initial_cells.txt")

print(Np)

nearest = np.empty(len(coordinates))
for i, xy in enumerate(coordinates):
    distances = np.linalg.norm(coordinates - xy, axis=1)
    distances[i] = np.inf
    nearest[i] = distances.min()

perturbation = 0.25 * np.median(nearest)
min_distance = nearest.min()
selected = coordinates[np.random.choice(len(coordinates), Np, replace=False)]
perturbed = np.empty_like(selected)

for i, xy in enumerate(selected):
    for _ in range(5000):
        candidate = xy + np.random.uniform(-perturbation, perturbation, size=2)
        if candidate[1] >= cell_radius and (
            i == 0 or np.all(np.linalg.norm(perturbed[:i] - candidate, axis=1) >= min_distance)
        ):
            perturbed[i] = candidate
            break
    else:
        raise RuntimeError("Could not place a cell without overlap; reduce the perturbation.")

output_file = "initial_cells.txt"
np.savetxt(output_file, perturbed, fmt="%.10g", delimiter="\t")
print(f"Saved {Np} perturbed cells to {output_file}")
