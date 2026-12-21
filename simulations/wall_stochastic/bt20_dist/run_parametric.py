import subprocess, os
import numpy as np
import scipy
from scipy.optimize import differential_evolution
import shutil
from collections import defaultdict
from itertools import product
import time
import math

import sys
py_src_path = '../../../scripts/'
sys.path.insert(0, py_src_path)

import utils as ut
import simulation_utils as smut

# Script for running the optimization simulations
# Goal: find bond properties that best match the experimental data 

def simulation_driver(x):

    # Settings 
    exe_name         = 'opt_exe'
    compile_script   = 'compilation.py'
    param_file       = 'parameters.txt'
    log_name         = 'opt_progress.log'
    outfile = "study_results_parametric.txt"

    # New parameter set
    cl, kn, ks, sigma, tau, Np, dPdL, prob, gstd = x
    
    ### Inputs
    filename = "bonds.txt"
    pos_file = "results.txt"        
    all_files = ["results", "bonds", "bond_failures", "wall_bonds", "wall_bond_failures"]
    res_dir = 'results'
    # Number of cells
    N = Np   
    duration = 120
    dt = 0.001 
    last_timestep = duration/dt

    max_realization = 99
    y_target = 1
    # Scaling factor for y-coordinate
    scaling_factor = 8.51e-6         
    # Target
    target_velocity = 2.3e-6

    # Substitute into your parameters dictionary 
    final_parameters = {}
    final_parameters['Single cell lift coefficient'] = cl
    final_parameters['Cell cluster lift coefficient'] = cl/2
    final_parameters['Wall bond normal stiffness'] = kn 
    final_parameters['Wall bond shear stiffness'] = ks
    final_parameters['Wall bond normal strength'] = sigma 
    final_parameters['Wall bond shear strength'] = tau
    final_parameters['Number of particles'] = Np
    final_parameters['Pressure drop'] = dPdL 
    final_parameters['Wall bond formation probability'] = prob 
    final_parameters['Gaussian std'] = gstd 

    ### Run the simulation
    # Update parameters.txt
    ut.sub_parameters(final_parameters, param_file)
    # Run        
    ut.subprocess.call(['./' + exe_name], shell=True)

    ### Compute the metrics
    # Check if all cells are still in the cluster
    # 0 - not in, 1 - in, average over all realizations
    
    # Results: one flag per realization
    results = np.zeros(max_realization + 1, dtype=int)

    # Track cell appearances per realization
    seen = [set() for _ in range(max_realization + 1)]

    with open(filename) as f:
        for line in f:
            parts = line.strip().split()
            cellpair, timestep, realization = parts
            timestep = int(timestep)
            realization = int(realization)

            if timestep != last_timestep:
                continue

            c1, c2 = map(int, cellpair.split('-'))
            seen[realization].update([c1, c2])

    # Now decide per realization
    for r in range(max_realization + 1):
        results[r] = 1 if len(seen[r]) == N else 0

    # Compute average
    average_fraction = results.mean()

    # Compute how far the outermost cell is from the wall
    # y-position of outermost cell per realization
    outermost_y = np.zeros(max_realization + 1)
    with open(pos_file) as f:
        for line in f:
            parts = line.strip().split()
            x, y, timestep, realization = parts
            x, y = float(x), float(y)
            timestep, realization = int(float(timestep)), int(realization)
            
            if timestep != last_timestep:
                continue
            
            # Update if this y is larger than current
            if y > outermost_y[realization]:
                outermost_y[realization] = y    

    # Compute average y, scaled
    average_outermost_y = outermost_y.mean() / scaling_factor

    # Compute cluster velocity
    # Dictionary to store x positions per cell and realization
    # { realization : { cell_index : [x0, x_last] } }
    cell_positions = {r: {} for r in range(max_realization + 1)}
    # Read file and record x positions at t=0 and t=last_timestep
    with open(pos_file) as f:
        for line in f:
            parts = line.strip().split()
            x, y, timestep, realization = parts
            x = float(x)
            timestep = int(float(timestep))
            realization = int(realization)

            # Assign cell index per line (assume rows correspond to cells 0..N-1 in order)
            if timestep == 0:
                for i in range(0, N):
                    parts = line.strip().split()
                    x, y, timestep, realization = parts
                    x = float(x)
                    timestep = int(float(timestep))
                    realization = int(realization)
                    cell_positions[realization][i] = [x, None]
                    if not (i == N-1):  
                        line = next(f)

            if timestep == last_timestep:
                for i in range(0, N):
                    parts = line.strip().split()
                    x, y, timestep, realization = parts
                    x = float(x)
                    timestep = int(float(timestep))
                    realization = int(realization)
                    cell_positions[realization][i][1] = x
                    if not (i == N-1):  
                        line = next(f)

    # Compute average velocity per realization
    velocities = np.zeros(max_realization + 1)

    for r in range(max_realization + 1):
        v_cells = []
        for cell, pos in cell_positions[r].items():
            x0, x_last = pos
            v = (x_last - x0) / float(duration) 
            v_cells.append(v)
        velocities[r] = np.mean(v_cells)

    # Average over all realizations
    average_velocity_all_realizations = velocities.mean()

    ### Append to file - parameter set and metrics
    with open(outfile, "a") as f:
    
        f.write("-------- Parameters:\n")
    
        for key, value in final_parameters.items():
            f.write(f"{key}: {value}\n")
    
        f.write(f"Cells in the cluster: {average_fraction}\n")
        f.write(f"Average outermost cell y position: {average_outermost_y}\n")
        f.write(f"Average velocity over all realizations: "
                f"{average_velocity_all_realizations}\n")

    average_error = np.abs(average_velocity_all_realizations - target_velocity)/target_velocity + np.abs(average_fraction-1) + np.abs(average_outermost_y-y_target)/y_target

    # Rename and move the result files
    for name in all_files:
        os.rename(f"{name}.txt", os.path.join(res_dir, f"{name}_{Np}_{dPdL:.2e}_{prob:.2f}_{gstd:.2f}.txt"))

    return average_error 

# Compile the code 
py_version       = 'python3'
subprocess.call([py_version + ' compilation.py'], shell=True)

# Parameters 
cl_list = [380]
kn_list = [1.7e-3]
ks_list = [1e-8]
sigma_list = [1e-6]
tau_list = [1e-11]
cell_list = [1, 2]
dpdL_list = [1333.3]
gaussian_std = [0.2, 0.1, 0.05]
prob_list = [0.25, 0.5, 0.75, 1]

configurations = list(product(cl_list, kn_list, ks_list, sigma_list, tau_list, cell_list, dpdL_list, prob_list, gaussian_std))

for cl, kn, ks, sigma, tau, N_cells, dPdL, prob, gstd in configurations:
    error = simulation_driver([cl, kn, ks, sigma, tau, N_cells, dPdL, prob, gstd])
    print(error)    

