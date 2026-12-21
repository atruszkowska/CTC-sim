import os
import numpy as np

Np_values = [1, 2, 3, 4, 5]
subdirs = ["bt20_parametric", "co_culture", "mcf7"]
labels = ["BT-20 Parametric", "Co-culture", "MCF-7"]
num_realizations = 100

print("=" * 85)
print(" WALL BOND FAILURES SUMMARY (% of 0, 1, 2 & Failures/Cell/Realization)")
print("=" * 85)

for subdir, label in zip(subdirs, labels):
  print(f"\n>>> {label} [{subdir}] <<<")
  subdir_all_data = []
  sum_fail_per_cell = 0.0

  for Np in Np_values:
    filepath = os.path.join(subdir, f"wall_bond_failures_{Np}.txt")

    if not os.path.exists(filepath):
      print(f"  Np={Np}: File not found ({filepath})")
      continue

    try:
      data = np.loadtxt(filepath).flatten()
      total_lines = len(data)  # Total failure events (file line count)

      if total_lines == 0:
        print(f"  Np={Np}: File is empty")
        continue

      pct_0 = np.mean(data == 0) * 100
      pct_1 = np.mean(data == 1) * 100
      pct_2 = np.mean(data == 2) * 100

      # Metric: (total lines / Np cells) / 100 realizations
      fail_per_cell_per_realization = (total_lines / Np) / num_realizations
      sum_fail_per_cell += fail_per_cell_per_realization

      print(
          f"  Np={Np} (Total: {total_lines:7d}) | 0: {pct_0:6.2f}% | 1:"
          f" {pct_1:6.2f}% | 2: {pct_2:6.2f}% | Fail/cell/realization:"
          f" {fail_per_cell_per_realization:8.4f}"
      )
      subdir_all_data.append(data)

    except Exception as e:
      print(f"  Np={Np}: Error loading file - {e}")

  # Aggregated per cell type across all Np=1..5
  if subdir_all_data:
    combined = np.concatenate(subdir_all_data)
    tot_comb = len(combined)
    c_0 = np.mean(combined == 0) * 100
    c_1 = np.mean(combined == 1) * 100
    c_2 = np.mean(combined == 2) * 100

    print("-" * 85)
    print(
        f"  AGGREGATED {label} (Total: {tot_comb:7d}) | "
        f"0: {c_0:6.2f}% | 1: {c_1:6.2f}% | 2: {c_2:6.2f}%"
    )
    print(
        f"  Sum of Failures/Cell/Realization across Np=1..5:"
        f" {sum_fail_per_cell:8.4f}"
    )
    print("-" * 85)

print("\n" + "=" * 85)
