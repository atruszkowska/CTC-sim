import math

results_file = "study_results_parametric.txt"
#results_file = "first_results.log"
target_velocity = 2.3e-6 
top_n = 100
target_pos = 2

entries = []
lines = [line.rstrip("\n") for line in open(results_file)]

i = 0
while i < len(lines):
    if lines[i].startswith("-------- Parameters:"):
        # Extract the 4-line block
        block = lines[i:i+4]
        params = block[0].split("-------- Parameters:")[1].strip()

        # Extract velocity from line 4 in the block
        velocity_str = block[3].split(":")[1].strip()
        velocity = float(velocity_str)

        diff_1 = abs(velocity - target_velocity)/target_velocity

        # Extract normalized position from line 3 of the block 
        pos_str = block[2].split(":")[1].strip()
        pos = float(pos_str)
        diff_2 = abs(pos - target_pos)/target_pos
        
        diff = 0.5*(diff_1 + diff_2)

        entries.append((diff, params, velocity, block, pos))
    
        i += 4  # move to next block

    else:
        i += 1

# Sort by closeness to target velocity
entries.sort(key=lambda x: x[0])

# Take top N
top_entries = entries[:top_n]

# Now sort too entries by closeness to target position
#top_entries.sort(key=lambda x: (x[-1]-target_pos)/target_pos)

# And print top 10
top_pos = top_entries[:10]

print(f"Top {top_n} entries closest to target velocity {target_velocity}:\n")
for rank, (diff, params, velocity, block, pos) in enumerate(top_pos, start=1):
    print(f"--- Entry #{rank} ---")
    for bline in block:
        print(bline)
    print(f"Velocity relative error, %: {diff:.3f}")
    print()

