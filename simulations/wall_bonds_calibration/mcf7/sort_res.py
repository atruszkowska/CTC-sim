import re

# Read file
with open("study_results_parametric.txt", "r") as f:
    content = f.read()

# Split into parameter blocks
blocks = re.split(r'(?=-------- Parameters:)', content.strip())

# Function to extract velocity
def get_velocity(block):
    match = re.search(
        r'Average velocity over all realizations:\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)',
        block
    )
    return float(match.group(1)) if match else float("inf")

# Sort blocks by velocity
sorted_blocks = sorted(blocks, key=get_velocity)

# Write sorted output
with open("sorted_output.txt", "w") as f:
    f.write("\n\n".join(sorted_blocks))

print("Done.")
