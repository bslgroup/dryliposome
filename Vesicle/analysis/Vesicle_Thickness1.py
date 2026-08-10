
## Citation

Khodadadi et al.
*Cholesterol-Dependent Structure and Dynamics of Curved Lipid Vesicles
Revealed by Dry MARTINI Simulations*

---

## Authors

Ehsan Khodadadi
Ehsaneh Khodadadi
Mahmoud Moradi

University of Arkansas

---

## Contact

moradi@uark.edu
---

import MDAnalysis as mda
import numpy as np
import matplotlib.pyplot as plt

# Load the universe and select the PO4 atoms
u = mda.Universe('step7_production8.gro', 'concatenated.xtc')
all_PO4 = u.select_atoms('name PO4')

times = []
thicknesses = []

# Loop through the trajectory and calculate vesicle thickness
for ts in u.trajectory[::1]:  # Skipping frames for efficiency
    vesicle_center = all_PO4.center_of_geometry()

    radial_distances = np.linalg.norm(all_PO4.positions - vesicle_center, axis=1)

    median_distance = np.median(radial_distances)
    inner_leaflet = all_PO4[radial_distances < median_distance]
    outer_leaflet = all_PO4[radial_distances >= median_distance]

    inner_distances = np.linalg.norm(inner_leaflet.positions - vesicle_center, axis=1)
    outer_distances = np.linalg.norm(outer_leaflet.positions - vesicle_center, axis=1)
    avg_thickness = np.mean(outer_distances) - np.mean(inner_distances)

    times.append(ts.time / 1e4)  # Convert time to microseconds
    thicknesses.append(avg_thickness)

# Save the data to a file
with open('vesicle_thickness_data.txt', 'w') as file:
    for time, thickness in zip(times, thicknesses):
        file.write(f"{time}\t{thickness}\n")

# Create the plot with visual adjustments
plt.figure(figsize=(10, 8))  # Increased figure size for better visibility
plt.plot(times, thicknesses, label='Vesicle Thickness', color='purple', linewidth=2.5)

# Set x-axis and y-axis labels with larger fonts and bold weight
plt.xlabel('Time (μs)', fontsize=30, fontname='Sans Serif', weight='bold', labelpad=20)  # Label in microseconds
plt.ylabel('Vesicle Thickness (Å)', fontsize=30, fontname='Sans Serif', weight='bold', labelpad=20)

# Set the title with a larger font size and bold weight
plt.title('Vesicle Thickness Over Time', fontsize=30, fontname='Sans Serif', weight='bold', pad=20)

# Customize tick sizes and make them bold
plt.xticks(fontsize=25, weight='bold')
plt.yticks(fontsize=25, weight='bold')

# Add a grid with thicker grid lines
plt.grid(linewidth=1.5)

# Set a thick black frame for the plot
plt.gca().spines['top'].set_color('black')
plt.gca().spines['top'].set_linewidth(6)
plt.gca().spines['right'].set_color('black')
plt.gca().spines['right'].set_linewidth(6)
plt.gca().spines['bottom'].set_color('black')
plt.gca().spines['bottom'].set_linewidth(6)
plt.gca().spines['left'].set_color('black')
plt.gca().spines['left'].set_linewidth(6)

# Save the plot to a PDF file
plt.tight_layout()  # Adjust the layout to make sure labels are not cut off
plt.savefig('vesicle_thickness_plot_highlighted.pdf', format='pdf')  # Save as PDF with a descriptive name

# Display the plot
plt.show()


