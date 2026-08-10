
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

# Load the universe
u = mda.Universe('step7_production6.gro', 'concatenated.xtc')

# Initialize lists to store data
times = []
outer_radii = []
inner_radii = []
outer_std_devs = []
inner_std_devs = []

# Loop through the trajectory and calculate radii and standard deviations
for ts in u.trajectory:
    time_ns = u.trajectory.time
    times.append(time_ns / 1e4)

    # Calculate center of the sphere
    sphere_center = u.atoms.center_of_geometry()

    # Select PO4 groups
    po4_groups = u.select_atoms('resname DOPC and name PO4')
    distances = np.linalg.norm(po4_groups.positions - sphere_center, axis=1)
    median_distance = np.median(distances)

    # Define outer and inner leaflets based on distance to the center
    outer_leaflet = po4_groups[distances > median_distance]
    inner_leaflet = po4_groups[distances <= median_distance]

    # Calculate distances for outer and inner leaflets
    outer_distances = np.linalg.norm(outer_leaflet.positions - sphere_center, axis=1)
    inner_distances = np.linalg.norm(inner_leaflet.positions - sphere_center, axis=1)

    if ts.frame == 0:
        print(f"Initial frame outer leaflet atoms: {len(outer_leaflet)}")
        print(f"Initial frame inner leaflet atoms: {len(inner_leaflet)}")

    # Append radius and smoothness (std deviation) data
    outer_radii.append(np.mean(outer_distances))
    outer_std_devs.append(np.std(outer_distances))

    if len(inner_distances) > 0:
        inner_radii.append(np.mean(inner_distances))
        inner_std_devs.append(np.std(inner_distances))
    else:
        inner_radii.append(np.nan)
        inner_std_devs.append(np.nan)

# Save the data to a file
with open('leaflet_data.txt', 'w') as f:
    f.write('Time (ns)\tOuterRadius\tInnerRadius\tOuterStd Dev\tInnerStdDev\n')
    for i in range(len(times)):
        f.write(f'{times[i]}\t{outer_radii[i]}\t{inner_radii[i]}\t{outer_std_devs[i]}\t{inner_std_devs[i]}\n')

# Create the plot with visual adjustments
fig, axs = plt.subplots(2, 1, figsize=(10, 8))  # Increased figure size for better visibility

# Plot smoothness data
axs[0].plot(times, outer_std_devs, label='Outer Leaflet', color='blue', linewidth=2.5)
axs[0].plot(times, inner_std_devs, label='Inner Leaflet', color='orange', linewidth=2.5)
axs[0].set_xlabel('Time (μs)', fontsize=20, fontname='Sans Serif', weight='bold', labelpad=20)
axs[0].set_ylabel('Standard Deviation', fontsize=20, fontname='Sans Serif', weight='bold', labelpad=20)
axs[0].set_title('Smoothness of Inner and Outer Leaflet', fontsize=20, fontname='Sans Serif', weight='bold', pad=20)
axs[0].legend(fontsize=20, loc='center right', frameon=True, edgecolor='black', facecolor='white', framealpha=1)
axs[0].grid(linewidth=1.5)

# Add a thick black frame to the top chart
axs[0].spines['top'].set_color('black')
axs[0].spines['top'].set_linewidth(5)
axs[0].spines['right'].set_color('black')
axs[0].spines['right'].set_linewidth(5)
axs[0].spines['bottom'].set_color('black')
axs[0].spines['bottom'].set_linewidth(5)
axs[0].spines['left'].set_color('black')
axs[0].spines['left'].set_linewidth(5)

# Customize tick sizes and make them bold for the top chart
axs[0].tick_params(axis='x', labelsize=20)
axs[0].tick_params(axis='y', labelsize=20)

# Plot radius data
axs[1].plot(times, outer_radii, label='Outer Leaflet', color='green', linewidth=2.5)
axs[1].plot(times, inner_radii, label='Inner Leaflet', color='red', linewidth=2.5)
axs[1].set_xlabel('Time (μs)', fontsize=20, fontname='Sans Serif', weight='bold', labelpad=20)
axs[1].set_ylabel('Radius (Å)', fontsize=20, fontname='Sans Serif', weight='bold', labelpad=20)
axs[1].set_title('Radius of Inner and Outer Leaflet', fontsize=20, fontname='Sans Serif', weight='bold', pad=20)
axs[1].legend(fontsize=20, loc='center right', frameon=True, edgecolor='black', facecolor='white', framealpha=1)
axs[1].grid(linewidth=1.5)

# Add a thick black frame to the lower chart
axs[1].spines['top'].set_color('black')
axs[1].spines['top'].set_linewidth(5)
axs[1].spines['right'].set_color('black')
axs[1].spines['right'].set_linewidth(5)
axs[1].spines['bottom'].set_color('black')
axs[1].spines['bottom'].set_linewidth(5)
axs[1].spines['left'].set_color('black')
axs[1].spines['left'].set_linewidth(5)

# Customize tick sizes and make them bold for the lower chart
axs[1].tick_params(axis='x', labelsize=20)
axs[1].tick_params(axis='y', labelsize=20)

# Save the plot to a PDF file
plt.tight_layout()  # Adjust the layout to make sure labels are not cut off
plt.savefig('Radius_smoothness_plots_highlighted.pdf', format='pdf')  # Save as PDF with a descriptive name

# Display the plot
plt.show()


