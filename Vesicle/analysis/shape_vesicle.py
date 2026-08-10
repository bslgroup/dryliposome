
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

# ==========================================================
# Vesicle Shape Analysis Using Principal Axes
# Based on Dr. Moradi's suggestion
# ==========================================================

# Load trajectory
u = mda.Universe('step7_production6.gro', 'concatenated.xtc')

# Select membrane headgroups
# DOPC headgroup = PO4
# CHOL headgroup = ROH
heads = u.select_atoms('(resname DOPC and name PO4) or (resname CHOL and name ROH)')

times = []

outer_axis1 = []
outer_axis2 = []
outer_axis3 = []

inner_axis1 = []
inner_axis2 = []
inner_axis3 = []

outer_asphericity = []
inner_asphericity = []

# ==========================================================
# Function to calculate principal axes from coordinates
# ==========================================================

def calculate_shape_axes(coords):
    center = coords.mean(axis=0)
    centered = coords - center

    # Gyration tensor
    gyr_tensor = np.dot(centered.T, centered) / len(coords)

    # Eigenvalues = variance along principal directions
    eigvals, eigvecs = np.linalg.eigh(gyr_tensor)

    # Sort from small to large
    eigvals = np.sort(eigvals)

    # Convert to axis-like values
    axes = np.sqrt(eigvals)

    a1, a2, a3 = axes[0], axes[1], axes[2]

    # Shape deviation from sphere
    # For perfect sphere: a1 ≈ a2 ≈ a3
    asphericity = (a3 - a1) / ((a1 + a2 + a3) / 3)

    return a1, a2, a3, asphericity

# ==========================================================
# Loop over trajectory
# ==========================================================

for ts in u.trajectory:

    # Time in microseconds
    # MDAnalysis usually reports GROMACS time in ps
    time_us = ts.time / 1e6
    times.append(time_us)

    # Vesicle center
    center = heads.center_of_geometry()

    # Distance of every headgroup from center
    distances = np.linalg.norm(heads.positions - center, axis=1)

    # Separate inner and outer leaflets
    median_dist = np.median(distances)

    outer_heads = heads[distances > median_dist]
    inner_heads = heads[distances <= median_dist]

    # Calculate shape for outer leaflet
    oa1, oa2, oa3, oasp = calculate_shape_axes(outer_heads.positions)

    # Calculate shape for inner leaflet
    ia1, ia2, ia3, iasp = calculate_shape_axes(inner_heads.positions)

    outer_axis1.append(oa1)
    outer_axis2.append(oa2)
    outer_axis3.append(oa3)

    inner_axis1.append(ia1)
    inner_axis2.append(ia2)
    inner_axis3.append(ia3)

    outer_asphericity.append(oasp)
    inner_asphericity.append(iasp)

# ==========================================================
# Save data
# ==========================================================

with open('vesicle_shape_axes.dat', 'w') as f:
    f.write('Time_us Outer_Axis1 Outer_Axis2 Outer_Axis3 Outer_Asphericity Inner_Axis1 Inner_Axis2 Inner_Axis3 Inner_Asphericity\n')

    for i in range(len(times)):
        f.write(
            f'{times[i]:.6f} '
            f'{outer_axis1[i]:.4f} {outer_axis2[i]:.4f} {outer_axis3[i]:.4f} {outer_asphericity[i]:.4f} '
            f'{inner_axis1[i]:.4f} {inner_axis2[i]:.4f} {inner_axis3[i]:.4f} {inner_asphericity[i]:.4f}\n'
        )

# ==========================================================
# Plot 1: Outer leaflet principal axes
# ==========================================================

plt.figure(figsize=(10,8))

plt.plot(times, outer_axis1, label='Outer Axis 1', linewidth=2.5)
plt.plot(times, outer_axis2, label='Outer Axis 2', linewidth=2.5)
plt.plot(times, outer_axis3, label='Outer Axis 3', linewidth=2.5)

plt.xlabel('Time (μs)', fontsize=28, weight='bold')
plt.ylabel('Principal Axis Length (Å)', fontsize=28, weight='bold')
plt.title('Outer Leaflet Shape Over Time', fontsize=29, weight='bold')

plt.xticks(fontsize=24, weight='bold')
plt.yticks(fontsize=24, weight='bold')

plt.legend(fontsize=18)
plt.grid(linewidth=1.5)

for s in plt.gca().spines.values():
    s.set_color('black')
    s.set_linewidth(5)

plt.tight_layout()
plt.savefig('outer_leaflet_shape_axes.pdf', format='pdf')
plt.savefig('outer_leaflet_shape_axes.png', dpi=300)
plt.show()

# ==========================================================
# Plot 2: Inner leaflet principal axes
# ==========================================================

plt.figure(figsize=(10,8))

plt.plot(times, inner_axis1, label='Inner Axis 1', linewidth=2.5)
plt.plot(times, inner_axis2, label='Inner Axis 2', linewidth=2.5)
plt.plot(times, inner_axis3, label='Inner Axis 3', linewidth=2.5)

plt.xlabel('Time (μs)', fontsize=28, weight='bold')
plt.ylabel('Principal Axis Length (Å)', fontsize=28, weight='bold')
plt.title('Inner Leaflet Shape Over Time', fontsize=29, weight='bold')

plt.xticks(fontsize=24, weight='bold')
plt.yticks(fontsize=24, weight='bold')

plt.legend(fontsize=18)
plt.grid(linewidth=1.5)

for s in plt.gca().spines.values():
    s.set_color('black')
    s.set_linewidth(5)

plt.tight_layout()
plt.savefig('inner_leaflet_shape_axes.pdf', format='pdf')
plt.savefig('inner_leaflet_shape_axes.png', dpi=300)
plt.show()

# ==========================================================
# Plot 3: Asphericity
# ==========================================================

plt.figure(figsize=(10,8))

plt.plot(times, outer_asphericity, label='Outer Leaflet', linewidth=2.5)
plt.plot(times, inner_asphericity, label='Inner Leaflet', linewidth=2.5)

plt.xlabel('Time (μs)', fontsize=28, weight='bold')
plt.ylabel('Asphericity', fontsize=28, weight='bold')
plt.title('Vesicle Shape Deviation Over Time', fontsize=29, weight='bold')

plt.xticks(fontsize=24, weight='bold')
plt.yticks(fontsize=24, weight='bold')

plt.legend(fontsize=18)
plt.grid(linewidth=1.5)

for s in plt.gca().spines.values():
    s.set_color('black')
    s.set_linewidth(5)

plt.tight_layout()
plt.savefig('vesicle_asphericity.pdf', format='pdf')
plt.savefig('vesicle_asphericity.png', dpi=300)
plt.show()
