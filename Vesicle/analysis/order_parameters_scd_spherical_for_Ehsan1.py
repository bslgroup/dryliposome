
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
import warnings

warnings.filterwarnings("ignore")

def calculate_order_parameter(atom1, atom2, bilayer_center):
    bond_vector = atom2.position - atom1.position
    bond_vector /= np.linalg.norm(bond_vector)
    normal_vector = atom1.position - bilayer_center
    normal_vector /= np.linalg.norm(normal_vector)
    cos_theta = np.dot(bond_vector, normal_vector)
    scd = 0.5 * (3 * cos_theta**2 - 1)
    return scd

u = mda.Universe('step7_production6.gro', 'concatenated.xtc')
bilayer_center = u.select_atoms('name C1A C1B').center_of_mass()

sn1_atoms = u.select_atoms('name C1A D2A C3A C4A')
sn2_atoms = u.select_atoms('name C1B D2B C3B C4B')

carbon_numbers = list(range(1, 5))

avg_scd_sn1 = []
avg_scd_sn2 = []

for ts in u.trajectory:
    scd_sn1_frame = []
    scd_sn2_frame = []

    for atoms, scd_list in zip([sn1_atoms, sn2_atoms], [scd_sn1_frame, scd_sn2_frame]):
        for i in range(len(atoms) - 1):
            scd = calculate_order_parameter(atoms[i], atoms[i+1], bilayer_center)
            scd_list.append(scd)

    avg_scd_sn1.append(np.mean(scd_sn1_frame))
    avg_scd_sn2.append(np.mean(scd_sn2_frame))

final_scd_sn1 = [np.mean([avg_scd_sn1[i] for i in range(j, len(avg_scd_sn1), 4)]) for j in range(4)]
final_scd_sn2 = [np.mean([avg_scd_sn2[i] for i in range(j, len(avg_scd_sn2), 4)]) for j in range(4)]

# Save the data to a file
with open('scd_data.dat', 'w') as file:
    for cn, scd1, scd2 in zip(carbon_numbers, final_scd_sn1, final_scd_sn2):
        file.write(f"{cn}\t{scd1:.3f}\t{scd2:.3f}\n")

# Create the plot with visual adjustments
plt.figure(figsize=(10, 8))  # Increased figure size for better visibility
plt.plot(carbon_numbers, final_scd_sn1, marker='o', label='Sn1', linewidth=2.5, color='blue')
plt.plot(carbon_numbers, final_scd_sn2, marker='o', label='Sn2', linewidth=2.5, color='orange')

# Set x-axis and y-axis labels with larger fonts and bold weight
plt.xlabel('Carbon Number', fontsize=25, fontname='Sans Serif', weight='bold', labelpad=20)
plt.ylabel('Order Parameter SCD', fontsize=25, fontname='Sans Serif', weight='bold', labelpad=20)

# Set the title with a larger font size and bold weight
plt.title('SCD vs. Carbon Number for Sn1 and Sn2', fontsize=25, fontname='Sans Serif', weight='bold', pad=20)

# Customize tick sizes and make them bold
plt.xticks(fontsize=25, weight='bold')
plt.yticks(fontsize=25, weight='bold')

# Add a legend with specific style
plt.legend(fontsize=25, loc='center right', frameon=True, edgecolor='black', facecolor='white', framealpha=1)

# Add a grid with thicker grid lines
plt.grid(linewidth=1.5)

# Set a thick black frame for the plot
plt.gca().spines['top'].set_color('black')
plt.gca().spines['top'].set_linewidth(5)
plt.gca().spines['right'].set_color('black')
plt.gca().spines['right'].set_linewidth(5)
plt.gca().spines['bottom'].set_color('black')
plt.gca().spines['bottom'].set_linewidth(5)
plt.gca().spines['left'].set_color('black')
plt.gca().spines['left'].set_linewidth(5)

# Save the plot to a PDF file
plt.tight_layout()  # Adjust the layout to make sure labels are not cut off
plt.savefig('scd_plot_highlighted.pdf', format='pdf')  # Save as PDF with a descriptive name

# Display the plot
plt.show()

