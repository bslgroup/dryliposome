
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

import numpy as np
import matplotlib.pyplot as plt

def read_xvg(file):
    data = []
    with open(file) as f:
        for line in f:
            if not line.startswith(('#','@')):
                data.append([float(x) for x in line.split()])
    return np.array(data)

# Load data
dopc = read_xvg("sasa_dopc.xvg")
chol = read_xvg("sasa_chol.xvg")
total = read_xvg("sasa_total.xvg")

# Convert time to microseconds
time_us = dopc[:,0] / 1e4

# IMPORTANT: number of lipids (adjust if needed)
n_dopc = 22018
n_chol = 3180

plt.figure()

# Plot SASA per lipid
plt.plot(time_us, dopc[:,1]/n_dopc, label='DOPC (per lipid)')
plt.plot(time_us, chol[:,1]/n_chol, label='CHOL (per lipid)')
plt.plot(time_us, total[:,1]/(n_dopc + n_chol), label='TOTAL (per lipid)')

#  Bold + bigger axis labels
plt.xlabel("Time (μs)", fontsize=14, fontweight='bold')
plt.ylabel("SASA per lipid (nm²)", fontsize=14, fontweight='bold')

#  Bold + bigger tick numbers
plt.xticks(fontsize=12, fontweight='bold')
plt.yticks(fontsize=12, fontweight='bold')

plt.legend()

plt.savefig("sasa4_per_lipid.png", dpi=300)
plt.show()

