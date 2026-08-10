#!/usr/bin/env python3

"""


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

============================================================
Vesicle Shape Analysis Using the Moment of Inertia Tensor
Dry MARTINI DOPC/CHOL Spherical Vesicle
============================================================

Scientific question:
    How much does the vesicle deviate from a perfect sphere?

Method:
    1. Select DOPC PO4 and CHOL ROH headgroup beads.
    2. Identify outer- and inner-leaflet headgroups in the first frame.
    3. Preserve the same leaflet membership during the trajectory.
    4. Calculate the equal-weight inertia tensor for each frame.
    5. Diagonalize the tensor to obtain three principal moments.
    6. Recover three principal RMS spatial extents.
    7. Calculate shape metrics:

       Axis ratio = Rmin / Rmax
       Deformation = 1 - Rmin / Rmax
       Relative shape anisotropy, kappa^2
       Radial coefficient of variation

Interpretation:
    Perfect sphere:
        R1 ≈ R2 ≈ R3
        axis ratio ≈ 1
        deformation ≈ 0
        kappa^2 ≈ 0

    Deformed or elongated vesicle:
        R1, R2, and R3 become different
        axis ratio decreases
        deformation and kappa^2 increase

Inputs:
    step7_production6.gro   or step7_production6.tpr
    concatenated.xtc

Outputs:
    vesicle_shape_outer.dat
    vesicle_shape_inner.dat
    outer_principal_extents.pdf/png
    inner_principal_extents.pdf/png
    vesicle_shape_metrics.pdf/png
============================================================
"""

from pathlib import Path
import sys

import MDAnalysis as mda
import matplotlib.pyplot as plt
import numpy as np


# ==========================================================
# USER SETTINGS
# ==========================================================

TOPOLOGY_FILE = "step7_production6.gro"
TRAJECTORY_FILE = "concatenated_whole_centered.xtc"

# Analyze every frame. Increase to 5, 10, etc. for faster analysis.
FRAME_STRIDE = 1

# Include both lipid species:
# DOPC headgroup = PO4
# CHOL headgroup = ROH
HEADGROUP_SELECTION = (
    "(resname DOPC and name PO4) "
    "or (resname CHOL and name ROH)"
)

# Matplotlib appearance
FIGSIZE = (10, 8)
LABEL_SIZE = 28
TITLE_SIZE = 29
TICK_SIZE = 23
LINE_WIDTH = 2.2
FRAME_WIDTH = 4


# ==========================================================
# VALIDATE INPUTS
# ==========================================================

for file_name in (TOPOLOGY_FILE, TRAJECTORY_FILE):
    if not Path(file_name).is_file():
        sys.exit(f"ERROR: Input file not found: {file_name}")


# ==========================================================
# HELPER: TWO-CLUSTER CLASSIFICATION OF RADIAL DISTANCES
# ==========================================================

def classify_two_radial_shells(
    distances: np.ndarray,
    max_iterations: int = 200,
    tolerance: float = 1e-8,
) -> tuple[np.ndarray, np.ndarray, float, float]:
    """
    Divide radial distances into two shells using one-dimensional k-means.

    This is more appropriate than dividing at the median because spherical
    vesicles generally contain different numbers of lipids in the inner and
    outer leaflets.

    Returns
    -------
    inner_mask, outer_mask, inner_center, outer_center
    """

    distances = np.asarray(distances, dtype=float)

    if distances.ndim != 1 or distances.size < 2:
        raise ValueError("At least two radial distances are required.")

    # Initial cluster centers from the radial distribution
    centers = np.array(
        [
            np.percentile(distances, 25),
            np.percentile(distances, 75),
        ],
        dtype=float,
    )

    for _ in range(max_iterations):
        delta = np.abs(distances[:, None] - centers[None, :])
        labels = np.argmin(delta, axis=1)

        new_centers = np.array(
            [
                distances[labels == cluster].mean()
                for cluster in range(2)
            ]
        )

        if np.any(np.isnan(new_centers)):
            raise RuntimeError(
                "Leaflet clustering failed because one cluster became empty."
            )

        if np.max(np.abs(new_centers - centers)) < tolerance:
            centers = new_centers
            break

        centers = new_centers

    inner_cluster = int(np.argmin(centers))
    outer_cluster = int(np.argmax(centers))

    inner_mask = labels == inner_cluster
    outer_mask = labels == outer_cluster

    return (
        inner_mask,
        outer_mask,
        float(centers[inner_cluster]),
        float(centers[outer_cluster]),
    )


# ==========================================================
# HELPER: INERTIA AND SHAPE CALCULATION
# ==========================================================

def calculate_inertia_shape(
    coordinates: np.ndarray,
) -> dict[str, np.ndarray | float]:
    """
    Calculate the equal-weight moment of inertia tensor and shape metrics.

    Equal weights reproduce the conceptual behavior of:
        VMD: measure inertia $selection weight none

    Coordinates are in Å in MDAnalysis, so:
        inertia eigenvalues are in arbitrary bead·Å² units
        principal RMS extents are in Å
    """

    coordinates = np.asarray(coordinates, dtype=np.float64)

    if coordinates.ndim != 2 or coordinates.shape[1] != 3:
        raise ValueError("Coordinates must have shape (N, 3).")

    number_of_points = coordinates.shape[0]

    if number_of_points < 4:
        raise ValueError(
            "At least four headgroup beads are required for shape analysis."
        )

    # Equal-weight center, equivalent to center of geometry
    center = coordinates.mean(axis=0)
    centered = coordinates - center

    x = centered[:, 0]
    y = centered[:, 1]
    z = centered[:, 2]

    # Equal-weight moment of inertia tensor
    inertia_tensor = np.array(
        [
            [
                np.sum(y * y + z * z),
                -np.sum(x * y),
                -np.sum(x * z),
            ],
            [
                -np.sum(x * y),
                np.sum(x * x + z * z),
                -np.sum(y * z),
            ],
            [
                -np.sum(x * z),
                -np.sum(y * z),
                np.sum(x * x + y * y),
            ],
        ],
        dtype=np.float64,
    )

    # eigh is appropriate because the inertia tensor is symmetric.
    inertia_values, inertia_vectors = np.linalg.eigh(inertia_tensor)

    # Sort principal moments from smallest to largest.
    order = np.argsort(inertia_values)
    inertia_values = inertia_values[order]
    inertia_vectors = inertia_vectors[:, order]

    # ------------------------------------------------------
    # Recover eigenvalues of the gyration tensor from inertia
    #
    # For equal-weight points:
    # I_i / N = Tr(G) - lambda_i
    #
    # Tr(I) / (2N) = Tr(G)
    # ------------------------------------------------------

    trace_gyration = np.trace(inertia_tensor) / (2.0 * number_of_points)

    gyration_values = (
        trace_gyration
        - inertia_values / number_of_points
    )

    # Numerical noise can occasionally produce tiny negative numbers.
    gyration_values = np.clip(gyration_values, 0.0, None)

    # Spatial RMS extents along principal directions
    principal_extents = np.sqrt(gyration_values)

    # Sort extents from shortest to longest
    principal_extents = np.sort(principal_extents)

    r1, r2, r3 = principal_extents
    mean_extent = principal_extents.mean()

    # Principal-axis ratio: 1 for an isotropic shape
    axis_ratio = r1 / r3 if r3 > 0 else np.nan

    # Simple dimensionless deformation
    deformation = 1.0 - axis_ratio

    # Relative shape anisotropy
    # 0 = isotropic/spherical; approaches 1 for highly anisotropic shape
    lambda_sum = gyration_values.sum()

    if lambda_sum > 0:
        lambda_mean = lambda_sum / 3.0
        kappa_squared = (
            1.5
            * np.sum((gyration_values - lambda_mean) ** 2)
            / (lambda_sum ** 2)
        )
    else:
        kappa_squared = np.nan

    # Radial spread around the center
    radial_distances = np.linalg.norm(centered, axis=1)
    mean_radius = radial_distances.mean()
    radial_std = radial_distances.std(ddof=0)

    radial_cv = (
        radial_std / mean_radius
        if mean_radius > 0
        else np.nan
    )

    return {
        "center": center,
        "inertia_tensor": inertia_tensor,
        "inertia_values": inertia_values,
        "inertia_vectors": inertia_vectors,
        "principal_extents": principal_extents,
        "axis_ratio": float(axis_ratio),
        "deformation": float(deformation),
        "kappa_squared": float(kappa_squared),
        "mean_radius": float(mean_radius),
        "radial_std": float(radial_std),
        "radial_cv": float(radial_cv),
    }


# ==========================================================
# HELPER: FIGURE FORMATTING
# ==========================================================

def format_axis(axis: plt.Axes) -> None:
    axis.tick_params(
        axis="both",
        labelsize=TICK_SIZE,
        width=2,
        length=7,
    )

    for tick_label in (
        axis.get_xticklabels() + axis.get_yticklabels()
    ):
        tick_label.set_fontweight("bold")

    for spine in axis.spines.values():
        spine.set_color("black")
        spine.set_linewidth(FRAME_WIDTH)

    axis.grid(linewidth=1.2, alpha=0.6)


# ==========================================================
# LOAD SIMULATION
# ==========================================================

print("Loading topology and trajectory...")

universe = mda.Universe(
    TOPOLOGY_FILE,
    TRAJECTORY_FILE,
)

all_heads = universe.select_atoms(HEADGROUP_SELECTION)

if all_heads.n_atoms == 0:
    sys.exit(
        "ERROR: No DOPC PO4 or CHOL ROH headgroup beads were found."
    )

print(f"Selected total headgroup beads: {all_heads.n_atoms}")


# ==========================================================
# ASSIGN LEAFLETS ONCE FROM THE FIRST FRAME
# ==========================================================

universe.trajectory[0]

initial_center = all_heads.center_of_geometry()
initial_distances = np.linalg.norm(
    all_heads.positions - initial_center,
    axis=1,
)

(
    inner_mask,
    outer_mask,
    initial_inner_radius,
    initial_outer_radius,
) = classify_two_radial_shells(initial_distances)

# Fixed atom indices throughout the trajectory
inner_atom_indices = all_heads.indices[inner_mask]
outer_atom_indices = all_heads.indices[outer_mask]

inner_heads = universe.atoms[inner_atom_indices]
outer_heads = universe.atoms[outer_atom_indices]

print(f"Inner leaflet headgroups: {inner_heads.n_atoms}")
print(f"Outer leaflet headgroups: {outer_heads.n_atoms}")
print(
    f"Initial inner shell center: "
    f"{initial_inner_radius:.3f} Å"
)
print(
    f"Initial outer shell center: "
    f"{initial_outer_radius:.3f} Å"
)

if inner_heads.n_atoms == outer_heads.n_atoms:
    print(
        "WARNING: Inner and outer leaflet counts are exactly equal. "
        "Inspect the radial distribution to ensure classification is correct."
    )


# ==========================================================
# TRAJECTORY ANALYSIS
# ==========================================================

outer_records = []
inner_records = []

print("Starting inertia-based shape analysis...")

for analyzed_index, timestep in enumerate(
    universe.trajectory[::FRAME_STRIDE]
):
    # MDAnalysis normally reports GROMACS trajectory time in ps.
    time_us = timestep.time / 1_000_000.0

    outer_result = calculate_inertia_shape(
        outer_heads.positions.copy()
    )

    inner_result = calculate_inertia_shape(
        inner_heads.positions.copy()
    )

    o_i1, o_i2, o_i3 = outer_result["inertia_values"]
    o_r1, o_r2, o_r3 = outer_result["principal_extents"]

    i_i1, i_i2, i_i3 = inner_result["inertia_values"]
    i_r1, i_r2, i_r3 = inner_result["principal_extents"]

    outer_records.append(
        [
            timestep.frame,
            time_us,
            o_i1,
            o_i2,
            o_i3,
            o_r1,
            o_r2,
            o_r3,
            outer_result["axis_ratio"],
            outer_result["deformation"],
            outer_result["kappa_squared"],
            outer_result["mean_radius"],
            outer_result["radial_std"],
            outer_result["radial_cv"],
        ]
    )

    inner_records.append(
        [
            timestep.frame,
            time_us,
            i_i1,
            i_i2,
            i_i3,
            i_r1,
            i_r2,
            i_r3,
            inner_result["axis_ratio"],
            inner_result["deformation"],
            inner_result["kappa_squared"],
            inner_result["mean_radius"],
            inner_result["radial_std"],
            inner_result["radial_cv"],
        ]
    )

    if analyzed_index % 100 == 0:
        print(
            f"Processed frame {timestep.frame}, "
            f"time = {time_us:.6f} μs"
        )


outer_data = np.asarray(outer_records, dtype=float)
inner_data = np.asarray(inner_records, dtype=float)

if outer_data.size == 0:
    sys.exit("ERROR: No trajectory frames were analyzed.")


# ==========================================================
# SAVE NUMERICAL DATA
# ==========================================================

header = (
    "Frame Time_us "
    "I1 I2 I3 "
    "R1_A R2_A R3_A "
    "AxisRatio_Rmin_over_Rmax "
    "Deformation_1_minus_AxisRatio "
    "KappaSquared "
    "MeanRadius_A RadialSTD_A RadialCV"
)

np.savetxt(
    "vesicle_shape_outer.dat",
    outer_data,
    header=header,
    fmt="%.8f",
)

np.savetxt(
    "vesicle_shape_inner.dat",
    inner_data,
    header=header,
    fmt="%.8f",
)

print("Saved: vesicle_shape_outer.dat")
print("Saved: vesicle_shape_inner.dat")


# ==========================================================
# PLOT 1: OUTER-LEAFLET PRINCIPAL EXTENTS
# ==========================================================

time = outer_data[:, 1]

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    outer_data[:, 5],
    linewidth=LINE_WIDTH,
    label="R1 (shortest)",
)

plt.plot(
    time,
    outer_data[:, 6],
    linewidth=LINE_WIDTH,
    label="R2 (intermediate)",
)

plt.plot(
    time,
    outer_data[:, 7],
    linewidth=LINE_WIDTH,
    label="R3 (longest)",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Principal RMS Extent (Å)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Outer Leaflet Shape Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.legend(fontsize=18, frameon=True)
format_axis(plt.gca())
plt.tight_layout()

plt.savefig(
    "outer_principal_extents.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "outer_principal_extents.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ==========================================================
# PLOT 2: INNER-LEAFLET PRINCIPAL EXTENTS
# ==========================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    inner_data[:, 5],
    linewidth=LINE_WIDTH,
    label="R1 (shortest)",
)

plt.plot(
    time,
    inner_data[:, 6],
    linewidth=LINE_WIDTH,
    label="R2 (intermediate)",
)

plt.plot(
    time,
    inner_data[:, 7],
    linewidth=LINE_WIDTH,
    label="R3 (longest)",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Principal RMS Extent (Å)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Inner Leaflet Shape Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.legend(fontsize=18, frameon=True)
format_axis(plt.gca())
plt.tight_layout()

plt.savefig(
    "inner_principal_extents.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "inner_principal_extents.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ==========================================================
# PLOT 3: AXIS RATIO
# ==========================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    outer_data[:, 8],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, 8],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.axhline(
    1.0,
    linestyle="--",
    linewidth=2,
    label="Perfect sphere",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Sphericity Ratio (Rmin/Rmax)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Vesicle Sphericity Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.ylim(0.0, 1.05)
plt.legend(fontsize=18, frameon=True)
format_axis(plt.gca())
plt.tight_layout()

plt.savefig(
    "vesicle_sphericity_ratio.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "vesicle_sphericity_ratio.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ==========================================================
# PLOT 4: RELATIVE SHAPE ANISOTROPY
# ==========================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    outer_data[:, 10],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, 10],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.axhline(
    0.0,
    linestyle="--",
    linewidth=2,
    label="Perfect sphere",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Relative Shape Anisotropy (κ²)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Deviation from Spherical Geometry",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.ylim(bottom=0.0)
plt.legend(fontsize=18, frameon=True)
format_axis(plt.gca())
plt.tight_layout()

plt.savefig(
    "vesicle_shape_anisotropy.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "vesicle_shape_anisotropy.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ==========================================================
# FINAL SUMMARY
# ==========================================================

print()
print("==============================================")
print("VESICLE SHAPE SUMMARY")
print("==============================================")

print(
    "Outer mean axis ratio (Rmin/Rmax): "
    f"{np.mean(outer_data[:, 8]):.5f}"
)

print(
    "Outer mean deformation: "
    f"{np.mean(outer_data[:, 9]):.5f}"
)

print(
    "Outer mean kappa squared: "
    f"{np.mean(outer_data[:, 10]):.6f}"
)

print(
    "Inner mean axis ratio (Rmin/Rmax): "
    f"{np.mean(inner_data[:, 8]):.5f}"
)

print(
    "Inner mean deformation: "
    f"{np.mean(inner_data[:, 9]):.5f}"
)

print(
    "Inner mean kappa squared: "
    f"{np.mean(inner_data[:, 10]):.6f}"
)

print("==============================================")
print()
print("Analysis completed successfully.")
