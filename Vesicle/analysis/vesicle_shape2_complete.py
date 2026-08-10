#!/usr/bin/env python3

"""

======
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
=========================================================
VESICLE SHAPE ANALYSIS USING THE INERTIA AND GYRATION TENSORS
===============================================================

System:
    Dry MARTINI spherical vesicle containing DOPC and CHOL

Scientific question:
    How much does the vesicle deviate from a perfect sphere?

Method:
    - Select DOPC PO4 and CHOL ROH headgroup beads.
    - Separate outer and inner leaflets.
    - Keep leaflet membership fixed throughout the trajectory.
    - For every frame, calculate:
        1. Equal-weight inertia tensor
        2. Three principal moments of inertia
        3. Three principal RMS spatial extents
        4. Principal-moment ratio
        5. Relative shape anisotropy, kappa squared
        6. Normalized asphericity
        7. Normalized acylindricity
        8. Radial standard deviation

Interpretation:
    Perfect sphere:
        I1 ≈ I2 ≈ I3
        R1 ≈ R2 ≈ R3
        MomentRatio ≈ 1
        KappaSquared ≈ 0
        Asphericity ≈ 0

    Deformed vesicle:
        Principal values separate
        MomentRatio decreases below 1
        KappaSquared and Asphericity increase

Important:
    Input trajectory must be whole and centered before analysis.

Inputs:
    step7_production6.gro
    concatenated_whole_centered.xtc

Optional input:
    index_colvars.ndx containing:
        [ OUTER_HEADS ]
        [ INNER_HEADS ]

If these two groups are unavailable, the script assigns leaflets once
from the first trajectory frame using two radial clusters.

Outputs:
    vesicle_shape_all_heads.dat
    vesicle_shape_outer.dat
    vesicle_shape_inner.dat
    principal_moments_*.pdf/png
    principal_extents_*.pdf/png
    vesicle_moment_ratio.pdf/png
    vesicle_shape_anisotropy.pdf/png
    vesicle_asphericity.pdf/png
    vesicle_shape_summary.txt
===============================================================
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Dict, Optional, Tuple

import numpy as np
import matplotlib.pyplot as plt

try:
    import MDAnalysis as mda
except ImportError as exc:
    sys.exit(
        "\nERROR: MDAnalysis could not be imported.\n"
        "Activate the vesicle environment and run:\n\n"
        "    export PYTHONNOUSERSITE=1\n"
        "    python vesicle_shape_complete.py\n\n"
        f"Original error: {exc}\n"
    )


# ===============================================================
# USER SETTINGS
# ===============================================================

TOPOLOGY_FILE = "step7_production6.gro"
TRAJECTORY_FILE = "concatenated_whole_centered.xtc"
INDEX_FILE = "index_colvars.ndx"

# Analyze every frame. Increase to 5, 10, or 20 for faster analysis.
FRAME_STRIDE = 1

# DOPC and cholesterol headgroup beads
HEADGROUP_SELECTION = (
    "(resname DOPC and name PO4) "
    "or (resname CHOL and name ROH)"
)

# Use fixed index groups when both are available.
USE_INDEX_LEAFLETS = True

OUTER_GROUP_NAME = "OUTER_HEADS"
INNER_GROUP_NAME = "INNER_HEADS"

# Figure settings
FIGSIZE = (10, 8)
LABEL_SIZE = 27
TITLE_SIZE = 28
TICK_SIZE = 22
LEGEND_SIZE = 17
LINE_WIDTH = 2.0
SPINE_WIDTH = 4.0

# Optional identical time range for comparison across systems.
# Set to None to use the complete trajectory automatically.
TIME_MIN_US = None
TIME_MAX_US = None

# Optional common shape-metric ranges for all cholesterol systems.
# Set to None for automatic scaling.
MOMENT_RATIO_YLIM = (0.80, 1.01)
KAPPA_YLIM = None
ASPHERICITY_YLIM = None


# ===============================================================
# INPUT VALIDATION
# ===============================================================

def require_file(filename: str) -> None:
    """Exit with a clear error if an input file is missing."""
    if not Path(filename).is_file():
        sys.exit(f"ERROR: Required input file was not found: {filename}")


require_file(TOPOLOGY_FILE)
require_file(TRAJECTORY_FILE)


# ===============================================================
# GROMACS INDEX READER
# ===============================================================

def read_gromacs_index(
    filename: str,
) -> Dict[str, np.ndarray]:
    """
    Read a GROMACS .ndx file.

    GROMACS atom indices are 1-based.
    MDAnalysis atom indices are 0-based.

    Returns
    -------
    Dictionary:
        group name -> NumPy array of zero-based atom indices
    """

    groups: Dict[str, list[int]] = {}
    current_group: Optional[str] = None

    with open(filename, "r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()

            if not line:
                continue

            if line.startswith("[") and line.endswith("]"):
                current_group = line[1:-1].strip()
                groups[current_group] = []
                continue

            if current_group is not None:
                groups[current_group].extend(
                    int(value) - 1 for value in line.split()
                )

    return {
        name: np.asarray(indices, dtype=int)
        for name, indices in groups.items()
    }


# ===============================================================
# RADIAL TWO-SHELL CLASSIFICATION
# ===============================================================

def classify_radial_shells(
    distances: np.ndarray,
    maximum_iterations: int = 200,
    tolerance: float = 1.0e-8,
) -> Tuple[np.ndarray, np.ndarray, float, float]:
    """
    Separate radial distances into inner and outer shells using
    simple one-dimensional two-cluster k-means.

    This avoids forcing equal inner/outer lipid counts, unlike a
    median split.

    Leaflet classification is performed only once, using the first
    trajectory frame. The same atom identities are then retained.
    """

    distances = np.asarray(distances, dtype=float)

    if distances.ndim != 1 or distances.size < 4:
        raise ValueError(
            "At least four headgroup distances are needed."
        )

    centers = np.array(
        [
            np.percentile(distances, 25.0),
            np.percentile(distances, 75.0),
        ],
        dtype=float,
    )

    labels = np.zeros(distances.size, dtype=int)

    for _ in range(maximum_iterations):
        separation = np.abs(
            distances[:, np.newaxis] - centers[np.newaxis, :]
        )

        labels = np.argmin(separation, axis=1)

        new_centers = np.empty(2, dtype=float)

        for cluster in range(2):
            cluster_values = distances[labels == cluster]

            if cluster_values.size == 0:
                raise RuntimeError(
                    "Radial leaflet clustering produced an empty group."
                )

            new_centers[cluster] = cluster_values.mean()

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


# ===============================================================
# SHAPE CALCULATION
# ===============================================================

def calculate_shape_metrics(
    coordinates: np.ndarray,
) -> Dict[str, np.ndarray | float]:
    """
    Calculate inertia- and gyration-based shape descriptors.

    Equal weight is assigned to every headgroup bead. This corresponds
    conceptually to VMD's 'measure inertia ... weight none'.

    Parameters
    ----------
    coordinates
        Array with shape (number of beads, 3), in Å.

    Returns
    -------
    Dictionary containing principal moments, principal RMS extents,
    and dimensionless shape descriptors.
    """

    xyz = np.asarray(coordinates, dtype=np.float64)

    if xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError("Coordinates must have shape (N, 3).")

    number_of_beads = xyz.shape[0]

    if number_of_beads < 4:
        raise ValueError(
            "At least four beads are required for shape analysis."
        )

    # Equal-weight center of geometry
    center = xyz.mean(axis=0)
    centered = xyz - center

    x = centered[:, 0]
    y = centered[:, 1]
    z = centered[:, 2]

    # -----------------------------------------------------------
    # Equal-weight inertia tensor
    #
    # I = sum(r^2 * identity - outer_product(r, r))
    # -----------------------------------------------------------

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

    inertia_values, inertia_vectors = np.linalg.eigh(
        inertia_tensor
    )

    # Smallest to largest principal moment
    inertia_order = np.argsort(inertia_values)
    inertia_values = inertia_values[inertia_order]
    inertia_vectors = inertia_vectors[:, inertia_order]

    i1, i2, i3 = inertia_values

    mean_inertia = inertia_values.mean()

    # Perfect sphere -> I1/I3 = 1
    moment_ratio = (
        i1 / i3
        if i3 > 0.0
        else np.nan
    )

    # Perfect sphere -> 0
    moment_deformation = 1.0 - moment_ratio

    # Normalized separation of largest and smallest moments
    inertia_anisotropy = (
        (i3 - i1) / mean_inertia
        if mean_inertia > 0.0
        else np.nan
    )

    # -----------------------------------------------------------
    # Gyration tensor
    #
    # This describes the geometric spatial distribution directly.
    # -----------------------------------------------------------

    gyration_tensor = (
        centered.T @ centered
    ) / float(number_of_beads)

    gyration_values, gyration_vectors = np.linalg.eigh(
        gyration_tensor
    )

    gyration_order = np.argsort(gyration_values)
    gyration_values = gyration_values[gyration_order]
    gyration_vectors = gyration_vectors[:, gyration_order]

    # Remove extremely small negative values from numerical roundoff
    gyration_values = np.clip(
        gyration_values,
        0.0,
        None,
    )

    lambda1, lambda2, lambda3 = gyration_values

    # RMS spatial extents along principal directions.
    # These are shape extents, not literal vesicle radii.
    principal_extents = np.sqrt(gyration_values)

    r1, r2, r3 = principal_extents

    extent_ratio = (
        r1 / r3
        if r3 > 0.0
        else np.nan
    )

    lambda_sum = gyration_values.sum()

    if lambda_sum > 0.0:
        lambda_mean = lambda_sum / 3.0

        # Relative shape anisotropy:
        # 0 for isotropic shape and approaches 1 for strong anisotropy.
        kappa_squared = (
            1.5
            * np.sum(
                (gyration_values - lambda_mean) ** 2
            )
            / (lambda_sum ** 2)
        )

        # Normalized asphericity
        normalized_asphericity = (
            lambda3
            - 0.5 * (lambda2 + lambda1)
        ) / lambda_sum

        # Normalized acylindricity
        normalized_acylindricity = (
            lambda2 - lambda1
        ) / lambda_sum

    else:
        kappa_squared = np.nan
        normalized_asphericity = np.nan
        normalized_acylindricity = np.nan

    # Radial shape spread
    radial_distances = np.linalg.norm(centered, axis=1)

    mean_radius = radial_distances.mean()
    radial_standard_deviation = radial_distances.std(ddof=0)

    radial_coefficient_variation = (
        radial_standard_deviation / mean_radius
        if mean_radius > 0.0
        else np.nan
    )

    return {
        "center": center,
        "inertia_tensor": inertia_tensor,
        "inertia_values": inertia_values,
        "inertia_vectors": inertia_vectors,
        "gyration_tensor": gyration_tensor,
        "gyration_values": gyration_values,
        "gyration_vectors": gyration_vectors,
        "principal_extents": principal_extents,
        "moment_ratio": float(moment_ratio),
        "moment_deformation": float(moment_deformation),
        "inertia_anisotropy": float(inertia_anisotropy),
        "extent_ratio": float(extent_ratio),
        "kappa_squared": float(kappa_squared),
        "normalized_asphericity": float(
            normalized_asphericity
        ),
        "normalized_acylindricity": float(
            normalized_acylindricity
        ),
        "mean_radius": float(mean_radius),
        "radial_std": float(radial_standard_deviation),
        "radial_cv": float(radial_coefficient_variation),
    }


# ===============================================================
# DATA ROW CONSTRUCTION
# ===============================================================

def result_to_row(
    frame_number: int,
    time_us: float,
    result: Dict[str, np.ndarray | float],
) -> list[float]:
    """Convert one frame's shape result into an output row."""

    i1, i2, i3 = result["inertia_values"]
    l1, l2, l3 = result["gyration_values"]
    r1, r2, r3 = result["principal_extents"]

    return [
        float(frame_number),
        float(time_us),
        float(i1),
        float(i2),
        float(i3),
        float(l1),
        float(l2),
        float(l3),
        float(r1),
        float(r2),
        float(r3),
        float(result["moment_ratio"]),
        float(result["moment_deformation"]),
        float(result["inertia_anisotropy"]),
        float(result["extent_ratio"]),
        float(result["kappa_squared"]),
        float(result["normalized_asphericity"]),
        float(result["normalized_acylindricity"]),
        float(result["mean_radius"]),
        float(result["radial_std"]),
        float(result["radial_cv"]),
    ]


OUTPUT_HEADER = (
    "Frame Time_us "
    "I1 I2 I3 "
    "Lambda1_A2 Lambda2_A2 Lambda3_A2 "
    "RMS_Extent1_A RMS_Extent2_A RMS_Extent3_A "
    "MomentRatio_Imin_over_Imax "
    "MomentDeformation "
    "InertiaAnisotropy "
    "ExtentRatio_Rmin_over_Rmax "
    "KappaSquared "
    "NormalizedAsphericity "
    "NormalizedAcylindricity "
    "MeanRadius_A "
    "RadialSTD_A "
    "RadialCV"
)


# ===============================================================
# FIGURE FORMATTING
# ===============================================================

def format_axis(axis: plt.Axes) -> None:
    """Apply consistent publication-style formatting."""

    axis.tick_params(
        axis="both",
        labelsize=TICK_SIZE,
        width=2.0,
        length=7,
    )

    for label in (
        axis.get_xticklabels()
        + axis.get_yticklabels()
    ):
        label.set_fontweight("bold")

    for spine in axis.spines.values():
        spine.set_color("black")
        spine.set_linewidth(SPINE_WIDTH)

    axis.grid(
        linewidth=1.2,
        alpha=0.6,
    )

    if TIME_MIN_US is not None or TIME_MAX_US is not None:
        current_min, current_max = axis.get_xlim()

        axis.set_xlim(
            TIME_MIN_US if TIME_MIN_US is not None else current_min,
            TIME_MAX_US if TIME_MAX_US is not None else current_max,
        )


def save_figure(
    base_filename: str,
) -> None:
    """Save the current figure as PDF and PNG."""

    plt.tight_layout()

    plt.savefig(
        f"{base_filename}.pdf",
        format="pdf",
        bbox_inches="tight",
    )

    plt.savefig(
        f"{base_filename}.png",
        dpi=300,
        bbox_inches="tight",
    )

    plt.close()


# ===============================================================
# LOAD SIMULATION
# ===============================================================

print()
print("Loading topology and trajectory...")

universe = mda.Universe(
    TOPOLOGY_FILE,
    TRAJECTORY_FILE,
)

all_heads = universe.select_atoms(
    HEADGROUP_SELECTION
)

if all_heads.n_atoms == 0:
    sys.exit(
        "ERROR: No DOPC PO4 or CHOL ROH beads were selected.\n"
        "Check residue and bead names."
    )

print(
    f"Selected total membrane headgroups: "
    f"{all_heads.n_atoms}"
)


# ===============================================================
# DEFINE OUTER AND INNER LEAFLETS
# ===============================================================

outer_heads = None
inner_heads = None
used_index_groups = False

if (
    USE_INDEX_LEAFLETS
    and Path(INDEX_FILE).is_file()
):
    index_groups = read_gromacs_index(INDEX_FILE)

    if (
        OUTER_GROUP_NAME in index_groups
        and INNER_GROUP_NAME in index_groups
    ):
        outer_indices = index_groups[OUTER_GROUP_NAME]
        inner_indices = index_groups[INNER_GROUP_NAME]

        maximum_index = universe.atoms.n_atoms - 1

        if (
            outer_indices.size == 0
            or inner_indices.size == 0
        ):
            sys.exit(
                "ERROR: One of the leaflet index groups is empty."
            )

        if (
            np.max(outer_indices) > maximum_index
            or np.max(inner_indices) > maximum_index
        ):
            sys.exit(
                "ERROR: Index file contains atom indices outside "
                "the topology atom range."
            )

        outer_heads = universe.atoms[outer_indices]
        inner_heads = universe.atoms[inner_indices]

        used_index_groups = True

        print(
            f"Using fixed leaflet groups from {INDEX_FILE}:"
        )
        print(
            f"  {OUTER_GROUP_NAME}: "
            f"{outer_heads.n_atoms} beads"
        )
        print(
            f"  {INNER_GROUP_NAME}: "
            f"{inner_heads.n_atoms} beads"
        )


if not used_index_groups:
    print(
        "OUTER_HEADS and INNER_HEADS were not both available."
    )
    print(
        "Assigning the two leaflets once from the first frame."
    )

    universe.trajectory[0]

    first_center = all_heads.center_of_geometry()

    first_distances = np.linalg.norm(
        all_heads.positions - first_center,
        axis=1,
    )

    (
        inner_mask,
        outer_mask,
        inner_shell_center,
        outer_shell_center,
    ) = classify_radial_shells(first_distances)

    inner_indices = all_heads.indices[inner_mask]
    outer_indices = all_heads.indices[outer_mask]

    inner_heads = universe.atoms[inner_indices]
    outer_heads = universe.atoms[outer_indices]

    print(
        f"  Inner leaflet: {inner_heads.n_atoms} beads, "
        f"initial radial center = "
        f"{inner_shell_center:.3f} Å"
    )

    print(
        f"  Outer leaflet: {outer_heads.n_atoms} beads, "
        f"initial radial center = "
        f"{outer_shell_center:.3f} Å"
    )


# ===============================================================
# SANITY CHECK LEAFLET COMPOSITION
# ===============================================================

def print_composition(
    group_name: str,
    atom_group,
) -> None:
    """Print DOPC and CHOL headgroup counts."""

    dopc_count = atom_group.select_atoms(
        "resname DOPC and name PO4"
    ).n_atoms

    chol_count = atom_group.select_atoms(
        "resname CHOL and name ROH"
    ).n_atoms

    print(
        f"{group_name}: "
        f"DOPC PO4 = {dopc_count}, "
        f"CHOL ROH = {chol_count}, "
        f"total = {atom_group.n_atoms}"
    )


print()
print_composition("All heads", all_heads)
print_composition("Outer heads", outer_heads)
print_composition("Inner heads", inner_heads)
print()


# ===============================================================
# TRAJECTORY ANALYSIS
# ===============================================================

all_rows: list[list[float]] = []
outer_rows: list[list[float]] = []
inner_rows: list[list[float]] = []

print("Starting trajectory analysis...")

for analyzed_count, timestep in enumerate(
    universe.trajectory[::FRAME_STRIDE]
):
    # GROMACS time read by MDAnalysis is normally in ps.
    time_us = float(timestep.time) / 1_000_000.0

    all_result = calculate_shape_metrics(
        all_heads.positions.copy()
    )

    outer_result = calculate_shape_metrics(
        outer_heads.positions.copy()
    )

    inner_result = calculate_shape_metrics(
        inner_heads.positions.copy()
    )

    all_rows.append(
        result_to_row(
            timestep.frame,
            time_us,
            all_result,
        )
    )

    outer_rows.append(
        result_to_row(
            timestep.frame,
            time_us,
            outer_result,
        )
    )

    inner_rows.append(
        result_to_row(
            timestep.frame,
            time_us,
            inner_result,
        )
    )

    if analyzed_count % 100 == 0:
        print(
            f"Processed trajectory frame "
            f"{timestep.frame}, "
            f"time = {time_us:.6f} μs"
        )


all_data = np.asarray(all_rows, dtype=float)
outer_data = np.asarray(outer_rows, dtype=float)
inner_data = np.asarray(inner_rows, dtype=float)

if all_data.size == 0:
    sys.exit("ERROR: No trajectory frames were analyzed.")


# ===============================================================
# SAVE NUMERICAL DATA
# ===============================================================

np.savetxt(
    "vesicle_shape_all_heads.dat",
    all_data,
    header=OUTPUT_HEADER,
    fmt="%.10f",
)

np.savetxt(
    "vesicle_shape_outer.dat",
    outer_data,
    header=OUTPUT_HEADER,
    fmt="%.10f",
)

np.savetxt(
    "vesicle_shape_inner.dat",
    inner_data,
    header=OUTPUT_HEADER,
    fmt="%.10f",
)

print()
print("Saved:")
print("  vesicle_shape_all_heads.dat")
print("  vesicle_shape_outer.dat")
print("  vesicle_shape_inner.dat")


# ===============================================================
# COLUMN NUMBERS
# ===============================================================

COL_TIME = 1

COL_I1 = 2
COL_I2 = 3
COL_I3 = 4

COL_R1 = 8
COL_R2 = 9
COL_R3 = 10

COL_MOMENT_RATIO = 11
COL_KAPPA = 15
COL_ASPHERICITY = 16
COL_ACYLINDRICITY = 17
COL_MEAN_RADIUS = 18
COL_RADIAL_STD = 19


# ===============================================================
# PLOT FUNCTIONS
# ===============================================================

def plot_principal_moments(
    data: np.ndarray,
    label_name: str,
    filename: str,
) -> None:
    """Plot normalized principal moments versus time."""

    time = data[:, COL_TIME]

    # Normalize each moment by the frame-wise mean.
    frame_mean = np.mean(
        data[:, [COL_I1, COL_I2, COL_I3]],
        axis=1,
    )

    normalized_i1 = data[:, COL_I1] / frame_mean
    normalized_i2 = data[:, COL_I2] / frame_mean
    normalized_i3 = data[:, COL_I3] / frame_mean

    plt.figure(figsize=FIGSIZE)

    plt.plot(
        time,
        normalized_i1,
        linewidth=LINE_WIDTH,
        label="I1 / mean(I)",
    )

    plt.plot(
        time,
        normalized_i2,
        linewidth=LINE_WIDTH,
        label="I2 / mean(I)",
    )

    plt.plot(
        time,
        normalized_i3,
        linewidth=LINE_WIDTH,
        label="I3 / mean(I)",
    )

    plt.axhline(
        1.0,
        linestyle="--",
        linewidth=1.8,
        label="Perfect isotropy",
    )

    plt.xlabel(
        "Time (μs)",
        fontsize=LABEL_SIZE,
        fontweight="bold",
        labelpad=18,
    )

    plt.ylabel(
        "Normalized Principal Moment",
        fontsize=LABEL_SIZE,
        fontweight="bold",
        labelpad=18,
    )

    plt.title(
        f"{label_name} Principal Moments",
        fontsize=TITLE_SIZE,
        fontweight="bold",
        pad=18,
    )

    plt.legend(
        fontsize=LEGEND_SIZE,
        frameon=True,
    )

    format_axis(plt.gca())
    save_figure(filename)


def plot_principal_extents(
    data: np.ndarray,
    label_name: str,
    filename: str,
) -> None:
    """Plot principal RMS extents versus time."""

    time = data[:, COL_TIME]

    plt.figure(figsize=FIGSIZE)

    plt.plot(
        time,
        data[:, COL_R1],
        linewidth=LINE_WIDTH,
        label="R1: shortest",
    )

    plt.plot(
        time,
        data[:, COL_R2],
        linewidth=LINE_WIDTH,
        label="R2: intermediate",
    )

    plt.plot(
        time,
        data[:, COL_R3],
        linewidth=LINE_WIDTH,
        label="R3: longest",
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
        f"{label_name} Principal Shape Extents",
        fontsize=TITLE_SIZE,
        fontweight="bold",
        pad=18,
    )

    plt.legend(
        fontsize=LEGEND_SIZE,
        frameon=True,
    )

    format_axis(plt.gca())
    save_figure(filename)


# ===============================================================
# PRINCIPAL-MOMENT PLOTS
# ===============================================================

plot_principal_moments(
    all_data,
    "Whole Vesicle",
    "principal_moments_all_heads",
)

plot_principal_moments(
    outer_data,
    "Outer Leaflet",
    "principal_moments_outer",
)

plot_principal_moments(
    inner_data,
    "Inner Leaflet",
    "principal_moments_inner",
)


# ===============================================================
# PRINCIPAL-EXTENT PLOTS
# ===============================================================

plot_principal_extents(
    all_data,
    "Whole Vesicle",
    "principal_extents_all_heads",
)

plot_principal_extents(
    outer_data,
    "Outer Leaflet",
    "principal_extents_outer",
)

plot_principal_extents(
    inner_data,
    "Inner Leaflet",
    "principal_extents_inner",
)


# ===============================================================
# MOMENT-RATIO PLOT
# ===============================================================

time = all_data[:, COL_TIME]

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    all_data[:, COL_MOMENT_RATIO],
    linewidth=LINE_WIDTH,
    label="All headgroups",
)

plt.plot(
    time,
    outer_data[:, COL_MOMENT_RATIO],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, COL_MOMENT_RATIO],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.axhline(
    1.0,
    linestyle="--",
    linewidth=1.8,
    label="Perfect sphere",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Principal-Moment Ratio (Imin/Imax)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Vesicle Shape Isotropy Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

if MOMENT_RATIO_YLIM is not None:
    plt.ylim(*MOMENT_RATIO_YLIM)

plt.legend(
    fontsize=LEGEND_SIZE,
    frameon=True,
)

format_axis(plt.gca())
save_figure("vesicle_moment_ratio")


# ===============================================================
# RELATIVE SHAPE ANISOTROPY PLOT
# ===============================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    all_data[:, COL_KAPPA],
    linewidth=LINE_WIDTH,
    label="All headgroups",
)

plt.plot(
    time,
    outer_data[:, COL_KAPPA],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, COL_KAPPA],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.axhline(
    0.0,
    linestyle="--",
    linewidth=1.8,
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

if KAPPA_YLIM is not None:
    plt.ylim(*KAPPA_YLIM)
else:
    plt.ylim(bottom=0.0)

plt.legend(
    fontsize=LEGEND_SIZE,
    frameon=True,
)

format_axis(plt.gca())
save_figure("vesicle_shape_anisotropy")


# ===============================================================
# ASPHERICITY PLOT
# ===============================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    all_data[:, COL_ASPHERICITY],
    linewidth=LINE_WIDTH,
    label="All headgroups",
)

plt.plot(
    time,
    outer_data[:, COL_ASPHERICITY],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, COL_ASPHERICITY],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.axhline(
    0.0,
    linestyle="--",
    linewidth=1.8,
    label="Perfect sphere",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Normalized Asphericity",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Vesicle Asphericity Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

if ASPHERICITY_YLIM is not None:
    plt.ylim(*ASPHERICITY_YLIM)
else:
    plt.ylim(bottom=0.0)

plt.legend(
    fontsize=LEGEND_SIZE,
    frameon=True,
)

format_axis(plt.gca())
save_figure("vesicle_asphericity")


# ===============================================================
# RADIAL STANDARD-DEVIATION PLOT
# ===============================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    time,
    all_data[:, COL_RADIAL_STD],
    linewidth=LINE_WIDTH,
    label="All headgroups",
)

plt.plot(
    time,
    outer_data[:, COL_RADIAL_STD],
    linewidth=LINE_WIDTH,
    label="Outer leaflet",
)

plt.plot(
    time,
    inner_data[:, COL_RADIAL_STD],
    linewidth=LINE_WIDTH,
    label="Inner leaflet",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Radial Standard Deviation (Å)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Radial Shape Fluctuation Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.legend(
    fontsize=LEGEND_SIZE,
    frameon=True,
)

format_axis(plt.gca())
save_figure("vesicle_radial_shape_fluctuation")


# ===============================================================
# SUMMARY STATISTICS
# ===============================================================

def describe_dataset(
    name: str,
    data: np.ndarray,
) -> str:
    """Create summary statistics for one selection."""

    ratio = data[:, COL_MOMENT_RATIO]
    kappa = data[:, COL_KAPPA]
    asphericity = data[:, COL_ASPHERICITY]
    radius = data[:, COL_MEAN_RADIUS]
    radial_std = data[:, COL_RADIAL_STD]

    return (
        f"{name}\n"
        f"  Frames analyzed: {data.shape[0]}\n"
        f"  Mean principal-moment ratio: "
        f"{np.nanmean(ratio):.6f}\n"
        f"  SD principal-moment ratio: "
        f"{np.nanstd(ratio):.6f}\n"
        f"  Mean kappa squared: "
        f"{np.nanmean(kappa):.8f}\n"
        f"  SD kappa squared: "
        f"{np.nanstd(kappa):.8f}\n"
        f"  Mean normalized asphericity: "
        f"{np.nanmean(asphericity):.8f}\n"
        f"  Mean radial distance: "
        f"{np.nanmean(radius):.4f} Å\n"
        f"  Mean radial standard deviation: "
        f"{np.nanmean(radial_std):.4f} Å\n"
    )


summary_text = (
    "==================================================\n"
    "VESICLE SHAPE ANALYSIS SUMMARY\n"
    "==================================================\n\n"
    + describe_dataset("ALL HEADGROUPS", all_data)
    + "\n"
    + describe_dataset("OUTER LEAFLET", outer_data)
    + "\n"
    + describe_dataset("INNER LEAFLET", inner_data)
    + "\n"
    "Interpretation:\n"
    "  Principal-moment ratio near 1 = more spherical.\n"
    "  Kappa squared near 0 = more isotropic/spherical.\n"
    "  Asphericity near 0 = more spherical.\n"
    "  Larger radial STD = larger radial surface variation.\n"
)

with open(
    "vesicle_shape_summary.txt",
    "w",
    encoding="utf-8",
) as output_handle:
    output_handle.write(summary_text)

print()
print(summary_text)
print("Saved: vesicle_shape_summary.txt")

print()
print("Analysis completed successfully.")
print()
