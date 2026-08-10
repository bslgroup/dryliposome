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

Radial interdigitation analysis for a spherical Dry MARTINI vesicle.

The analysis calculates the overlap between normalized radial
probability-density profiles of DOPC tail beads from the inner and
outer leaflets.

Interdigitation coefficient:

    I(t) = integral min[p_inner(r,t), p_outer(r,t)] dr

where each radial probability density is normalized such that:

    integral p(r,t) dr = 1

Interpretation:
    I = 0  : no radial overlap
    I = 1  : complete overlap of the two normalized distributions

Input:
    step7_production6.gro
    concatenated_whole_centered.xtc

Outputs:
    radial_interdigitation_time_series.dat
    average_radial_tail_profiles.dat
    radial_interdigitation_over_time.pdf/.png
    average_radial_tail_profiles.pdf/.png
    radial_interdigitation_summary.txt
"""

from pathlib import Path
import sys
import warnings

import MDAnalysis as mda
import matplotlib.pyplot as plt
import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)


# ============================================================
# USER SETTINGS
# ============================================================

TOPOLOGY_FILE = "step7_production6.gro"
TRAJECTORY_FILE = "concatenated_whole_centered.xtc"

# Analyze every frame. Use 5, 10, or 20 for faster analysis.
FRAME_STRIDE = 1

# DOPC reference bead used to assign each lipid to a leaflet.
HEADGROUP_NAME = "PO4"

# DOPC beads included in the hydrophobic-tail analysis.
#
# GL1 and GL2 are interfacial glycerol beads rather than deeply
# hydrophobic tail beads. Set INCLUDE_GLYCEROL_BEADS=False for
# a stricter hydrocarbon-tail definition.
INCLUDE_GLYCEROL_BEADS = False

HYDROCARBON_TAIL_BEADS = [
    "C1A", "D2A", "C3A", "C4A",
    "C1B", "D2B", "C3B", "C4B",
]

GLYCEROL_BEADS = ["GL1", "GL2"]

# Vesicle-center selection.
# PO4 and ROH together provide a stable geometric reference.
CENTER_SELECTION = (
    "(resname DOPC and name PO4) or "
    "(resname CHOL and name ROH)"
)

# Number of radial histogram bins.
N_BINS = 160

# Extra radial range added around the first-frame tail positions.
RADIAL_PADDING_ANGSTROM = 30.0

# Small Gaussian-like smoothing using a moving-average kernel.
# Set to 1 for no smoothing.
SMOOTHING_WINDOW = 5

# Plot settings.
FIGSIZE = (11, 8)
LINE_WIDTH = 2.5
LABEL_SIZE = 26
TITLE_SIZE = 28
TICK_SIZE = 20
SPINE_WIDTH = 4.0


# ============================================================
# BASIC CHECKS
# ============================================================

for filename in [TOPOLOGY_FILE, TRAJECTORY_FILE]:
    if not Path(filename).is_file():
        sys.exit(f"ERROR: Required file was not found: {filename}")

if N_BINS < 20:
    sys.exit("ERROR: N_BINS should normally be at least 20.")

if FRAME_STRIDE < 1:
    sys.exit("ERROR: FRAME_STRIDE must be at least 1.")


# ============================================================
# HELPER FUNCTIONS
# ============================================================

def radial_distances(positions, center):
    """Return radial distances from a common vesicle center."""
    return np.linalg.norm(
        positions.astype(np.float64) - center.astype(np.float64),
        axis=1,
    )


def two_cluster_radial_assignment(values, max_iterations=200):
    """
    Divide radial headgroup positions into inner and outer clusters
    using a simple one-dimensional two-cluster k-means method.

    Returns
    -------
    inner_mask, outer_mask, inner_center, outer_center
    """
    values = np.asarray(values, dtype=np.float64)

    if values.ndim != 1 or values.size < 4:
        raise ValueError(
            "At least four lipid headgroups are needed for "
            "leaflet assignment."
        )

    centers = np.array(
        [
            np.percentile(values, 25.0),
            np.percentile(values, 75.0),
        ],
        dtype=np.float64,
    )

    for _ in range(max_iterations):
        distances_to_centers = np.abs(
            values[:, None] - centers[None, :]
        )

        labels = np.argmin(distances_to_centers, axis=1)

        new_centers = np.zeros(2, dtype=np.float64)

        for cluster_id in (0, 1):
            cluster_values = values[labels == cluster_id]

            if cluster_values.size == 0:
                raise RuntimeError(
                    "Leaflet classification failed because one "
                    "radial cluster became empty."
                )

            new_centers[cluster_id] = np.mean(cluster_values)

        if np.max(np.abs(new_centers - centers)) < 1.0e-8:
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


def normalized_probability_density(values, bin_edges):
    """
    Construct a normalized one-dimensional radial probability density.

    The returned profile satisfies approximately:

        sum(profile * dr) = 1
    """
    counts, _ = np.histogram(values, bins=bin_edges)

    counts = counts.astype(np.float64)
    bin_widths = np.diff(bin_edges)

    total_count = np.sum(counts)

    if total_count <= 0:
        return np.full(len(bin_widths), np.nan)

    probability_density = counts / (
        total_count * bin_widths
    )

    return probability_density


def smooth_profile(profile, window):
    """Apply a simple moving-average smoother."""
    if window <= 1:
        return profile.copy()

    kernel = np.ones(window, dtype=np.float64) / window

    return np.convolve(
        profile,
        kernel,
        mode="same",
    )


def overlap_coefficient(profile_1, profile_2, bin_widths):
    """
    Calculate the overlap coefficient:

        I = integral min[p1(r), p2(r)] dr

    For normalized profiles, the result is nominally between 0 and 1.
    """
    if (
        np.any(~np.isfinite(profile_1))
        or np.any(~np.isfinite(profile_2))
    ):
        return np.nan

    overlap = np.sum(
        np.minimum(profile_1, profile_2) * bin_widths
    )

    # Protect against very small numerical excursions.
    return float(np.clip(overlap, 0.0, 1.0))


def format_axis(axis):
    """Apply consistent publication-style plot formatting."""
    axis.tick_params(
        axis="both",
        labelsize=TICK_SIZE,
        width=2.0,
        length=7,
    )

    for label in axis.get_xticklabels():
        label.set_fontweight("bold")

    for label in axis.get_yticklabels():
        label.set_fontweight("bold")

    for spine in axis.spines.values():
        spine.set_color("black")
        spine.set_linewidth(SPINE_WIDTH)

    axis.grid(linewidth=1.2, alpha=0.55)


# ============================================================
# LOAD SYSTEM
# ============================================================

print("\nLoading trajectory...")

universe = mda.Universe(
    TOPOLOGY_FILE,
    TRAJECTORY_FILE,
)

center_atoms = universe.select_atoms(CENTER_SELECTION)

if center_atoms.n_atoms == 0:
    sys.exit(
        "ERROR: No atoms matched CENTER_SELECTION. "
        "Check DOPC PO4 and CHOL ROH bead names."
    )

dopc_heads = universe.select_atoms(
    f"resname DOPC and name {HEADGROUP_NAME}"
)

if dopc_heads.n_atoms == 0:
    sys.exit(
        "ERROR: No DOPC PO4 beads were found."
    )

tail_names = HYDROCARBON_TAIL_BEADS.copy()

if INCLUDE_GLYCEROL_BEADS:
    tail_names = GLYCEROL_BEADS + tail_names

tail_name_selection = " ".join(tail_names)

all_dopc_tails = universe.select_atoms(
    f"resname DOPC and name {tail_name_selection}"
)

if all_dopc_tails.n_atoms == 0:
    sys.exit(
        "ERROR: No selected DOPC tail beads were found. "
        "Check the bead names in your topology."
    )

print(f"DOPC molecules detected: {dopc_heads.n_atoms}")
print(f"Selected DOPC tail beads: {all_dopc_tails.n_atoms}")
print(f"Tail bead names: {', '.join(tail_names)}")


# ============================================================
# FIXED LEAFLET ASSIGNMENT FROM FIRST FRAME
# ============================================================

universe.trajectory[0]

initial_center = center_atoms.center_of_geometry()

initial_head_radii = radial_distances(
    dopc_heads.positions,
    initial_center,
)

(
    inner_head_mask,
    outer_head_mask,
    inner_head_radius,
    outer_head_radius,
) = two_cluster_radial_assignment(initial_head_radii)

inner_resindices = np.unique(
    dopc_heads[inner_head_mask].resindices
)

outer_resindices = np.unique(
    dopc_heads[outer_head_mask].resindices
)

if np.intersect1d(
    inner_resindices,
    outer_resindices,
).size != 0:
    sys.exit(
        "ERROR: The same DOPC residue was assigned to both leaflets."
    )

inner_tail_mask = np.isin(
    all_dopc_tails.resindices,
    inner_resindices,
)

outer_tail_mask = np.isin(
    all_dopc_tails.resindices,
    outer_resindices,
)

inner_tails = all_dopc_tails[inner_tail_mask]
outer_tails = all_dopc_tails[outer_tail_mask]

if inner_tails.n_atoms == 0 or outer_tails.n_atoms == 0:
    sys.exit(
        "ERROR: Tail beads could not be assigned to both leaflets."
    )

print("\nFixed first-frame leaflet assignment:")
print(
    f"  Inner leaflet: {len(inner_resindices)} DOPC molecules, "
    f"mean PO4 shell radius = {inner_head_radius:.3f} Å"
)
print(
    f"  Outer leaflet: {len(outer_resindices)} DOPC molecules, "
    f"mean PO4 shell radius = {outer_head_radius:.3f} Å"
)
print(
    f"  Inner tail beads: {inner_tails.n_atoms}"
)
print(
    f"  Outer tail beads: {outer_tails.n_atoms}"
)


# ============================================================
# DEFINE A COMMON RADIAL GRID
# ============================================================

initial_inner_tail_radii = radial_distances(
    inner_tails.positions,
    initial_center,
)

initial_outer_tail_radii = radial_distances(
    outer_tails.positions,
    initial_center,
)

initial_all_tail_radii = np.concatenate(
    [
        initial_inner_tail_radii,
        initial_outer_tail_radii,
    ]
)

radial_min = (
    np.min(initial_all_tail_radii)
    - RADIAL_PADDING_ANGSTROM
)

radial_max = (
    np.max(initial_all_tail_radii)
    + RADIAL_PADDING_ANGSTROM
)

radial_min = max(0.0, radial_min)

bin_edges = np.linspace(
    radial_min,
    radial_max,
    N_BINS + 1,
)

bin_centers = 0.5 * (
    bin_edges[:-1] + bin_edges[1:]
)

bin_widths = np.diff(bin_edges)

print(
    f"\nRadial histogram range: "
    f"{radial_min:.2f}–{radial_max:.2f} Å"
)
print(f"Number of bins: {N_BINS}")


# ============================================================
# TRAJECTORY ANALYSIS
# ============================================================

times_us = []
interdigitation_values = []

inner_profiles = []
outer_profiles = []

out_of_range_frames = 0

print("\nCalculating radial interdigitation...")

for analyzed_frame, timestep in enumerate(
    universe.trajectory[::FRAME_STRIDE]
):
    center = center_atoms.center_of_geometry()

    inner_radii = radial_distances(
        inner_tails.positions,
        center,
    )

    outer_radii = radial_distances(
        outer_tails.positions,
        center,
    )

    if (
        np.min(inner_radii) < radial_min
        or np.max(inner_radii) > radial_max
        or np.min(outer_radii) < radial_min
        or np.max(outer_radii) > radial_max
    ):
        out_of_range_frames += 1

    inner_profile = normalized_probability_density(
        inner_radii,
        bin_edges,
    )

    outer_profile = normalized_probability_density(
        outer_radii,
        bin_edges,
    )

    inner_profile = smooth_profile(
        inner_profile,
        SMOOTHING_WINDOW,
    )

    outer_profile = smooth_profile(
        outer_profile,
        SMOOTHING_WINDOW,
    )

    # Renormalize after smoothing.
    inner_integral = np.sum(
        inner_profile * bin_widths
    )
    outer_integral = np.sum(
        outer_profile * bin_widths
    )

    if inner_integral > 0:
        inner_profile /= inner_integral

    if outer_integral > 0:
        outer_profile /= outer_integral

    interdigitation = overlap_coefficient(
        inner_profile,
        outer_profile,
        bin_widths,
    )

    # GROMACS trajectory times are normally reported by MDAnalysis in ps.
    time_us = float(timestep.time) / 1_000_000.0

    times_us.append(time_us)
    interdigitation_values.append(interdigitation)

    inner_profiles.append(inner_profile)
    outer_profiles.append(outer_profile)

    if analyzed_frame % 100 == 0:
        print(
            f"  Frame {timestep.frame:8d} | "
            f"time = {time_us:.6f} μs | "
            f"overlap = {interdigitation:.6f}"
        )


times_us = np.asarray(times_us, dtype=np.float64)

interdigitation_values = np.asarray(
    interdigitation_values,
    dtype=np.float64,
)

inner_profiles = np.asarray(
    inner_profiles,
    dtype=np.float64,
)

outer_profiles = np.asarray(
    outer_profiles,
    dtype=np.float64,
)

if times_us.size == 0:
    sys.exit("ERROR: No trajectory frames were analyzed.")


# ============================================================
# SAVE TIME SERIES
# ============================================================

time_series = np.column_stack(
    [
        times_us,
        interdigitation_values,
    ]
)

np.savetxt(
    "radial_interdigitation_time_series.dat",
    time_series,
    header=(
        "Time_us "
        "Normalized_Radial_Tail_Overlap"
    ),
    fmt="%.10f",
)


# ============================================================
# SAVE AVERAGE RADIAL PROFILES
# ============================================================

mean_inner_profile = np.nanmean(
    inner_profiles,
    axis=0,
)

mean_outer_profile = np.nanmean(
    outer_profiles,
    axis=0,
)

profile_output = np.column_stack(
    [
        bin_centers,
        mean_inner_profile,
        mean_outer_profile,
        np.minimum(
            mean_inner_profile,
            mean_outer_profile,
        ),
    ]
)

np.savetxt(
    "average_radial_tail_profiles.dat",
    profile_output,
    header=(
        "Radius_A "
        "Inner_Tail_Probability_Density_per_A "
        "Outer_Tail_Probability_Density_per_A "
        "Overlap_Profile_per_A"
    ),
    fmt="%.10f",
)


# ============================================================
# PLOT 1: INTERDIGITATION OVER TIME
# ============================================================

mean_interdigitation = np.nanmean(
    interdigitation_values
)

std_interdigitation = np.nanstd(
    interdigitation_values
)

plt.figure(figsize=FIGSIZE)

plt.plot(
    times_us,
    interdigitation_values,
    linewidth=LINE_WIDTH,
    label="Radial tail-overlap coefficient",
)

plt.axhline(
    mean_interdigitation,
    linestyle="--",
    linewidth=2.2,
    label=f"Mean = {mean_interdigitation:.4f}",
)

plt.xlabel(
    "Time (μs)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Normalized Radial Tail Overlap",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Radial Lipid-Tail Interdigitation Over Time",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.ylim(0.0, 1.0)

plt.legend(
    fontsize=16,
    frameon=True,
)

format_axis(plt.gca())

plt.tight_layout()

plt.savefig(
    "radial_interdigitation_over_time.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "radial_interdigitation_over_time.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ============================================================
# PLOT 2: AVERAGE RADIAL DISTRIBUTIONS
# ============================================================

plt.figure(figsize=FIGSIZE)

plt.plot(
    bin_centers,
    mean_inner_profile,
    linewidth=LINE_WIDTH,
    label="Inner-leaflet DOPC tails",
)

plt.plot(
    bin_centers,
    mean_outer_profile,
    linewidth=LINE_WIDTH,
    label="Outer-leaflet DOPC tails",
)

plt.fill_between(
    bin_centers,
    0.0,
    np.minimum(
        mean_inner_profile,
        mean_outer_profile,
    ),
    alpha=0.3,
    label="Overlapping region",
)

plt.xlabel(
    "Radial Distance from Vesicle Center (Å)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.ylabel(
    "Normalized Probability Density (Å$^{-1}$)",
    fontsize=LABEL_SIZE,
    fontweight="bold",
    labelpad=18,
)

plt.title(
    "Average Radial Distribution of DOPC Tail Beads",
    fontsize=TITLE_SIZE,
    fontweight="bold",
    pad=18,
)

plt.ylim(bottom=0.0)

plt.legend(
    fontsize=16,
    frameon=True,
)

format_axis(plt.gca())

plt.tight_layout()

plt.savefig(
    "average_radial_tail_profiles.pdf",
    format="pdf",
    bbox_inches="tight",
)

plt.savefig(
    "average_radial_tail_profiles.png",
    dpi=300,
    bbox_inches="tight",
)

plt.close()


# ============================================================
# SUMMARY
# ============================================================

summary = f"""
============================================================
RADIAL INTERDIGITATION SUMMARY
============================================================

Topology:
    {TOPOLOGY_FILE}

Trajectory:
    {TRAJECTORY_FILE}

Frames analyzed:
    {len(times_us)}

Frame stride:
    {FRAME_STRIDE}

DOPC inner-leaflet molecules:
    {len(inner_resindices)}

DOPC outer-leaflet molecules:
    {len(outer_resindices)}

Tail beads included:
    {", ".join(tail_names)}

Mean normalized radial tail overlap:
    {mean_interdigitation:.10f}

Standard deviation:
    {std_interdigitation:.10f}

Minimum:
    {np.nanmin(interdigitation_values):.10f}

Maximum:
    {np.nanmax(interdigitation_values):.10f}

Interpretation:
    0 = no overlap between normalized inner- and outer-leaflet
        radial tail distributions.

    1 = complete overlap between the two normalized radial
        tail distributions.

Important:
    This value describes DOPC tail interdigitation. Cholesterol
    affects the result indirectly through its effect on DOPC
    packing, ordering, and vesicle structure.

Frames containing tail beads outside the preset radial range:
    {out_of_range_frames}

============================================================
"""

with open(
    "radial_interdigitation_summary.txt",
    "w",
    encoding="utf-8",
) as output_file:
    output_file.write(summary)

print(summary)

print("Generated files:")
print("  radial_interdigitation_time_series.dat")
print("  average_radial_tail_profiles.dat")
print("  radial_interdigitation_over_time.pdf")
print("  radial_interdigitation_over_time.png")
print("  average_radial_tail_profiles.pdf")
print("  average_radial_tail_profiles.png")
print("  radial_interdigitation_summary.txt")
