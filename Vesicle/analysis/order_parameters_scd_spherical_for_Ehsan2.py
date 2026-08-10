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


Segmental order parameter analysis for spherical Dry MARTINI vesicles.

For each DOPC molecule, the script calculates:

sn-1:
    C1A--D2A
    D2A--C3A
    C3A--C4A

sn-2:
    C1B--D2B
    D2B--C3B
    C3B--C4B

The local membrane normal is defined as the radial vector from the
instantaneous vesicle center to the PO4 bead of each DOPC molecule.

The calculated quantity is:

    P2 = 0.5 * (3*cos(theta)^2 - 1)

For a coarse-grained MARTINI model, P2 is an effective segmental
order parameter and should not be interpreted as an atomistic
deuterium NMR S_CD value.

Requirements:
    MDAnalysis
    NumPy
    Matplotlib

Example:
    python dry_martini_order_parameter.py \
        -s step7_production6.gro \
        -f concatenated.xtc
"""

import argparse
import csv
import sys
import warnings
from pathlib import Path

import MDAnalysis as mda
import matplotlib.pyplot as plt
import numpy as np

try:
    from MDAnalysis.lib.distances import minimize_vectors
except ImportError:
    minimize_vectors = None


DOPC_RESNAME = "DOPC"
HEADGROUP_NAME = "PO4"

SN1_BEADS = ("C1A", "D2A", "C3A", "C4A")
SN2_BEADS = ("C1B", "D2B", "C3B", "C4B")

SN1_LABELS = (
    "C1A-D2A",
    "D2A-C3A",
    "C3A-C4A",
)

SN2_LABELS = (
    "C1B-D2B",
    "D2B-C3B",
    "C3B-C4B",
)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate coarse-grained segmental order parameters for "
            "spherical Dry MARTINI DOPC vesicles."
        )
    )

    parser.add_argument(
        "-s",
        "--structure",
        required=True,
        help="Structure/topology file, for example step7_production6.gro",
    )

    parser.add_argument(
        "-f",
        "--trajectory",
        required=True,
        nargs="+",
        help=(
            "One or more trajectory files. Multiple files are treated as "
            "independent replicas."
        ),
    )

    parser.add_argument(
        "-o",
        "--output-prefix",
        default="dry_martini_order",
        help="Prefix for output files. Default: dry_martini_order",
    )

    parser.add_argument(
        "--start",
        type=float,
        default=None,
        help="Starting time in ps. Default: beginning of trajectory",
    )

    parser.add_argument(
        "--stop",
        type=float,
        default=None,
        help="Ending time in ps. Default: end of trajectory",
    )

    parser.add_argument(
        "--step",
        type=int,
        default=1,
        help="Analyze every Nth frame. Default: 1",
    )

    return parser.parse_args()


def minimum_image_vectors(vectors, box):
    """
    Apply the minimum-image convention when valid box information is present.

    The trajectory should still be made whole and centered before analysis,
    particularly for a large vesicle.
    """
    vectors = np.asarray(vectors, dtype=np.float64)

    if minimize_vectors is None:
        return vectors

    if box is None or len(box) < 6:
        return vectors

    if np.any(np.asarray(box[:3]) <= 0):
        return vectors

    try:
        return minimize_vectors(vectors, box)
    except Exception:
        return vectors


def find_single_atom_index(residue, bead_name):
    """
    Return the global atom index of one named bead in a residue.
    """
    atoms = residue.atoms.select_atoms(f"name {bead_name}")

    if len(atoms) != 1:
        raise ValueError(
            f"Residue {residue.resid} {residue.resname} contains "
            f"{len(atoms)} beads named {bead_name}; exactly one was expected."
        )

    return atoms[0].index


def prepare_dopc_indices(universe):
    """
    Build residue-by-residue atom-index arrays.

    This prevents accidental calculation of vectors between beads belonging
    to different DOPC molecules.
    """
    dopc_residues = universe.select_atoms(
        f"resname {DOPC_RESNAME}"
    ).residues

    if len(dopc_residues) == 0:
        raise ValueError(
            f"No residues with resname {DOPC_RESNAME} were found."
        )

    head_indices = []
    sn1_indices = []
    sn2_indices = []

    required_names = (
        HEADGROUP_NAME,
        *SN1_BEADS,
        *SN2_BEADS,
    )

    skipped_residues = []

    for residue in dopc_residues:
        available_names = set(residue.atoms.names)

        missing = [
            bead_name
            for bead_name in required_names
            if bead_name not in available_names
        ]

        if missing:
            skipped_residues.append((residue.resid, missing))
            continue

        head_indices.append(
            find_single_atom_index(residue, HEADGROUP_NAME)
        )

        sn1_indices.append(
            [find_single_atom_index(residue, name) for name in SN1_BEADS]
        )

        sn2_indices.append(
            [find_single_atom_index(residue, name) for name in SN2_BEADS]
        )

    if skipped_residues:
        warnings.warn(
            f"{len(skipped_residues)} DOPC residues were skipped because "
            "required beads were missing."
        )

    if len(head_indices) == 0:
        raise ValueError(
            "No complete DOPC residues were available for analysis."
        )

    return (
        np.asarray(head_indices, dtype=int),
        np.asarray(sn1_indices, dtype=int),
        np.asarray(sn2_indices, dtype=int),
    )


def calculate_p2(bond_vectors, normal_vectors):
    """
    Calculate P2 for arrays of bond and normal vectors.

    Parameters
    ----------
    bond_vectors : ndarray, shape (n_lipids, n_bonds, 3)
    normal_vectors : ndarray, shape (n_lipids, 3)

    Returns
    -------
    p2 : ndarray, shape (n_lipids, n_bonds)
    """
    bond_norms = np.linalg.norm(bond_vectors, axis=2)
    normal_norms = np.linalg.norm(normal_vectors, axis=1)

    valid_bonds = bond_norms > 1.0e-12
    valid_normals = normal_norms > 1.0e-12

    unit_bonds = np.zeros_like(bond_vectors, dtype=np.float64)
    unit_normals = np.zeros_like(normal_vectors, dtype=np.float64)

    unit_bonds[valid_bonds] = (
        bond_vectors[valid_bonds] / bond_norms[valid_bonds, None]
    )

    unit_normals[valid_normals] = (
        normal_vectors[valid_normals] / normal_norms[valid_normals, None]
    )

    cos_theta = np.einsum(
        "ijk,ik->ij",
        unit_bonds,
        unit_normals,
    )

    cos_theta = np.clip(cos_theta, -1.0, 1.0)

    p2 = 0.5 * (3.0 * cos_theta**2 - 1.0)

    invalid = (~valid_bonds) | (~valid_normals[:, None])
    p2[invalid] = np.nan

    return p2


def frame_slice_from_times(universe, start, stop, step):
    """
    Convert optional trajectory times into a trajectory slice.
    """
    if step < 1:
        raise ValueError("--step must be at least 1.")

    first_frame = 0
    last_frame = len(universe.trajectory)

    if start is not None:
        for i, ts in enumerate(universe.trajectory):
            if ts.time >= start:
                first_frame = i
                break
        else:
            raise ValueError(
                f"Starting time {start} ps is beyond the trajectory."
            )

    if stop is not None:
        last_frame = len(universe.trajectory)

        for i, ts in enumerate(universe.trajectory):
            if ts.time > stop:
                last_frame = i
                break

    universe.trajectory[0]

    return slice(first_frame, last_frame, step)


def analyze_replica(
    structure_file,
    trajectory_file,
    start=None,
    stop=None,
    step=1,
):
    """
    Analyze one trajectory replica.
    """
    universe = mda.Universe(structure_file, trajectory_file)

    head_indices, sn1_indices, sn2_indices = prepare_dopc_indices(universe)

    # Use all lipid polar/headgroup beads to define the vesicle center.
    # Including cholesterol ROH reduces composition-dependent bias.
    center_atoms = universe.select_atoms(
        "(resname DOPC and name PO4) or "
        "(resname CHOL and name ROH)"
    )

    if len(center_atoms) == 0:
        raise ValueError(
            "No DOPC PO4 or CHOL ROH beads were found for center calculation."
        )

    trajectory_slice = frame_slice_from_times(
        universe,
        start,
        stop,
        step,
    )

    frame_times = []
    frame_sn1 = []
    frame_sn2 = []

    for ts in universe.trajectory[trajectory_slice]:
        positions = universe.atoms.positions.astype(
            np.float64,
            copy=False,
        )

        # Recalculate the vesicle center in every trajectory frame.
        vesicle_center = center_atoms.center_of_geometry()

        head_positions = positions[head_indices]

        # Local radial normal for every DOPC molecule.
        radial_vectors = head_positions - vesicle_center
        radial_vectors = minimum_image_vectors(
            radial_vectors,
            ts.dimensions,
        )

        # Shape: (n_lipids, 4, 3)
        sn1_positions = positions[sn1_indices]
        sn2_positions = positions[sn2_indices]

        # Consecutive intramolecular coarse-grained tail vectors.
        # Shape: (n_lipids, 3, 3)
        sn1_vectors = sn1_positions[:, 1:, :] - sn1_positions[:, :-1, :]
        sn2_vectors = sn2_positions[:, 1:, :] - sn2_positions[:, :-1, :]

        sn1_vectors = minimum_image_vectors(
            sn1_vectors.reshape(-1, 3),
            ts.dimensions,
        ).reshape(sn1_vectors.shape)

        sn2_vectors = minimum_image_vectors(
            sn2_vectors.reshape(-1, 3),
            ts.dimensions,
        ).reshape(sn2_vectors.shape)

        sn1_p2 = calculate_p2(sn1_vectors, radial_vectors)
        sn2_p2 = calculate_p2(sn2_vectors, radial_vectors)

        # Average each segment over all DOPC molecules in this frame.
        frame_sn1.append(np.nanmean(sn1_p2, axis=0))
        frame_sn2.append(np.nanmean(sn2_p2, axis=0))
        frame_times.append(ts.time)

    if len(frame_times) == 0:
        raise ValueError(
            f"No frames were analyzed from {trajectory_file}."
        )

    frame_sn1 = np.asarray(frame_sn1)
    frame_sn2 = np.asarray(frame_sn2)

    results = {
        "trajectory": str(trajectory_file),
        "times": np.asarray(frame_times),
        "frame_sn1": frame_sn1,
        "frame_sn2": frame_sn2,
        "mean_sn1": np.nanmean(frame_sn1, axis=0),
        "mean_sn2": np.nanmean(frame_sn2, axis=0),
        "frame_sd_sn1": np.nanstd(frame_sn1, axis=0, ddof=1),
        "frame_sd_sn2": np.nanstd(frame_sn2, axis=0, ddof=1),
        "n_frames": len(frame_times),
        "n_dopc": len(head_indices),
    }

    return results


def save_replica_time_series(result, output_prefix, replica_number):
    filename = (
        f"{output_prefix}_replica_{replica_number}_time_series.csv"
    )

    with open(filename, "w", newline="") as handle:
        writer = csv.writer(handle)

        writer.writerow(
            [
                "time_ps",
                *[f"sn1_{label}" for label in SN1_LABELS],
                *[f"sn2_{label}" for label in SN2_LABELS],
            ]
        )

        for time, sn1, sn2 in zip(
            result["times"],
            result["frame_sn1"],
            result["frame_sn2"],
        ):
            writer.writerow(
                [
                    f"{time:.6f}",
                    *[f"{value:.8f}" for value in sn1],
                    *[f"{value:.8f}" for value in sn2],
                ]
            )

    return filename


def combine_replicas(results):
    """
    Combine independent trajectory means.

    Standard deviations are calculated across independent replicas rather
    than treating correlated trajectory frames as independent observations.
    """
    replica_sn1 = np.vstack(
        [result["mean_sn1"] for result in results]
    )

    replica_sn2 = np.vstack(
        [result["mean_sn2"] for result in results]
    )

    mean_sn1 = np.nanmean(replica_sn1, axis=0)
    mean_sn2 = np.nanmean(replica_sn2, axis=0)

    if len(results) > 1:
        sd_sn1 = np.nanstd(replica_sn1, axis=0, ddof=1)
        sd_sn2 = np.nanstd(replica_sn2, axis=0, ddof=1)
    else:
        sd_sn1 = results[0]["frame_sd_sn1"]
        sd_sn2 = results[0]["frame_sd_sn2"]

        warnings.warn(
            "Only one trajectory was supplied. Error bars therefore show "
            "the standard deviation across analyzed frames, not the "
            "variation among independent replicas."
        )

    return {
        "replica_sn1": replica_sn1,
        "replica_sn2": replica_sn2,
        "mean_sn1": mean_sn1,
        "mean_sn2": mean_sn2,
        "sd_sn1": sd_sn1,
        "sd_sn2": sd_sn2,
    }


def save_summary(combined, results, output_prefix):
    csv_filename = f"{output_prefix}_summary.csv"
    dat_filename = f"{output_prefix}_summary.dat"

    with open(csv_filename, "w", newline="") as handle:
        writer = csv.writer(handle)

        writer.writerow(
            [
                "chain",
                "segment",
                "mean_P2",
                "standard_deviation",
                "number_of_replicas",
            ]
        )

        for label, mean, sd in zip(
            SN1_LABELS,
            combined["mean_sn1"],
            combined["sd_sn1"],
        ):
            writer.writerow(
                ["sn-1", label, mean, sd, len(results)]
            )

        for label, mean, sd in zip(
            SN2_LABELS,
            combined["mean_sn2"],
            combined["sd_sn2"],
        ):
            writer.writerow(
                ["sn-2", label, mean, sd, len(results)]
            )

    with open(dat_filename, "w") as handle:
        handle.write(
            "# Dry MARTINI coarse-grained segmental order parameter\n"
        )
        handle.write(
            "# chain segment mean_P2 standard_deviation n_replicas\n"
        )

        for label, mean, sd in zip(
            SN1_LABELS,
            combined["mean_sn1"],
            combined["sd_sn1"],
        ):
            handle.write(
                f"sn-1 {label:10s} {mean: .8f} "
                f"{sd: .8f} {len(results)}\n"
            )

        for label, mean, sd in zip(
            SN2_LABELS,
            combined["mean_sn2"],
            combined["sd_sn2"],
        ):
            handle.write(
                f"sn-2 {label:10s} {mean: .8f} "
                f"{sd: .8f} {len(results)}\n"
            )

    return csv_filename, dat_filename


def create_plot(combined, output_prefix):
    x = np.arange(1, 4)

    fig, ax = plt.subplots(figsize=(8, 6))

    ax.errorbar(
        x,
        combined["mean_sn1"],
        yerr=combined["sd_sn1"],
        marker="o",
        linewidth=2,
        capsize=4,
        label="sn-1",
    )

    ax.errorbar(
        x,
        combined["mean_sn2"],
        yerr=combined["sd_sn2"],
        marker="s",
        linewidth=2,
        capsize=4,
        label="sn-2",
    )

    ax.set_xticks(x)
    ax.set_xticklabels(
        [
            "Segment 1",
            "Segment 2",
            "Segment 3",
        ]
    )

    ax.set_xlabel("Coarse-grained tail segment")
    ax.set_ylabel(r"Segmental order parameter, $P_2$")
    ax.set_title("DOPC Tail Ordering in a Dry MARTINI Vesicle")

    ax.axhline(0.0, linewidth=1)
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)

    fig.tight_layout()

    pdf_filename = f"{output_prefix}_profile.pdf"
    png_filename = f"{output_prefix}_profile.png"

    fig.savefig(pdf_filename, bbox_inches="tight")
    fig.savefig(png_filename, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return pdf_filename, png_filename


def print_results(combined, results):
    print("\nAnalysis completed successfully.")
    print(f"Independent trajectories: {len(results)}")

    for i, result in enumerate(results, start=1):
        print(
            f"Replica {i}: {result['n_frames']} frames, "
            f"{result['n_dopc']} DOPC molecules"
        )

    print("\nMean coarse-grained segmental order parameters:")

    print("\nsn-1 chain")
    for label, mean, sd in zip(
        SN1_LABELS,
        combined["mean_sn1"],
        combined["sd_sn1"],
    ):
        print(f"  {label:10s}: {mean: .5f} +/- {sd:.5f}")

    print("\nsn-2 chain")
    for label, mean, sd in zip(
        SN2_LABELS,
        combined["mean_sn2"],
        combined["sd_sn2"],
    ):
        print(f"  {label:10s}: {mean: .5f} +/- {sd:.5f}")


def main():
    args = parse_arguments()

    structure_path = Path(args.structure)

    if not structure_path.exists():
        sys.exit(f"Structure file not found: {structure_path}")

    for trajectory in args.trajectory:
        if not Path(trajectory).exists():
            sys.exit(f"Trajectory file not found: {trajectory}")

    results = []

    for replica_number, trajectory in enumerate(
        args.trajectory,
        start=1,
    ):
        print(
            f"Analyzing replica {replica_number}: {trajectory}"
        )

        result = analyze_replica(
            structure_file=args.structure,
            trajectory_file=trajectory,
            start=args.start,
            stop=args.stop,
            step=args.step,
        )

        results.append(result)

        filename = save_replica_time_series(
            result,
            args.output_prefix,
            replica_number,
        )

        print(f"Saved frame-level results: {filename}")

    combined = combine_replicas(results)

    csv_filename, dat_filename = save_summary(
        combined,
        results,
        args.output_prefix,
    )

    pdf_filename, png_filename = create_plot(
        combined,
        args.output_prefix,
    )

    print_results(combined, results)

    print("\nOutput files:")
    print(f"  {csv_filename}")
    print(f"  {dat_filename}")
    print(f"  {pdf_filename}")
    print(f"  {png_filename}")


if __name__ == "__main__":
    main()
