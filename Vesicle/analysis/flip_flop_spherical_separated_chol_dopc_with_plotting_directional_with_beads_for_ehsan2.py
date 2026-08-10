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

Flip-flop analysis for spherical coarse-grained Dry MARTINI vesicles.

Tracks DOPC (PO4) and/or cholesterol (ROH) transbilayer exchange using:
1) frame-by-frame vesicle-center calculation,
2) radial two-cluster leaflet identification,
3) a hysteresis zone around the instantaneous bilayer mid-surface, and
4) a persistence criterion before confirming a flip-flop event.

Dry MARTINI dynamics are model dependent. Report the resulting values as
relative transbilayer exchange frequencies, not direct experimental rates.

Example
-------
python dry_martini_flipflop.py \
  -s step7_production6.gro \
  -f concatenated_whole.xtc \
  -o flipflop \
  --species both \
  --persistence-ns 50 \
  --hysteresis-nm 0.30
"""

from __future__ import annotations

import argparse
import csv
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import MDAnalysis as mda
import matplotlib.pyplot as plt
import numpy as np

ANGSTROM_PER_NM = 10.0
PS_PER_NS = 1000.0
PS_PER_US = 1_000_000.0


@dataclass
class LipidTracker:
    resid: int
    resname: str
    atom_index: int
    stable_state: int  # -1 inner, +1 outer
    candidate_state: Optional[int] = None
    candidate_start_ps: Optional[float] = None
    candidate_origin_state: Optional[int] = None
    n_inner_to_outer: int = 0
    n_outer_to_inner: int = 0


@dataclass
class FlipEvent:
    resid: int
    resname: str
    direction: str
    candidate_start_ps: float
    confirmation_time_ps: float
    residence_time_ps: float
    radius_nm: float
    midplane_nm: float


def parse_arguments() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Detect persistent lipid flip-flop events in spherical Dry MARTINI vesicles."
    )
    p.add_argument("-s", "--structure", required=True)
    p.add_argument("-f", "--trajectory", required=True)
    p.add_argument("-o", "--output-prefix", default="dry_martini_flipflop")
    p.add_argument("--species", choices=("dopc", "chol", "both"), default="both")
    p.add_argument("--persistence-ns", type=float, default=50.0)
    p.add_argument("--hysteresis-nm", type=float, default=0.30)
    p.add_argument("--start-ns", type=float, default=None)
    p.add_argument("--stop-ns", type=float, default=None)
    p.add_argument("--step", type=int, default=1)
    p.add_argument("--minimum-leaflet-separation-nm", type=float, default=1.0)
    return p.parse_args()


def validate_files(*filenames: str) -> None:
    for filename in filenames:
        if not Path(filename).exists():
            sys.exit(f"File not found: {filename}")


def two_cluster_1d(values: np.ndarray, max_iter: int = 100) -> Tuple[np.ndarray, float, float]:
    """Cluster radial distances into inner and outer leaflet populations."""
    x = np.asarray(values, dtype=float)
    if x.ndim != 1 or x.size < 2:
        raise ValueError("At least two radial distances are required.")

    centers = np.array([np.percentile(x, 25), np.percentile(x, 75)], dtype=float)
    if np.isclose(centers[0], centers[1]):
        centers = np.array([np.min(x), np.max(x)], dtype=float)

    for _ in range(max_iter):
        labels = np.argmin(np.abs(x[:, None] - centers[None, :]), axis=1)
        new_centers = centers.copy()
        for k in (0, 1):
            members = x[labels == k]
            if members.size:
                new_centers[k] = members.mean()
            else:
                other = 1 - k
                new_centers[k] = x[np.argmax(np.abs(x - centers[other]))]
        if np.max(np.abs(new_centers - centers)) < 1e-8:
            centers = new_centers
            break
        centers = new_centers

    order = np.argsort(centers)
    inner_old, outer_old = int(order[0]), int(order[1])
    relabeled = np.where(labels == inner_old, 0, 1)
    return relabeled, float(centers[inner_old]), float(centers[outer_old])


def tracking_selection(species: str) -> str:
    if species == "dopc":
        return "resname DOPC and name PO4"
    if species == "chol":
        return "resname CHOL and name ROH"
    return "(resname DOPC and name PO4) or (resname CHOL and name ROH)"


def classify_radius(radius: float, midplane: float, hysteresis: float) -> int:
    if radius < midplane - hysteresis:
        return -1
    if radius > midplane + hysteresis:
        return 1
    return 0


def frame_indices(u: mda.Universe, start_ns: Optional[float], stop_ns: Optional[float], step: int) -> List[int]:
    if step < 1:
        raise ValueError("--step must be at least 1")
    start_ps = -np.inf if start_ns is None else start_ns * PS_PER_NS
    stop_ps = np.inf if stop_ns is None else stop_ns * PS_PER_NS
    indices = [i for i, ts in enumerate(u.trajectory) if start_ps <= ts.time <= stop_ps]
    u.trajectory[0]
    selected = indices[::step]
    if not selected:
        raise ValueError("No frames fall in the requested time range.")
    return selected


def initialize_trackers(headgroups, initial_labels: np.ndarray) -> Dict[int, LipidTracker]:
    trackers: Dict[int, LipidTracker] = {}
    for atom, label in zip(headgroups, initial_labels):
        resid = int(atom.resid)
        if resid in trackers:
            raise ValueError(f"More than one selected headgroup bead in residue {resid}")
        trackers[resid] = LipidTracker(
            resid=resid,
            resname=str(atom.resname),
            atom_index=int(atom.index),
            stable_state=(-1 if int(label) == 0 else 1),
        )
    return trackers


def update_tracker(
    tracker: LipidTracker,
    observed_state: int,
    time_ps: float,
    persistence_ps: float,
    radius_nm: float,
    midplane_nm: float,
) -> Optional[FlipEvent]:
    """State machine for persistent leaflet transitions."""
    if observed_state == tracker.stable_state:
        tracker.candidate_state = None
        tracker.candidate_start_ps = None
        tracker.candidate_origin_state = None
        return None

    if observed_state == 0:
        return None

    if tracker.candidate_state != observed_state:
        tracker.candidate_state = observed_state
        tracker.candidate_start_ps = time_ps
        tracker.candidate_origin_state = tracker.stable_state
        return None

    if tracker.candidate_start_ps is None:
        tracker.candidate_start_ps = time_ps
        return None

    residence_ps = time_ps - tracker.candidate_start_ps
    if residence_ps < persistence_ps:
        return None

    origin = int(tracker.candidate_origin_state)
    destination = int(tracker.candidate_state)
    if origin == -1 and destination == 1:
        direction = "inner_to_outer"
        tracker.n_inner_to_outer += 1
    elif origin == 1 and destination == -1:
        direction = "outer_to_inner"
        tracker.n_outer_to_inner += 1
    else:
        raise RuntimeError("Invalid leaflet transition")

    event = FlipEvent(
        resid=tracker.resid,
        resname=tracker.resname,
        direction=direction,
        candidate_start_ps=float(tracker.candidate_start_ps),
        confirmation_time_ps=float(time_ps),
        residence_time_ps=float(residence_ps),
        radius_nm=float(radius_nm),
        midplane_nm=float(midplane_nm),
    )

    tracker.stable_state = destination
    tracker.candidate_state = None
    tracker.candidate_start_ps = None
    tracker.candidate_origin_state = None
    return event


def save_events(events: Sequence[FlipEvent], prefix: str) -> str:
    fn = f"{prefix}_events.csv"
    with open(fn, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "resid", "resname", "direction", "candidate_start_us",
            "confirmation_time_us", "residence_time_ns",
            "radius_at_confirmation_nm", "midplane_at_confirmation_nm"
        ])
        for e in events:
            w.writerow([
                e.resid, e.resname, e.direction,
                e.candidate_start_ps / PS_PER_US,
                e.confirmation_time_ps / PS_PER_US,
                e.residence_time_ps / PS_PER_NS,
                e.radius_nm, e.midplane_nm
            ])
    return fn


def save_per_lipid(trackers: Dict[int, LipidTracker], duration_us: float, prefix: str) -> str:
    fn = f"{prefix}_per_lipid.csv"
    with open(fn, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "resid", "resname", "final_stable_leaflet", "inner_to_outer_events",
            "outer_to_inner_events", "total_events", "events_per_us"
        ])
        for resid in sorted(trackers):
            t = trackers[resid]
            total = t.n_inner_to_outer + t.n_outer_to_inner
            w.writerow([
                t.resid, t.resname, ("inner" if t.stable_state == -1 else "outer"),
                t.n_inner_to_outer, t.n_outer_to_inner, total,
                (total / duration_us if duration_us > 0 else np.nan)
            ])
    return fn


def save_timeseries(rows: Sequence[Sequence[float]], prefix: str) -> str:
    fn = f"{prefix}_timeseries.csv"
    with open(fn, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "time_us", "inner_leaflet_center_nm", "outer_leaflet_center_nm",
            "midplane_nm", "n_inner", "n_transition", "n_outer",
            "new_inner_to_outer", "new_outer_to_inner",
            "cumulative_inner_to_outer", "cumulative_outer_to_inner"
        ])
        w.writerows(rows)
    return fn


def save_summary(
    trackers: Dict[int, LipidTracker],
    events: Sequence[FlipEvent],
    duration_us: float,
    persistence_ns: float,
    hysteresis_nm: float,
    species: str,
    prefix: str,
) -> str:
    fn = f"{prefix}_summary.txt"
    species_counts: Dict[str, int] = {}
    direction_counts: Dict[Tuple[str, str], int] = {}

    for t in trackers.values():
        species_counts[t.resname] = species_counts.get(t.resname, 0) + 1
    for e in events:
        key = (e.resname, e.direction)
        direction_counts[key] = direction_counts.get(key, 0) + 1

    with open(fn, "w") as f:
        f.write("Dry MARTINI vesicle flip-flop analysis\n")
        f.write("=======================================\n\n")
        f.write(f"Tracked species: {species}\n")
        f.write(f"Analyzed duration: {duration_us:.6f} us\n")
        f.write(f"Persistence criterion: {persistence_ns:.3f} ns\n")
        f.write(f"Hysteresis half-width: {hysteresis_nm:.3f} nm\n")
        f.write(f"Total confirmed events: {len(events)}\n\n")

        for resname in sorted(species_counts):
            n = species_counts[resname]
            i2o = direction_counts.get((resname, "inner_to_outer"), 0)
            o2i = direction_counts.get((resname, "outer_to_inner"), 0)
            total = i2o + o2i
            rate = total / (n * duration_us) if n > 0 and duration_us > 0 else np.nan
            f.write(f"{resname}\n")
            f.write(f"  Number of tracked lipids: {n}\n")
            f.write(f"  Inner-to-outer events: {i2o}\n")
            f.write(f"  Outer-to-inner events: {o2i}\n")
            f.write(f"  Total events: {total}\n")
            f.write(f"  Relative exchange frequency: {rate:.8e} events lipid^-1 us^-1\n\n")

        f.write(
            "Interpretation: Dry MARTINI dynamics are model dependent. Use these "
            "frequencies for relative comparison among systems, not as direct "
            "experimental flip-flop rates.\n"
        )
    return fn


def make_plots(arr: np.ndarray, prefix: str) -> List[str]:
    time_us = arr[:, 0]
    new_i2o, new_o2i = arr[:, 7], arr[:, 8]
    cum_i2o, cum_o2i = arr[:, 9], arr[:, 10]
    made: List[str] = []

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(time_us, cum_i2o, linewidth=2, label="Inner to outer")
    ax.plot(time_us, cum_o2i, linewidth=2, label="Outer to inner")
    ax.set_xlabel("Time ($\\mu$s)")
    ax.set_ylabel("Cumulative confirmed events")
    ax.set_title("Lipid transbilayer exchange")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    for ext, kwargs in (("pdf", {}), ("png", {"dpi": 300})):
        fn = f"{prefix}_cumulative.{ext}"
        fig.savefig(fn, bbox_inches="tight", **kwargs)
        made.append(fn)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.plot(time_us, new_i2o, linewidth=1.5, label="Inner to outer")
    ax.plot(time_us, new_o2i, linewidth=1.5, label="Outer to inner")
    ax.set_xlabel("Time ($\\mu$s)")
    ax.set_ylabel("New confirmed events per analyzed frame")
    ax.set_title("Time-resolved transbilayer exchange")
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    for ext, kwargs in (("pdf", {}), ("png", {"dpi": 300})):
        fn = f"{prefix}_new_events.{ext}"
        fig.savefig(fn, bbox_inches="tight", **kwargs)
        made.append(fn)
    plt.close(fig)
    return made


def main() -> None:
    args = parse_arguments()
    validate_files(args.structure, args.trajectory)

    if args.persistence_ns <= 0:
        sys.exit("--persistence-ns must be positive")
    if args.hysteresis_nm < 0:
        sys.exit("--hysteresis-nm cannot be negative")

    u = mda.Universe(args.structure, args.trajectory)

    geometry_headgroups = u.select_atoms(
        "(resname DOPC and name PO4) or (resname CHOL and name ROH)"
    )
    tracked = u.select_atoms(tracking_selection(args.species))

    if len(geometry_headgroups) < 2:
        sys.exit("Not enough DOPC PO4 and/or CHOL ROH beads were found")
    if len(tracked) == 0:
        sys.exit("The requested tracking selection contains no atoms")
    if len(tracked.residues) != len(tracked):
        sys.exit("Exactly one selected headgroup bead per lipid residue is required")

    indices = frame_indices(u, args.start_ns, args.stop_ns, args.step)
    persistence_ps = args.persistence_ns * PS_PER_NS
    hysteresis_A = args.hysteresis_nm * ANGSTROM_PER_NM
    min_sep_A = args.minimum_leaflet_separation_nm * ANGSTROM_PER_NM

    # Initial leaflet assignment from the first analyzed frame.
    u.trajectory[indices[0]]
    center = geometry_headgroups.center_of_geometry()
    geom_r = np.linalg.norm(geometry_headgroups.positions - center, axis=1)
    _, inner_c, outer_c = two_cluster_1d(geom_r)
    if outer_c - inner_c < min_sep_A:
        sys.exit("Leaflet populations are not sufficiently separated. Check PBC preparation.")

    tracked_r = np.linalg.norm(tracked.positions - center, axis=1)
    initial_labels = (
        np.abs(tracked_r - outer_c) < np.abs(tracked_r - inner_c)
    ).astype(int)
    trackers = initialize_trackers(tracked, initial_labels)
    tracker_list = list(trackers.values())
    atom_indices = np.array([t.atom_index for t in tracker_list], dtype=int)

    events: List[FlipEvent] = []
    rows: List[List[float]] = []
    cumulative_i2o = 0
    cumulative_o2i = 0

    print(f"Tracking {len(trackers)} lipids across {len(indices)} frames")

    for nframe, iframe in enumerate(indices, start=1):
        ts = u.trajectory[iframe]
        time_ps = float(ts.time)

        center = geometry_headgroups.center_of_geometry()
        geom_r = np.linalg.norm(geometry_headgroups.positions - center, axis=1)
        _, inner_c, outer_c = two_cluster_1d(geom_r)
        separation = outer_c - inner_c
        if separation < min_sep_A:
            warnings.warn(
                f"Frame {iframe}: fitted leaflet separation is only "
                f"{separation / ANGSTROM_PER_NM:.3f} nm"
            )

        midplane = 0.5 * (inner_c + outer_c)
        radii = np.linalg.norm(u.atoms.positions[atom_indices] - center, axis=1)

        n_inner = n_transition = n_outer = 0
        new_i2o = new_o2i = 0

        for tracker, radius in zip(tracker_list, radii):
            observed = classify_radius(float(radius), midplane, hysteresis_A)
            if observed == -1:
                n_inner += 1
            elif observed == 1:
                n_outer += 1
            else:
                n_transition += 1

            event = update_tracker(
                tracker, observed, time_ps, persistence_ps,
                float(radius / ANGSTROM_PER_NM),
                float(midplane / ANGSTROM_PER_NM)
            )
            if event is not None:
                events.append(event)
                if event.direction == "inner_to_outer":
                    new_i2o += 1
                    cumulative_i2o += 1
                else:
                    new_o2i += 1
                    cumulative_o2i += 1

        rows.append([
            time_ps / PS_PER_US,
            inner_c / ANGSTROM_PER_NM,
            outer_c / ANGSTROM_PER_NM,
            midplane / ANGSTROM_PER_NM,
            n_inner, n_transition, n_outer,
            new_i2o, new_o2i,
            cumulative_i2o, cumulative_o2i,
        ])

        if nframe % 100 == 0 or nframe == len(indices):
            print(f"Processed {nframe}/{len(indices)} frames; events={len(events)}")

    duration_us = max(rows[-1][0] - rows[0][0], 0.0)

    outputs = [
        save_events(events, args.output_prefix),
        save_per_lipid(trackers, duration_us, args.output_prefix),
        save_timeseries(rows, args.output_prefix),
        save_summary(
            trackers, events, duration_us,
            args.persistence_ns, args.hysteresis_nm,
            args.species, args.output_prefix
        ),
    ]
    outputs.extend(make_plots(np.asarray(rows, dtype=float), args.output_prefix))

    print("\nAnalysis complete")
    print(f"Confirmed events: {len(events)}")
    for fn in outputs:
        print(f"  {fn}")


if __name__ == "__main__":
    main()
