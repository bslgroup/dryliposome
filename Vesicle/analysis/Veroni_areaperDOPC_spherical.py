#!/usr/bin/env python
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

Spherical Voronoi Area per DOPC (Dry MARTINI Vesicle)
------------------------------------------------------------------------
Corrected version: replaces the flawed planar/periodic-box Voronoi
tessellation (which is only valid for flat, periodically-tiled bilayers)
with a proper SPHERICAL Voronoi tessellation, matching:
  (1) the method already working correctly in your CHOL script
      (Veroni14_areaperCHOL.py), and
  (2) your paper's own Methods section ("Area per Lipid Analysis"),
      which explicitly describes projecting headgroup beads onto a unit
      sphere and constructing a spherical Voronoi tessellation before
      scaling cell areas by the leaflet radius.

FIXES applied relative to your CHOL script as well (apply the same fixes
there for consistency):
  - Computes BOTH inner and outer leaflets, not just the outer leaflet.
  - Uses a robust two-cluster leaflet split (same logic as your flip-flop
    analysis script) instead of a simple above/below-mean-distance cut,
    which can misclassify lipids near the midplane.
  - Vesicle center is computed from all DOPC + CHOL headgroups together
    (consistent with your CHOL script), not from DOPC alone, so both
    scripts define "vesicle center" identically.
"""

import warnings
import numpy as np
import MDAnalysis as mda
import matplotlib.pyplot as plt
from scipy.spatial import SphericalVoronoi
from numpy.linalg import norm

warnings.filterwarnings("ignore", category=RuntimeWarning)

# -----------------------------
#         INPUT FILES
# -----------------------------
gro_file = 'step7_production.gro'
xtc_file = 'concatenated_0_40.xtc'

resname_dopc = 'DOPC'
head_atom_dopc = 'PO4'

OUTLIER_AREA_CUTOFF_A2 = 100.0  # same cutoff used in your CHOL script;
                                 # documented here as: cells this large
                                 # generally indicate a boundary/degenerate
                                 # Voronoi region rather than real packing

# -----------------------------
#     LOAD SYSTEM
# -----------------------------
u = mda.Universe(gro_file, xtc_file)

# Vesicle center defined from ALL membrane lipids (DOPC + CHOL together),
# exactly as in your CHOL script, so both analyses use the same center.
vesicle_atoms = u.select_atoms("resname DOPC or resname CHOL")
dopc_heads = u.select_atoms(f"resname {resname_dopc} and name {head_atom_dopc}")


# -----------------------------
#   SPHERICAL AREA FUNCTION
# -----------------------------
def spherical_polygon_area(vertices):
    """Spherical excess area of a polygon on the unit sphere."""
    if len(vertices) < 3:
        return 0.0
    area = 0.0
    for i in range(1, len(vertices) - 1):
        a = vertices[0]
        b = vertices[i]
        c = vertices[i + 1]
        ab = np.dot(a, b)
        bc = np.dot(b, c)
        ca = np.dot(c, a)
        angle = (np.arccos(np.clip(ab, -1, 1))
                 + np.arccos(np.clip(bc, -1, 1))
                 + np.arccos(np.clip(ca, -1, 1)))
        excess = angle - np.pi
        area += excess
    return area


def two_cluster_leaflets(distances):
    """Robust 2-cluster split of radial distances into inner/outer leaflet
    populations (same approach used in the flip-flop analysis script,
    rather than a simple above/below-mean threshold)."""
    x = np.asarray(distances, dtype=float)
    centers = np.array([np.percentile(x, 25), np.percentile(x, 75)])
    if np.isclose(centers[0], centers[1]):
        centers = np.array([x.min(), x.max()])
    for _ in range(100):
        labels = np.argmin(np.abs(x[:, None] - centers[None, :]), axis=1)
        new_centers = centers.copy()
        for k in (0, 1):
            members = x[labels == k]
            if members.size:
                new_centers[k] = members.mean()
        if np.max(np.abs(new_centers - centers)) < 1e-8:
            centers = new_centers
            break
        centers = new_centers
    order = np.argsort(centers)
    inner_label, outer_label = order[0], order[1]
    inner_idx = np.where(labels == inner_label)[0]
    outer_idx = np.where(labels == outer_label)[0]
    return inner_idx, outer_idx


def leaflet_spherical_apl(positions, center):
    """Given a set of headgroup positions (one leaflet) and the vesicle
    center, build a spherical Voronoi tessellation and return the mean
    real (physical) polygon area, or NaN if it can't be computed."""
    if len(positions) < 4:
        return np.nan

    rel_pos = positions - center
    radii = norm(rel_pos, axis=1)
    avg_radius = np.mean(radii)
    unit_vectors = rel_pos / radii[:, None]

    try:
        sv = SphericalVoronoi(unit_vectors)
        sv.sort_vertices_of_regions()

        areas_unit = []
        for region in sv.regions:
            if region:
                poly_vertices = sv.vertices[region]
                areas_unit.append(spherical_polygon_area(poly_vertices))
            else:
                areas_unit.append(np.nan)

        areas_real = np.array(areas_unit) * avg_radius ** 2
        filtered = areas_real[(~np.isnan(areas_real))
                               & (areas_real < OUTLIER_AREA_CUTOFF_A2)]
        return np.mean(filtered) if len(filtered) > 0 else np.nan
    except Exception:
        return np.nan


# -----------------------------
#     MAIN LOOP
# -----------------------------
times = []
apl_inner = []
apl_outer = []
apl_combined = []

for ts in u.trajectory:
    times.append(ts.time / 1000.0)  # ps -> ns

    center = vesicle_atoms.center_of_geometry()

    positions = dopc_heads.positions
    distances = norm(positions - center, axis=1)

    if len(positions) < 8:
        apl_inner.append(np.nan)
        apl_outer.append(np.nan)
        apl_combined.append(np.nan)
        continue

    inner_idx, outer_idx = two_cluster_leaflets(distances)

    a_inner = leaflet_spherical_apl(positions[inner_idx], center)
    a_outer = leaflet_spherical_apl(positions[outer_idx], center)

    apl_inner.append(a_inner)
    apl_outer.append(a_outer)

    # Combined (both leaflets), weighted by number of lipids in each
    n_in, n_out = len(inner_idx), len(outer_idx)
    if not np.isnan(a_inner) and not np.isnan(a_outer) and (n_in + n_out) > 0:
        apl_combined.append((a_inner * n_in + a_outer * n_out) / (n_in + n_out))
    else:
        apl_combined.append(np.nan)

times = np.array(times)
apl_inner = np.array(apl_inner)
apl_outer = np.array(apl_outer)
apl_combined = np.array(apl_combined)

# -----------------------------
#     SAVE DATA
# -----------------------------
with open("voronoi_area_per_dopc_spherical.txt", "w") as f:
    f.write("# time_ns\tinner_leaflet_A2\touter_leaflet_A2\tcombined_A2\n")
    for t, ai, ao, ac in zip(times, apl_inner, apl_outer, apl_combined):
        f.write(f"{t:.3f}\t{ai:.3f}\t{ao:.3f}\t{ac:.3f}\n")

mean_inner = np.nanmean(apl_inner)
mean_outer = np.nanmean(apl_outer)
mean_combined = np.nanmean(apl_combined)

print(f"Mean inner-leaflet DOPC APL:  {mean_inner:.2f} A^2")
print(f"Mean outer-leaflet DOPC APL:  {mean_outer:.2f} A^2")
print(f"Mean combined DOPC APL:       {mean_combined:.2f} A^2")

# -----------------------------
#     PLOT RESULTS
# -----------------------------
plt.figure(figsize=(10, 8))
plt.plot(times, apl_inner, color='steelblue', linewidth=1.5,
         label=f'Inner leaflet (mean={mean_inner:.1f} \u00c5\u00b2)')
plt.plot(times, apl_outer, color='darkorange', linewidth=1.5,
         label=f'Outer leaflet (mean={mean_outer:.1f} \u00c5\u00b2)')
plt.plot(times, apl_combined, color='darkgreen', linewidth=2.5,
         label=f'Combined (mean={mean_combined:.1f} \u00c5\u00b2)')

plt.xlabel('Time (ns)', fontsize=24, weight='bold', labelpad=15)
plt.ylabel('Average Area per DOPC (\u00c5\u00b2)', fontsize=24, weight='bold', labelpad=15)
plt.title('Spherical Voronoi-Based DOPC APL Over Time', fontsize=24, weight='bold', pad=15)
plt.xticks(fontsize=16, weight='bold')
plt.yticks(fontsize=16, weight='bold')
plt.grid(linewidth=1.0, alpha=0.4)
for side in ['top', 'right', 'left', 'bottom']:
    plt.gca().spines[side].set_color('black')
    plt.gca().spines[side].set_linewidth(3)
plt.legend(fontsize=14)
plt.tight_layout()
plt.savefig('voronoi_area_per_dopc_spherical.pdf')
plt.show()
