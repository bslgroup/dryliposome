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

Spherical Voronoi Area per Cholesterol (Dry MARTINI Vesicle)
------------------------------------------------------------------------
Corrected version of your original CHOL script. FIXES applied:
  - Computes BOTH inner and outer leaflets, not just the outer leaflet
    (your original script's title says "Outer Leaflet APL for CHOL" --
    if you want the whole-vesicle average, the inner leaflet was missing
    entirely).
  - Uses a robust two-cluster leaflet split (same logic as your flip-flop
    analysis script) instead of a simple above/below-mean-distance cut,
    which can misclassify lipids near the midplane.
  - No longer hardcoded to "10%" in the title/filename -- set CHOL_PCT
    below for whichever composition you're processing.
  - Same spherical Voronoi method as before (this part of your original
    script was already correct) -- unit-sphere projection relative to
    vesicle center, SphericalVoronoi tessellation, spherical-excess area,
    scaled by avg_radius**2.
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
xtc_file = 'all_0_16_corrected.xtc'
resname_chol = 'CHOL'
head_atom_chol = 'ROH'

CHOL_PCT = 10  # set to whichever composition this run corresponds to
OUTLIER_AREA_CUTOFF_A2 = 100.0

# -----------------------------
#     LOAD SYSTEM
# -----------------------------
u = mda.Universe(gro_file, xtc_file)
vesicle_atoms = u.select_atoms("resname DOPC or resname CHOL")
chol_heads = u.select_atoms(f"resname {resname_chol} and name {head_atom_chol}")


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

    positions = chol_heads.positions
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
outname_txt = f"voronoi_area_per_chol{CHOL_PCT}_spherical.txt"
with open(outname_txt, "w") as f:
    f.write("# time_ns\tinner_leaflet_A2\touter_leaflet_A2\tcombined_A2\n")
    for t, ai, ao, ac in zip(times, apl_inner, apl_outer, apl_combined):
        f.write(f"{t:.3f}\t{ai:.3f}\t{ao:.3f}\t{ac:.3f}\n")
print(f"  -> Saved {outname_txt}")

mean_inner = np.nanmean(apl_inner)
mean_outer = np.nanmean(apl_outer)
mean_combined = np.nanmean(apl_combined)

print(f"Mean inner-leaflet CHOL APL:  {mean_inner:.2f} A^2")
print(f"Mean outer-leaflet CHOL APL:  {mean_outer:.2f} A^2")
print(f"Mean combined CHOL APL:       {mean_combined:.2f} A^2")

# -----------------------------
#     PLOT RESULTS
# -----------------------------
plt.figure(figsize=(10, 6))
plt.plot(times, apl_inner, color='steelblue', linewidth=1.2,
         label=f'Inner leaflet (mean={mean_inner:.1f} \u00c5\u00b2)')
plt.plot(times, apl_outer, color='darkorange', linewidth=1.2,
         label=f'Outer leaflet (mean={mean_outer:.1f} \u00c5\u00b2)')
plt.plot(times, apl_combined, color='green', linewidth=2.0,
         label=f'Combined (mean={mean_combined:.1f} \u00c5\u00b2)')

plt.title(f'CHOL APL ({CHOL_PCT}%) in Spherical Vesicle -- Both Leaflets',
          fontsize=16, fontweight='bold')
plt.xlabel('Time (ns)', fontsize=14, fontweight='bold')
plt.ylabel('Area per CHOL (\u00c5\u00b2)', fontsize=14, fontweight='bold')
plt.xticks(fontsize=12, fontweight='bold')
plt.yticks(fontsize=12, fontweight='bold')
plt.legend()
plt.tight_layout()
plt.savefig(f"apl_chol{CHOL_PCT}_both_leaflets.pdf")
plt.show()
