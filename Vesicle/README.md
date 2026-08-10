# Vesicle (Spherical) Simulations -- Dry MARTINI

This directory contains simulation input files and analysis scripts for
the spherical DOPC/cholesterol vesicle systems simulated with the
implicit-solvent Dry MARTINI force field.

---

## Description

Vesicles were constructed with the TS2CG membrane builder as
~50 nm-diameter spherical DOPC/cholesterol systems containing 0, 10, 20,
30, and 40 mol% cholesterol. Because Dry MARTINI is an implicit-solvent
model, large curved vesicles are prone to transient membrane
protrusions and curvature instabilities during equilibration; these
systems therefore required a dedicated leaflet-specific
restrained-equilibration protocol (independent radius-of-gyration
restraints on the inner and outer leaflets, applied via Colvars) to
preserve overall vesicle geometry while allowing local lipid
relaxation. All restraints were removed before production, so all
reported results derive from fully unbiased trajectories.

These systems are used to examine cholesterol-dependent membrane
behavior in a curved geometry, and to assess -- by comparison with our
previous explicit-solvent (Wet MARTINI) simulations of the same vesicle
system -- which structural and dynamical trends are preserved across
solvent representations and which remain solvent dependent.

---

## Contents

---

## Simulation Details

- **Force field:** Dry MARTINI (implicit-solvent CG)
- **Membrane builder:** TS2CG (v2.0)
- **Software:** GROMACS (2024)
- **Temperature:** 310 K
- **Equilibration time step:** 10 fs
- **Production time step:** 4 fs
- **Simulation time:** 20 microseconds per replica (3 replicas per
  composition; 60 microseconds per composition; 300 microseconds total)
- **Ensemble:** NVT (no pressure coupling; isolated vesicle in implicit
  solvent)

---

## Analysis

Includes scripts for:

- Membrane thickness (radial definition)
- Radial lipid-tail interdigitation
- Species-specific Voronoi area per lipid (cholesterol and DOPC)
- Solvent-accessible surface area (SASA), total and species-resolved
- Segmental order parameter (S_CD), sn-1 and sn-2 chains
- Lipid flip-flop dynamics (cholesterol and DOPC)
- Vesicle shape anisotropy (relative shape anisotropy, kappa^2)

---

## Notes

- Membrane curvature introduces structural heterogeneity between the
  inner and outer leaflets, which these analyses account for explicitly
  (e.g., leaflet-specific restraints during equilibration, radial
  definitions for thickness and interdigitation)
- Reported quantities represent global averages over the entire vesicle
  surface rather than local, curvature-resolved measurements
- All restraints were removed prior to production; results reported here
  are from fully unbiased, unrestrained trajectories
- Used to compare against our previous explicit-solvent (Wet MARTINI)
  simulations of the same curved vesicle system, not against planar
  bilayers, which are not part of this study
- Large trajectory files (`.xtc`, `.trr`) are excluded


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