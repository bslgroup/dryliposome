# Dry MARTINI Cholesterol Vesicle MD Reproducibility

This repository contains input files and analysis scripts for reproducing
coarse-grained molecular dynamics (CG-MD) simulations of DOPC/cholesterol
vesicles using the implicit-solvent Dry MARTINI force field.

---

## Scientific Objective

This study investigates how **cholesterol concentration** affects the
structural and dynamic properties of curved lipid membranes under an
**implicit-solvent (Dry MARTINI)** representation.

A single system geometry is considered:

- Spherical DOPC/cholesterol vesicles (~50 nm diameter), constructed with
  TS2CG, containing 0, 10, 20, 30, and 40 mol% cholesterol

Results are compared against our previous explicit-solvent (Wet MARTINI)
simulations of the same curved vesicle system to identify which structural
and dynamical trends are preserved across solvent representations and
which remain solvent dependent.

---

## Repository Structure

---

## Simulation Details

- **Force field:** Dry MARTINI (implicit-solvent CG)
- **Membrane builder:** TS2CG (v2.0)
- **Software:** GROMACS (2024)
- **Temperature:** 310 K
- **Equilibration time step:** 10 fs
- **Production time step:** 4 fs
- **Production simulation time:** 20 microseconds per replica
  (3 independent replicas per composition; 60 microseconds per
  composition; 300 microseconds total)
- **Ensemble:** NVT (no pressure coupling; isolated vesicles in an
  implicit solvent)

### Workflow:

1. Energy minimization (steepest descent)
2. Leaflet-specific restrained equilibration: independent
   radius-of-gyration (Rg) restraints on the inner and outer leaflets,
   applied via the Colvars module, to preserve overall vesicle geometry
   while allowing local lipid relaxation
3. Removal of all restraints
4. Production MD (fully unrestrained, unbiased trajectories)

---

## Analysis

Analysis performed using:

- Python (MDAnalysis, NumPy, Matplotlib)
- GROMACS tools (`gmx sasa`)
- VMD (visualization)

Computed properties:

- Membrane thickness (radial definition)
- Radial lipid-tail interdigitation
- Species-specific Voronoi area per lipid (cholesterol and DOPC)
- Solvent-accessible surface area (SASA), total and species-resolved
- Lipid-tail order parameter (S_CD), sn-1 and sn-2 chains
- Lipid transbilayer exchange (flip-flop), cholesterol and DOPC
- Vesicle shape anisotropy (relative shape anisotropy, kappa^2)

---

## Notes

- Large trajectory files (`.xtc`, `.trr`) are not included
- Only input files and scripts required for reproducibility are provided
- All equilibration restraints were removed before production; all
  reported results derive from fully unbiased production trajectories
- Dry MARTINI is an implicit-solvent, qualitative CG model; reported
  quantities (including flip-flop frequencies) should be interpreted as
  relative, composition-dependent trends rather than direct estimates of
  experimental rates or absolute physical values

---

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
