# Multi-Morphological Design of TPMS-Based Microchannels for Thermal Performance Optimization
 
A from-scratch MATLAB finite element implementation of the main computational stages of the multi-morphological triply periodic minimal surface (TPMS) heat-sink design approach of Chi et al. (2024).
 
**Author:** Utkarsh Kumar (Roll No. B24470)  
**Course:** Advanced Finite Element Methods (ME 601)  
**Links:** [Full report (PDF)](REPORT.pdf) · [STL files](https://github.com/UTKDZ/Triply-Periodic-Minimal-Surfaces--Microchannels/releases/tag/STL)
 
![The four generated structures: gradient P, gradient G, G-P hybrid and P-G hybrid](MEDIA/Final_structures.png)
 
---
 
## What is a TPMS?
 
A **triply periodic minimal surface** is a smooth surface with zero mean curvature that repeats in all three directions. Simple trigonometric level-set functions approximate it closely, and a single constant `C` controls how much of the unit cell is solid. This makes TPMS lattices easy to grade in porosity and well suited to additive manufacturing.
 
| Primitive (P) | Gyroid (G) |
|---|---|
| ![Primitive unit cell](MEDIA/Primitive_surface.png) | ![Gyroid unit cell](MEDIA/Gyroid%20Surface.png) |
 
## Overview
 
Chi et al. [1] design a heat sink from two TPMS types, Primitive (P) and Gyroid (G). Their effective conductivities depend differently on porosity and cross at about 48% porosity, so the better type depends on the local porosity. This project reproduces the finite element part of that workflow with self-written code.
 
**Design problem:** a 60 × 60 mm AlSi10Mg plate is cooled through four 2 mm sink segments at the corners (held at 22 °C) and loaded by a heat flux of 0.03 W/mm². Find a spatial layout of TPMS type and porosity that minimizes thermal compliance, then compare the resulting P/G hybrids with single-type gradient structures.
 
Fluid flow is not modeled. As in the paper, the heat sink is treated as a conducting solid skeleton.
 
## Pipeline
 
```mermaid
flowchart LR
    A[Porosity calibration] --> B[Periodic homogenization]
    B --> C[2D topology optimization]
    C --> D[48% contour and blending]
    D --> E[3D geometry and checks]
```
 
1. **TPMS generation and porosity calibration**: implicit P and G fields and the porosity versus level-constant relation.
2. **Periodic homogenization**: effective conductivity of a TPMS unit cell (RVE) using trilinear Hex8 elements.
3. **2D thermal topology optimization**: SIMP with Helmholtz filter, Heaviside projection and MMA, on bilinear Q4 elements.
4. **Blending**: 48% porosity contour extraction, signed distance field and beta-growth transition to build P-G and G-P hybrids.
5. **3D geometry generation and verification**: four structures (gradient P, gradient G, G-P, P-G) checked for watertightness, connectivity, volume and mesh quality.
 
## Key Results
 
| Stage | Result |
|---|---|
| Porosity calibration | Slopes within 0.47% (P) and 1.14% (G) of published fits |
| Homogenization (about 48% porosity) | k_H/k_s = 0.349 (P), 0.350 (G); within 1.5% and 0.5% of published fits |
| Cubic symmetry of conductivity tensor | Recovered to round-off |
| 2D topology optimization | Thermal compliance reduced by about 43% (1.458e7 to 8.312e6) vs. uniform 50% porosity |
| 2D optimization constraint | Mean porosity 50.002%, volume constraint satisfied |
| 3D geometries | 4 watertight structures, single solid component, solid-volume spread 0.38% |
 
### Final 3D structures (60 × 60 × 4 mm)
 
| Structure | Volume (mm³) | Porosity (%) |
|---|---|---|
| Gradient P | 7199.9 | 50.001 |
| Gradient G | 7210.8 | 49.925 |
| G-P hybrid | 7217.8 | 49.876 |
| P-G hybrid | 7190.3 | 50.067 |
 
## Figures
 
### Porosity calibration
 
| Primitive | Gyroid |
|---|---|
| ![Porosity against C for Primitive](MEDIA/Fit_primitive.png) | ![Porosity against C for Gyroid](MEDIA/Fit_Gyroid.png) |
 
![Comparison of the P and G porosity fits](MEDIA/P_G_fit%20comparison.png)
 
### Topology optimization
 
Temperature field of the uniform-porosity starting design:
 
![Normalized temperature at uniform porosity](MEDIA/T_MAP_VALIDATION.png)
 
Optimized porosity with the 48% contour that separates the two TPMS types:
 
![Optimized porosity with 48% contour](MEDIA/Optimized_porosity_48.png)
 
![Compliance history](MEDIA/Compliance_history.png)
 
<details>
<summary>Convergence over the final 200 iterations</summary>
 
![Compliance](MEDIA/c_C0.png)
![Volume constraint](MEDIA/V_Vmax.png)
![Design change](MEDIA/Design_change.png)
 
</details>
 
### Blending
 
![Porosity map, signed distance, blending weight and transition function](MEDIA/MAP_MAP.png)
 
<details>
<summary>Porosity mesh check, Primitive cell</summary>
 
![Porosity against mesh resolution](MEDIA/Primitive_convergence.png)
 
</details>
 
## Method Summary
 
- **Fields:**
  - P: `cos 2πx + cos 2πy + cos 2πz − C`
  - G: `sin 2πx cos 2πy + sin 2πz cos 2πx + sin 2πy cos 2πz − C`
  - Solid is the region where the field is ≤ 0.
- **Porosity calibration:** `P_P = −28.731 C + 50.003`, `P_G = −32.811 C + 50.031` (valid for 25% to 75%).
- **Material:** AlSi10Mg, k_s = 112 W/(m·K); void conductivity k_v = 1e-6 k_s.
- **Homogenization:** periodic fluctuation formulation on a structured cubic voxel mesh (N = 20, 30, 45, 60 convergence study), 2×2×2 Gauss quadrature.
- **Topology optimization:** 60 × 60 Q4 mesh, Helmholtz filter (R = 4 mm), projection with β = 1 → 2 → 4, porosity bounds 25% to 75%, 50% mean solid fraction, MMA optimizer.
- **Blending:** signed distance to the 48% contour, 2 mm transition band, smoothstep weight α.
- **3D generation:** 0.2 mm grid, marching cubes surface extraction, mesh-volume-based porosity.
 
## Verification Performed
 
- Hex8: mesh convergence and tensor symmetry. The [report](REPORT.pdf) also records 1D conduction, distorted-mesh patch and 1D heat-generation tests.
- Q4: element matrix vs. closed form (2e-16), energy balance, stiffness symmetry, mirror symmetry of temperature field, mesh sensitivity.
- Sensitivities: analytic vs. central finite differences (relative error as low as 6e-8, at most 9e-5).
- Geometry: boundary and non-manifold edges, connected components, mesh shells, bounding box, triangle quality.
 
## Limitations
 
- A full 3D steady-state thermal FE comparison of the four structures was **not completed** because of memory and compute requirements.
- Independent ANSYS validation was **not carried out**.
- The reported 43% reduction applies to the **2D topology-optimization compliance only**. It is not a measured 3D heat-sink improvement, and no 3D thermal ranking is claimed.
- A full porosity sweep (25% to 75%) with refitting of the conductivity exponentials was not done. The published fits are used directly and checked at 48%.
- The 2D optimization is close to, but not fully at, a converged optimum.
 
## Assumptions and Deviations from the Paper
 
- Porosity is defined as void fraction throughout.
- Porosity bounds are 25% to 75%.
- The conductivity law in the optimization is the envelope max(k_P, k_G) of the published fits, which cross at about 49.6% rather than 48%.
- Filter radius, projection parameters and starting design were chosen by the author, since the paper does not give them. MMA in MATLAB replaces COMSOL.
- Sinks are assumed to be L-shaped 2 mm segments at each corner, and the load is uniform over the plate.
- Plate thickness is 4 mm (two unit cells), since the paper does not state it.
- P-G and G-P are named by physical arrangement, because the paper's labels are ambiguous.
 
## Requirements
 
- MATLAB (sparse linear algebra and image/contour tools)
- Svanberg's MMA implementation (`mmasub.m`, `subsolv.m`), obtained separately from the original author and placed in `src/`. These files are not redistributed here.
 
## Repository Structure
 
```
.
├── README.md
├── REPORT.pdf
├── LICENSE
├── MEDIA/
└── src/
    ├── 01_tpms_porosity_calibration.m
    ├── 02_tpms_voxel_check.m
    ├── 03_homogenization_hex8_script.m
    ├── 04_homogenization_convergence.m
    ├── 05_thermal_2d_baseline.m
    ├── 06_topology_optimization_2d.m
    ├── 07_blending_signed_distance.m
    ├── 08_generate_3d_structures.m
    ├── 09_remove_floating_fragments.m
    ├── 10_compare_structures.m
    ├── periodic_TPMS.m
    ├── extract_solid_mesh.m
    ├── signed_volume.m
    ├── solid_components.m
    ├── mmasub.m        (not included, see Requirements)
    └── subsolv.m       (not included, see Requirements)
  
```
 
## How to Run
 
Open MATLAB in the `src/` folder and run the numbered scripts in order. Scripts hand data to each other through `.mat` files written in the current folder (`topopt_result.mat`, `blend_stage1.mat`, `fields_all.mat`, `solid_*.mat`), so always run from `src/`. Scripts 01 to 05 are independent checks; the main pipeline is 06, 07, 08, 09, 10.
 
## Future Work
 
- Resource-appropriate 3D thermal analysis of the four structures with mesh convergence.
- Comparison under identical thermal boundary conditions.
- Independent validation, for example in ANSYS.
- Full porosity sweep and refit of the conductivity relations.
 
## References
 
1. Z.-P. Chi, G.-H. Yang, Q.-H. Wang, *Multi-morphological design of TPMS-based microchannels for thermal performance optimization*, Applied Thermal Engineering 255 (2024) 124050. https://doi.org/10.1016/j.applthermaleng.2024.124050
2. J. Chen et al., *Numerical and experimental investigation of TPMS-structured cold plates for electronic device cooling*, Applied Energy 401 (2025) 126745. https://doi.org/10.1016/j.apenergy.2025.126745
3. E. Andreassen, C. S. Andreasen, *How to determine composite material properties using numerical homogenization*, Computational Materials Science 83 (2014) 488-495.
4. G. Dong, Y. Tang, Y. F. Zhao, *A 149 line homogenization code for three-dimensional cellular materials written in MATLAB*, J. Eng. Mater. Technol. 141 (1) (2019).
5. O. Sigmund, *A 99 line topology optimization code written in MATLAB*, Struct. Multidisc. Optim. 21 (2) (2001) 120-127.
6. K. Svanberg, *The method of moving asymptotes: a new method for structural optimization*, Int. J. Numer. Methods Eng. 24 (2) (1987) 359-373.
7. B. S. Lazarov, O. Sigmund, *Filters in topology optimization based on Helmholtz-type differential equations*, Computational Materials Science 86 (6) (2011) 765-781.
 
## License
 
MIT. See [LICENSE](LICENSE).
 
