# AT1 vs AT2 Phase-Field Fracture in Single-Edge Notched Tension

**FEniCSx | Fixed triangular mesh | Crack-density formulations and damage constraints**

This repository compares AT1 and AT2 phase-field models for the single-edge notched tension benchmark of Miehe, Hofacker, and Welschinger (2010). Four archived simulations use the same fixed mesh, material parameters, loading schedule and nominal viscosity, with two regularization length scales. The repository contains the original solvers, mesh inputs, load–displacement histories, run logs, original comparison plots and crack-evolution panels reconstructed from the saved phase-field solutions.

The comparison changes both the fracture regularization and the discrete damage constraints: AT1 uses explicit lower and upper bounds, while AT2 uses a history-driven linear solve without explicit bounds. It compares the **two implemented models**, not solely the influence of the crack-density function.

## 1. Benchmark setup

The specimen is a 1 mm × 1 mm square centered at the origin, with an approximately 0.5 mm long narrow edge notch extending from the left edge toward the center. The notch is represented geometrically; the initial scalar damage field is zero.

| Boundary | Horizontal displacement | Vertical displacement |
|---|---|---|
| Top | Zero | Prescribed displacement |
| Bottom | Free except at bottom-left corner | Zero |
| Bottom-left corner | Zero | Zero |
| Remaining boundaries and notch faces | Natural | Natural |

The body force is zero. No essential phase-field conditions are imposed; the gradient term gives natural no-flux conditions.

| Parameter | Value |
|---|---:|
| First Lamé parameter, $\lambda$ | 121.15 kN/mm² |
| Shear modulus, $\mu$ | 80.77 kN/mm² |
| Critical fracture energy, $G_c$ | 0.0027 kN/mm |
| Residual stiffness, $k$ | $10^{-8}$ |
| Length scale, $\ell$ | 0.0150 or 0.0075 mm |
| Nominal viscosity, $\eta$ | $10^{-6}$ kN·s/mm² |
| Load increments | 2,000 |
| First 500 displacement increments | $10^{-5}$ mm |
| Remaining 1,500 increments | $10^{-6}$ mm |
| Final applied displacement | 0.0065 mm |
| Fixed mesh | 9,990 triangles; 5,089 nodes |
| Displacement space | Continuous linear vector elements (P1) |
| Damage space | Continuous linear scalar elements (P1) |
| History space | Discontinuous piecewise constants (DG0) |

The four supplied MSH files have identical SHA-256 hashes. The mesh is locally refined near the expected crack path but **not adaptively refined during loading**. The two AT1 solver filenames contain the word "adaptive" for historical reasons; both archived AT1 runs used fixed meshes.

The numerical pseudo-time increment $\tau$ is set equal to the numerical displacement increment. No independently calibrated physical loading rate is established; interpret the viscosity results in the context of this loading convention.

## 2. Common elastic formulation

The small-strain tensor is

$$
\boldsymbol{\varepsilon}(\mathbf{u})=\frac{1}{2}\left(\nabla\mathbf{u}+(\nabla\mathbf{u})^T\right).
$$

The two-dimensional spectral strain-energy split uses principal strains $\varepsilon_i$ and scalar positive and negative parts $\langle x\rangle_+=\max(x,0)$ and $\langle x\rangle_-=\min(x,0)$:

$$
\psi^{\pm}(\boldsymbol{\varepsilon})=
\frac{\lambda}{2}\langle\mathrm{tr}(\boldsymbol{\varepsilon})\rangle_{\pm}^{2}
+\mu\sum_{i=1}^{2}\langle\varepsilon_i\rangle_{\pm}^{2}.
$$

The scripts add $10^{-16}$ under the square root in the two-dimensional principal-strain calculation. The degraded elastic energy and stress are

$$
g(d)=(1-d)^2+k,\qquad
\psi_{\mathrm{el}}(\boldsymbol{\varepsilon},d)=g(d)\psi^+(\boldsymbol{\varepsilon})+\psi^-(\boldsymbol{\varepsilon}),
$$

$$
\boldsymbol{\sigma}=\frac{\partial\psi_{\mathrm{el}}}{\partial\boldsymbol{\varepsilon}}.
$$

Here $d=0$ denotes intact material and $d=1$ denotes fully developed phase-field damage. The residual stiffness prevents the tensile stiffness from vanishing completely. Mechanical equilibrium is imposed in weak form,

$$
\int_{\Omega}\boldsymbol{\sigma}:\boldsymbol{\varepsilon}(\mathbf{v})\,d\Omega=0,
$$

where $\mathbf{v}$ is an admissible displacement test function. The nonlinear mechanical problem is solved using PETSc SNES Newton iterations. The load is the magnitude of the summed vertical reactions on the top boundary.

## 3. AT1 and AT2 phase-field formulations

The regularized fracture energy is

$$
\mathcal{E}_{\mathrm{frac}}(d)=\int_{\Omega}G_c\,\gamma_{\ell}(d,\nabla d)\,d\Omega.
$$

| Model | Crack-density function |
|---|---|
| AT1 | $\displaystyle\gamma_{\ell}=\frac{3}{8}\left(\frac{d}{\ell}+\ell\lVert\nabla d\rVert^{2}\right)$ |
| AT2 | $\displaystyle\gamma_{\ell}=\frac{1}{2}\left(\frac{d^{2}}{\ell}+\ell\lVert\nabla d\rVert^{2}\right)$ |

Both scripts update the history field by projecting onto DG0:

$$
H_n=\Pi_{\mathrm{DG0}}\left[\max\left(H_{n-1},\psi^+(\boldsymbol{\varepsilon}(\mathbf{u}_{n-1}))\right)\right].
$$

### AT2: history-driven linear equation

For a scalar phase-field test function $q$, the implemented weak equation is

$$
\int_{\Omega}\left[
\frac{\eta}{\tau}(d_n-d_{n-1})q+2H_n(d_n-1)q
+G_c\left(\frac{d_nq}{\ell}+\ell\nabla d_n\cdot\nabla q\right)
\right]\,d\Omega=0.
$$

The history field supplies a nondecreasing driving field. The archived implementation solves the resulting linear system without explicit nodal box constraints or a nodal irreversibility inequality.

### AT1: bound-constrained variational inequality

The first variation of the history-driven incremental AT1 damage functional is

$$
F_d(d_n;q)=
\int_{\Omega}\left[
\left(\frac{\eta}{\tau}(d_n-d_{n-1})+2H_n(d_n-1)+\frac{3G_c}{8\ell}\right)q
+\frac{3G_c\ell}{4}\nabla d_n\cdot\nabla q
\right]\,d\Omega.
$$

The discrete problem is solved over the admissible set

$$
K_n=\{d_h\mid d_{n-1}\le d_h\le 1\},
$$

with inequalities imposed at the damage degrees of freedom:

$$
d_n\in K_n,\qquad F_d(d_n;v-d_n)\ge 0\quad\text{for all }v\in K_n.
$$

The lower bound is updated from the previous step, and the upper bound remains one. Since the initial damage is zero, this enforces nonnegative damage, an upper bound and nodal irreversibility. The original implementation uses the PETSc SNES variational-inequality solver `vinewtonrsls` and checks its convergence reason.

For homogeneous, initially intact material (zero damage gradient and $d_{n-1}=0$), the AT1 residual coefficient at zero damage is $-2H+3G_c/(8\ell)$. The intact state remains admissible until the driving energy exceeds

$$
H_c=\frac{3G_c}{16\ell}.
$$

For $\ell=0.0150$ and 0.0075 mm, the homogeneous onset thresholds are respectively 0.03375 and 0.06750 kN/mm². This is not a prediction of the peak load or crack-initiation displacement in the notched specimen. AT2 has no equivalent finite homogeneous damage-onset threshold. Identical numerical values of $\ell$ and $G_c$ do not imply equal intrinsic strength in the two regularizations.

### Operator-split algorithm

Each load increment uses the following sequence:

1. Increase the prescribed top displacement and update the numerical pseudo-time increment.
2. Compute the history field from the previous displacement solution.
3. Solve the AT1 constrained or AT2 unconstrained phase-field problem.
4. Solve the nonlinear mechanical equilibrium problem with the updated damage.
5. Evaluate the top reaction, update the stored fields and write selected output states.

There is one history–damage–mechanics pass per increment rather than repeated staggered iterations to a coupled convergence tolerance.

## 4. Load–displacement comparison

The original plots are preserved without editing their curves, labels or titles. AT1 is the solid red line; AT2 is the dashed green line. The dashed black curve is the supplied Miehe et al. reference at the same nominal viscosity, corresponding to an AT2-type model. It is a comparison reference for the AT2 implementation, **not an independent reference solution for AT1**.

### Length scale: 0.0150 mm

![AT1 and AT2 load-displacement curves, length scale 0.0150 mm](figures/at1_vs_at2_ell_00150_load_displacement.png)

### Length scale: 0.0075 mm

![AT1 and AT2 load-displacement curves, length scale 0.0075 mm](figures/at1_vs_at2_ell_00075_load_displacement.png)

### Results from original CSV histories

| Model | Length scale [mm] | Peak load [kN] | Displacement at peak [mm] | Load at 0.0065 mm [kN] |
|---|---:|---:|---:|---:|
| AT1 | 0.0150 | 0.829936 | 0.006061 | 0.003585 |
| AT2 | 0.0150 | 0.707587 | 0.005629 | 0.005731 |
| AT1 | 0.0075 | 0.846993 | 0.006157 | 0.272791 |
| AT2 | 0.0075 | 0.748139 | 0.005702 | 0.011223 |

AT1 peak loads are about 17.3% and 13.2% higher than the corresponding AT2 results, respectively. The AT1 peaks occur later. These results apply to the particular parameters, discrete constraints and loading algorithm; they do not establish that one model is universally more accurate.

The AT1 run with $\ell=0.0075$ mm completed its prescribed 2,000 increments, but its reaction force remains about 0.273 kN at the final displacement. It is not fully unloaded. Its curve is neither extrapolated nor replaced by a completed-failure result.

The reference-curve coordinates were not supplied, so no quantitative Miehe reference error is asserted from the plotted comparison alone.

## 5. Crack patterns at matched applied displacements

The following phase-field plots were reconstructed from the original stored XDMF/HDF5 data **without rerunning the solvers**. Each column compares both models at precisely the same saved applied displacement, using matching spatial domains and the same color range. AT2 is shown above AT1.

### Length scale: 0.0150 mm

![AT2 and AT1 crack growth at common displacements, length scale 0.0150 mm](figures/at1_vs_at2_ell_00150_eta_1e-6_snapshots.png)

### Length scale: 0.0075 mm

![AT2 and AT1 crack growth at common displacements, length scale 0.0075 mm](figures/at1_vs_at2_ell_00075_eta_1e-6_snapshots.png)

The first three displacements per length scale follow the comparison stages identified in Fig. 8 of Miehe et al. (2010), with an additional common final displacement of 0.0065 mm. The panels contain the contributor's numerical solutions rather than copies of the published crack-pattern figures.

In these runs, AT2 exhibits more diffuse early damage and earlier crack extension, whereas AT1 delays localization. At the final displacement, the smaller-length-scale AT1 crack has not extended to the right edge, consistent with its substantial remaining load. The plots use undeformed coordinates. Colors outside the interval zero to one are saturated at the colorbar endpoints for visualization only; no original nodal values are altered.

### Damage admissibility in the archived states

All 41 saved phase-field states per case were examined. The minimum nodal change compares consecutive saved states, not every load increment. Matching coordinate and connectivity order was verified for each AT1/AT2 pair.

| Model | Length scale [mm] | Minimum saved nodal damage | Maximum saved nodal damage | Minimum nodal change between saved states |
|---|---:|---:|---:|---:|
| AT1 | 0.0150 | 0 | 1 | 0 |
| AT2 | 0.0150 | -4.65e-7 | 1.006451 | -9.09e-4 |
| AT1 | 0.0075 | 0 | 1 | 0 |
| AT2 | 0.0075 | -4.58e-7 | 1.007730 | -2.15e-3 |

The saved AT1 states satisfy the nodal bounds and are nondecreasing at each node. The saved AT2 states show small negative values, overshoots above one and local decreases between some consecutive saved states despite the history-field treatment. This is a diagnostic of the archived discrete implementations, not a general impossibility of enforcing admissibility with AT2.

## 6. Repository organization

~~~text
Phase-Field-Fracture-AT1-vs-AT2/
├── AT1/
│   ├── ell_00075_eta_1e-6/
│   └── ell_00150_eta_1e-6/
├── AT2/
│   ├── ell_00075_eta_1e-6/
│   └── ell_00150_eta_1e-6/
├── figures/
├── summary/
├── .gitignore
├── README.md
└── THIRD_PARTY_NOTICE.md
~~~

Each case contains the unmodified Python solver, original mesh.msh, mesh and facet XDMF/HDF5 input pairs, and an archived_results folder with the original CSV and log. AT1 also includes the original individual load–displacement plots. AT2 includes the later mesh.geo geometry reconstruction, which is not a guarantee of producing the identical archived fixed mesh if regenerated.

| Model | Length scale [mm] | Original solver | Archived load history |
|---|---:|---|---|
| AT1 | 0.0150 | [Python](AT1/ell_00150_eta_1e-6/Miehe_adaptive_d_only.py) | [CSV](AT1/ell_00150_eta_1e-6/archived_results/load_displacement.csv) |
| AT1 | 0.0075 | [Python](AT1/ell_00075_eta_1e-6/Miehe_adaptive_d_only.py) | [CSV](AT1/ell_00075_eta_1e-6/archived_results/load_displacement.csv) |
| AT2 | 0.0150 | [Python](AT2/ell_00150_eta_1e-6/Miehe_ell_00150_eta_1e-6.py) | [CSV](AT2/ell_00150_eta_1e-6/archived_results/load_displacement.csv) |
| AT2 | 0.0075 | [Python](AT2/ell_00075_eta_1e-6/Miehe_ell_00075_eta_1e-6.py) | [CSV](AT2/ell_00075_eta_1e-6/archived_results/load_displacement.csv) |

- [Case summary](summary/case_summary.csv): numerical peak and final loads, mesh sizes, load increments and logged run times. Historical run times do not establish relative solver performance under controlled conditions.
- [Snapshot summary](summary/snapshot_summary.csv): nodal extrema at matched displacements.
- [Saved-state diagnostics](summary/saved_phase_field_ranges.csv): extrema and minimum changes for all 164 saved states.
- [Original-file checksum manifest](summary/original_file_sha256.csv): included source assets and SHA-256 hashes.

The lightweight archive intentionally omits bulky solution time series (d, H and u XDMF/HDF5 pairs) while retaining original mesh inputs, CSVs, logs and derived figures. Full phase-field fields remain in the contributor's original archives.

## 7. Running the cases

The scripts use Python, FEniCSx/DOLFINx (0.10-style API), UFL, MPI (mpi4py), petsc4py/PETSc with MUMPS, NumPy, meshio (with HDF5 support) and Matplotlib. A compatible environment is needed; a version-locked dependency environment was not supplied.

Run each script from its own directory so that relative paths resolve. For example, from the repository root:

~~~bash
cd AT1/ell_00150_eta_1e-6
python Miehe_adaptive_d_only.py
~~~

Alternatively, for AT2:

~~~bash
cd AT2/ell_00150_eta_1e-6
python Miehe_ell_00150_eta_1e-6.py
~~~

The scripts convert mesh.msh into mesh and facet XDMF/HDF5 pairs and produce a new Miehe_ell_..._eta_1e-6 output directory with the phase-field, displacement and history fields, CSV and plot. Archived results remain separate. ParaView can inspect regenerated fields; keep every XDMF with its HDF5 partner.

The original solver sources are preserved byte-for-byte. Syntax and referenced input files were checked; no new finite element simulations or fresh environment compatibility tests were performed.

## 8. References and attribution

- Miehe, C., Hofacker, M., & Welschinger, F. (2010). A phase field model for rate-independent crack propagation: Robust algorithmic implementation based on operator splits. *Computer Methods in Applied Mechanics and Engineering*, 199, 2765–2778. https://doi.org/10.1016/j.cma.2010.04.011
- Further context on phase-field model choice and crack initiation: *An assessment of phase field fracture: crack initiation and growth*. https://doi.org/10.1098/rsta.2021.0021
- See [THIRD_PARTY_NOTICE.md](THIRD_PARTY_NOTICE.md) for mesh and reference-curve provenance, including unresolved upstream attribution.

## Author

**Mohammad Rezanejadnafouti**  
Ph.D. Student, Civil Engineering  
Department of Civil and Environmental Engineering  
Case Western Reserve University  
Email: mxr861@case.edu
