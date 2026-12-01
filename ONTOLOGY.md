# Public Data & Verification Ontology

Explicit provenance mapping for all figures, tables, macroscopic benchmark datasets, and live API verification endpoints supporting:

> **Quantum Boltzmann Equation for Static Correlation with Cumulant Kernel Closure**  
> Romit Chakraborty, Point Reyes Sound, Inc. (2026)  
> **Zenodo DOI:** `10.5281/zenodo.24149207` | **Live Gateway:** `https://api.pointreyessound.com`

---

## 1. Two-Tier Reproducibility & IP Boundary

| Tier | Access | What Is Provided | What Is Withheld |
| :--- | :--- | :--- | :--- |
| **Tier 1 — Offline Archival Suite** | Open (`verify_reproducibility.py --mode offline`) | Cryptographically hashed macroscopic observables (`data/*.{npz,json}`), `MANIFEST.sha256`, `openapi.json`, and standalone PySCF polytope/observable audits | Raw AO 1-RDM matrices and proprietary solver source code |
| **Tier 2 — Live Non-Invertible Gateway** | Open (`https://api.pointreyessound.com`) | Live single-point `POST /v1/q-beck` ($N_{\mathrm{AO}} \le 104$) and `POST /v1/q-besc` ($N_{\mathrm{AO}} \le 60$, $n_{\mathrm{orb}} \le 8$) for manuscript benchmarks and arbitrary user molecules | Internal susceptibility heuristics, per-orbital $\omega_i$ vectors, and AO density matrices (`IN 202634135090`; `US 64/033,274`) |

---

## 2. Figure & Table Provenance Map

### FIG1: Collinear H3 Exchange Reaction & Generalized Pauli Polytope Distances (`cc-pVDZ`)
* **Data Artifacts:**
  * `data/h3_mep_data.npz` — 41-point MEP potential energy curves (`FCI`, `ROHF`, `UHF`, `QBE-SCF`, `Q-BECK`, `Q-BESC`)
  * `data/h3_mep_gpc_distances.{npz,json}` — Pure Borland–Dennis ($\|\mathbf{n}-\mathbf{p}\|_2$) and ensemble Pauli ($\|\mathbf{n}-\mathbf{e}\|_2$) distances
  * `data/h3_collinear_data.npz` — Collinear stretch & Borland–Dennis slack ($D_{\mathrm{BD}} \ge 0$)
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc`

### FIG2: Symmetric Square H4 (`D4h`) Dissociation & Mott Fractionalization (`cc-pVDZ`)
* **Data Artifacts:**
  * `data/h4_d4h_data.npz` — 25-point $D_{4h}$ dissociation curves (`FCI`, `RHF`, `UHF/QBE-SCF`, `Q-BECK`, `Q-BESC`)
  * `data/h4_d4h_mott_transition.{npz,json}` — Frontier natural occupations and configurational entropy $S_{\mathrm{config}}(R)$
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc`

### FIG3: Non-Adiabatic C2v Avoided Crossing in BeH2 (`6-31G`)
* **Data Artifacts:**
  * `data/fig7a_beh2_data.npz` — 90-point Purvis–Bartlett insertion PES (`CASCI(12,4)`, `QBE-SCF`, `Q-BECK`, `Q-BESC`)
  * `data/beh2_c2v_avoided_crossing_diagnostics.{npz,json}` — Spin-pure $S_0$ occupations ($3a_1, 1b_2$) and numerical energy gradients $\mathrm{d}E/\mathrm{d}x$
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc` (`singlet_s0_only: true`)

### FIG4: Symmetric Double Dissociation of H2O (`cc-pVDZ`)
* **Data Artifacts:**
  * `data/h2o_dissociation_data.npz` & `data/h2o_dissociation_data_dense.npz` — 73-point symmetric O–H cleavage curves
  * `data/h2o_dissociation_benchmark.json` — Equilibrium and stretched energies, virial ratios, and active-space references
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc`

### FIG5 & TABLE 1: N2 Triple-Bond Dissociation & Equilibrium Basis Hierarchy (`cc-pVDZ`–`aug-cc-pV5Z`)
* **Data Artifacts:**
  * `data/n2_casci_registers_study.{npz,json}` — Triple-bond dissociation curves across `Q-BECK`, `Q-BESC(6,6)`, `CASSCF(6,6)`, and `NEVPT2`
  * `data/n2_eq_table1_convergence.json` — Table 1 energies, commutator norms, virial ratios, timings, and cycle counts ($N_{\mathrm{AO}} = 28\text{--}254$)
  * `data/n2_virial_defect.npz` & `data/n2_eq_virial_basis_convergence.{npz,json}` — Basis-set virial defect convergence
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc` (public tier up to `aug-cc-pVTZ`, $N_{\mathrm{AO}} = 92$)

### FIG6: Singlet Diradical Isomers of Benzyne (`o-`, `m-`, `p-C6H4`, `cc-pVDZ`)
* **Data Artifacts:**
  * `data/benzyne_and_scaling_data.{npz,json}` — Adiabatic singlet isomer splittings ($\Delta E_{m\text{-}o}$, $\Delta E_{p\text{-}o}$) and frontier occupations
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` ($N_{\mathrm{AO}} = 104$)

### TABLE 2: 11-Molecule `MR-MGN-BE17` Homolytic Dissociation Benchmark (`5.0 Å`, `cc-pVDZ`)
* **Data Artifacts:**
  * `data/mr_mgn_be17_benchmark.json` — Block I (`QBE-SCF`, `Q-BECK`, `Q-BESC` vs. `CASSCF`) and Block II literature reference deviations
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` & `/v1/q-besc`

### FIG7: Computational Scaling & $\mathcal{O}(N_{\mathrm{AO}}^2)$ Memory Footprint ($N_{\mathrm{AO}} \in [15, 300]$)
* **Data Artifacts:**
  * `data/benzyne_and_scaling_data.{npz,json}` — 36-system wall-clock timings (`H10`–`H60`, `CH4`–`C12H26`, `N2` `DZ`–`a5Z`, `MR-MGN-BE17`) and 1-RDM vs. 2-RDM memory scaling
* **Offline Audit:** `verify_reproducibility.py --mode offline`
* **Live API Endpoint:** `POST https://api.pointreyessound.com/v1/q-beck` (public tier $N_{\mathrm{AO}} \le 104$)
