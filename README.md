# Reproducible Data & Verification Suite: Q-BESC & Q-BECK

[![arXiv:2611.17245](https://img.shields.io/badge/Preprint-arXiv%3A2611.17245-B31B1B.svg?style=flat-square)](https://arxiv.org/abs/2611.17245)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24149207.svg)](https://doi.org/10.5281/zenodo.24149207)
[![Gate-Oxide TCAD Demo](https://img.shields.io/badge/Live%20Workstation-pointreyessound.com%2Fdemo-2563eb.svg?style=flat-square)](https://www.pointreyessound.com/demo)
[![Phase-Space Cinema](https://img.shields.io/badge/Film%20%26%20Cinema-pointreyessound.com%2Fpreview-0d9488.svg?style=flat-square)](https://www.pointreyessound.com/preview)

![Q-BECK & Q-BESC Physics & Dataset Ontology](dataset_ontology.png)

**Title:** *Quantum Boltzmann Equation for Static Correlation with Cumulant Kernel Closure* (`arXiv:2611.17245`, *Under review, J. Chem. Theory Comput.*)  
**Author:** Romit Chakraborty ([Point Reyes Sound, Inc.](https://www.pointreyessound.com))  
**Companion Publications:**
- **Foundational Solver (`QBE-SCF`):** [*Quantum Boltzmann Equation Self-Consistent-Field for the Entropic Regularization of Mean-Field Singularities*](https://arxiv.org/abs/2608.14979) — ***Accepted, The Journal of Chemical Physics (2026, Special Collection on Emerging Investigators)*** ([GitHub Data](https://github.com/point-reyes-sound/p1_qbescf))
- **Periodic Crystalline Solids (`k-Q-BECK`):** [*Quantum Boltzmann Equation for Static Correlation in Crystalline Solids*](https://arxiv.org/abs/2612.03652) (`arXiv:2612.03652`, [GitHub Data](https://github.com/point-reyes-sound/kqbe-solid-state-data))
- **Interactive Workstation & Narrated Film:** [`pointreyessound.com/demo`](https://www.pointreyessound.com/demo) • [`pointreyessound.com/preview`](https://www.pointreyessound.com/preview)  
**Corporate Copyright:** Copyright © 2026 Point Reyes Sound, Inc.  
**Zenodo DOI:** [`10.5281/zenodo.24149207`](https://doi.org/10.5281/zenodo.24149207)  
**GitHub Repository:** [`https://github.com/point-reyes-sound/qbeck-static-correlation-data`](https://github.com/point-reyes-sound/qbeck-static-correlation-data) (`v1.0.0`)  
**Live Verification Gateway:** [`https://api.pointreyessound.com`](https://api.pointreyessound.com/docs) (`GET /v1/health`, `POST /v1/q-beck`, `POST /v1/q-besc`)  
**IP & Trade-Secret Notice:** The Q-BESC and Q-BECK solver kernels constitute proprietary trade secrets and patent-pending intellectual property of Point Reyes Sound, Inc. protected under Indian Convention Patent Application No. IN 202634135090 and U.S. Provisional Patent Application No. US 64/033,274.  
**Verification Scope:** This deposit provides macroscopic benchmark observables (total energies, virial ratios, natural occupation spectra, von Neumann entropies, and Borland–Dennis polytope distances), standalone figure-reproduction/verification scripts, the physics & dataset provenance map (`ONTOLOGY.md`), and the OpenAPI schema for live single-point verification. Raw atomic-orbital 1-RDM matrices and internal solver parameters/kernels are withheld to protect trade-secret IP.

---

## 1. Repository Layout

```text
qbeck-static-correlation-data/
├── .zenodo.json                           # Zenodo archival metadata (Point Reyes Sound, Inc.)
├── LICENSE                                # Corporate copyright & patent reservation (Point Reyes Sound, Inc.)
├── MANIFEST.sha256                        # Cryptographic SHA-256 digests of all datasets & OpenAPI schema
├── ONTOLOGY.md                            # Explicit physics & dataset provenance map (Figs. 1–7, Tables 1–2)
├── dataset_ontology.png                   # Visual physics & dataset knowledge graph
├── README.md                              # Documentation and reproduction guide
├── openapi.json                           # OpenAPI 3.1 schema for GET /v1/health, POST /v1/q-beck, POST /v1/q-besc
├── requirements.txt                       # Python dependencies (numpy, scipy, pyscf, httpx)
├── verify_reproducibility.py              # Unified standalone offline (PySCF) & live API (httpx) verifier
└── data/
    ├── h3_collinear_data.npz              # Collinear H3 stretch & Borland-Dennis audit (cc-pVDZ)
    ├── h3_mep_data.npz                    # H3 Jahn-Teller pseudorotation minimum-energy path (cc-pVDZ)
    ├── h3_mep_gpc_distances.{npz,json}    # H3 pure Borland-Dennis & ensemble Pauli polytope distances
    ├── h4_d4h_data.npz                    # H4 square D4h symmetric dissociation (cc-pVDZ)
    ├── h4_d4h_mott_transition.{npz,json}  # H4 configurational entropy & Mott fractionalization diagnostics
    ├── fig7a_beh2_data.npz                # BeH2 + H2 C2v insertion avoided crossing (6-31G)
    ├── beh2_c2v_avoided_crossing_diagnostics.{npz,json} # Symmetry-resolved 3a1/1b2 occupations & dE/dx
    ├── h2o_dissociation_data.npz          # Symmetric H2O double dissociation (cc-pVDZ)
    ├── h2o_dissociation_data_dense.npz    # Dense 73-point H2O double dissociation curve (cc-pVDZ)
    ├── h2o_dissociation_benchmark.json    # Complete H2O benchmark JSON table
    ├── n2_casci_registers_study.{npz,json}# N2 triple-bond dissociation across active spaces (cc-pVDZ)
    ├── n2_virial_defect.npz               # N2 quantum virial ratio -<V>/(2<T>) audit
    ├── n2_eq_table1_convergence.json      # N2 Dunning basis hierarchy (cc-pVDZ..aug-cc-pV5Z, Table 1)
    ├── n2_eq_virial_basis_convergence.{npz,json} # N2 basis-set virial convergence data
    ├── mr_mgn_be17_benchmark.json         # 11-molecule MR-MGN-BE17 strong-correlation benchmark
    └── benzyne_and_scaling_data.{npz,json}# Singlet o-, m-, p-C6H4 diradicals & 36-system O(N^3) scaling (N_AO<=300)
```

---

## 2. Offline PySCF Verification (`--mode offline`)

`verify_reproducibility.py --mode offline` runs completely offline using open-source `numpy`, `scipy`, and `pyscf` with zero proprietary solver dependencies. It validates:
1. **Cryptographic Integrity:** Verifies SHA-256 digests in `MANIFEST.sha256` and schema structure in `openapi.json`.
2. **Macroscopic Observable & Polytope Audit (`< 10^{-9}`):** Recomputes generalized Pauli polytope distances ($\|\mathbf{n} - \mathbf{p}\|_2$, $\|\mathbf{n} - \mathbf{e}\|_2$) and Borland–Dennis slack $D_{\mathrm{BD}} = \max(0, n_5 + n_6 - n_4) \ge 0$ for $\mathrm{H}_3$ from natural occupation spectra, and audits all 8 manuscript benchmark suites (trajectory curves, virial defects, isomer splittings, `MR-MGN-BE17` MUEs, and $\mathcal{O}(N_{\mathrm{AO}}^3)$ scaling metrics across $N_{\mathrm{AO}} \in [15, 300]$).

```bash
python verify_reproducibility.py --mode offline
```

---

## 3. Live FastAPI Gateway Verification (`--mode api`)

`verify_reproducibility.py --mode api` queries the live Point Reyes Sound Quantum Boltzmann Gateway (`https://api.pointreyessound.com`, documented in `openapi.json` and interactively at [`/docs`](https://api.pointreyessound.com/docs)) over HTTPS via `httpx` across the manuscript benchmark suites — and is open to arbitrary user molecules within the public research tier ($N_{\mathrm{AO}} \le 104$ for Q-BECK, $N_{\mathrm{AO}} \le 60$ for Q-BESC):

```bash
python verify_reproducibility.py --mode api --url https://api.pointreyessound.com
```

Pass `--extended` to include the largest Dunning basis expansions on $\mathrm{N}_2$ (`aug-cc-pVQZ` through `aug-cc-pV5Z`, $N_{\mathrm{AO}} \le 254$) and hydrogen chains up to $\mathrm{H}_{60}$ ($N_{\mathrm{AO}} = 300$), or `--mode both` to execute both offline and live API audits sequentially.

---

## 4. Citation

```bibtex
@dataset{chakraborty2026qbeck_data,
  author       = {Chakraborty, Romit},
  title        = {{Reproducible Data and Verification Suite for: Quantum Boltzmann Equation for Static Correlation with Cumulant Kernel Closure}},
  year         = {2026},
  publisher    = {Point Reyes Sound, Inc. / Zenodo},
  version      = {v1.0.0},
  doi          = {10.5281/zenodo.24149207},
  url          = {https://doi.org/10.5281/zenodo.24149207}
}
```
