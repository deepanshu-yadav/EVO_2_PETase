# Module 3: Structural Relaxation, Active-Site Architecture & Induced-Fit Docking

## Overview

Module 3 takes the **140 novel screened de novo PETase designs** generated in **Module 2** (`designs_exp3_screened_novel.faa`) and implements the structural validation, local energy relaxation, and reactive docking pipeline planned in `experiment_3_modular_plan.md`.

### Core Engineering Breakthroughs Over Experiment 2
1. **OpenMM Constrained Energy Minimization (AMBER14SB):**
   - In Experiment 2, static ESMFold rigid-receptor docking caused a **98.5% Near-Attack Conformation (NAC) false-negative rate** due to unminimized side-chain rotamers blocking catalytic Ser $O\gamma$.
   - Module 3 applies harmonic position restraints ($k = 10\text{ kcal/mol}\cdot\text{\AA}^2$) on all heavy backbone atoms ($N, C\alpha, C, O$), allowing side chains to resolve steric strain into physical minima while preserving fold geometry ($< 0.5\text{ \AA}$ backbone RMSD).
2. **Dual-Ligand Induced-Fit Docking:**
   - Docks both **2-HE(MHET)** (monomer intermediate) and **3PET** (trimeric PET chain representing the solid plastic surface interface).
   - Flexible active-site side chains centered on catalytic Ser $O\gamma$.
3. **Bürgi-Dunitz Trajectory Angle:**
   - Evaluates the physical attack trajectory angle $\theta = \angle(O\gamma \cdots C_{\text{ester}} = O_{\text{carbonyl}}) \in [95^\circ, 115^\circ]$.
4. **Disulfide Topology Audit:**
   - Scans for conserved C-terminal disulfides ($T_m > 70^\circ\text{C}$ cutinase determinants) and active-site disulfides (DS1/DS2).

---

## File Structure

```
module_3_structural_relaxation_and_docking/
├── exp3_module_3_structural_relaxation_and_docking.ipynb  # Primary Colab GPU/CPU notebook
├── mod_03_induced_fit_docking.py                         # Standalone Linux/HPC CLI runner
├── docking_relaxation_utils.py                           # Core biophysical algorithms & utilities
├── create_colab_notebook.py                              # Notebook generator script
├── README.md                                             # This guide & results summary
├── inputs/
│   ├── designs_exp3_screened_novel.faa                   # 140 novel de novo candidates from Module 2
│   └── contrastive_reranked_designs.tsv                  # Contrastive log-likelihood scores (Delta-LL)
└── module_3_results/
    ├── esmfold_plddt_summary.tsv                         # Tier 1 & Tier 2 ESMFold pLDDT evaluation (n = 140)
    ├── relaxation_results.tsv                            # OpenMM AMBER14SB backbone RMSD report (n = 139)
    ├── catalytic_triad_geometry_report.tsv               # 3D triad, oxyanion hole & groove audit (n = 139)
    ├── disulfide_topology_report.tsv                     # Cysteine pair & C-terminal disulfide audit (n = 139)
    ├── foldseek_vs_references.m8                         # Foldseek TM-score alignment vs 6EQE & 4EB0 (n = 139; synced to Drive)
    ├── smina_flexible_docking_results.tsv                # 2-HE(MHET) & gated 3PET docking metrics (n = 129)
    └── module_3_biophysical_summary.png                  # Multi-panel biophysical summary figure
```

> **Aggregated Cross-Module Report:** See [`../exp3_combined_results_report.ipynb`](../exp3_combined_results_report.ipynb) for the combined view across Modules 3, 4+5, and 6.

---

## Module 3 Results & Explainability Analysis

### Pipeline Funnel & Quantitative Outcomes

| Stage | Input | Passed | Summary Metrics (`module_3_results/`) |
| :--- | :---: | :---: | :--- |
| **Tier 1: Sequence Quality Gate** | 140 | **140 (100.0%)** | Lengths `242–298` aa (median `262`); motifs: `GHSMG` (113), `GWSMG` (19), `GWSWG` (2), 6 singletons |
| **Tier 2: ESMFold Folding (`pLDDT >= 80`)** | 140 | **139 (99.3%)** | Mean pLDDT `90.537` (median `91.585`, max `96.030`); 1 dropped (`petase_n064_T1.0_seq_38`, `40.87`) |
| **Tier 3: OpenMM Constrained Relaxation** | 139 | **139 (100.0%)** | Mean backbone RMSD `0.1162 Å` (range `0.095–0.163 Å`), confirming local side-chain relaxation without fold drift |
| **Tier 5: 3D Active-Site Pocket Audit** | 139 | **129 (92.8%)** | `135` seq triad intact; `134` 3D triad intact (median Ser–His `2.89 Å`, His–Asp `3.06 Å`); `132` oxyanion Tyr; `22` Trp159 groove; `131` Trp185 clamp; `129` complete pockets |
| **Tier 6a: Flexible Smina `2-HE(MHET)` Docking** | 129 | **129 (100.0%)** | Mean affinity `-5.149 kcal/mol` (median `-5.208`, best `-5.840`); `22 / 129` achieved `d_attack <= 3.5 Å` (min `3.11 Å`) |
| **Tier 6b: Gated Flexible Smina `3PET` Docking** | 129 | **70 (54.3%)** | `70` passed `2-HE` gating into `3PET` docking: mean affinity `-5.459 kcal/mol` (best `-7.081`); `24 / 70` achieved `d_attack <= 3.5 Å` |
| **Tier 7: Disulfide Topology Audit** | 139 | **131 (94.2%)** | `131 / 139` retain the C-terminal disulfide (`1` disulfide: 119, `2`: 13, `0`: 7) |

![Module 3 Biophysical Summary](module_3_results/module_3_biophysical_summary.png)

### Why Module 3 Results Are More Explainable
1. **Explicit Pocket-Completeness Filtering Before Docking:** Rather than running docking blindly on defective active sites, Module 3 audits the 3D catalytic triad, oxyanion hole, and substrate groove first (`catalytic_triad_geometry_report.tsv`). The `10 / 139` models with incomplete pockets (`4` missing sequence triad + `6` missing oxyanion/groove geometry, including high-stability outlier `petase_n032_T0.8_seq_37`) are cleanly separated before Smina runs (and Module 5's PDB re-audit further flags `2` borderline `His–Asp` distances at `3.25 Å` and `3.36 Å`, yielding `127` complete pockets in `ranked_exp3_candidates.tsv`).
2. **Calibrated Interpretation of Strict NAC (`0 / 129`) via Module 6 Benchmarks:** None of the `129` generated designs passed the simultaneous strict `is_nac` gate (`d_attack <= 3.5 Å` **and** Bürgi-Dunitz angle $\theta \in [95^\circ, 115^\circ]$). Module 6 benchmarked **6 gold-standard natural and engineered PETases** (`IsPETase`, `Fast-PETase`, `LCC`, `LCC-ICCG`, `PHL7`, `TfCut2`) through the exact same protocol and likewise observed **`0 / 6` passing that simultaneous `[95°, 115°]` Bürgi-Dunitz angle filter** (while `4 / 6` benchmarks and `100 / 127` Module 5 passers clear the coarse steric approach gate `2.2 <= d_attack <= 4.0 Å`). This confirms the simultaneous angle cutoff in Smina poses is a docking-pose geometry limitation rather than a defect in the generated designs—while continuous `min_attack_dist` (`22 / 129 <= 3.5 Å` on `2-HE`, `24 / 70 <= 3.5 Å` on `3PET`) and `combined_nac_score` provide clean separation (top-10 generated designs average `3.208 Å` vs. benchmark mean `4.470 Å`).
3. **Explainable Gating & Sentinel Values:** In `smina_flexible_docking_results.tsv`, the `59` candidates that did not pass the `2-HE(MHET)` gating step carry sentinel `3pet_affinity = 0.0` / `3pet_attack_dist = 99.0` (rather than unphysical fallback scores), and the `5` broken 3D triads in `catalytic_triad_geometry_report.tsv` carry `99.0 Å` sentinel distances.
4. **Fold Preservation Under Relaxation:** Every high-pLDDT model relaxed with `0.095–0.163 Å` backbone RMSD, guaranteeing that side-chain clashes were resolved locally while retaining the ESMFold fold.

### Top 10 Module 3 Candidates by `2-HE(MHET)` Flexible Docking Affinity

| Candidate ID | `2-HE` Affinity (kcal/mol) | `2-HE` Attack Dist ($\text{\AA}$) | `2-HE` BD Angle ($^\circ$) | `2-HE` NAC Score | `3PET` Affinity (kcal/mol) | `3PET` Attack Dist ($\text{\AA}$) | `3PET` NAC Score |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`petase_n008_T0.8_seq_40`** | **-5.840** | 3.75 | 45.85 | 0.645 | -5.893 | **3.13** | **1.000** |
| **`petase_n008_T0.8_seq_13`** | **-5.823** | **3.46** | 45.58 | 0.794 | -4.895 | **3.24** | **0.962** |
| **`petase_n016_T0.8_seq_19`** | **-5.669** | **3.46** | 49.87 | 0.794 | -5.025 | **3.28** | **0.926** |
| **`petase_n032_T0.8_seq_17`** | **-5.633** | 3.82 | 40.57 | 0.617 | *gated (0.0)* | *99.0* | *0.0* |
| **`petase_n008_T0.8_seq_37`** | **-5.617** | 4.80 | 163.68 | 0.385 | *gated (0.0)* | *99.0* | *0.0* |
| **`petase_n064_T0.8_seq_7`**  | **-5.576** | **3.43** | 49.23 | **0.813** | **-6.772** | 6.26 | 0.246 |
| **`petase_n016_T1.0_seq_38`** | **-5.551** | 3.61 | 44.10 | 0.709 | -5.729 | **3.30** | **0.909** |
| **`petase_n008_T0.8_seq_14`** | **-5.546** | 3.58 | 49.10 | 0.725 | -5.621 | 3.62 | 0.704 |
| **`petase_n008_T1.0_seq_31`** | **-5.541** | 3.52 | 50.26 | 0.758 | -5.718 | **3.24** | **0.962** |
| **`petase_n064_T1.0_seq_21`** | **-5.532** | 3.51 | 47.81 | 0.763 | -5.510 | 3.61 | 0.709 |

---

## Instructions for Google Colab Execution

Because ESMFold folding requires 16–24 GB GPU VRAM and structural tools (OpenMM, Foldseek, Smina) are optimized for Linux, run the pipeline on Google Colab:

1. **Open Google Colab:**
   - Go to [Google Colab](https://colab.research.google.com/).
   - Click **File > Upload notebook** and select `exp3_module_3_structural_relaxation_and_docking.ipynb`.
2. **Select GPU Accelerator:**
   - Go to **Runtime > Change runtime type**.
   - Select **T4**, **L4**, or **A100 GPU** and **High-RAM**.
3. **Upload Inputs or Mount Google Drive:**
   - If using Google Drive, place the `evo_2_try` repository in your Drive (`/content/drive/MyDrive/evo_2_try`), and Cell 1 will automatically link it.
   - Alternatively, upload `designs_exp3_screened_novel.faa` directly to the Colab files panel.
4. **Execute Cells Sequentially:**
   - **Cell 1–3:** Verifies GPU (`nvidia-smi`), installs OpenMM, Foldseek, Smina, RDKit, Meeko, and downloads reference structures (`6EQE` and `4EB0`).
   - **Cell 4–5 (ESMFold):** Folds all candidate sequences and generates PDB files in `esmfold_pdbs/`, evaluating mean pLDDT ($\ge 80.0$).
   - **Cell 6 (OpenMM):** Relaxes the PDBs into `relaxed_pdbs/` resolving side-chain rotamers.
   - **Cell 7–8 (Foldseek & Active Site):** Evaluates TM-scores, catalytic triad distances (Ser-His, His-Asp), oxyanion donor, and substrate clamp.
   - **Cell 9–10 (Smina Docking):** Performs flexible docking with 2-HE(MHET) and 3PET, computing attack distances and Bürgi-Dunitz angles.
   - **Cell 11–13 (Export):** Automatically creates `esmfold_pdbs.zip` and `relaxed_pdbs.zip` for instant download back to your local workspace, and syncs all TSV reports to Google Drive.
