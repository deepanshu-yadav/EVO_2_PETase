# Experiment 3 — Technical & 48-Target Wet-Lab Panel Report

**Evo 2 Genomic In-Context Learning for Novel PETase Discovery: Pipeline Verification, All-Atom Physics Audit, Benchmark Calibration, and 48-Target Wet-Lab Panel Design**

- **Master Repository README:** [`../../README.md`](../../README.md)
- **Aggregated Notebook Report:** [`exp3_combined_results_report.ipynb`](exp3_combined_results_report.ipynb)
- **Wet-Lab Target Table (TSV):** [`module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv`](module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv)
- **Wet-Lab Target Sequences (FASTA):** [`module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa`](module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa)
- **Full Ranked Cohort (140 Designs):** [`module_5_triage_and_panel/module_5_results/ranked_exp3_candidates.tsv`](module_5_triage_and_panel/module_5_results/ranked_exp3_candidates.tsv)
- **Benchmark Master Table (6 Standards):** [`module_6_reference_benchmarking/benchmark_results/benchmark_master_table.tsv`](module_6_reference_benchmarking/benchmark_results/benchmark_master_table.tsv)

---

## Executive Summary

Prompting **Evo 2 (7B)** with a curated PETase/cutinase genomic context—without parameter fine-tuning, structural backbone conditioning, or inverse folding—generates structurally coherent, pocket-intact novel PETase scaffolds (**99.3% ESMFold folding at $\text{pLDDT} \ge 80$**; **90.7% passing all six Stage-1 structural, catalytic, and solubility gates**).

All-atom physics auditing (**EvoEF2**) reveals a **mesophilic stability ceiling** (`5.037 kcal/mol/res` cohort mean), positioning Evo 2 ICL as a novel scaffold generator to be paired with downstream structure-guided thermostabilization (e.g., ThermoMPNN, ProteinMPNN, or rational disulfide engineering) for industrial PET depolymerization ($> 70^\circ\text{C}$). Calibration against six canonical PETase benchmarks exposed systematic biases in static docking (**Smina**), cleft SASA weighting, and empirical force-field disulfide scoring, informing a rigorously controlled **48-target experimental validation panel** ([`wetlab_panel_exp3_48targets.tsv`](module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv)).

---

## 1. Pipeline Verification & Audit Resolution

A comprehensive technical audit across **Modules 4, 5, and 6** verified that the computational evaluation pipeline and aggregated reporting are internally consistent and scientifically sound. Three key methodological refinements were implemented and verified:

1. **Activation of Structural Reference Scoring ($Z(\text{TM}_{\text{ref}})$):** Module 5 automatically ingested [`foldseek_vs_references.m8`](module_5_triage_and_panel/module_5_results/foldseek_vs_references.m8) against crystal standards `6EQE` and `4EB0`, yielding a mean Foldseek TM-score of **$0.9633 \pm 0.0119$** across Stage-1 passers and enforcing a non-zero variance assertion. Restoring this `20%` weight in the Stage-2 composite Z-score corrected the benchmark hierarchy: wild-type **`003_LCC`** rose to **`+1.2792`**, outscoring all 127 generated designs (top generated design: **`petase_n064_T0.8_seq_38`** at **`+1.2041`**), with the 6-benchmark mean (**`+0.734`**) cleanly exceeding the generated cohort mean (**`0.000`**).
2. **Removal of Unvalidated Linear $T_m$ Extrapolation:** The unvalidated 2-point linear `predicted_tm` ($^\circ\text{C}$) fit was removed from Modules 4, 5, and 6. Stability is now reported directly as raw all-atom physics-based **EvoEF2 stability** (`-energy/res` in `kcal/mol/res`).
3. **Transparent Methodological Framing:** The mesophilic stability ceiling, EvoEF2 disulfide blindness, static docking Goodhart's Law risk, and NetSolP-1.0's role as a non-selective developability sanity check are explicitly documented. A single ESMFold failure (`petase_n064_T1.0_seq_38`, `pLDDT = 40.87`) lacked a relaxed PDB and was eliminated in Stage 1, with zero effect on Module 5 or Module 6 rankings.

---

## 2. Generation & Screening Funnel

Starting from **140** Evo 2 ICL-generated sequences, the pipeline applies sequential ESMFold structural folding, OpenMM AMBER14SB constrained side-chain relaxation (`0.1162 Å` mean backbone RMSD, range `0.095–0.163 Å`), six Stage-1 viability gates (structural fidelity, catalytic geometry, and solubility), Stage-2 composite Z-score ranking calibrated against six natural/engineered standards, and stratified selection into the **48-target wet-lab panel**:

```
Evo 2 ICL (140 Generated Sequences)
  └──▶ ESMFold (139 / 140 Folded, 99.3%, pLDDT >= 80, mean = 90.54)
        └──▶ OpenMM AMBER14SB Relaxation (139 / 139, mean RMSD = 0.1162 Å)
              └──▶ Stage-1 Gates (127 / 140 Passed, 90.7%, TM = 0.963 ± 0.012)
                    └──▶ Stage-2 Audit (Z-Score + 6 Canonical Benchmarks)
                          └──▶ Wet-Lab Panel (48 Targets: Panels A–F)
```

| Pipeline Metric | Observed Value | Scope / Reference |
| :--- | :---: | :--- |
| **ESMFold Structural Folding ($\text{pLDDT} \ge 80$)** | `139 / 140` (`99.3%`) | Full generated cohort; mean `pLDDT = 90.54` (`90.537`) |
| **OpenMM Constrained Relaxation** | `139 / 139` (`100.0%`) | Mean backbone RMSD `0.1162 Å` (`0.095–0.163 Å`) |
| **Stage-1 Multi-Gate Pass Rate (6 Gates)** | `127 / 140` (`90.7%`) | `pLDDT >= 80`, `SeqTriad`, `241 <= L <= 306`, `NetSolP >= 0.30`, `active_site_complete`, `combined_affinity < 0` |
| **Foldseek TM-score vs. Crystal Standards** | `0.9633 ± 0.0119` | Stage-1 passers vs. `6EQE` and `4EB0` |
| **C-Terminal Disulfide Conservation** | `94.2%` (`131 / 139`) | Folded structures (Module 3 disulfide audit) |
| **NetSolP-1.0 *E. coli* Solubility Baseline** | `140 / 140` (`100%`) | Cohort mean `0.516` vs. `LCC-ICCG` baseline `0.3575` |
| **Stage-2 Composite Z-Score (Benchmarks vs. Cohort)** | `+0.734` vs. `0.000` | `003_LCC`: `+1.2792`; Top generated: `+1.2041` |

![Module 4 & 5 Triage Summary](module_5_triage_and_panel/module_5_results/module_4_5_triage_summary.png)

---

## 3. All-Atom Stability Ceiling & Benchmark Calibration

Evaluating all relaxed structures with **EvoEF2** (`-energy/res` in `kcal/mol/res`) reveals that raw Evo 2 ICL generation interpolates toward mesophilic-to-moderate packing stability:

| Cohort / Benchmark | EvoEF2 `stability_score` (`kcal/mol/res`) | Notes / Experimental $T_m$ |
| :--- | :---: | :--- |
| **Generated Cohort Mean (139 folded / 127 passers)** | `5.037` | Predominantly mesophilic packing stability |
| **Top-10 Generated (by Fitness Score)** | `5.076` | Top design `petase_n064_T0.8_seq_38 = 5.3458` |
| **`001_IsPETase` (WT)** | `5.263` (`5.2629`) | Mesophilic benchmark ($T_m = 48.0^\circ\text{C}$) |
| **`001_IsPETase_FastPETase` (5-mut)** | `5.310` (`5.3100`) | Engineered mesophilic benchmark ($T_m = 56.0^\circ\text{C}$) |
| **Top-10 Generated (by EvoEF2 Stability)** | `5.322` | Clusters near mesophilic `Fast-PETase` |
| **`004_PHL7` (WT)** | `5.374` (`5.3735`) | Thermophilic cutinase ($T_m = 79.0^\circ\text{C}$) |
| **`002_TfCut2` (WT)** | `5.466` (`5.4663`) | Thermophilic cutinase ($T_m = 71.0^\circ\text{C}$) |
| **`003_LCC_ICCG` (4-mut)** | `5.544` (`5.5437`) | Engineered thermophilic cutinase ($T_m = 94.0^\circ\text{C}$) |
| **`003_LCC` (WT)** | **`5.566`** (`5.5663`) | Thermophilic cutinase ($T_m = 71.0^\circ\text{C}$) |

Consequently, Evo 2 ICL is best positioned as a **novel scaffold generator** to be paired with downstream structure-guided thermostabilization (such as ThermoMPNN, ProteinMPNN, or rational disulfide engineering) to reach industrial PET-depolymerization temperatures ($> 70^\circ\text{C}$).

![Module 6 Benchmark Comparison](module_6_reference_benchmarking/benchmark_results/module_6_benchmark_comparison.png)

---

## 4. Methodological Audit of In Silico Screening Proxies

Running the six canonical reference enzymes through the identical pipeline (Module 6) uncovered three systematic biases in standard computational screening proxies:

| Screening Proxy | Observed Benchmark Anomaly | Root Cause & Design Implication |
| :--- | :--- | :--- |
| **EvoEF2 All-Atom Force Field** | Scores `LCC-ICCG` ($T_m = 94^\circ\text{C}$, `5.5437`) *below* `WT LCC` ($T_m = 71^\circ\text{C}$, `5.5663`). | Empirical force fields capture local enthalpic packing well but are blind to unfolded-state entropic stabilization from engineered covalent disulfides (`D238C/S283C`). |
| **Static Smina Docking & Cleft SASA** | `0 / 129` generated and `0 / 6` natural benchmarks pass simultaneous Bürgi-Dunitz angle (`[95°, 115°]`) + distance (`<= 3.5 Å`) cutoffs; `IsPETase` (`6.50 Å`) and `Fast-PETase` (`6.21 Å`) fail the coarse steric gate (`d <= 4.0 Å`); `LCC-ICCG` ranks `5th / 6` (`+0.4889`) due to a tighter cleft (`269.46 Å²`) and poor `3PET` pose (`d = 5.09 Å`). | Heavy weighting of static docking affinity (`0.20`), NAC (`0.15`), and cleft SASA (`0.10`) in composite Z-scores risks **Goodhart's Law** unless calibrated directly against known active standards. |
| **NetSolP-1.0 (`ESM12`) Solubility** | `140 / 140` generated designs (mean `0.516`) meet or exceed `LCC-ICCG`'s baseline (`0.3575`). | Expression/solubility is not a bottleneck for Evo 2 ICL scaffolds; NetSolP-1.0 functions as a non-selective **developability sanity check**. |

---

## 5. Experimental Validation: 48-Target Wet-Lab Panel

To rigorously test both whether Evo 2 ICL scaffolds are catalytically active on PET and whether the Stage-2 composite Z-score genuinely enriches for activity over unranked gate-passers, the **48-target wet-lab panel** ([`wetlab_panel_exp3_48targets.tsv`](module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv) | [`wetlab_panel_exp3_48targets.faa`](module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa)) is stratified into six functional groups:

| Panel | Category | Count | Experimental Role |
| :---: | :--- | :---: | :--- |
| **Panel A** | `A_structural_lead` (Top Structural Leads) | **12** | Highest Stage-2 composite Z-score generated designs clearing the coarse steric gate (`d <= 4.0 Å`), led by `petase_n064_T0.8_seq_38` (`+1.2041`). |
| **Panel B** | `B_deep_novelty` (Deep-Novelty Farthest-Point) | **12** | Maximally diverse Stage-1 passers (`55.2%–64.3%` max pool identity) testing catalytic retention across distant sequence space. |
| **Panel C** | `C_ispetase_groove_rescue` (`Trp159` Groove Rescues) | **8** | Targeted substrate-binding groove variants carrying `Trp159` evaluating *Is*PETase-like aromatic cleft geometry. |
| **Panel D** | `D_random_control` (Random Gate-Passers) | **6** | Unranked Stage-1 passers (`seed=42`) serving as a calibration control for Stage-2 Z-score enrichment. |
| **Panel E** | `E_catalytic_ko_S_to_A` (Catalytic `Ser -> Ala` Knockouts) | **4** | Active-site nucleophile knockouts of the top 4 Panel A leads serving as strict negative activity controls. |
| **Panel F** | `F_natural_standard` (Canonical Benchmark Standards) | **6** | Reference standards (`003_LCC`, `003_LCC_ICCG`, `004_PHL7`, `002_TfCut2`, `001_IsPETase`, `001_IsPETase_FastPETase`). |
| **Total** | **Controlled Experimental Panel** | **48** | **Controlled evaluation of scaffold activity, novelty, and computational ranking fidelity.** |

---

### Panel A: Top Structural Leads (`A_structural_lead`, n = 12)

| ID | Len | pLDDT | `tm_ref` | Max %ID | Combined $\Delta G$ (kcal/mol) | Min Attack Dist ($\text{\AA}$) | EvoEF2 Stability | NetSolP | Fitness | Selection Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `petase_n064_T0.8_seq_38` | 261 | 93.78 | 0.9722 | 79.8 | -6.042 | 3.66 | 5.3458 | 0.5029 | **1.2041** | Top fitness + coarse d<=4.0A |
| `petase_n064_T1.0_seq_3` | 265 | 92.88 | 0.9673 | 73.8 | -6.076 | **3.13** | 5.2003 | 0.5062 | **1.1196** | Top fitness + coarse d<=4.0A |
| `petase_n016_T0.8_seq_34` | 265 | 91.42 | 0.9755 | 73.7 | **-6.212** | 3.67 | 5.0202 | 0.5199 | **0.9574** | Top fitness + coarse d<=4.0A |
| `petase_n008_T0.8_seq_34` | 279 | **96.03** | 0.9731 | 82.1 | -5.322 | 3.57 | 4.7928 | 0.5811 | 0.8785 | Top fitness + coarse d<=4.0A |
| `petase_n064_T1.0_seq_7` | 262 | 93.19 | **0.9831** | 70.4 | -5.620 | 3.68 | 5.1768 | 0.5588 | 0.8177 | Top fitness + coarse d<=4.0A |
| `petase_n008_T1.0_seq_31` | 279 | 93.27 | 0.9680 | 69.6 | -5.629 | 3.24 | 4.8337 | 0.6030 | 0.7818 | Top fitness + coarse d<=4.0A |
| `petase_n032_T1.0_seq_18` | 274 | 93.34 | 0.9700 | **60.7** | -5.609 | 3.41 | 4.7564 | 0.5818 | 0.7056 | Top fitness + coarse d<=4.0A |
| `petase_n032_T1.0_seq_29` | 264 | 92.79 | 0.9655 | 60.8 | -5.653 | 3.26 | 5.1142 | **0.6253** | 0.7014 | Top fitness + coarse d<=4.0A |
| `petase_n032_T0.8_seq_4` | 262 | 93.13 | 0.9711 | 65.2 | -5.171 | 3.53 | **5.3707** | 0.4442 | 0.6761 | Top fitness + coarse d<=4.0A |
| `petase_n008_T0.8_seq_40` | 247 | 91.62 | 0.9562 | 68.7 | -5.867 | **3.13** | 5.1500 | 0.4912 | 0.6471 | Top fitness + coarse d<=4.0A |
| `petase_n064_T1.0_seq_9` | 270 | 94.11 | 0.9761 | 79.8 | -5.260 | 3.51 | 5.0361 | 0.5981 | 0.6132 | Top fitness + coarse d<=4.0A |
| `petase_n064_T0.8_seq_40` | 260 | 93.03 | 0.9745 | 67.0 | -5.383 | 3.40 | 5.1132 | 0.5877 | 0.6056 | Top fitness + coarse d<=4.0A |

### Panel B: Deep-Novelty Farthest-Point (`B_deep_novelty`, n = 12)

| ID | Len | pLDDT | `tm_ref` | Max %ID | Combined $\Delta G$ (kcal/mol) | Min Attack Dist ($\text{\AA}$) | EvoEF2 Stability | NetSolP | Fitness | Selection Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `petase_n032_T1.0_seq_32` | 264 | 89.81 | 0.9573 | **55.2** | -5.411 | 3.40 | 4.8741 | 0.4531 | -0.2582 | FPS novelty (50-65% PID) |
| `petase_n032_T1.0_seq_28` | 246 | 86.35 | 0.9520 | 61.5 | -5.472 | 3.86 | 4.6580 | 0.4966 | -0.7831 | FPS novelty (50-65% PID) |
| `petase_n016_T1.0_seq_24` | 260 | 91.59 | 0.9623 | 59.4 | -5.101 | 5.96 | 5.1933 | 0.6219 | -0.1317 | FPS novelty (50-65% PID) |
| `petase_n064_T1.0_seq_28` | 244 | 80.00 | 0.9381 | 60.9 | -4.483 | 5.49 | 4.7206 | 0.4499 | -2.3326 | FPS novelty (50-65% PID) |
| `petase_n016_T1.0_seq_38` | 270 | 89.77 | 0.9538 | 56.7 | -5.640 | 3.30 | 4.8898 | 0.5358 | -0.0064 | FPS novelty (50-65% PID) |
| `petase_n016_T1.0_seq_12` | 277 | 89.68 | 0.9691 | 63.5 | -4.841 | 3.92 | 5.0569 | 0.5301 | -0.3249 | FPS novelty (50-65% PID) |
| `petase_n064_T1.0_seq_4` | 278 | 90.01 | 0.9514 | 58.7 | -4.850 | 3.66 | 4.5864 | 0.5422 | -0.8773 | FPS novelty (50-65% PID) |
| `petase_n032_T1.0_seq_10` | 279 | 82.84 | 0.9297 | 62.5 | -5.433 | 3.75 | 4.6811 | 0.4141 | -1.4973 | FPS novelty (50-65% PID) |
| `petase_n064_T1.0_seq_40` | 260 | 90.68 | 0.9492 | 62.0 | -4.972 | 3.57 | 4.8061 | 0.5842 | -0.4768 | FPS novelty (50-65% PID) |
| `petase_n032_T0.8_seq_10` | 281 | 86.55 | 0.9501 | 63.2 | -5.034 | 3.47 | 4.2580 | 0.4739 | -1.0157 | FPS novelty (50-65% PID) |
| `petase_n016_T1.0_seq_1` | 280 | 89.86 | 0.9511 | 64.3 | -5.043 | 4.02 | 4.6902 | 0.5954 | -0.7317 | FPS novelty (50-65% PID) |
| `petase_n064_T1.0_seq_11` | 272 | 84.20 | 0.9670 | 64.2 | -5.929 | 3.38 | 4.5590 | 0.4551 | -0.3103 | FPS novelty (50-65% PID) |

### Panel C: `Trp159` Groove Rescues (`C_ispetase_groove_rescue`, n = 8)

| ID | Len | pLDDT | `tm_ref` | Max %ID | Combined $\Delta G$ (kcal/mol) | Min Attack Dist ($\text{\AA}$) | EvoEF2 Stability | NetSolP | Fitness | Selection Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `petase_n064_T0.8_seq_20` | 254 | 90.70 | 0.9437 | 73.5 | -4.551 | 6.33 | 5.3675 | 0.4463 | -0.8495 | Trp159 groove + EvoEF2>=Fast-PETase |
| `petase_n032_T0.8_seq_17` | 267 | 92.75 | 0.9706 | 64.2 | -5.633 | 3.82 | 5.1922 | 0.4733 | 0.5471 | Trp159 groove + triad |
| `petase_n064_T0.8_seq_11` | 260 | 91.90 | 0.9776 | 68.7 | -5.111 | 3.39 | 5.2447 | 0.4789 | 0.5424 | Trp159 groove + triad |
| `petase_n064_T0.8_seq_7` | 264 | 93.21 | 0.9543 | 64.5 | -6.174 | 3.43 | 4.9791 | 0.5618 | 0.5361 | Trp159 groove + triad |
| `petase_n016_T0.8_seq_37` | 276 | 92.89 | 0.9739 | 75.0 | -5.511 | 3.52 | 5.1376 | 0.5274 | 0.3570 | Trp159 groove + triad |
| `petase_n008_T0.8_seq_26` | 256 | 93.22 | 0.9644 | 78.4 | -5.052 | 3.47 | 5.2034 | 0.5305 | 0.3457 | Trp159 groove + triad |
| `petase_n008_T0.8_seq_13` | 276 | 91.39 | 0.9571 | 76.2 | -5.359 | 3.24 | 4.9059 | 0.5124 | 0.3451 | Trp159 groove + triad |
| `petase_n064_T1.0_seq_27` | 257 | 92.26 | 0.9544 | 71.1 | -5.464 | 3.57 | 4.8860 | 0.4980 | 0.3149 | Trp159 groove + triad |

### Panel D: Random Gate-Passers (`D_random_control`, n = 6)

| ID | Len | pLDDT | `tm_ref` | Max %ID | Combined $\Delta G$ (kcal/mol) | Min Attack Dist ($\text{\AA}$) | EvoEF2 Stability | NetSolP | Fitness | Selection Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `petase_n064_T0.8_seq_6` | 264 | 91.06 | 0.9629 | 64.1 | -4.952 | 3.56 | 5.2283 | 0.4967 | -0.1809 | Uniform random gate-passer (seed=42) |
| `petase_n032_T0.8_seq_36` | 266 | 92.51 | 0.9741 | 78.9 | -4.915 | 3.56 | 5.0227 | 0.4657 | 0.2870 | Uniform random gate-passer (seed=42) |
| `petase_n064_T1.0_seq_22` | 259 | 90.66 | 0.9687 | 65.3 | -4.882 | 4.05 | 5.2033 | 0.5603 | -0.2230 | Uniform random gate-passer (seed=42) |
| `petase_n064_T1.0_seq_12` | 259 | 93.78 | 0.9590 | 68.9 | -4.504 | 4.54 | 4.9948 | 0.5249 | -0.2318 | Uniform random gate-passer (seed=42) |
| `petase_n016_T1.0_seq_35` | 278 | 92.93 | 0.9537 | 71.0 | -6.129 | 3.43 | 4.7602 | 0.5843 | 0.5860 | Uniform random gate-passer (seed=42) |
| `petase_n064_T1.0_seq_10` | 261 | 93.31 | 0.9752 | 70.3 | -4.999 | 3.62 | 5.2135 | 0.4562 | 0.2654 | Uniform random gate-passer (seed=42) |

### Panel E: Catalytic `Ser -> Ala` Knockouts (`E_catalytic_ko_S_to_A`, n = 4)

| ID | Len | Parent Scaffold pLDDT | Parent EvoEF2 Stability | Parent NetSolP | Selection Note |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `petase_n064_T0.8_seq_38_KO_S132A` | 261 | 93.78 | 5.3458 | 0.5029 | Catalytic knockout of `petase_n064_T0.8_seq_38` at `S132A` |
| `petase_n064_T1.0_seq_3_KO_S134A` | 265 | 92.88 | 5.2003 | 0.5062 | Catalytic knockout of `petase_n064_T1.0_seq_3` at `S134A` |
| `petase_n016_T0.8_seq_34_KO_S134A` | 265 | 91.42 | 5.0202 | 0.5199 | Catalytic knockout of `petase_n016_T0.8_seq_34` at `S134A` |
| `petase_n008_T0.8_seq_34_KO_S151A` | 279 | 96.03 | 4.7928 | 0.5811 | Catalytic knockout of `petase_n008_T0.8_seq_34` at `S151A` |

### Panel F: Canonical Benchmark Standards (`F_natural_standard`, n = 6, Module 6 Evaluated)

| ID | Label | Len | $T_{m,\text{exp}}$ ($^\circ\text{C}$) | pLDDT | `tm_ref` | Combined $\Delta G$ | Min Attack Dist ($\text{\AA}$) | EvoEF2 Stability | NetSolP | Projected Fitness |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `003_LCC` | LCC (WT) | 260 | 71.0 | 95.53 | 0.9963 | -5.018 | 3.34 | 5.5663 | 0.3993 | **+1.2792** |
| `002_TfCut2` | TfCut2 (WT) | 262 | 71.0 | 94.02 | 0.9839 | -5.487 | 3.58 | 5.4663 | 0.4716 | +1.0473 |
| `004_PHL7` | PHL7 (WT) | 260 | 79.0 | 94.65 | 0.9749 | -5.255 | 3.42 | 5.3735 | 0.5039 | +0.8856 |
| `001_IsPETase_FastPETase` | Fast-PETase (S121E/D186H/R224Q/N233K/R280A) | 264 | 56.0 | 94.76 | 0.9968 | -5.039 | 6.21 | 5.3100 | 0.4606 | +0.6362 |
| `003_LCC_ICCG` | LCC-ICCG (Y127G/D238C/F243I/S283C) | 260 | 94.0 | 94.72 | 0.9928 | -4.431 | 3.77 | 5.5437 | 0.3575 | +0.4889 |
| `001_IsPETase` | IsPETase (WT) | 264 | 48.0 | 93.07 | 0.9937 | -4.390 | 6.50 | 5.2629 | 0.4600 | +0.0690 |
