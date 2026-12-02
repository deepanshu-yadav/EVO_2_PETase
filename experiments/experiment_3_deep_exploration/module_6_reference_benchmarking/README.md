# Module 6: Gold-Standard Reference Enzyme Benchmarking (Modules 3 + 4 + 5)

Standalone, end-to-end Colab notebook evaluating the **6 canonical PETase/cutinase reference standards (Panel F)** through the complete **Module 3 + Module 4 + Module 5** pipeline (including **EvoEF2** folding stability, **NetSolP-1.0 (`ESM12`)** solubility, and **CamSol 3D** surface-corrected solubility) for direct apples-to-apples benchmarking against the Evo 2 generated cohort.

> **Aggregated Cross-Module Report:** See [`../exp3_combined_results_report.ipynb`](../exp3_combined_results_report.ipynb) for the combined report across Modules 3, 4+5, and 6.

---

## Reference Enzymes Evaluated

1. `003_LCC` — Wild-type leaf-branch compost cutinase ($T_m = 71.0^\circ\text{C}$)
2. `002_TfCut2` — Wild-type *Thermobifida fusca* cutinase TfCut2 ($T_m = 71.0^\circ\text{C}$)
3. `004_PHL7` — Wild-type PHL7 ($T_m = 79.0^\circ\text{C}$)
4. `001_IsPETase_FastPETase` — Fast-PETase (`S121E/D186H/R224Q/N233K/R280A`, $T_m = 56.0^\circ\text{C}$)
5. `003_LCC_ICCG` — LCC-ICCG (`Y127G/D238C/F243I/S283C`, $T_m = 94.0^\circ\text{C}$)
6. `001_IsPETase` — Wild-type *Ideonella sakaiensis* PETase ($T_m = 48.0^\circ\text{C}$)

---

## Benchmark Master Results (`benchmark_results/benchmark_master_table.tsv`)

All `6 / 6` benchmarks passed the updated 6-gate Module 5 Stage-1 filter (`pLDDT >= 80`, `SeqTriad`, `241 <= L <= 306`, `NetSolP >= 0.30`, `active_site_complete`, `combined_affinity < 0`) and were projected onto the `127`-passer generated cohort's Stage-2 Z-score space:

| Benchmark ID | Label | $T_{m,\text{exp}}$ ($^\circ\text{C}$) | pLDDT | Foldseek `tm_ref` | Combined $\Delta G$ (kcal/mol) | Min Attack Dist ($\text{\AA}$) | Coarse Steric (`d <= 4.0`) | Cleft HP SASA ($\text{\AA}^2$) | EvoEF2 `stability_score` (kcal/mol/res) | NetSolP `solubility_score` | Projected Heuristic Fitness |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`003_LCC`** | LCC (WT) | 71.0 | **95.53** | 0.9963 | -5.018 | **3.34** | True | 358.59 | **5.5663** | 0.3993 | **+0.7333** |
| **`002_TfCut2`** | TfCut2 (WT) | 71.0 | 94.02 | 0.9839 | **-5.487** | 3.58 | True | 359.50 | 5.4663 | 0.4716 | +0.7097 |
| **`004_PHL7`** | PHL7 (WT) | 79.0 | 94.65 | 0.9749 | -5.255 | 3.42 | True | **367.52** | 5.3735 | **0.5039** | +0.6976 |
| **`001_IsPETase_FastPETase`** | Fast-PETase (5-mut) | 56.0 | 94.76 | **0.9968** | -5.039 | 6.21 | False | 321.77 | 5.3100 | 0.4606 | +0.0896 |
| **`003_LCC_ICCG`** | LCC-ICCG (4-mut) | **94.0** | 94.72 | 0.9928 | -4.431 | 3.77 | True | 269.46 | 5.5437 | 0.3575 | +0.0205 |
| **`001_IsPETase`** | IsPETase (WT) | 48.0 | 93.07 | 0.9937 | -4.390 | 6.50 | False | 327.41 | 5.2629 | 0.4600 | -0.4266 |

---

## Head-to-Head vs. Generated Cohort (`benchmark_results/benchmark_vs_generated_comparison.tsv`)

| Metric | Benchmark Mean (6) | Benchmark Best | Generated Mean (127 Passers) | Generated Top-10 Mean |
| :--- | :---: | :---: | :---: | :---: |
| **`mean_plddt`** | 94.458 | 95.530 | 91.143 | 94.211 |
| **`tm_ref`** | 0.990 | 0.997 | 0.850 *(silent fallback; pending Colab re-run)* | 0.850 *(silent fallback)* |
| **`combined_affinity` (kcal/mol)** | -4.937 | -5.487 | -5.193 | -5.950 |
| **`min_attack_dist` ($\text{\AA}$)** | 4.470 | 3.340 | 3.997 | 3.208 |
| **`combined_nac_score`** | 0.505 | 0.807 | 0.493 | 0.868 |
| **`cleft_hydrophobic_sasa` ($\text{\AA}^2$)** | 334.042 | 367.520 | 385.433 | 478.185 |
| **`stability_score` (`-EvoEF2/res`, kcal/mol/res)** | 5.420 | **5.566** | 5.037 | 5.322 |
| **`solubility_score` (NetSolP-1.0)** | 0.442 | 0.504 | 0.515 | 0.627 |
| **`fitness_score` (Internal Z-score)** | 0.304 | 0.733 (`003_LCC`) | 0.000 | 0.766 |

![Module 6 Benchmark Comparison](benchmark_results/module_6_benchmark_comparison.png)

### Key Takeaways & Methodological Caveats
- **Raw EvoEF2 Stability — Mesophilic Ceiling & Disulfide Blindness:** Raw EvoEF2 (`-energy/res` in kcal/mol/res) cleanly separates thermophilic cutinases (`003_LCC = 5.5663`, `003_LCC_ICCG = 5.5437`, `002_TfCut2 = 5.4663`, `004_PHL7 = 5.3735`) from mesophilic scaffolds (`Fast-PETase = 5.3100`, `IsPETase = 5.2629`). However, the generated cohort sits at a predominantly mesophilic ceiling (cohort mean `5.037`, top-10 mean `5.322` near `Fast-PETase`, and `#1` overall `5.3458` below `PHL7`), showing Evo 2 ICL interpolates toward mesophilic stability. Furthermore, EvoEF2 is blind to covalent disulfide unfolded-state entropic stabilization (`LCC-ICCG` $T_m = 94^\circ\text{C}$ scores `5.5437` < `WT LCC` $T_m = 71^\circ\text{C}$ at `5.5663`). The unvalidated two-point linear `predicted_tm` (°C) conversion has been removed from the pipelines and reporting.
- **Smina Parity & Goodhart's Law Caveat:** Enforcing identical Module 3 Smina flags still places `003_LCC_ICCG` `5th / 6` (`fitness = +0.0205`) because Smina produces a poor `3PET` pose (`d = 5.09 Å`, `aff = -4.10`) and it has the smallest cleft SASA (`269.46 Å²`), while `001_IsPETase` (`6.50 Å`) and `001_IsPETase_FastPETase` (`6.21 Å`) fail the `2-HE` coarse steric gate and are excluded from `3PET`. We therefore frame the weighted Z-score (`0.20` affinity, `0.15` NAC, `0.10` cleft SASA) strictly as an internal triage heuristic subject to Goodhart's Law—not evidence that generated leads outperform engineered benchmarks like `LCC-ICCG`.
- **Silent `tm_ref = 0.850` Fallback Pending Colab Re-Run:** In the currently checked-in TSVs, `foldseek_vs_references.m8` was absent, fixing `tm_ref = 0.850` (`std = 0.0`) across all 140 designs and zeroing `0.20 * Z(TM_ref)` in both Module 5 and Module 6 projected fitness. Modules 3, 5, and 6 Colab notebooks have now been patched to sync/compute `.m8` and error if constant; re-run Modules 5 and 6 in Colab to refresh `benchmark_master_table.tsv` and `benchmark_vs_generated_comparison.tsv`.
- **NetSolP-1.0 (`>= 0.30`) Developability Sanity Check & NAC Calibration:** Because `LCC-ICCG` scores `0.3575`, setting `>= 0.30` passes `140 / 140` generated designs (`mean = 0.516`)—so NetSolP acts as a non-selective baseline developability sanity check (`100%` match/exceed `LCC-ICCG`). Meanwhile, `4 / 6` benchmarks pass `2.2 <= d_attack <= 4.0 Å` (`coarse_steric_pass` on `2-HE`) vs `0 / 6` on simultaneous `[95°, 115°]` angles.

---

## Files
- `exp3_module_6_reference_benchmarking.ipynb` — Complete runnable Colab notebook (GPU or CPU).
- `exp3_module_6_stability_solubility_pilot.ipynb` — 6-benchmark pilot calibration for EvoEF2, NetSolP-1.0, and CamSol 3D.
- `create_colab_notebook.py` / `create_pilot_notebook.py` — Generator scripts for the notebooks.
- `benchmark_results/` — Pre-computed TSV/CSV tables (`benchmark_master_table.tsv`, `benchmark_vs_generated_comparison.tsv`, `benchmark_netsolp_predictions.csv`, etc.) and `module_6_benchmark_comparison.png`.
