# Experiment 4: Refinement, Context-Scaling Saturation (`n=128`), Ablation & Boltz-2 Validation

Experiment 4 builds directly on [`experiment_3_deep_exploration`](../experiment_3_deep_exploration/WETLAB_REPORT.md) with extended context scaling (`n = 128`), a 4-arm prompt-composition ablation (`n = 64`), local audits on the Exp 3 cohort, and a **unified Boltz-2 + Modules 3–5 evaluation campaign** across all **199 novel designs** + **6 Panel F benchmarks** + **2 crystal controls (`6EQE`, `4EB0`)**.

> **Reproducible 3-Phase Pipeline Package:** See [`../../pipeline/README.md`](../../pipeline/README.md) for self-contained `prompt_engineering/`, `generation/`, and `evaluation/` phases with `inputs/`, `outputs/`, and dry-run instructions.

---

## Completed Modules & Outputs

1. **Module 1 & 2 — Context-Scaling Saturation (`n ∈ {8, 16, 32, 64, 128}`, `T = 0.8`) + Prompt Ablation (`n = 64`):**
   - Retires `T = 0.6` and `T = 1.0`; fixes `T = 0.8` (`top_k = 4`, `top_p = 0.92`).
   - Extends context depth to **`n = 128`** (100% coverage of all 81 70%-identity clusters before round-robin fill).
   - 4-arm ablation at `n = 64`: `curriculum` (`30` novel), `uniform_random` (`31`), `balanced_unordered` (`29`), `thermo_enriched` (`27`).
   - **Code & Outputs:** [`module_1_prompt_engineering/mod_01_stratified_prompts.py`](module_1_prompt_engineering/mod_01_stratified_prompts.py) | [`module_2_decoding_sweeps/exp4_module_2_decoding_and_scaling_sweeps.ipynb`](module_2_decoding_sweeps/exp4_module_2_decoding_and_scaling_sweeps.ipynb) | [`outputs/generated_continuations_grid.tsv`](outputs/generated_continuations_grid.tsv) | [`outputs/designs_exp4_screened_novel.faa`](outputs/designs_exp4_screened_novel.faa)

2. **Module 3 — Local Audits on Experiment 3 Cohort (`140` Designs):**
   - Stage-1 error taxonomy (`13/140` drops), 1,000-draw weight-perturbation sensitivity ($\rho = 0.9808$), and sequence length/indel audit.
   - **Report & Script:** [`module_3_local_audits/run_exp4_local_audits.py`](module_3_local_audits/run_exp4_local_audits.py) | [`module_3_local_audits/outputs/EXP4_LOCAL_AUDITS_REPORT.md`](module_3_local_audits/outputs/EXP4_LOCAL_AUDITS_REPORT.md)

3. **Module 4 — Orthogonal 3-Way Folding Benchmark (`30` Shortlist + `2` Crystals):**
   - Justified replacing ESMFold with **Boltz-2** (`6EQE` RMSD `0.742 Å`, `4EB0` `0.471 Å`, mean pLDDT `94.58`, ipTM `0.897`, ~7× faster than Chai-1).
   - **Outputs:** [`module_4_orthogonal_folding/outputs/side_by_side_comparison.tsv`](module_4_orthogonal_folding/outputs/side_by_side_comparison.tsv)

4. **Unified Boltz-2 + Modules 3–5 Evaluation (`207` Targets + `24` PET-Dimer Pass) — Completed:**
   - **Notebook:** [`exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb`](exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb) *(mirrored at [`../../pipeline/evaluation/evaluation.ipynb`](../../pipeline/evaluation/evaluation.ipynb))*
   - **Results Directory:** [`outputs/boltz2_m345_results/`](outputs/boltz2_m345_results/) (`20` tables + `2` summary plots)
   - **Plots:** [`exp4_boltz2_m345_summary.png`](outputs/boltz2_m345_results/plots/exp4_boltz2_m345_summary.png) | [`pet_interaction_heatmap.png`](outputs/boltz2_m345_results/plots/pet_interaction_heatmap.png)

   | Metric | Value | Notes |
   | :--- | :---: | :--- |
   | **Boltz-2 Folding (`pLDDT >= 80`)** | **`207 / 207` (`100%`)** | Novel mean `95.49`; passer mean `95.58`; benchmarks `97.68` |
   | **OpenMM AMBER14SB Relaxation** | **`207 / 207` (`100%`)** | Mean backbone RMSD `0.1005 Å` |
   | **Stage-1 Gate Pass Rate** | **`192 / 199` (`96.5%`)** | 6 gates incl. triad, length, NetSolP, docking |
   | **Foldseek `tm_ref` vs. `6EQE`/`4EB0`** | **`0.9677`** | Mean across 192 Stage-1 passers |
   | **EvoEF2 Stability (`-energy/res`)** | **`5.341`** vs. **`5.512`** | Passer mean vs. 6-benchmark mean |
   | **NetSolP-1.0 Solubility** | **`0.515`** | Passer mean |
   | **HE-Capped PET-Dimer Pass (Burgin 2024)** | **`24 / 24` (`100%`)** | Top 20 Module-5 winners + 4 benchmarks (`001_IsPETase`, `003_LCC`, `003_LCC_ICCG`, `004_PHL7`) |

   ### Ablation & Context-Scaling Verdict (`n = 64, T = 0.8`)
   - **Fitness / quality / stability:** *Null difference* — `curriculum` (`+0.134`) is statistically indistinguishable from `uniform_random` (`+0.141`, `p = 0.50`), `thermo_enriched` (`−0.053`, `p = 0.80`), and `balanced_unordered` (`−0.199`, `p = 0.31`).
   - **Novelty (`max_pid`):** *Significant win for diversity balancing* — `curriculum` (`68.8%`) is **`6.25%` more novel** than `uniform_random` (`75.0%`, **`p = 0.0033`**); `balanced_unordered` (`68.2%`) and `thermo_enriched` (`70.1%`) match it.
   - **Context scaling (`n = 8 → 128`, `curriculum`):** `boltz2_iptm` significantly improves (`0.875 → 0.904`, **`p = 0.019`**); `stability_score` slightly dips (`5.43 → 5.34`, `p = 0.031`).

   ### Key Core Tables ([`outputs/boltz2_m345_results/tables/`](outputs/boltz2_m345_results/tables/))
   - [`ranked_exp4_candidates.tsv`](outputs/boltz2_m345_results/tables/ranked_exp4_candidates.tsv) (199 novel designs; #1: `petase_n128_T0.8_seq_17` at `+0.891`, `pLDDT = 97.71`, `d_attack = 2.60 Å`)
   - [`benchmark_master_table_boltz2.tsv`](outputs/boltz2_m345_results/tables/benchmark_master_table_boltz2.tsv) (6 Panel F benchmarks; mean fitness `+0.558`, `003_LCC = +0.842`)
   - [`wetlab_panel_exp4_48targets.tsv`](outputs/boltz2_m345_results/tables/wetlab_panel_exp4_48targets.tsv) | [`.faa`](outputs/boltz2_m345_results/tables/wetlab_panel_exp4_48targets.faa) (Panels A–F)
   - [`pet_dimer_mechanistic_audit.tsv`](outputs/boltz2_m345_results/tables/pet_dimer_mechanistic_audit.tsv) | [`pet_dimer_interaction_contacts.tsv`](outputs/boltz2_m345_results/tables/pet_dimer_interaction_contacts.tsv) (24/24 complexes)
   - [`md_shortlist_9_targets.tsv`](outputs/boltz2_m345_results/tables/md_shortlist_9_targets.tsv) | [`.faa`](outputs/boltz2_m345_results/tables/md_shortlist_9_targets.faa) (drop-in GROMACS MD handoff)
   - [`all_targets_master_features.tsv`](outputs/boltz2_m345_results/tables/all_targets_master_features.tsv) | [`triage_elimination_audit.tsv`](outputs/boltz2_m345_results/tables/triage_elimination_audit.tsv)

   *(Heavy 3D coordinate archives—207 Boltz-2 holo/protein/relaxed PDBs, 24 PET-dimer PDBs, 368 docked complex PDBs, and 12 standalone HTML viewers—are stored on Google Drive `Evo2_exp4_boltz2_m345/`.)*

   ### PyMOL 3D Visualization ([`render_pet_interactions.pml`](render_pet_interactions.pml))
   1. Create a `pdbs/` folder in the same directory as `render_pet_interactions.pml`.
   2. Extract **`boltz2_pet_dimer_holo_pdbs.zip`** and **`boltz2_holo_pdbs.zip`** inside `pdbs/` (giving `pdbs/boltz2_pet_dimer_holo_pdbs/*.pdb` and `pdbs/boltz2_holo_pdbs/*.pdb`).
   3. Run:
      ```powershell
      pymol render_pet_interactions.pml
      ```
   *(Aligns against `pdbs/boltz2_holo_pdbs/001_IsPETase.pdb`, loads the 12 featured complexes—preferring PET-dimer PDBs when present and falling back to `2-HE(MHET)` PDBs—and highlights the catalytic triad, oxyanion hole, aromatic clamp, and `chain B` substrate.)*

5. **Module 5 — Targeted Explicit-Solvent GROMACS MD (9 Priority Targets, Planned Next):**
   - Ready to run from [`md_shortlist_9_targets.tsv`](outputs/boltz2_m345_results/tables/md_shortlist_9_targets.tsv) (Top 4 Panel A + Top 2 Panel B + `003_LCC_ICCG`, `001_IsPETase`, `004_PHL7`) at `338.15 K` (65 °C) with AMBER99SB-ILDN + GAFF2/ACPYPE.
   - **Notebook:** [`module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb`](module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb)
