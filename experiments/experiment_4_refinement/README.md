# Experiment 4: Refinement, Context-Scaling Saturation (`n=128`) & Orthogonal Validation

Experiment 4 builds directly on [`experiment_3_deep_exploration`](../experiment_3_deep_exploration/WETLAB_REPORT.md) to address five methodological and scaling refinements before manuscript preparation:

1. **Module 1 & 2 — Context-Scaling Saturation (`n in {8, 16, 32, 64, 128}`) at Fixed `T = 0.8` + Prompt Ablation (`n = 64`):**
   - Retires `T = 0.6` (affected by the Exp 3 script bug) and fixes `T = 0.8` (`top_k = 4`, `top_p = 0.92`; `min_p` omitted because `evo2_flash`'s `Evo2.generate()` does not accept it).
   - Extends context depth to **`n = 128`** (~103,152 nt max prompt; automatic `kv_cache_dtype="fp8"` fallback if `max_model_len` requires it). Because the 139-member pool forms **81** 70%-identity clusters, `n = 128` samples 1 exemplar from all 81 clusters first (100% cluster coverage) and fills the remaining 47 slots round-robin without sequence duplication, sorted in ascending $T_m$ curriculum order.
   - Adds a 4-arm prompt-composition ablation at `n = 64` (`uniform_random`, `balanced_unordered`, `thermo_curriculum`, `thermo_enriched`).
   - **Code & Outputs:** [`module_1_prompt_engineering/mod_01_stratified_prompts.py`](module_1_prompt_engineering/mod_01_stratified_prompts.py) | [`outputs/prompts_thermo_curriculum.json`](outputs/prompts_thermo_curriculum.json) | [`module_2_decoding_sweeps/exp4_module_2_decoding_and_scaling_sweeps.ipynb`](module_2_decoding_sweeps/exp4_module_2_decoding_and_scaling_sweeps.ipynb)

2. **Module 3 — Local Audits on Experiment 3 Cohort (`140` Designs, Completed):**
   - **Stage-1 Error Taxonomy (`13 / 140` drops):** `1` fold collapse (`pLDDT = 40.87`), `4` missing catalytic triads (`seq_triad_missing`), `5` missing oxyanion Tyr / Trp185 groove residues, and `3` 3D triad geometry distortions (`d_His-Asp = 3.21–3.36 Å`, including `petase_n032_T0.8_seq_37` with `GDSDG` non-PETase hydrolase fold).
   - **Stage-2 Weight-Perturbation Sensitivity:** 1,000 Monte Carlo $\pm 50\%$ perturbations give mean Spearman $\rho = 0.9808$ (`min = 0.9230`) and `10.19 / 12` Panel A overlap; removing docking/cleft-SASA Goodhart terms lifts `003_LCC_ICCG` from `5th/6` to `2nd/6`.
   - **Sequence Length & Indel Audit:** Rejected designs carry >2.2× more internal indels (`18.77 aa` vs. `8.33 aa`, $\rho_{\text{pLDDT}} = -0.4091$), and C-terminal disulfide loss tracks C-terminal truncation (`-3.90 aa` vs. `-0.15 aa`).
   - **Report & Script:** [`module_3_local_audits/run_exp4_local_audits.py`](module_3_local_audits/run_exp4_local_audits.py) | [`module_3_local_audits/outputs/EXP4_LOCAL_AUDITS_REPORT.md`](module_3_local_audits/outputs/EXP4_LOCAL_AUDITS_REPORT.md)

3. **Module 4 — Orthogonal Structure & Co-Folding Validation (Boltz-2 / Chai-1 on 30-Target Shortlist):**
   - 30 targets: `12` Panel A + `12` Panel B (`55.2%–64.3%` max PID) + `6` Panel F benchmarks, with pre-generated Boltz-2 apo/holo (`2-HE(MHET)`) YAMLs and Chai-1 FASTAs.
   - **Scripts & Notebook:** [`module_4_orthogonal_folding/prepare_shortlist.py`](module_4_orthogonal_folding/prepare_shortlist.py) | [`module_4_orthogonal_folding/exp4_orthogonal_folding_boltz2_chai1.ipynb`](module_4_orthogonal_folding/exp4_orthogonal_folding_boltz2_chai1.ipynb)

4. **Module 5 — Targeted Explicit-Solvent GROMACS MD (9 Priority Targets):**
   - 9 targets: Top 4 Panel A + Top 2 Panel B + `003_LCC_ICCG`, `004_PHL7`, `001_IsPETase`, configured for 20–50 ns at `338.15 K` (65 °C) with AMBER99SB-ILDN + GAFF2/ACPYPE `2-HE(MHET)`, measuring active-site RMSF, cleft contact persistence, and PRS occupancy.
   - **Scripts & Notebook:** [`module_5_targeted_gromacs_md/prepare_md_shortlist.py`](module_5_targeted_gromacs_md/prepare_md_shortlist.py) | [`module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb`](module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb)
