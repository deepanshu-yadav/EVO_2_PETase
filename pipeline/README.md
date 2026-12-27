# End-to-End Evo 2 PETase Discovery Pipeline (3 Phases)

This directory packages the **complete, already-executed Experiment 4 workflow** into three self-contained phases, each with its own `inputs/` and `outputs/` directories so you can inspect every artifact or re-run any stage independently.

> **Status: Already Executed.** All outputs in `prompt_engineering/outputs/`, `generation/outputs/`, and `evaluation/outputs/` are the verified final Experiment 4 artifacts. Commands below are provided as a **dry-run / reproducibility guide** (GPU stages require Google Colab L4/T4; they are not intended to be run locally on Windows CPU).

---

## Pipeline Overview

```mermaid
flowchart LR
    P1["Phase 1: Prompt Engineering<br/>(prompt_engineering/)"] -->|"prompts_*.json"| P2["Phase 2: Evo 2 Generation<br/>(generation/)"]
    P2 -->|"designs_exp4_screened_novel.faa<br/>generated_continuations_grid.tsv"| P3["Phase 3: Boltz-2 Evaluation<br/>(evaluation/)"]
    P3 --> R["Final Deliverables<br/>207 folded complexes • 24 PET-dimer audits<br/>48-target panel • 9-target MD shortlist"]
```

| Phase | Directory | Entry Point | Runtime | Status |
| :--- | :--- | :--- | :--- | :---: |
| **1. Prompt Engineering** | [`prompt_engineering/`](prompt_engineering/) | [`mod_01_stratified_prompts.py`](prompt_engineering/mod_01_stratified_prompts.py) | Local CPU (~1 min) | Executed |
| **2. Generation (Evo 2 7B)** | [`generation/`](generation/) | [`generation.ipynb`](generation/generation.ipynb) | Colab GPU (H100 / A100 / L4) | Executed |
| **3. Evaluation (Boltz-2 + M3–M5)** | [`evaluation/`](evaluation/) | [`evaluation.ipynb`](evaluation/evaluation.ipynb) | Colab L4 (GPU) → T4/CPU → L4 (PET-dimer) | Executed |

---

## Phase 1 — Prompt Engineering (`prompt_engineering/`)

Annotates the 139-member mature PETase pool with thermal metadata ($T_m$, $T_{\text{opt}}$, taxonomy), builds 70%-identity clusters (81 clusters), and generates:
- Extended-context thermophilic curriculum prompts (`n ∈ {8, 16, 32, 64, 128}`, `K = 50` draws/cell, `seed = 1337`).
- 4-arm prompt-composition ablation suite at `n = 64` (`curriculum`, `uniform_random`, `balanced_unordered`, `thermo_enriched`).
- Paired contrastive prompts for $\Delta\text{LL}$ reranking.

| Direction | Files |
| :--- | :--- |
| **Inputs (`inputs/`)** | `petase_pool.fasta`, `petase_codons.json`, `panda.xlsx`, `petase_pool_report.tsv` |
| **Outputs (`outputs/`)** | `metadata_pool_annotated.tsv`, `clusters_70pct.json`, `module_1_summary.json`, `prompts_thermo_curriculum.json`, `prompts_ablation_n064.json`, `prompts_contrastive.json`, `prompts_thermo.json`, `prompts_meso.json` |

### Dry-Run Command (Reproduce Phase 1 Locally)
```bash
cd pipeline/prompt_engineering
python mod_01_stratified_prompts.py \
    --fasta inputs/petase_pool.fasta \
    --codons inputs/petase_codons.json \
    --panda inputs/panda.xlsx \
    --report inputs/petase_pool_report.tsv \
    --out outputs
```

---

## Phase 2 — Generation (`generation/`)

Runs **Evo 2 (7B)** autoregressive DNA continuation at fixed `T = 0.8` (`top_k = 4`, `top_p = 0.92`) across:
- **Context-scaling curriculum:** `n ∈ {8, 16, 32, 64, 128}` (`112` novel designs).
- **Prompt-composition ablation at `n = 64`:** `uniform_random` (`31`), `balanced_unordered` (`29`), `thermo_enriched` (`27`).

Translates CDS continuations, applies coherence/length/novelty screening, and computes contrastive $\Delta\text{LL}$.

| Direction | Files |
| :--- | :--- |
| **Inputs (`inputs/`)** | `petase_pool.fasta`, `petase_codons.json`, `prompts_thermo_curriculum.json`, `prompts_ablation_n064.json`, `prompts_contrastive.json` |
| **Outputs (`outputs/`)** | `generated_continuations_grid.tsv` (`293` total rows, `199` novel), `designs_exp4_screened_novel.faa` (`199` unique Tier-1 novel designs) |

### Dry-Run Walkthrough (Colab GPU)
1. Upload `generation/generation.ipynb` to Google Colab (A100/H100 recommended; L4 works with `fp8` KV cache).
2. Place `generation/inputs/*` in your Drive working folder (`Evo2_exp4/`).
3. Run cells top-to-bottom (`Runtime -> Run all`) to regenerate `generated_continuations_grid.tsv` and `designs_exp4_screened_novel.faa`.

---

## Phase 3 — Structural Evaluation & Triage (`evaluation/`)

Runs the unified **Boltz-2 + Modules 3–5** pipeline (`evaluation.ipynb`, patched `v2`) on **207 targets** (`199` novel + `6` Panel F benchmarks + `2` crystal controls `6EQE`, `4EB0`) using a resumable two-phase Drive-backed split:
- **N-term audit & trimming** (1 purification tag + 6 signal peptides trimmed; `199/199` Tier-1 intact).
- **Boltz-2 co-folding** with `2-HE(MHET)` (`207/207` `pLDDT >= 80`, novel mean `95.49`), including automatic `.a3m` NUL-byte (`\x00`) sanitization on MSA caching/reuse.
- **OpenMM AMBER14SB relaxation** (`207/207`, mean backbone RMSD `0.1005 Å`).
- **Foldseek vs. `6EQE`/`4EB0`**, **Burgin et al. (2024) mechanistic audit** (`Ser–His–Asp`, oxyanion hole `Y87`/`M161`, `Trp185` $\chi_{1C}$, `pos214` gate), **two-stage flexible Smina docking** (`2-HE(MHET)` + `3PET`), **EvoEF2 stability**, **NetSolP-1.0 / CamSol 3D solubility**.
- **6-gate Stage-1 triage** (`192/199 = 96.5%` pass), **Boltz-2 hybrid Z-score ranking**, **48-target wet-lab panel**, **9-target GROMACS MD shortlist**.
- **24-target HE-capped PET-dimer co-folding pass** (top 20 Module-5 winners + 4 benchmarks: `001_IsPETase`, `003_LCC`, `003_LCC_ICCG`, `004_PHL7` — **24/24 complete**).

| Direction | Files |
| :--- | :--- |
| **Inputs (`inputs/`)** | `designs_exp4_screened_novel.faa`, `generated_continuations_grid.tsv` (`199/199` exact sequence match), `petase_pool.fasta`, `metadata_pool_annotated.tsv` |
| **Core Outputs (`outputs/tables/`)** | `ranked_exp4_candidates.tsv`, `benchmark_master_table_boltz2.tsv`, `wetlab_panel_exp4_48targets.{tsv,faa}`, `md_shortlist_9_targets.{tsv,faa}`, `pet_dimer_mechanistic_audit.tsv`, `pet_dimer_interaction_contacts.tsv`, `all_targets_master_features.tsv`, `triage_elimination_audit.tsv` |
| **Supporting Audit Tables (`outputs/tables/`)** | `all_novel_tier1_audit.tsv`, `boltz2_plddt_summary.tsv`, `boltz2_target_queue.tsv`, `catalytic_triad_geometry_report.tsv`, `foldseek_vs_references.m8`, `interfacial_and_stability_features.tsv`, `netsolp_predictions.csv`, `pet_interaction_contacts.tsv`, `relaxation_results.tsv`, `smina_flexible_docking_results.tsv` |
| **Plots (`outputs/plots/`)** | `exp4_boltz2_m345_summary.png`, `pet_interaction_heatmap.png` |

> **Heavy 3D Archives (stored on Google Drive `Evo2_exp4_boltz2_m345/`, not committed to Git):** `boltz2_holo_pdbs.zip` (207), `boltz2_protein_pdbs.zip` (207), `relaxed_pdbs.zip` (207), `boltz2_cifs.zip` (207), `boltz2_pet_dimer_holo_pdbs.zip` (24), `boltz2_pet_dimer_prot_pdbs.zip` (24), `docked_complex_pdbs.zip` (368), `docking_results.zip` (385), `viz/`.
>
> **PyMOL Visualization:** To run `render_pet_interactions.pml`, extract **`boltz2_pet_dimer_holo_pdbs.zip`** and **`boltz2_holo_pdbs.zip`** into a `pdbs/` subfolder right next to the `.pml` file (`pdbs/boltz2_pet_dimer_holo_pdbs/` and `pdbs/boltz2_holo_pdbs/`), then run `pymol render_pet_interactions.pml`.

### Dry-Run Walkthrough (Colab Two-Phase Split)
1. Upload `evaluation/inputs/*` to `/content/drive/MyDrive/Evo2_exp4/`.
2. **Phase 1 — GPU Folding (`L4`):** Open `evaluation/evaluation.ipynb`, set `PIPELINE_PHASE = "phase1_gpu"`, run all cells. Saves all 207 Boltz-2 structures, cached `.a3m` MSAs, and OpenMM-relaxed PDBs to Drive.
3. **Phase 2 — CPU Analysis (`T4` or `CPU High-RAM`):** Set `PIPELINE_PHASE = "phase2_cpu"`, run all cells. Restores Drive outputs and runs Foldseek, mechanistic audit, Smina, EvoEF2, NetSolP, triage, ranking, plots, and panel exports.
4. **Phase 3 — PET-Dimer Co-Folding (`L4`):** Set `PIPELINE_PHASE = "phase3_pet_dimer_gpu"`, run all cells. Sanitizes cached `.a3m` files and co-folds the top 20 winners + 4 benchmarks with the Burgin et al. (2024) HE-capped PET dimer.

---

## Key Experiment 4 Findings (Quick Reference)
- **Top Candidate:** `petase_n128_T0.8_seq_17` (`fitness = +0.891`, `pLDDT = 97.71`, `tm_ref = 0.9824`, `d_attack = 2.60 Å`, `max_pid = 74.7%`), outscoring `003_LCC` (`+0.842`) on the Boltz-2 hybrid Z-score.
- **Ablation Verdict (`n = 64, T = 0.8`):** `curriculum` is statistically tied with the other 3 arms on fitness/pLDDT/stability (`p = 0.31–0.80`), but **significantly more novel** than `uniform_random` (`68.8%` vs. `75.0%` median `max_pid`, `p = 0.0033`) — driven by cluster/diversity balancing rather than $T_m$ ordering.
- **Context Scaling (`n = 8 → 128`, `curriculum`):** `boltz2_iptm` significantly improves (`0.875 → 0.904`, `p = 0.019`).
- **Next Step:** Explicit-solvent GROMACS MD (20–50 ns, 338.15 K) on [`outputs/tables/md_shortlist_9_targets.tsv`](evaluation/outputs/tables/md_shortlist_9_targets.tsv) via [`../experiments/experiment_4_refinement/module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb`](../experiments/experiment_4_refinement/module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb).
