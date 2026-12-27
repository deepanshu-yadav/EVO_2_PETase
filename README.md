# De Novo Enzymatic Plastic Degradation via Genomic In-Context Learning (Evo 2)

[![Model: Evo 2 (7B)](https://img.shields.io/badge/Model-Evo_2_(7B)-blueviolet.svg)](https://github.com/evo-design/evo2_flash)
[![Folding: Boltz-2](https://img.shields.io/badge/Co--Folding-Boltz--2-blue.svg)](https://github.com/jwohlwend/boltz)
[![Folding: ESMFold](https://img.shields.io/badge/Folding-ESMFold_v1-emerald.svg)](https://github.com/facebookresearch/esm)
[![Structural Search: Foldseek](https://img.shields.io/badge/Aligner-Foldseek-orange.svg)](https://github.com/steineggerlab/foldseek)
[![Host: E. coli](https://img.shields.io/badge/Expression_Host-E._coli_general-brightgreen.svg)](https://github.com/cswaney/codon-transformer)

This repository contains the end-to-end computational discovery, generative design, all-atom physics auditing, and benchmark-calibrated validation suite for engineering **novel de novo plastic-degrading enzymes (PET hydrolases / PETases)** using the long-context nucleotide autoregressive foundation model **Evo 2 (7B)**.

---

## 📖 Navigation & Documentation Hub

Every phase of the project is documented in modular, reproducible experiment reports:

- 🗂️ **[Experiments Suite Overview (`experiments/README.md`)](experiments/README.md):** Architectural roadmap connecting data curation, nucleotide generative design, and multi-tiered biophysical validation.
- 🔬 **[Experiment 1: In-Context Learning & Initial Discovery (`experiments/experiment1_initial_tests/README.md`)](experiments/experiment1_initial_tests/README.md):** DNA prompt engineering, context depth scaling ($n \in \{2, 4, 8, 16, 32, 64\}$), Evo 2 autoregression, 4-stage screening funnel, and curation of **71 novel de novo designs**.
- 🧬 **[Experiment 2: Structural Validation & Active-Site Architecture (`experiments/experiment_2_folding/README.md`)](experiments/experiment_2_folding/README.md)** ([v2 Audit Report](experiments/experiment_2_folding/Evo%202%20PETase%20Discovery%20Results%20Interpretation%20and%20Pipeline%20v2%20%281%29.md)): Historical v2 rigid-docking baseline on the Experiment 1 pool. *Linked here for archival completeness only—its results are omitted from this main README as Experiment 3 supersedes it with OpenMM relaxation, dual-ligand flexible docking, all-atom EvoEF2 physics auditing, and benchmark-calibrated triage.*
- 🚀 **[Experiment 3: Combined Results & Technical Report (`experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb`)](experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb):** Primary flagship results across **Module 3** ([README](experiments/experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/README.md)), **Modules 4 & 5** (cleft SASA, disulfides, **EvoEF2** stability, **NetSolP-1.0** & **CamSol 3D** solubility, 6-gate triage, and Foldseek `tm_ref` Z-score ranking), and **Module 6** ([README](experiments/experiment_3_deep_exploration/module_6_reference_benchmarking/README.md)) gold-standard benchmarking. See also [`experiment_3_modular_plan.md`](experiments/experiment_3_deep_exploration/experiment_3_modular_plan.md).
- 🔁 **[Reproducible 3-Phase Pipeline (`pipeline/README.md`)](pipeline/README.md):** Self-contained, already-executed Experiment 4 workflow split into `prompt_engineering/`, `generation/`, and `evaluation/`, each with its own `inputs/`, `outputs/`, and dry-run guide.
- 🏆 **[Experiment 4: Refinement, `n=128` Scaling, Ablation & Boltz-2 Validation (`experiments/experiment_4_refinement/README.md`)](experiments/experiment_4_refinement/README.md):** Latest completed campaign (**207/207** Boltz-2 `pLDDT >= 80`, **192/199** Stage-1 passers, **24/24** HE-capped PET-dimer audits, 48-target panel, and 9-target GROMACS MD handoff).
- 🧪 **[Experiment 3 Wet-Lab Panel Report (`experiments/experiment_3_deep_exploration/WETLAB_REPORT.md`)](experiments/experiment_3_deep_exploration/WETLAB_REPORT.md):** Benchmark-calibrated **48-target wet-lab validation panel** ([`wetlab_panel_exp3_48targets.tsv`](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv) | [FASTA](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa)), pipeline audit resolutions, EvoEF2 mesophilic stability ceiling analysis, screening proxy caveats, and Panels A–F experimental design.

---

## 🎯 What We Are Doing: Scientific Background & Rationale

### The Global Plastic Challenge
Polyethylene terephthalate (PET) constitutes over 12% of global municipal solid waste. While mechanically recalcitrant, PET can be biologically depolymerized into its benign monomeric components—terephthalic acid (TPA) and ethylene glycol (EG)—by specialized **$\alpha/\beta$-hydrolase fold enzymes (PET hydrolases)** via the critical rate-limiting intermediate **mono-(2-hydroxyethyl) terephthalate (MHET)**.

```
       [PET Plastic Chain]
                │
                │  PET Hydrolase (Ser-His-Asp Catalytic Triad)
                ▼
   [Mono-(2-hydroxyethyl) terephthalate (MHET)]  <── [Our Target Substrate]
                │
                │  MHETase / Secondary Hydrolysis
                ▼
   Terephthalic Acid (TPA) + Ethylene Glycol (EG)
```

### The In-Context Generative Hypothesis
Traditional protein engineering relies on directed evolution (slow, labor-intensive) or structure-guided diffusion backbones (RFdiffusion/Chroma, which require pre-specified structural scaffolds and inverse folding passes).

Here, we employ **In-Context Learning (ICL) directly on bacterial DNA coding sequences**:
- Using **Evo 2 (7B)**, a single-nucleotide autoregressive transformer trained on 9.3 trillion tokens of biological genomes.
- By prompting the model with multiple natural PETase coding sequences separated by poly-G spacer sequences (`GGGGGGGG`), the model implicitly learns the structural, functional, and codon constraints of the enzyme family.
- The model autoregressively completes a novel coding sequence that is translated, folded, relaxed, and validated in silico.
- **Zero fine-tuning, zero structural backbone conditioning, and zero inverse folding passes.**

```
[Prompt Layout (up to ~53 kb)]
GGGGGGGG <CDS_1> GGGGGGGG <CDS_2> ... GGGGGGGG <CDS_N> GGGGGGGG <Continuation>
```

---

## 🔬 End-to-End Computational Pipeline

```mermaid
flowchart TD
    subgraph Phase1_2 ["Phase 1 & 2: Dataset Curation & Codon Cache"]
        A["Database Aggregation<br/>PANDA (SSN Cluster 1) + PAZy + PlasticDB"] --> B["Homology Gate & Signal Peptide Trim<br/>Identity >= 35%, Coverage >= 70%"]
        B --> C["Greedy 90% Redundancy Cluster<br/>(139 Non-Redundant Mature Sequences)"]
        C --> D["CodonTransformer Optimization<br/>E. coli general host + TGA stop"]
        D --> E["DNA Codon Cache<br/>(petase_codons.json)"]
    end

    subgraph Exp1 ["Experiment 1: Initial ICL Discovery"]
        E --> F["Evo 2 (7B) Autoregressive ICL<br/>Context Sizes: n ∈ {2, 4, 8, 16, 32, 64}"]
        F --> G["71 Novel De Novo Designs<br/>(Historical Exp 2 Baseline Linked Separately)"]
    end

    subgraph Exp3 ["Experiment 3: Modular Deep Exploration, Physics Audit & Benchmarking (Modules 1–6)"]
        E --> O["Modules 1–2: Thermally Stratified 70%-Cluster Prompts<br/>Temperature Sweeps & Contrastive ΔLL Reranking (140 Designs)"]
        O --> P["Module 3: ESMFold (139/140 pLDDT>=80) → OpenMM AMBER14SB (0.1162 Å)<br/>3D Pocket Audit (129/139) → Flexible Smina 2-HE(MHET) & 3PET Docking"]
        P --> Q["Modules 4–5: Cleft SASA, Disulfides, EvoEF2 & NetSolP-1.0<br/>6-Gate Stage-1 (127/140) → Foldseek tm_ref Z-Score Ranking"]
        Q --> R["Module 6: Head-to-Head vs 6 Canonical PETase Benchmarks<br/>(003_LCC +1.279 > Top Gen +1.204; Mesophilic Stability Ceiling)"]
        R --> S["48-Target Wet-Lab Panel (Panels A–F)<br/>wetlab_panel_exp3_48targets.tsv & WETLAB_REPORT.md"]
    end
    subgraph Exp4 ["Experiment 4: n=128 Scaling, Prompt Ablation & Boltz-2 Co-Folding"]
        E --> T["Phase 1: Extended Prompts (n=8..128) & 4-Arm Ablation (n=64)<br/>pipeline/prompt_engineering/"]
        T --> U["Phase 2: Evo 2 (7B) T=0.8 Generation<br/>199 Novel Designs (pipeline/generation/)"]
        U --> V["Phase 3: Boltz-2 (207/207) → OpenMM (0.101 Å) → Smina + EvoEF2 + NetSolP<br/>6-Gate Stage-1 (192/199) + 24/24 PET-Dimer Audit (pipeline/evaluation/)"]
        V --> W["48-Target Exp 4 Panel & 9-Target GROMACS MD Handoff"]
    end
```

---

## 🏆 Experiment 4: Latest Boltz-2 Refinement & Ablation Summary

Experiment 4 supersedes ESMFold with **Boltz-2 co-folding** across **207 targets** (`199` novel + `6` Panel F benchmarks + `2` crystal controls `6EQE`, `4EB0`), adds a **4-arm prompt-composition ablation** at `n = 64, T = 0.8`, extends context scaling to **`n = 128`**, and validates the top 20 winners + 4 key benchmarks (`001_IsPETase`, `003_LCC`, `003_LCC_ICCG`, `004_PHL7`) with the **Burgin et al. (2024) HE-capped PET dimer**.

- **Full Report & Tables:** [`experiments/experiment_4_refinement/README.md`](experiments/experiment_4_refinement/README.md) | [`outputs/boltz2_m345_results/tables/`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/)
- **Reproducible 3-Phase Pipeline:** [`pipeline/README.md`](pipeline/README.md)
- **Diagnostic Plots:** [`exp4_boltz2_m345_summary.png`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/plots/exp4_boltz2_m345_summary.png) | [`pet_interaction_heatmap.png`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/plots/pet_interaction_heatmap.png)

| Headline Metric | Observed Value | Reference |
| :--- | :---: | :--- |
| **Boltz-2 Co-Folding (`pLDDT >= 80`)** | **`207 / 207` (`100%`)** | Novel mean `95.49`; 6 benchmarks `97.68` |
| **OpenMM AMBER14SB Relaxation** | **`207 / 207` (`100%`)** | Mean backbone RMSD `0.1005 Å` |
| **Stage-1 Multi-Gate Pass Rate** | **`192 / 199` (`96.5%`)** | Mean Foldseek `tm_ref = 0.9677` |
| **Top Novel Candidate** | **`petase_n128_T0.8_seq_17` (`+0.891`)** | `pLDDT = 97.71`, `tm_ref = 0.9824`, `d_attack = 2.60 Å` (vs. `003_LCC = +0.842`) |
| **HE-Capped PET-Dimer Audit** | **`24 / 24` (`100%`)** | `20` winners + `4` benchmarks |
| **Ablation (`n = 64, T = 0.8`)** | **Fitness tied (`p = 0.31–0.80`); Novelty `p = 0.0033`** | `curriculum` (`68.8%` `max_pid`) vs. `uniform_random` (`75.0%`); driven by diversity balancing |
| **Context Scaling (`n = 8 → 128`)** | **`boltz2_iptm` `0.875 → 0.904` (`p = 0.019`)** | `stability_score` slightly dips (`5.43 → 5.34`, `p = 0.031`) |
| **Next Step (Planned)** | **9-target explicit-solvent GROMACS MD** | [`md_shortlist_9_targets.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/md_shortlist_9_targets.tsv) (338.15 K) |

---

## 🧪 Experiment 3: ESMFold Flagship Results & Audit Summary (Modules 3–6)

Experiment 3 represents the definitive computational campaign of this repository, upgrading earlier baselines with **cluster-balanced thermally stratified prompts**, **OpenMM AMBER14SB local relaxation**, **complete-pocket pre-filtering**, **dual-ligand (`2-HE(MHET)` + `3PET`) flexible Smina docking**, **EvoEF2 all-atom folding stability**, **NetSolP-1.0 (`ESM12`) & CamSol 3D solubility proxies**, **6-gate Stage-1 triage & Foldseek-weighted Z-score ranking**, and **Module 6 head-to-head benchmarking against 6 canonical PETases**.

- **Aggregated Notebook:** [`exp3_combined_results_report.ipynb`](experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb)
- **Wet-Lab Panel & Technical Report:** [`WETLAB_REPORT.md`](experiments/experiment_3_deep_exploration/WETLAB_REPORT.md) | [`wetlab_panel_exp3_48targets.tsv`](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv) | [`wetlab_panel_exp3_48targets.faa`](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa)

### Pipeline Verification & Audit Resolutions
- **Activation of Structural Reference Scoring ($Z(\text{TM}_{\text{ref}})$):** Module 5 automatically generated [`foldseek_vs_references.m8`](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/foldseek_vs_references.m8) against crystal standards `6EQE` and `4EB0`, yielding a mean Foldseek TM-score of **`0.9633 ± 0.0119`** across Stage-1 passers. Restoring this `20%` weight in the Stage-2 composite Z-score corrected the benchmark hierarchy: wild-type **`003_LCC`** rose to **`+1.2792`**, outscoring all 127 generated designs (top generated design: **`petase_n064_T0.8_seq_38`** at **`+1.2041`**), with the 6-benchmark mean (**`+0.734`**) cleanly exceeding the generated cohort mean (**`0.000`**).
- **Removal of Unvalidated Linear $T_m$ Extrapolation:** The unvalidated 2-point linear `predicted_tm` ($^\circ\text{C}$) fit was removed from Modules 4, 5, and 6. Stability is reported directly as raw all-atom physics-based **EvoEF2 stability** (`-energy/res` in `kcal/mol/res`).
- **Transparent Methodological Framing:** One ESMFold failure (`petase_n064_T1.0_seq_38`, `pLDDT = 40.87`) lacked a relaxed PDB and was cleanly eliminated in Stage 1 with zero effect on Module 5 or Module 6 rankings.

### Generation & Screening Funnel

| Pipeline Metric | Observed Value | Scope / Reference |
| :--- | :---: | :--- |
| **ESMFold Structural Folding ($\text{pLDDT} \ge 80$)** | **`139 / 140` (`99.3%`)** | Full generated cohort; mean `pLDDT = 90.54` (`90.537`, max `96.030`) |
| **OpenMM Constrained Relaxation (AMBER14SB)** | **`139 / 139` (`100.0%`)** | Mean backbone RMSD `0.1162 Å` (`0.095–0.163 Å`), no fold drift |
| **Stage-1 Multi-Gate Pass Rate (6 Gates)** | **`127 / 140` (`90.7%`)** | `pLDDT >= 80`, `seq_triad`, `241 <= L <= 306`, `NetSolP >= 0.30`, `active_site_complete`, `combined_affinity < 0` |
| **Foldseek TM-score vs. Crystal Standards** | **`0.9633 ± 0.0119`** | Stage-1 passers vs. `6EQE` and `4EB0` |
| **C-Terminal Disulfide Conservation** | **`94.2%` (`131 / 139`)** | Folded structures retaining C-terminal disulfide |
| **NetSolP-1.0 *E. coli* Solubility Baseline** | **`140 / 140` (`100%`)** | Cohort mean `0.516` vs. `LCC-ICCG` baseline `0.3575` (developability sanity check) |
| **Stage-2 Composite Z-Score (Benchmarks vs. Cohort)** | **`+0.734` vs. `0.000`** | `003_LCC`: `+1.2792`; Top generated: `+1.2041` |

### All-Atom Stability Ceiling (EvoEF2) & Screening Proxy Audit
- **Mesophilic Stability Ceiling:** Evaluating all relaxed structures with **EvoEF2** (`-energy/res` in `kcal/mol/res`) shows raw Evo 2 ICL generation clusters near mesophilic packing stability: generated cohort mean **`5.037`** and top-10 generated stability mean **`5.322`** sit near mesophilic `IsPETase` (**`5.263`**) and `Fast-PETase` (**`5.310`**), remaining below thermophilic cutinases `PHL7` (**`5.374`**), `TfCut2` (**`5.466`**), `LCC-ICCG` (**`5.544`**), and `WT LCC` (**`5.566`**). Evo 2 ICL is therefore best positioned as a **novel scaffold generator** to be paired with downstream structure-guided thermostabilization (e.g., ThermoMPNN, ProteinMPNN, or rational disulfide engineering) for industrial PET depolymerization ($> 70^\circ\text{C}$).
- **Proxy Calibration Caveats (Module 6 Audit):**
  - *EvoEF2 Disulfide Blindness:* Scores `LCC-ICCG` ($T_m = 94^\circ\text{C}$, `5.5437`) below `WT LCC` ($T_m = 71^\circ\text{C}$, `5.5663`) because empirical force fields do not capture unfolded-state entropic stabilization from engineered covalent disulfides (`D238C/S283C`).
  - *Static Smina Docking & Cleft SASA (Goodhart's Law):* `0 / 129` generated and `0 / 6` natural benchmarks pass simultaneous Bürgi-Dunitz angle (`[95°, 115°]`) + distance (`<= 3.5 Å`) cutoffs (`4 / 6` benchmarks and `100 / 127` passers clear the coarse steric approach gate `d <= 4.0 Å`; `IsPETase` `6.50 Å` and `Fast-PETase` `6.21 Å` fail it). `LCC-ICCG` ranks `5th / 6` (`+0.4889`) due to a tighter cleft (`269.46 Å²`) and poor `3PET` pose (`d = 5.09 Å`). The composite Z-score is strictly an internal triage heuristic, not proof of superior catalytic turnover.
  - *NetSolP-1.0 (`>= 0.30`):* `140 / 140` generated designs meet or exceed `LCC-ICCG` (`0.3575`), acting as a non-selective developability sanity check (companion `camsol_3d_proxy` mean `0.705`).

### Top 10 Ranked Experiment 3 Candidates ([`ranked_exp3_candidates.tsv`](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/ranked_exp3_candidates.tsv))

| Rank | Candidate ID | Context $n$ / $T$ | ESMFold pLDDT | Foldseek `tm_ref` | Max %ID | Ser–His / His–Asp ($\text{\AA}$) | Min Attack Dist ($\text{\AA}$) | Combined $\Delta G$ (kcal/mol) | EvoEF2 `stability_score` (kcal/mol/res) | NetSolP Solubility | Fitness Score |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **`petase_n064_T0.8_seq_38`** | 64 / 0.8 | 93.78 | 0.9722 | 79.8% | 2.92 / 2.95 | 3.66 | -6.042 | 5.3458 | 0.5029 | **+1.2041** |
| **2** | **`petase_n064_T1.0_seq_3`**  | 64 / 1.0 | 92.88 | 0.9673 | 73.8% | 2.87 / 3.03 | **3.13** | -6.076 | 5.2003 | 0.5062 | **+1.1196** |
| **3** | **`petase_n016_T0.8_seq_34`** | 16 / 0.8 | 91.42 | 0.9755 | 73.7% | 2.99 / 3.01 | 3.67 | **-6.212** | 5.0202 | 0.5199 | **+0.9574** |
| **4** | **`petase_n008_T0.8_seq_34`** | 8 / 0.8  | **96.03** | 0.9731 | 82.1% | 2.99 / 2.87 | 3.57 | -5.322 | 4.7928 | 0.5811 | +0.8785 |
| **5** | **`petase_n064_T1.0_seq_7`**  | 64 / 1.0 | 93.19 | **0.9831** | 70.4% | 3.00 / 2.85 | 3.68 | -5.620 | 5.1768 | 0.5588 | +0.8177 |
| **6** | **`petase_n008_T1.0_seq_31`** | 8 / 1.0  | 93.27 | 0.9680 | 69.6% | 3.03 / 2.97 | **3.24** | -5.629 | 4.8337 | 0.6030 | +0.7818 |
| **7** | **`petase_n032_T1.0_seq_18`** | 32 / 1.0 | 93.34 | 0.9700 | **60.7%** | 2.99 / 2.91 | 3.41 | -5.609 | 4.7564 | 0.5818 | +0.7056 |
| **8** | **`petase_n032_T1.0_seq_29`** | 32 / 1.0 | 92.79 | 0.9655 | **60.8%** | 2.83 / 2.88 | **3.26** | -5.653 | 5.1142 | **0.6253** | +0.7014 |
| **9** | **`petase_n032_T0.8_seq_4`**  | 32 / 0.8 | 93.13 | 0.9711 | 65.2% | 2.95 / 2.99 | 3.53 | -5.171 | **5.3707** | 0.4442 | +0.6761 |
| **10**| **`petase_n008_T0.8_seq_40`** | 8 / 0.8  | 91.62 | 0.9562 | 68.7% | 2.94 / 3.05 | **3.13** | -5.867 | 5.1500 | 0.4912 | +0.6471 |

### Module 6 Head-to-Head Benchmark vs. Generated Cohort ([`benchmark_vs_generated_comparison.tsv`](experiments/experiment_3_deep_exploration/module_6_reference_benchmarking/benchmark_results/benchmark_vs_generated_comparison.tsv))

| Metric | Benchmark Mean (6 Standards) | Benchmark Best | Generated Mean (127 Passers) | Generated Top-10 Mean |
| :--- | :---: | :---: | :---: | :---: |
| **`mean_plddt`** | 94.458 | 95.530 | 91.143 | 94.211 |
| **`tm_ref`** | 0.990 | 0.997 | 0.963 | 0.978 |
| **`combined_affinity` (kcal/mol)** | -4.937 | -5.487 | -5.193 | -5.950 |
| **`min_attack_dist` ($\text{\AA}$)** | 4.470 | 3.340 | 3.997 | 3.208 |
| **`combined_nac_score`** | 0.505 | 0.807 | 0.493 | 0.868 |
| **`cleft_hydrophobic_sasa` ($\text{\AA}^2$)** | 334.042 | 367.520 | 387.276 | 478.185 |
| **`stability_score` (`-EvoEF2/res`, kcal/mol/res)** | 5.420 | **5.566** | 5.037 | 5.322 |
| **`solubility_score` (NetSolP-1.0)** | 0.442 | 0.504 | 0.515 | 0.628 |
| **`fitness_score` (Internal Z-score)** | 0.734 | **1.279 (`003_LCC`)** | 0.000 | 0.849 |

### Experimental Validation: 48-Target Wet-Lab Panel ([Full Wet-Lab Report](experiments/experiment_3_deep_exploration/WETLAB_REPORT.md))

To test both whether Evo 2 ICL scaffolds are catalytically active on PET and whether the Stage-2 composite Z-score genuinely enriches for activity over unranked gate-passers, the [`48`-target wet-lab panel](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.tsv) ([FASTA](experiments/experiment_3_deep_exploration/module_5_triage_and_panel/module_5_results/wetlab_panel_exp3_48targets.faa)) is stratified into six functional arms:

| Panel | Category | Count | Experimental Role |
| :---: | :--- | :---: | :--- |
| **Panel A** | Top Structural Leads (`A_structural_lead`) | **12** | Highest Stage-2 composite Z-score designs (`+0.6056` to `+1.2041`, led by `petase_n064_T0.8_seq_38`) |
| **Panel B** | Deep-Novelty Farthest-Point (`B_deep_novelty`) | **12** | Maximally diverse Stage-1 passers (`55.2%–64.3%` PID) testing activity across distant sequence space |
| **Panel C** | `Trp159` Groove Rescues (`C_ispetase_groove_rescue`) | **8** | Targeted substrate-binding groove variants evaluating aromatic cleft geometry |
| **Panel D** | Random Gate-Passers (`D_random_control`) | **6** | Unranked Stage-1 passers serving as a calibration control for Stage-2 Z-score enrichment |
| **Panel E** | Catalytic `Ser -> Ala` Knockouts (`E_catalytic_ko_S_to_A`) | **4** | Active-site nucleophile knockouts of the top 4 Panel A leads serving as strict negative controls |
| **Panel F** | Canonical Benchmark Standards (`F_natural_standard`) | **6** | Reference standards (`IsPETase`, `Fast-PETase`, `PHL7`, `TfCut2`, `WT LCC`, `LCC-ICCG`) |

---

## 📁 Repository Structure

```
evo_2_try/
├── README.md                                  # Master repository documentation (this file)
├── phase1_build_pool.py                       # Pipeline: Filter & cluster PANDA, PAZy, PlasticDB
├── phase2_codon_cache.py                      # Pipeline: CodonTransformer E. coli DNA optimization
├── requirements.txt                           # Core dependencies
│
├── data/                                      # Raw and pre-compiled datasets
│   ├── panda.xlsx                             # PANDA systematic review dataset
│   ├── pazy_proteins.fasta                    # PAZy plastics-active enzyme database
│   ├── PlasticDB.fasta                        # PlasticDB enzyme sequence database
│   ├── petase_pool.fasta                      # Curated 139 non-redundant mature PETases
│   └── petase_codons.json                     # E. coli optimized coding sequences
│
├── pipeline/                                  # Self-contained, executed 3-phase Exp 4 pipeline
│   ├── README.md                              # Step-by-step walkthrough & dry-run guide
│   ├── prompt_engineering/                    # Phase 1: scripts + inputs/ + outputs/
│   ├── generation/                            # Phase 2: generation.ipynb + inputs/ + outputs/
│   └── evaluation/                            # Phase 3: evaluation.ipynb (Boltz-2 v2) + inputs/ + outputs/
│
└── experiments/                               # Modular experimental suites
    ├── README.md                              # Experiments directory overview & cross-comparisons
    ├── experiment1_initial_tests/             # Phase 1: In-context generation & discovery
    │   ├── README.md                          # Experiment 1 full report
    │   ├── exp1_initial_discovery.ipynb       # Evo 2 (7B) generation notebook
    │   └── designs_71_novel.faa               # 71 curated novel de novo sequences
    ├── experiment_2_folding/                  # Historical v2 baseline (linked only; superseded by Exp 3)
    │   ├── README.md                          # Experiment 2 full report & audited v2 results
    │   └── Evo 2 PETase Discovery Results Interpretation and Pipeline v2 (1).md
    ├── experiment_3_deep_exploration/         # ESMFold flagship: Modular exploration, relaxation & benchmarking
        ├── WETLAB_REPORT.md                   # Technical & 48-target wet-lab panel validation report
        ├── experiment_3_modular_plan.md       # Experiment 3 architectural plan
        ├── exp3_combined_results_report.ipynb # Aggregated results notebook & report (Modules 3, 4+5, 6)
        ├── module_1_prompt_engineering/       # MMseqs2 70%-cluster balanced & thermally stratified prompts
        ├── module_2_decoding_sweeps/          # Temperature/min-p sweeps & contrastive ΔLL reranking
        ├── module_3_structural_relaxation_and_docking/
        │   ├── README.md                      # Module 3 guide, results & explainability analysis
        │   ├── exp3_module_3_structural_relaxation_and_docking.ipynb
        │   └── module_3_results/              # ESMFold, OpenMM relaxation, pocket & Smina docking TSVs + PNG
        ├── module_4_biophysical_proxies/      # Interfacial cleft SASA, disulfides, EvoEF2 & NetSolP-1.0/CamSol
        ├── module_5_triage_and_panel/
        │   ├── exp3_module_4_and_5_triage_and_panel.ipynb
        │   └── module_5_results/              # NetSolP CSV, 6-gate audit, Z-score ranking & 48-target panel (.tsv/.faa)
        └── module_6_reference_benchmarking/
            ├── README.md                      # Module 6 reference standards guide & benchmark results
            ├── exp3_module_6_reference_benchmarking.ipynb
            ├── exp3_module_6_stability_solubility_pilot.ipynb
            └── benchmark_results/             # 6-reference master table, NetSolP CSV & head-to-head comparison
    └── experiment_4_refinement/               # Latest: n=128 scaling, ablation, Boltz-2 M3-M5 & MD handoff
        ├── README.md                          # Experiment 4 summary, ablation verdict & outputs index
        ├── exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb
        ├── module_1_prompt_engineering/       # Extended-context & ablation prompt scripts
        ├── module_2_decoding_sweeps/          # T=0.8 scaling & ablation generation notebook
        ├── module_3_local_audits/             # Exp 3 cohort audits & sensitivity report
        ├── module_4_orthogonal_folding/       # 3-way ESMFold/Boltz-2/Chai-1 benchmark
        ├── module_5_targeted_gromacs_md/      # Planned 9-target explicit-solvent MD notebook
        └── outputs/
            ├── boltz2_m345_results/           # Final Exp 4 tables/ (20) & plots/ (2)
            ├── designs_exp4_screened_novel.faa
            └── generated_continuations_grid.tsv
```
