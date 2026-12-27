# De Novo Enzymatic Plastic Degradation via Genomic In-Context Learning (Evo 2)

[![Model: Evo 2 (7B)](https://img.shields.io/badge/Model-Evo_2_(7B)-blueviolet.svg)](https://github.com/evo-design/evo2_flash)
[![Folding: Boltz-2](https://img.shields.io/badge/Co--Folding-Boltz--2-blue.svg)](https://github.com/jwohlwend/boltz)
[![Structural Search: Foldseek](https://img.shields.io/badge/Aligner-Foldseek-orange.svg)](https://github.com/steineggerlab/foldseek)
[![Host: E. coli](https://img.shields.io/badge/Expression_Host-E._coli_general-brightgreen.svg)](https://github.com/cswaney/codon-transformer)

This repository contains the end-to-end computational discovery, generative design, all-atom physics auditing, and benchmark-calibrated validation suite for engineering **novel de novo plastic-degrading enzymes (PET hydrolases / PETases)** using the long-context nucleotide autoregressive foundation model **Evo 2 (7B)**.

---

## 📖 Navigation & Documentation Hub

Every phase of the project is documented in modular, reproducible experiment reports:

- 🏆 **[Experiment 4: Refinement, `n=128` Scaling, Ablation & Boltz-2 Validation (`experiments/experiment_4_refinement/README.md`)](experiments/experiment_4_refinement/README.md):** **Primary flagship campaign** — extended context scaling (`n ∈ {8, 16, 32, 64, 128}`, `T = 0.8`), prompt-composition ablation (`n = 64`), **Boltz-2 co-folding (`207/207` `pLDDT >= 80`)**, OpenMM relaxation, dual-ligand docking, EvoEF2/NetSolP audits, **HE-capped PET-dimer complexes (`24/24`)**, 48-target wet-lab panel, and 9-target GROMACS MD handoff.
- 🔁 **[Reproducible 3-Phase Pipeline (`pipeline/README.md`)](pipeline/README.md):** Self-contained, already-executed Experiment 4 workflow split into `prompt_engineering/`, `generation/`, and `evaluation/`, each with its own `inputs/`, `outputs/`, and dry-run guide.
- 🗂️ **[Experiments Suite Overview (`experiments/README.md`)](experiments/README.md):** Architectural roadmap connecting data curation, nucleotide generative design, and multi-tiered biophysical validation.
- 🔬 **[Experiment 1: In-Context Learning & Initial Discovery (`experiments/experiment1_initial_tests/README.md`)](experiments/experiment1_initial_tests/README.md):** Early DNA prompt engineering, context depth scaling (`n ∈ {2, 4, 8, 16, 32, 64}`), and curation of **71 novel de novo designs**.
- 🧬 **[Experiment 2: Historical Structural Validation Baseline (`experiments/experiment_2_folding/README.md`)](experiments/experiment_2_folding/README.md):** Archival ESMFold + rigid-docking baseline on the Experiment 1 pool. *Superseded by later campaigns and omitted from this main README.*
- 📦 **[Experiment 3: Prior ESMFold Campaign (`experiments/experiment_3_deep_exploration/WETLAB_REPORT.md`)](experiments/experiment_3_deep_exploration/WETLAB_REPORT.md):** Earlier 140-design ESMFold + OpenMM + Smina + EvoEF2 + NetSolP pipeline (`127/140` Stage-1 passers, 48-target panel) — see also [`exp3_combined_results_report.ipynb`](experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb). *Mentioned here only in brief; superseded in this main README by Experiment 4's larger cohort, `n = 128` scaling, ablation, and Boltz-2 co-folding validation.*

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
[Prompt Layout (up to 103,152 nt / ~103 kb at n = 128)]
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

    subgraph Prior ["Prior Exploratory Runs (Linked Above Only)"]
        E --> F["Exp 1 (71 designs) · Exp 2 (rigid baseline)<br/>Exp 3 (140 designs, ESMFold — superseded)"]
    end

    subgraph Exp4 ["Experiment 4 (Flagship): n=128 Scaling, Prompt Ablation & Boltz-2 Validation"]
        E --> T["Modules 1–2: Extended Prompts (n=8..128) & n=64 Ablation<br/>Evo 2 (7B) T=0.8 → 293 continuations / 199 Novel Designs"]
        T --> U["Module 4 Justification: 3-Way Folding Benchmark<br/>ESMFold vs. Boltz-2 vs. Chai-1 (30 Shortlist + 2 Crystals)"]
        U --> V["Unified Boltz-2 + M3–M5 Pipeline (207 Targets)<br/>Boltz-2 (207/207) → OpenMM (0.1005 Å) → Smina + EvoEF2 + NetSolP"]
        V --> W["6-Gate Stage-1 (192/199) + Foldseek tm_ref Hybrid Z-Score<br/>+ 24/24 HE-Capped PET-Dimer Audit (Burgin 2024)"]
        W --> X["48-Target Wet-Lab Panel (Panels A–F)<br/>& 9-Target GROMACS MD Handoff (338.15 K)"]
    end
```

---

## 🏆 Experiment 4: Flagship Boltz-2 Results & Validation Summary

Experiment 4 is the primary computational campaign of this repository. It retires `T = 0.6` and `T = 1.0` in favor of fixed **`T = 0.8`** (`top_k = 4`, `top_p = 0.92`), extends thermally stratified context scaling to **`n = 128`** (100% coverage of all 81 70%-identity clusters before round-robin fill), runs a prompt-composition ablation at `n = 64`, replaces ESMFold with **Boltz-2 co-folding** across **207 targets** (`199` novel + `6` Panel F benchmarks + `2` crystal controls `6EQE`, `4EB0`), and audits **24 HE-capped PET-dimer complexes** (Burgin et al. 2024).

- **Report & Index:** [`experiments/experiment_4_refinement/README.md`](experiments/experiment_4_refinement/README.md) | [`boltz2_m345_results/tables/`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/)
- **Pipeline Notebook:** [`exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb`](experiments/experiment_4_refinement/exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb) *(mirrored at [`pipeline/evaluation/evaluation.ipynb`](pipeline/evaluation/evaluation.ipynb))*
- **Diagnostic Plots:** [`exp4_boltz2_m345_summary.png`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/plots/exp4_boltz2_m345_summary.png) | [`pet_interaction_heatmap.png`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/plots/pet_interaction_heatmap.png)
- **3D PyMOL Scene:** [`render_pet_interactions.pml`](experiments/experiment_4_refinement/render_pet_interactions.pml)

### Generation, Folding & Screening Funnel

| Pipeline Metric | Observed Value | Scope / Notes |
| :--- | :---: | :--- |
| **Evo 2 (7B) Generation (`T = 0.8`)** | **`293` continuations → `199` novel** | `n ∈ {8, 16, 32, 64, 128}` + `n = 64` ablation (`max_pid < 85%`) |
| **Boltz-2 Co-Folding (`pLDDT >= 80`)** | **`207 / 207` (`100%`)** | Novel mean **`95.49`** (`87.08–98.08`); Passer mean `95.58`; Benchmarks **`97.68`** |
| **Crystal Control Accuracy (Boltz-2)** | **`6EQE`: `0.747 Å` · `4EB0`: `0.475 Å`** | Mean pLDDT `98.02` (`6EQE`) and `97.84` (`4EB0`) |
| **OpenMM AMBER14SB Relaxation** | **`207 / 207` (`100%`)** | Mean backbone RMSD **`0.1005 Å`** |
| **Stage-1 Multi-Gate Pass Rate (6 Gates)** | **`192 / 199` (`96.5%`)** | `pLDDT >= 80`, `seq_triad`, length, `NetSolP >= 0.30`, `active_site_complete`, valid docking |
| **Foldseek `tm_ref` vs. `6EQE` / `4EB0`** | **`0.9677 ± 0.0124`** | Mean across 192 Stage-1 passers (6 benchmarks: `0.995`) |
| **C-Terminal Disulfide Conservation** | **`97.9%` (`188 / 192`) passers** | `193 / 199` (`97.0%`) across all novel designs |
| **NetSolP-1.0 *E. coli* Solubility** | **`199 / 199` (`100%`) pass `>= 0.30`** | Passer mean **`0.515`** (vs. `LCC-ICCG = 0.4288`; `CamSol 3D = 0.689`) |
| **EvoEF2 Stability (`-energy/res`)** | **`5.341` passers vs. `5.512` bench** | Top-10 novel mean `5.410`; `002_TfCut2 = 5.719`, `003_LCC = 5.639` |
| **Composite Z-Score (`fitness_boltz2_hybrid`)** | **Bench `+0.558` vs. Passers `0.000`** | Top novel **`+0.891`** (`petase_n128_T0.8_seq_17`) vs. `003_LCC` **`+0.842`** |
| **HE-Capped PET-Dimer Audit (Burgin 2024)** | **`24 / 24` (`100%`) bound, `0` clashes** | 20 winners + 4 benchmarks; median `d_attack = 3.21 Å` (`2.53–6.49 Å`); `23/24` intact triad* |

*\*In the PET-dimer run, `001_IsPETase` had a displaced His–Asp distance (`8.38 Å`), and `0/24` simultaneously satisfied strict Bürgi–Dunitz angle + distance cutoffs.*

### Prompt-Composition Ablation (`n = 64, T = 0.8`) & Context-Scaling Audit

An audit of [`prompts_ablation_n064.json`](experiments/experiment_4_refinement/outputs/prompts_ablation_n064.json), [`generated_continuations_grid.tsv`](experiments/experiment_4_refinement/outputs/generated_continuations_grid.tsv), and [`ranked_exp4_candidates.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/ranked_exp4_candidates.tsv) revealed a nuanced picture:

- **Duplicate-arm caveat (3 distinct arms + 1 accidental replicate):** Because the pool only contains **11 thermophilic sequences across 11 clusters** and `prompt_sampler.py` omits `mode` from the prompt RNG seed, `ablation_thermo_curriculum_n064` and `ablation_thermo_enriched_n064` produced **50/50 bit-for-bit identical prompts** (`mean_jaccard = 1.000`). Different decoding seeds in Module 2 turned them into an independent replicate rather than two distinct prompt designs.
- **Cluster balancing → Strong novelty & diversity win:**
  - `balanced_unordered` (`n = 29` novel): median `max_pid` **`68.2%`** (`0.0%` > 75% PID; **`0/29` memorized `≥85%`** in coherent set), vs. `uniform_random` (`n = 31` novel) median **`75.0%`** (`45.2%` > 75% PID) — MWU **`p = 1.2e-5`** (prompt-level `N = 10`: `p = 0.0046`).
  - `curriculum` (**`68.8%`**, `p = 0.0034`) and `thermo_enriched` (**`70.1%`**, `p = 0.0129`) also beat `uniform_random`, and balanced arms hit **`13–17` unique pool clusters** vs. **`8`** for `uniform_random`.
- **Thermo-curriculum → Clear thermophilic-clade steering (with dilution at high `n`):**
  - *Nearest-hit thermophilic rate (`n = 64` coherent):* `curriculum` **`33.3%`** (`11/33`) and `thermo_enriched` **`31.2%`** (`10/32`) vs. `balanced_unordered` **`10.3%`** (`3/29`) and `uniform_random` **`9.4%`** (`3/32`) — pooled **`32.3%` vs. `9.8%`, OR = `4.38`, Fisher `p = 0.0023`** (novel-only: `26.3%` vs. `10.0%`, `p = 0.0295`).
  - *Contrastive `ΔLL` (novel `n = 64`):* `curriculum` (`+0.051`) and `thermo_enriched` (`+0.078`) exceeded `balanced_unordered` (`-0.002`) and `uniform_random` (`+0.002`; KW `p = 0.0238`, prompt-level `p = 0.0100`), tracking clade steering (`Spearman(ΔLL, hit_Tm) = +0.536`, `p = 3.2e-16`).
  - *Recency copy-bias & dilution:* `9/49` in-prompt `curr+enr` hits copied/matched the exact last exemplar (`051_PAZy_171_PHL-2`, `Tm = 79 °C`; `0/29` and `0/32` in unordered arms). Across context depth (`n = 8 → 128`), coherent thermo-hit rate fell as the 11 thermo exemplars were diluted (`70.6% → 80.8% → 68.8% → 33.3% → 11.4%`, `ρ = -0.509`, `p = 8.7e-11`).
- **Structural quality, stability & fitness → Null (and underpowered):** All 4 arms saturate Stage-1 pass rates (`96.6–100%`), `pLDDT` (`95.0–95.8`), `ipTM` (`0.875–0.896`), `EvoEF2` (`5.29–5.37`), and `fitness_boltz2_hybrid` (medians `+0.134`, `-0.053`, `-0.199`, `+0.141`; KW `p = 0.205`). Because `n ≈ 29/arm` only detects large effects (MDE `d = 0.74`) and `max_pid` positively correlates with `EvoEF2`/`fitness`/`pLDDT`, this does not disprove thermo-prompting—true `Tm` must be tested by MD or wet-lab assays.
- **Context scaling (`n = 8 → 128`, `curriculum`):** `boltz2_iptm` rises (`0.874 → 0.898`, MWU `p = 0.020`, `ρ = +0.221`, `p = 0.019`), while `EvoEF2` `stability_score` dips slightly (`5.405 → 5.330`, MWU `p = 0.032`; `ρ = -0.134`, `p = 0.157`).

### Top 10 Ranked Experiment 4 Candidates ([`ranked_exp4_candidates.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/ranked_exp4_candidates.tsv))

| Rank | Candidate ID | Context `n` / Mode | Boltz-2 pLDDT | `tm_ref` | Boltz-2 ipTM | Max %ID | Ser–His / His–Asp (Å) | Boltz-2 `d_attack` (Å) | Combined ΔG (kcal/mol) | EvoEF2 `-E/res` | NetSolP | Hybrid Fitness |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **`petase_n128_T0.8_seq_17`** | 128 / `curriculum` | 97.71 | 0.9824 | 0.873 | 74.7% | 2.87 / 2.77 | **2.60** | -5.273 | 5.2963 | 0.5156 | **+0.8910** |
| **2** | **`petase_n008_T0.8_seq_39`** | 8 / `curriculum` | 97.55 | 0.9663 | 0.855 | 68.8% | 2.91 / 2.79 | **2.65** | -5.692 | 5.2617 | 0.4660 | **+0.7551** |
| **3** | **`ablation_thermo_enriched_n064_T0.8_seq_10`** | 64 / `thermo_enriched`* | 96.94 | 0.9706 | 0.838 | 72.4% | 2.97 / 2.80 | 3.84 | -5.722 | 5.3832 | 0.5132 | **+0.6545** |
| **4** | **`petase_n008_T0.8_seq_1`** | 8 / `curriculum` | 95.61 | 0.9707 | 0.858 | **66.2%** | 2.85 / 2.88 | **3.03** | -5.314 | **5.4945** | 0.4780 | +0.6411 |
| **5** | **`ablation_uniform_random_n064_T0.8_seq_5`** | 64 / `uniform_random` | 97.85 | 0.9751 | **0.927** | 77.2% | 2.88 / 2.79 | 7.33 | -5.524 | 5.4811 | 0.4604 | +0.6294 |
| **6** | **`ablation_thermo_enriched_n064_T0.8_seq_4`** | 64 / `thermo_enriched`* | 97.50 | 0.9810 | 0.897 | 72.9% | 2.84 / 2.77 | 7.18 | -5.266 | 5.4605 | 0.4943 | +0.5957 |
| **7** | **`petase_n032_T0.8_seq_24`** | 32 / `curriculum` | 96.54 | 0.9688 | 0.913 | 82.6% | 2.89 / 2.78 | 6.82 | **-5.747** | 5.4444 | 0.4342 | +0.5675 |
| **8** | **`ablation_balanced_unordered_n064_T0.8_seq_26`** | 64 / `balanced_unordered` | 97.96 | 0.9756 | 0.859 | 70.0% | 2.81 / 2.78 | 3.91 | -5.435 | 5.3899 | **0.5731** | +0.5596 |
| **9** | **`petase_n064_T0.8_seq_22`** | 64 / `curriculum` | 97.06 | **0.9846** | 0.914 | 70.6% | 2.87 / 2.79 | 6.62 | -5.422 | 5.4931 | 0.5229 | +0.5489 |
| **10** | **`ablation_balanced_unordered_n064_T0.8_seq_33`** | 64 / `balanced_unordered` | **98.00** | 0.9740 | 0.911 | 71.8% | 2.87 / 2.78 | 7.82 | -5.250 | 5.3988 | 0.4529 | +0.5482 |

*\*`thermo_enriched` prompts at `n = 64` are identical to `curriculum` prompts (independent decoding seeds).*

### Head-to-Head Benchmark vs. Generated Cohort ([`benchmark_master_table_boltz2.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/benchmark_master_table_boltz2.tsv))

| Metric | Benchmark Mean (6 Standards) | Benchmark Best | Generated Mean (192 Passers) | Generated Top-10 Mean |
| :--- | :---: | :---: | :---: | :---: |
| **`mean_plddt`** | 97.678 | 98.150 (`001_IsPETase`) | 95.583 | 97.272 |
| **`tm_ref`** | 0.995 | 1.002 (`001_IsPETase` / `Fast`) | 0.968 | 0.975 |
| **`boltz2_iptm`** | 0.876 | 0.905 (`003_LCC_ICCG`) | 0.888 | 0.884 |
| **`boltz2_d_attack` (Å)** | 7.294 | 6.930 (`003_LCC_ICCG`) | 6.890 | **5.180** |
| **`combined_affinity` (kcal/mol)** | -5.224 | -5.451 (`002_TfCut2`) | -5.154 | **-5.464** |
| **`min_attack_dist` (Å)** | 3.937 | 3.170 (`001_IsPETase`) | 3.822 | 3.737 |
| **`combined_nac_score`** | 0.667 | 0.886 (`004_PHL7`) | 0.671 | 0.723 |
| **`cleft_hydrophobic_sasa` (Å²)** | 341.702 | 373.400 (`003_LCC_ICCG`) | 363.176 | 379.439 |
| **`stability_score` (`-EvoEF2/res`)** | **5.512** | **5.719 (`002_TfCut2`)** | 5.341 | 5.410 |
| **`solubility_score` (NetSolP-1.0)** | 0.481 | 0.537 (`004_PHL7`) | **0.515** | 0.491 |
| **`fitness_boltz2_hybrid`** | **+0.558** | +0.842 (`003_LCC`) | 0.000 | **+0.639** |

**Proxy calibration caveats:**
- **EvoEF2 disulfide blindness:** Empirical packing energy scores `003_LCC_ICCG` (`Tm = 94 °C`, `5.5844`) below `003_LCC` (`Tm = 71 °C`, `5.6391`) and `002_TfCut2` (`Tm = 71 °C`, `5.7194`); across the 6 benchmarks, EvoEF2 correlates only weakly with experimental `Tm` (`ρ = +0.46`, `p = 0.35`).
- **Strict NAC cutoff & `004_PHL7` outlier:** `0/192` passers and `0/6` benchmarks meet the strict simultaneous Boltz-2 ester NAC gate (whereas `161/192` passers and `5/6` benchmarks pass `2-HE(MHET)` Smina NAC); `004_PHL7` scores `-0.101` due to lower `boltz2_iptm` (`0.770`) and longer `boltz2_d_attack` (`8.58 Å`). The composite Z-score is strictly an internal triage heuristic, not proof of superior catalysis.
- **NetSolP-1.0 saturation:** `199/199` novel designs pass `>= 0.30` (mean `0.515` vs. `LCC-ICCG = 0.4288`), serving as a developability sanity check.

### Experimental Validation: 48-Target Wet-Lab Panel & 9-Target MD Shortlist

- **Wet-Lab Panel:** [`wetlab_panel_exp4_48targets.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/wetlab_panel_exp4_48targets.tsv) | [`.faa`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/wetlab_panel_exp4_48targets.faa)
- **GROMACS MD Handoff (Planned Next, `338.15 K` / 65 °C):** [`md_shortlist_9_targets.tsv`](experiments/experiment_4_refinement/outputs/boltz2_m345_results/tables/md_shortlist_9_targets.tsv) | [`exp4_targeted_gromacs_md.ipynb`](experiments/experiment_4_refinement/module_5_targeted_gromacs_md/exp4_targeted_gromacs_md.ipynb)

| Panel | Category | Count | Experimental Role |
| :---: | :--- | :---: | :--- |
| **Panel A** | Priority Structural Leads (`A_structural_lead`) | **12** | High EvoEF2 (`>= PHL7`) + intact triad + Boltz-2 `d_attack <= 3.5 Å` priority leads (`max_pid` `63.8–83.7%`) |
| **Panel B** | Deep-Novelty Farthest-Point (`B_deep_novelty`) | **12** | Maximally diverse passers (`max_pid` `59.9–66.5%`) testing distant sequence space |
| **Panel C** | `Trp159` Groove Rescues (`C_ispetase_groove_rescue`) | **8** | All `8/8` carry `W159` to probe aromatic substrate-groove rescue |
| **Panel D** | Random Gate-Passers (`D_random_control`) | **6** | Unranked Stage-1 passers calibrating composite-score enrichment |
| **Panel E** | Catalytic `Ser → Ala` Knockouts (`E_catalytic_ko_S_to_A`) | **4** | Active-site nucleophile knockouts of the top 4 Panel A leads (`petase_n008_T0.8_seq_1`, `petase_n064_T0.8_seq_4`, `petase_n008_T0.8_seq_27`, `ablation_thermo_enriched_n064_T0.8_seq_5`) |
| **Panel F** | Canonical Benchmark Standards (`F_natural_standard`) | **6** | `IsPETase`, `Fast-PETase`, `PHL7`, `TfCut2`, `WT LCC`, `LCC-ICCG` |

*(The 9-target GROMACS MD shortlist combines the top 4 Panel A leads + top 2 Panel B novelty picks + `003_LCC_ICCG`, `001_IsPETase`, and `004_PHL7`.)*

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
    ├── experiment1_initial_tests/             # Early ICL discovery (71 novel designs)
    ├── experiment_2_folding/                  # Historical rigid-docking baseline (linked only)
    ├── experiment_3_deep_exploration/         # Prior ESMFold campaign (superseded by Exp 4)
    └── experiment_4_refinement/               # Flagship: n=128 scaling, ablation, Boltz-2 M3–M5 & MD handoff
        ├── README.md                          # Experiment 4 summary, ablation notes & outputs index
        ├── exp4_boltz2_modules_3_4_5_pipeline_v2.ipynb
        ├── render_pet_interactions.pml        # PyMOL 3D visualization script for featured complexes
        ├── module_1_prompt_engineering/       # Extended-context (n=8..128) & n=64 ablation scripts
        ├── module_2_decoding_sweeps/          # T=0.8 scaling & ablation generation notebook
        ├── module_3_local_audits/             # Prior-cohort audits & sensitivity report
        ├── module_4_orthogonal_folding/       # 3-way ESMFold / Boltz-2 / Chai-1 benchmark
        ├── module_5_targeted_gromacs_md/      # Planned 9-target explicit-solvent MD notebook
        └── outputs/
            ├── boltz2_m345_results/           # Final Exp 4 tables/ (20) & plots/ (2)
            ├── designs_exp4_screened_novel.faa
            └── generated_continuations_grid.tsv
```
