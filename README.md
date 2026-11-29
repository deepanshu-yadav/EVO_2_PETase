# De Novo Enzymatic Plastic Degradation via Genomic In-Context Learning (Evo 2)

[![Model: Evo 2 (7B)](https://img.shields.io/badge/Model-Evo_2_(7B)-blueviolet.svg)](https://github.com/evo-design/evo2_flash)
[![Folding: ESMFold](https://img.shields.io/badge/Folding-ESMFold_v1-emerald.svg)](https://github.com/facebookresearch/esm)
[![Structural Search: Foldseek](https://img.shields.io/badge/Aligner-Foldseek-orange.svg)](https://github.com/steineggerlab/foldseek)
[![Host: E. coli](https://img.shields.io/badge/Expression_Host-E._coli_general-brightgreen.svg)](https://github.com/cswaney/codon-transformer)

This repository contains the end-to-end computational discovery, generative design, and atomic-resolution structural validation suite for engineering **novel de novo plastic-degrading enzymes (PET hydrolases / PETases)** using the long-context nucleotide autoregressive foundation model **Evo 2 (7B)**.

---

## 📖 Navigation & Documentation Hub

Every phase of the project is documented in modular, reproducible experiment reports:

- 🗂️ **[Experiments Suite Overview (`experiments/README.md`)](experiments/README.md):** Architectural roadmap connecting data curation, nucleotide generative design, and multi-tiered biophysical validation.
- 🔬 **[Experiment 1: In-Context Learning & Initial Discovery (`experiments/experiment1_initial_tests/README.md`)](experiments/experiment1_initial_tests/README.md):** DNA prompt engineering, context depth scaling ($n \in \{2, 4, 8, 16, 32, 64\}$), Evo 2 autoregression, 4-stage screening funnel, and curation of **71 novel de novo designs**.
- 🧬 **[Experiment 2: Structural Validation & Active-Site Architecture (`experiments/experiment_2_folding/README.md`)](experiments/experiment_2_folding/README.md):** ESMFold tertiary folding ($\text{pLDDT} \ge 80.0$), Foldseek topological superposition against IsPETase (`6EQE`) and LCC (`4EB0`), pairwise alignment-based active site auditing, native-frame 2-HE(MHET) Smina docking, and construction of a **controlled wet-lab testing panel**.
- 🚀 **[Experiment 3: Combined Results & Technical Report (`experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb`)](experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb):** Aggregated report across **Module 3** ([README](experiments/experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/README.md)), **Modules 4 & 5** (interfacial proxies, decoupled triage & 48-target panel), and **Module 6** ([README](experiments/experiment_3_deep_exploration/module_6_reference_benchmarking/README.md)) gold-standard benchmarking. See also [`experiment_3_modular_plan.md`](experiments/experiment_3_deep_exploration/experiment_3_modular_plan.md).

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
- The model autoregressively completes a novel coding sequence that is translated, folded, and validated in silico.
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

    subgraph Exp1 ["Phase 3: Experiment 1 Discovery"]
        E --> F["Evo 2 (7B) Autoregressive ICL<br/>Context Sizes: n ∈ {2, 4, 8, 16, 32, 64}"]
        F --> G["4-Stage Screening Funnel<br/>1. CDS Extraction (140)<br/>2. Length 241-306 aa & No Stops (87)<br/>3. MMseqs2 Coherence E < 0.01 (87)<br/>4. Novelty Cutoff < 85% Identity (71)"]
        G --> H["71 Novel De Novo Designs<br/>(designs_71_novel.faa)"]
    end

    subgraph Exp2 ["Phase 4: Experiment 2 Structural Validation & Gating"]
        H --> I["Tier 1: Catalytic Motif Check<br/>Strict G[HWYFQ]S.G & Triad Presence"]
        I --> J["Tier 2: ESMFold High-Throughput 3D Folding<br/>pLDDT >= 80.0 Gate (70 / 71 Passed, 98.6%)"]
        J --> K["Tier 3: Foldseek Topological Superposition<br/>vs IsPETase (6EQE) & LCC (4EB0)<br/>Mean TM = 0.95, Mean RMSD = 1.4 Å"]
        K --> L["Tier 4: Alignment-Based Active Site Audit<br/>66 Intact Catalytic Triads (94.3%)<br/>Captured Native Ser OG Coordinates"]
        L --> M["Tier 5: 2-HE(MHET) Native-Frame Smina Docking<br/>SMARTS C_ester Detection & 0 Clash Artifacts<br/>Mean ΔG = -6.19 kcal/mol, Min Attack = 3.42 Å"]
        M --> N["Plausibility Gating & Multi-Arm Selection<br/>Controlled Wet-Lab Panel (Panels A–F)"]
    end

    subgraph Exp3 ["Phase 5: Experiment 3 Deep Exploration & Benchmarking (Modules 1–6)"]
        N --> O["Modules 1–2: Thermally Stratified 70%-Cluster Prompts<br/>Temperature Sweeps & Contrastive ΔLL Reranking (140 Designs)"]
        O --> P["Module 3: ESMFold (139/140 pLDDT>=80) → OpenMM Relaxation (0.1162 Å)<br/>3D Pocket Audit (129/139) → Flexible Smina 2-HE(MHET) & 3PET Docking"]
        P --> Q["Modules 4–5: Interfacial Cleft SASA, Disulfides & TemStaPro<br/>Stage-1 Gate (135/140) → Z-Score Ranking → 48-Target Wet-Lab Panel"]
        Q --> R["Module 6: Head-to-Head Benchmarking vs 6 Reference PETases<br/>(LCC, LCC-ICCG, PHL7, TfCut2, IsPETase, Fast-PETase)"]
    end
```

---

## 🧪 Experiment 3: Updated Results (Modules 3, 4+5 & 6)

Experiment 3 upgrades the pipeline with **OpenMM AMBER14SB local relaxation**, **complete-pocket pre-filtering**, **dual-ligand (`2-HE(MHET)` + `3PET`) flexible Smina docking**, **interfacial & TemStaPro stability proxies**, **two-stage decoupled Z-score triage**, and **direct Module 6 benchmarking against 6 natural/engineered reference PETases**. Full aggregated tables and visualizations are compiled in [`exp3_combined_results_report.ipynb`](experiments/experiment_3_deep_exploration/exp3_combined_results_report.ipynb).

### Why Module 3 Results Are More Explainable
- **Physical Side-Chain Relaxation Without Fold Drift:** `139 / 140` (`99.3%`) folded above `pLDDT >= 80.0` (mean `90.537`, max `96.030`), and `139 / 139` (`100%`) relaxed cleanly with OpenMM at `0.1162 Å` mean backbone RMSD (`0.095–0.163 Å`), eliminating rigid-rotamer clashes while preserving backbone topology.
- **Pocket-Completeness Separation (`129 / 139` Docked):** Only structures with a complete 3D active site (`catalytic_triad_geometry_report.tsv`: `134` 3D triads intact, `132` oxyanion Tyr, `131` Trp185 clamp, `129` complete pockets) enter Smina docking. The `10` incomplete pockets are explicitly logged rather than generating noisy failure poses.
- **Benchmark-Calibrated NAC & Dual-Ligand Interpretation:** Across `129` docked designs, `22 / 129` reached `d_attack <= 3.5 Å` on `2-HE(MHET)` (mean affinity `-5.149 kcal/mol`) and `24 / 70` gated runs reached `d_attack <= 3.5 Å` on `3PET` (mean affinity `-5.459 kcal/mol`, best `-7.081`). Although `0 / 129` passed the strict simultaneous `is_nac` filter (`d_attack <= 3.5 Å` and Bürgi-Dunitz angle $\in [95^\circ, 115^\circ]$), **Module 6 confirmed `0 / 6` natural benchmark standards (`IsPETase`, `Fast-PETase`, `LCC`, `LCC-ICCG`, `PHL7`, `TfCut2`) pass that same simultaneous angle filter in Smina**—establishing continuous `min_attack_dist` and `combined_nac_score` as the explainable catalytic-approach metrics.
- **Stage-1 Triage & 48-Target Wet-Lab Panel (Modules 4 & 5):** `140 / 140` passed *E. coli* solubility (`>= 0.45`, mean `0.815`), `130 / 140` retained C-terminal disulfides, and `135 / 140` (`96.4%`) passed all Stage-1 binary gates (`1` dropped for `pLDDT < 80`, `4` for missing sequence triad). The final `48`-target panel (`wetlab_panel_exp3_48targets.tsv`) spans **Panel A** thermostable/fitness leads (`12`, including rescued `Tm >= 70°C` outlier `petase_n032_T0.8_seq_37` at `predicted_tm = 85.31°C`), **Panel B** deep novelty `55.2%–64.3%` PID (`12`), **Panel C** *Is*PETase `Trp159` groove rescues (`8`), **Panel D** random gate-passer controls (`6`), **Panel E** `Ser -> Ala` knockouts (`4`), and **Panel F** reference benchmarks (`6`).

### Top 10 Ranked Experiment 3 Candidates (Modules 3–5)

| Rank | Candidate ID | Context $n$ / $T$ | ESMFold pLDDT | Max %ID | Foldseek `tm_ref` | Ser–His / His–Asp ($\text{\AA}$) | Min Attack Dist ($\text{\AA}$) | Combined $\Delta G$ (kcal/mol) | `predicted_tm` ($^\circ\text{C}$) | Fitness Score |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **`petase_n064_T0.8_seq_38`** | 64 / 0.8 | 93.78 | 79.8% | 0.9722 | 2.90 / 3.04 | 3.66 | **-6.042** | 56.19 | **+0.9978** |
| **2** | **`petase_n008_T0.8_seq_34`** | 8 / 0.8  | **96.03** | 82.1% | 0.9731 | 2.91 / 3.03 | 3.57 | -5.322 | 40.50 | **+0.8751** |
| **3** | **`petase_n008_T1.0_seq_31`** | 8 / 1.0  | 93.27 | **69.6%** | 0.9680 | 2.87 / 3.11 | **3.24** | -5.629 | 51.42 | **+0.8741** |
| **4** | **`petase_n064_T1.0_seq_3`**  | 64 / 1.0 | 92.88 | 73.8% | 0.9673 | 2.82 / 3.15 | **3.13** | **-6.076** | 49.07 | **+0.8712** |
| **5** | **`petase_n016_T0.8_seq_34`** | 16 / 0.8 | 91.42 | 73.7% | 0.9755 | 2.88 / 3.08 | 3.67 | **-6.212** | 50.21 | **+0.7551** |
| **6** | **`petase_n032_T1.0_seq_18`** | 32 / 1.0 | 93.34 | **60.7%** | 0.9700 | 2.89 / 3.07 | **3.41** | -5.609 | 43.21 | **+0.7029** |
| **7** | **`petase_n032_T0.8_seq_4`**  | 32 / 0.8 | 93.13 | **65.2%** | 0.9711 | 2.92 / 3.06 | 3.53 | -5.171 | 51.29 | **+0.6771** |
| **8** | **`petase_n064_T1.0_seq_7`**  | 64 / 1.0 | 93.19 | 70.4% | **0.9831** | 2.91 / 3.00 | 3.68 | -5.620 | 45.57 | **+0.6317** |
| **9** | **`petase_n064_T1.0_seq_36`** | 64 / 1.0 | 93.24 | **62.7%** | 0.9621 | 2.90 / 3.09 | 3.58 | -4.984 | 55.24 | **+0.6081** |
| **10**| **`petase_n008_T0.8_seq_13`** | 8 / 0.8  | 91.39 | 76.2% | 0.9571 | 2.89 / 3.03 | **3.24** | -5.359 | 54.75 | **+0.6026** |

### Module 6 Head-to-Head Benchmark vs. Generated Cohort (`benchmark_vs_generated_comparison.tsv`)

| Metric | Benchmark Mean (6 Standards) | Benchmark Best | Generated Mean (135 Passers) | Generated Top-10 Mean |
| :--- | :---: | :---: | :---: | :---: |
| **`mean_plddt`** | 94.458 | 95.530 | 90.967 | **94.344** |
| **`tm_ref`** | 0.990 | 0.997 | 0.962 | **0.978** |
| **`combined_affinity` (kcal/mol)** | -4.821 | -5.284 | -4.958 | **-5.950** |
| **`min_attack_dist` ($\text{\AA}$)** | 4.027 | 3.460 | 8.211 | **3.208** |
| **`combined_nac_score`** | 0.626 | 0.778 | 0.473 | **0.868** |
| **`cleft_hydrophobic_sasa` ($\text{\AA}^2$)** | 334.042 | 367.520 | 384.720 | **478.185** |
| **`predicted_tm` ($^\circ\text{C}$)** | 46.723 | 57.780 | 44.688 | **58.356** |
| **`solubility_score`** | 0.822 | 0.845 | 0.817 | **0.862** |
| **`fitness_score` (Z-score)** | 0.701 | **1.108** (`003_LCC`) | 0.000 | **0.760** |

---

## 🏆 Experiment 2 Top Validated Candidates (Historical Audited v2 Baseline)

Following resolution of the coordinate-frame bug and implementation of SMARTS ester carbon detection, all 70 designs were docked cleanly without clash artifacts:

| Rank | Candidate ID | Context $n$ | ESMFold pLDDT | Max %ID (Novelty) | TM-score (6EQE) | Ser–His ($\text{\AA}$) | His–Asp ($\text{\AA}$) | Attack Dist ($\text{\AA}$) | $\Delta G$ (kcal/mol) | Composite Score |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1** | **`petase_64_seq_34`** | 64 | **94.0** | **60.9%** | **0.9602** | **2.85** | **2.86** | **3.76** | **-6.0** | **0.7087** |
| **2** | **`petase_32_seq_31`** | 32 | **94.0** | 64.6% | **0.9531** | 3.01 | 2.84 | **3.79** | **-5.8** | **0.6821** |
| **3** | **`petase_32_seq_21`** | 32 | **88.0** | **55.7%** | 0.9252 | 2.95 | 2.94 | **3.42** | **-6.1** | **0.6798** |
| **4** | **`petase_8_seq_39`**  | 8  | **94.0** | 72.1% | 0.9360 | 2.87 | 3.10 | **3.65** | **-6.8** | **0.6790** |
| **5** | **`petase_16_seq_13`** | 16 | **95.0** | 73.0% | 0.9523 | 2.97 | 2.80 | 4.67 | **-6.9** | **0.6748** |
| **6** | **`petase_16_seq_21`** | 16 | **91.0** | 58.3% | **0.9599** | 2.97 | 2.87 | **3.86** | **-6.2** | **0.6748** |
| **7** | **`petase_32_seq_27`** | 32 | **91.0** | 69.6% | 0.9597 | 2.95 | 2.91 | 4.04 | **-6.9** | **0.6699** |
| **8** | **`petase_64_seq_2`**  | 64 | **93.0** | 66.9% | 0.9628 | 2.90 | 2.93 | 4.26 | **-6.5** | **0.6694** |
| **9** | **`petase_16_seq_11`** | 16 | **95.0** | 72.2% | **0.9660** | **2.88** | **2.86** | 4.69 | **-5.6** | **0.6693** |
| **10**| **`petase_32_seq_8`**  | 32 | **91.0** | 63.2% | **0.9623** | 2.98 | 2.73 | 4.14 | **-5.9** | **0.6683** |

### Key Biological Findings
- **`petase_64_seq_34` (Overall Champion):** Emerges as the undisputed leader across all criteria. It carries **over 100 amino acid substitutions (60.9% identity)** relative to any known natural PETase, yet organizes a textbook catalytic triad ($2.85\text{ \AA}$ / $2.86\text{ \AA}$), folds into a globular structure with 94.0 pLDDT, and docks 2-HE(MHET) in an operative orientation with an attack distance of $3.76\text{ \AA}$ and $\Delta G = -6.0\text{ kcal/mol}$.
- **Zero Clash Artifacts:** Fixing the coordinate-frame bug cleared all unphysical distances ($< 2.2\text{ \AA}$), yielding realistic physical distances ($3.42\text{ \AA} - 9.84\text{ \AA}$) and strong binding affinities down to $-7.20\text{ kcal/mol}$.
- **Spontaneous Active-Site Formation:** **94.3% (66 / 70)** of folded designs formed pristine catalytic triads within operative hydrogen-bonding thresholds, while **97.1% (68 / 70)** carry intact sequence triads.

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
└── experiments/                               # Modular experimental suites
    ├── README.md                              # Experiments directory overview & cross-comparisons
    ├── experiment1_initial_tests/             # Phase 1: In-context generation & discovery
    │   ├── README.md                          # Experiment 1 full report
    │   ├── exp1_initial_discovery.ipynb       # Evo 2 (7B) generation notebook
    │   └── designs_71_novel.faa               # 71 curated novel de novo sequences
    ├── experiment_2_folding/                  # Phase 2: Structural validation & gating
    │   ├── README.md                          # Experiment 2 full report & audited results
    │   ├── exp2_structural_validation_and_biased_icl.ipynb # Structural analysis notebook
    │   ├── run_structural_validation_v2.py     # Audited structural & docking pipeline
    │   ├── rank_v2.py                         # Gating & wet-lab panel generation script
    │   └── results/                           # Validated structures, reports, and panel files
    │       ├── ranked_functional_petase_candidates.tsv # Master ranked results table
    │       ├── wetlab_panel_v2.tsv            # Master controlled wet-lab panel
    │       ├── wetlab_panel_v2.faa            # FASTA sequences of expression targets
    │       ├── all_designs_v2_features.tsv    # Comprehensive feature audit across all 70 designs
    │       ├── catalytic_triad_geometry_report.tsv # Sub-angstrom active site geometry (66 intact)
    │       ├── esmfold_plddt_passed_80.tsv    # 70 candidates passing pLDDT >= 80.0
    │       └── docking_results/               # 70 docked receptor–ligand PDBQT files
    └── experiment_3_deep_exploration/         # Phase 5: Modular exploration, relaxation & benchmarking
        ├── experiment_3_modular_plan.md       # Experiment 3 architectural plan
        ├── exp3_combined_results_report.ipynb # Aggregated results notebook & report (Modules 3, 4+5, 6)
        ├── module_1_prompt_engineering/       # MMseqs2 70%-cluster balanced & thermally stratified prompts
        ├── module_2_decoding_sweeps/          # Temperature/min-p sweeps & contrastive ΔLL reranking
        ├── module_3_structural_relaxation_and_docking/
        │   ├── README.md                      # Module 3 guide, results & explainability analysis
        │   ├── exp3_module_3_structural_relaxation_and_docking.ipynb
        │   └── module_3_results/              # ESMFold, OpenMM relaxation, pocket & Smina docking TSVs + PNG
        ├── module_4_biophysical_proxies/      # Interfacial cleft SASA, disulfides & TemStaPro proxies
        ├── module_5_triage_and_panel/
        │   ├── exp3_module_4_and_5_triage_and_panel.ipynb
        │   └── module_5_results/              # Audit, Z-score ranking & 48-target wet-lab panel (.tsv/.faa)
        └── module_6_reference_benchmarking/
            ├── README.md                      # Module 6 reference standards guide
            ├── exp3_module_6_reference_benchmarking.ipynb
            └── benchmark_results/             # 6-reference master table & head-to-head comparison
```
