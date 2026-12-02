# Experiments Suite: De Novo PETase Design via Genomic In-Context Learning

This directory houses the experimental campaigns for designing and validating **de novo plastic-degrading enzymes (PET hydrolases)** using the nucleotide autoregressive foundation model **Evo 2 (7B)**.

---

## Navigation & Quick Links
- **[Main Project README (`../README.md`)](../README.md)**
- **[Experiment 1: In-Context Learning & Generation (`experiment1_initial_tests/README.md`)](experiment1_initial_tests/README.md)**
- **[Experiment 2: Structural Validation & Active-Site Architecture (`experiment_2_folding/README.md`)](experiment_2_folding/README.md)**
- **[Experiment 3: Combined Results Report (`experiment_3_deep_exploration/exp3_combined_results_report.ipynb`)](experiment_3_deep_exploration/exp3_combined_results_report.ipynb)**
  - [Module 3: Structural Relaxation & Induced-Fit Docking (`README.md`)](experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/README.md)
  - [Module 6: Reference Benchmarking (`README.md`)](experiment_3_deep_exploration/module_6_reference_benchmarking/README.md)

---

## Experimental Progression

```mermaid
flowchart TD
    subgraph DataPrep ["Data Preparation (Phases 1 & 2)"]
        D1["Raw Databases<br/>PANDA + PAZy + PlasticDB"] --> D2["phase1_build_pool.py<br/>Homology Gating & Greedy 90% Cluster"]
        D2 --> D3["139 Mature PETases<br/>(petase_pool.fasta)"]
        D3 --> D4["phase2_codon_cache.py<br/>CodonTransformer (E. coli Binned)"]
        D4 --> D5["Codon Cache JSON<br/>(petase_codons.json)"]
    end

    subgraph Exp1 ["Experiment 1: Generation & Discovery"]
        D5 --> E1["exp1_initial_discovery.ipynb<br/>Evo 2 (7B) In-Context Generation<br/>n ∈ {2, 4, 8, 16, 32, 64}"]
        E1 --> E2["Screening Funnel<br/>CDS extraction → Coherence → Novelty < 85%"]
        E2 --> E3["71 Curated Novel De Novo Designs<br/>(designs_71_novel.faa)"]
    end

    subgraph Exp2 ["Experiment 2: Structural Validation & Gating"]
        E3 --> V1["ESMFold Tertiary Folding<br/>pLDDT >= 80.0 Filter<br/>(70 / 71 Passed, Mean = 90.5)"]
        V1 --> V2["Foldseek Alignment vs 6EQE & 4EB0<br/>(Mean TM = 0.95, RMSD = 1.4 Å)"]
        V2 --> V3["Alignment-Based Active-Site 3D Audit<br/>(66 Triads Intact, 68 Sequence Triads)"]
        V3 --> V4["Native-Frame Smina Reactive Docking<br/>SMARTS Ester C_ester Detection & 0 Clash Artifacts<br/>(Mean ΔG = -6.19 kcal/mol, Min Attack = 3.42 Å)"]
        V4 --> V5["Plausibility Gating (68 Passers)<br/>Controlled Wet-Lab Panel (Panels A–F)"]
    end

    subgraph Exp3 ["Phase 3: Experiment 3 Deep Exploration & Benchmarking (Modules 1–6)"]
        V5 --> M12["Modules 1–2: Stratified 70%-Cluster Prompts<br/>Temperature Sweeps & Contrastive ΔLL (140 Designs)"]
        M12 --> M3["Module 3: ESMFold (139/140 pLDDT>=80) → OpenMM (0.1162 Å)<br/>Pocket Audit (129/139) → Flexible Smina 2-HE & 3PET"]
        M3 --> M45["Modules 4–5: Cleft SASA, Disulfides, EvoEF2 & NetSolP-1.0<br/>6-Gate Stage-1 (127/140) → Z-Score → 48-Target Panel"]
        M45 --> M6["Module 6: Head-to-Head vs 6 Reference PETases<br/>(Mesophilic Ceiling & Smina Goodhart Diagnostics)"]
    end
```

---

## Directory Index & Experiment Summaries

### [1. Experiment 1: In-Context Learning for De Novo PETase Generation](experiment1_initial_tests/README.md)
- **Path:** [`experiments/experiment1_initial_tests/`](experiment1_initial_tests/)
- **Notebook:** [`exp1_initial_discovery.ipynb`](experiment1_initial_tests/exp1_initial_discovery.ipynb)
- **Focus:** Demonstrating that in-context learning with nucleotide foundation models (Evo 2 7B) generates functional enzyme coding sequences without explicit structural backbones or fine-tuning.
- **Key Protocol:**
  - Evaluated context depths $n \in \{2, 4, 8, 16, 32, 64\}$ across 10 independent prompt draws and 4 samples per prompt (240 total generated sequences).
  - Built a 4-stage automated screening funnel: CDS parsing $\rightarrow$ mature length window (241–306 aa) $\rightarrow$ family coherence (MMseqs2 $E < 0.01$) $\rightarrow$ sequence novelty ($< 85.0\%$ max identity to training pool).
- **Core Results:**
  - Novel coherent yield scaled monotonically from **0.0% at $n=2$** to **65.0% at $n=64$**.
  - Curated **71 novel de novo PETase designs** ([`designs_71_novel.faa`](experiment1_initial_tests/designs_71_novel.faa)).

---

### [2. Experiment 2: Structural Validation, Active-Site Architecture & Multi-Parametric Ranking](experiment_2_folding/README.md)
- **Path:** [`experiments/experiment_2_folding/`](experiment_2_folding/)
- **Notebook:** [`exp2_structural_validation_and_biased_icl.ipynb`](experiment_2_folding/exp2_structural_validation_and_biased_icl.ipynb)
- **Scripts:** [`run_structural_validation_v2.py`](experiment_2_folding/run_structural_validation_v2.py) & [`rank_v2.py`](experiment_2_folding/rank_v2.py)
- **Focus:** Multi-tiered atomic-resolution validation of the 71 curated designs from Experiment 1 to evaluate foldability, active-site integrity, and substrate binding.
- **Key Results from Audited Pipeline:**
  - **70 / 71 designs (98.6%)** adopted high-confidence globular folds ($\text{mean pLDDT} = 90.5$).
  - **66 / 70 designs (94.3%)** formed pristine catalytic triads within operative hydrogen-bonding distances, while **68 / 70 (97.1%)** possess intact sequence triads.
  - **0 clash artifacts (< 2.2 Å):** Capture of native coordinates before superposition eliminated all previous coordinate-frame clash bugs.
  - Smina reactive docking against **2-HE(MHET)** achieved binding affinities down to **$-7.20\text{ kcal/mol}$** (mean: **$-6.19\text{ kcal/mol}$**) and clean physical attack distances ($3.42\text{ \AA} - 9.84\text{ \AA}$).
  - Standout Candidates:
    - **`petase_64_seq_34` (Overall Champion):** Top rank (0.7087) with 94.0 pLDDT, 0.9602 TM-score, pristine catalytic triad (2.85 Å / 2.86 Å), strong binding affinity ($-6.0\text{ kcal/mol}$), physical attack distance of **$3.76\text{ \AA}$**, and extreme sequence novelty (**60.9% identity** — over 100 mutations from the nearest known PETase).
    - **`petase_32_seq_21`:** Tightest physical attack approach at **$3.42\text{ \AA}$**, $\Delta G = -6.1\text{ kcal/mol}$, and 55.7% sequence identity.
    - **`petase_16_seq_11`:** Structural purity champion with **95.0 pLDDT**, 0.9660 TM-score, and sub-angstrom triad (2.88 Å / 2.86 Å).
  - Selected a **controlled wet-lab testing panel** ([`results/wetlab_panel_v2.tsv`](experiment_2_folding/results/wetlab_panel_v2.tsv)) balancing structure leads, diverse sequences, random controls, rescued designs, knockouts, and natural benchmarks.

---

### [3. Experiment 3: Modular Deep Exploration, Relaxation, EvoEF2/NetSolP Triage & Benchmarking](experiment_3_deep_exploration/exp3_combined_results_report.ipynb)
- **Path:** [`experiments/experiment_3_deep_exploration/`](experiment_3_deep_exploration/)
- **Combined Report:** [`exp3_combined_results_report.ipynb`](experiment_3_deep_exploration/exp3_combined_results_report.ipynb)
- **Module Guides:** [Module 3 README](experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/README.md) | [Module 6 README](experiment_3_deep_exploration/module_6_reference_benchmarking/README.md) | [Modular Plan](experiment_3_deep_exploration/experiment_3_modular_plan.md)
- **Focus:** Eliminating rigid-docking rotamer clashes, taxonomic/thermal skew, score compression, and proxy saturation via a 6-module biophysical pipeline across `140` novel Evo 2 designs and `6` gold-standard PETase references.
- **Key Updated Outcomes (Modules 3, 4+5 & 6):**
  - **Module 3:** `139 / 140` (`99.3%`) folded with `pLDDT >= 80.0` (mean `90.537`), `139 / 139` minimized cleanly via OpenMM AMBER14SB (`0.1162 Å` mean backbone RMSD), `129 / 139` complete pockets entered flexible Smina docking (`2-HE(MHET)` mean `-5.149 kcal/mol`; `70` gated to `3PET` mean `-5.459 kcal/mol`).
  - **Module 4 (EvoEF2 + NetSolP-1.0 + CamSol 3D):** Replaced TemStaPro and heuristic solubility with raw **EvoEF2** `-energy/res` (`stability_score` mean `5.037 kcal/mol/res`, top-10 mean `5.322`, right around `Fast-PETase = 5.310` and below `WT LCC = 5.566`—an honest mesophilic stability ceiling; unvalidated linear `predicted_tm` removed, and `EvoEF2` notes disulfide entropic blindness on `LCC-ICCG`), **NetSolP-1.0 (`ESM12`)** (`140 / 140 >= 0.30` developability sanity check matching/exceeding `LCC-ICCG = 0.3575`, mean `0.516`), **CamSol 3D** (mean `0.705`), `cleft_hydrophobic_sasa` (mean `378.89 Å²`), and `130 / 140` C-terminal disulfides.
  - **Module 5 (6-Gate Triage & 48-Target Panel):** `127 / 140` (`90.7%`) passed all 6 binary gates (`active_site_complete` and `combined_affinity < 0` strictly enforced); top internal heuristic Z-score **`petase_n064_T0.8_seq_38`** reached `+1.0426` (*caveat:* in the pre-rerun TSVs, `tm_ref = 0.850` defaulted due to missing `foldseek_vs_references.m8`, zeroing `0.20 * Z(TM_ref)`; patched Colab notebooks now require/generate `.m8` and rename Panel A to `A_structural_lead`). Assembled `wetlab_panel_exp3_48targets.tsv` / `.faa` (`12` A + `12` B + `8` C + `6` D + `4` E + `6` F).
  - **Module 6 (Gold-Standard Benchmarking):** Evaluated `003_LCC`, `002_TfCut2`, `004_PHL7`, `001_IsPETase_FastPETase`, `003_LCC_ICCG`, and `001_IsPETase` through the identical Modules 3–5 pipeline. Exposes Goodhart's Law on Smina/cleft-SASA Z-scoring (`003_LCC_ICCG` ranks `5th / 6` at `+0.0205` and `IsPETase`/`Fast-PETase` fail the `2-HE` coarse steric gate), confirming Z-scores are internal triage heuristics rather than benchmarks of catalytic superiority.

---

## Cross-Experiment Comparison & Summary

| Parameter | Phase 1 (Data Prep) | Experiment 1 (Discovery) | Experiment 2 (Validation & Gating) | Experiment 3 (Modules 1–6) |
| :--- | :--- | :--- | :--- | :--- |
| **Input Sequences** | 3 databases (PANDA, PAZy, PlasticDB) | 139 non-redundant mature PETases | 71 novel de novo designs | 140 stratified-sweep designs + 6 ref standards |
| **Primary Method** | Homology gating & CodonTransformer | Evo 2 (7B) in-context autoregression | ESMFold + Foldseek + Alignment Audit + Native Smina | OpenMM + Flexible Dual-Ligand Smina + EvoEF2 + NetSolP-1.0 + 6-Gate Z-Score |
| **Output Library** | `petase_pool.fasta` & `petase_codons.json` | 71 novel designs (`designs_71_novel.faa`) | Ranked Table (70 docked PDBQTs) & v2 Panel | 127 Stage-1 Passers, 48-Target Panel (`wetlab_panel_exp3_48targets.tsv`) & Module 6 Benchmark |
| **Key Metric** | Identity $\le 90\%$, Coverage $\ge 70\%$ | Yield vs context depth ($0\% \rightarrow 65\%$) | 66 Intact Triads (94.3%), Mean $\Delta G = -6.19\text{ kcal/mol}$ | 139/140 Folded, 127 Stage-1 Passers, Mesophilic EvoEF2 Ceiling (`5.037`) & 48-Target Panel |
| **Status** | Completed | Completed | Completed & Validated | Completed & Benchmarked |

---

## Reproducing the Experiments

### 1. Environment Setup
```bash
pip install -r requirements.txt
pip install torch transformers accelerate biopython rdkit pandas numpy matplotlib
```

### 2. Execution Order
1. **Pool Curation:**
   ```bash
   python phase1_build_pool.py --panda data/panda.xlsx --pazy data/pazy_proteins.fasta --plasticdb data/PlasticDB.fasta
   ```
2. **Codon Caching:**
   ```bash
   python phase2_codon_cache.py
   ```
3. **Experiment 1 (Generation):** Run [`experiments/experiment1_initial_tests/exp1_initial_discovery.ipynb`](experiment1_initial_tests/exp1_initial_discovery.ipynb).
4. **Experiment 2 (Structural Validation & Gating):**
   ```bash
   # Run structural validation and native-frame Smina reactive docking:
   python experiments/experiment_2_folding/run_structural_validation_v2.py \
       --fasta experiments/experiment1_initial_tests/designs_71_novel.faa \
       --out experiments/experiment_2_folding/results \
       --device cuda

   # Generate the controlled wet-lab panel:
   python experiments/experiment_2_folding/rank_v2.py . experiments/experiment_2_folding/results
   ```
   Or execute [`experiments/experiment_2_folding/exp2_structural_validation_and_biased_icl.ipynb`](experiment_2_folding/exp2_structural_validation_and_biased_icl.ipynb).
5. **Experiment 3 (Modules 1–6 Deep Exploration & Benchmarking):**
   - Run Module 3 ([`exp3_module_3_structural_relaxation_and_docking.ipynb`](experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/exp3_module_3_structural_relaxation_and_docking.ipynb)), Modules 4 & 5 ([`exp3_module_4_and_5_triage_and_panel.ipynb`](experiment_3_deep_exploration/module_5_triage_and_panel/exp3_module_4_and_5_triage_and_panel.ipynb)), and Module 6 ([`exp3_module_6_reference_benchmarking.ipynb`](experiment_3_deep_exploration/module_6_reference_benchmarking/exp3_module_6_reference_benchmarking.ipynb)), then inspect the aggregated report in [`exp3_combined_results_report.ipynb`](experiment_3_deep_exploration/exp3_combined_results_report.ipynb).
