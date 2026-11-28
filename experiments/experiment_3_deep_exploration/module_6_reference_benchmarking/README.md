# Module 6: Gold-Standard Reference Enzyme Benchmarking (Modules 3 + 4 + 5)

Standalone, end-to-end Colab notebook evaluating the 6 canonical PETase/cutinase reference standards (Panel F) through the complete **Module 3 + Module 4 + Module 5** pipeline for direct apples-to-apples comparison against Evo 2 generated designs.

## Reference Enzymes Evaluated
1. `001_IsPETase` — Wild-type *Ideonella sakaiensis* PETase ($T_m = 48.0^\circ\text{C}$)
2. `001_IsPETase_FastPETase` — Fast-PETase (`S121E/D186H/R224Q/N233K/R280A`, $T_m = 56.0^\circ\text{C}$)
3. `003_LCC` — Wild-type leaf-branch compost cutinase ($T_m = 71.0^\circ\text{C}$)
4. `003_LCC_ICCG` — LCC-ICCG (`Y127G/D238C/F243I/S283C`, $T_m = 94.0^\circ\text{C}$)
5. `004_PHL7` — Wild-type PHL7 ($T_m = 79.0^\circ\text{C}$)
6. `002_TfCut2` — Wild-type *Thermobifida fusca* cutinase TfCut2 ($T_m = 71.0^\circ\text{C}$)

## Files
- `exp3_module_6_reference_benchmarking.ipynb` — Complete runnable Colab notebook (GPU or CPU).
- `create_colab_notebook.py` — Generator script for the notebook.
