#!/usr/bin/env python3
"""Prepare the 30-target orthogonal structure validation shortlist for Experiment 4.

Selects from the audited Experiment 3 48-target wet-lab panel:
  - 12 Panel A leads (A_structural_lead)
  - 12 Panel B deep-novelty designs (B_deep_novelty, 55-65% max PID)
  -  6 Panel F canonical PETase benchmarks (F_natural_standard)

Exports:
  - shortlist_30_targets.tsv
  - shortlist_30_targets.faa
  - boltz2_yamls/*.yaml (apo and holo 2-HE(MHET) co-folding inputs)
  - chai1_fastas/*.fasta (Chai-1 protein + ligand FASTA inputs)
"""
import pathlib
import pandas as pd

REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
PANEL_TSV = (
    REPO_ROOT
    / "experiments"
    / "experiment_3_deep_exploration"
    / "module_5_triage_and_panel"
    / "module_5_results"
    / "wetlab_panel_exp3_48targets.tsv"
)
OUT_DIR = pathlib.Path(__file__).resolve().parent / "outputs"
LIGAND_SMILES_2HE_MHET = "O=C(O)c1ccc(C(=O)OCCO)cc1"


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    boltz_apo_dir = OUT_DIR / "boltz2_yamls_apo"
    boltz_holo_dir = OUT_DIR / "boltz2_yamls_holo_2he"
    chai_dir = OUT_DIR / "chai1_fastas"
    for d in (boltz_apo_dir, boltz_holo_dir, chai_dir):
        d.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(PANEL_TSV, sep="\t")
    arms = ["A_structural_lead", "B_deep_novelty", "F_natural_standard"]
    shortlist = df[df["panel"].isin(arms)].copy().reset_index(drop=True)

    shortlist.to_csv(OUT_DIR / "shortlist_30_targets.tsv", sep="\t", index=False)
    with open(OUT_DIR / "shortlist_30_targets.faa", "w", encoding="utf-8") as f:
        for _, r in shortlist.iterrows():
            f.write(f">{r['id']} panel={r['panel']} max_pid={r['max_pid']}\n{r['sequence']}\n")

    for _, r in shortlist.iterrows():
        tid = str(r["id"])
        seq = str(r["sequence"]).strip().upper().replace("*", "")

        # Boltz-2 Apo YAML
        apo_yaml = (
            "version: 1\n"
            "sequences:\n"
            "  - protein:\n"
            "      id: A\n"
            f"      sequence: {seq}\n"
        )
        (boltz_apo_dir / f"{tid}.yaml").write_text(apo_yaml, encoding="utf-8")

        # Boltz-2 Holo YAML (protein + 2-HE(MHET))
        holo_yaml = (
            "version: 1\n"
            "sequences:\n"
            "  - protein:\n"
            "      id: A\n"
            f"      sequence: {seq}\n"
            "  - ligand:\n"
            "      id: B\n"
            f"      smiles: '{LIGAND_SMILES_2HE_MHET}'\n"
        )
        (boltz_holo_dir / f"{tid}.yaml").write_text(holo_yaml, encoding="utf-8")

        # Chai-1 FASTA (protein + ligand SMILES)
        chai_fa = f">protein|name={tid}\n{seq}\n>ligand|name=2HE_MHET\n{LIGAND_SMILES_2HE_MHET}\n"
        (chai_dir / f"{tid}.fasta").write_text(chai_fa, encoding="utf-8")

    counts = shortlist["panel"].value_counts().to_dict()
    print(f"Prepared {len(shortlist)} orthogonal folding targets -> {OUT_DIR}")
    print("Arm breakdown:", counts)


if __name__ == "__main__":
    main()
