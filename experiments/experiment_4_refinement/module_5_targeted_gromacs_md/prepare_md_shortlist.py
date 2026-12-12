#!/usr/bin/env python3
"""Prepare the 9-sequence targeted GROMACS MD shortlist for Experiment 4.

Selects from Experiment 3's 48-target wet-lab panel:
  - Top 4 Panel A leads (A_structural_lead, ranked by fitness_score)
  - Top 2 Panel B deep-novelty designs (B_deep_novelty, highest fitness / 55-60% PID)
  - 3 Reference Standards: 003_LCC_ICCG, 004_PHL7, 001_IsPETase

Exports:
  - md_shortlist_9_targets.tsv
  - md_shortlist_9_targets.faa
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


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(PANEL_TSV, sep="\t")

    panel_a = df[df["panel"] == "A_structural_lead"].head(4)
    panel_b = (
        df[df["panel"] == "B_deep_novelty"]
        .sort_values("fitness_score", ascending=False)
        .head(2)
    )
    refs = df[df["id"].isin(["003_LCC_ICCG", "004_PHL7", "001_IsPETase"])]

    md_df = pd.concat([panel_a, panel_b, refs], ignore_index=True)
    md_df.to_csv(OUT_DIR / "md_shortlist_9_targets.tsv", sep="\t", index=False)

    with open(OUT_DIR / "md_shortlist_9_targets.faa", "w", encoding="utf-8") as f:
        for _, r in md_df.iterrows():
            f.write(f">{r['id']} panel={r['panel']}\n{r['sequence']}\n")

    print(f"Prepared {len(md_df)} targeted GROMACS MD sequences -> {OUT_DIR}")
    print(md_df[["panel", "id", "length", "max_pid", "fitness_score"]].to_string(index=False))


if __name__ == "__main__":
    main()
