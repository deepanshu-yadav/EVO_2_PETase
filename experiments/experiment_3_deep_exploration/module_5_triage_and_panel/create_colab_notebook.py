#!/usr/bin/env python3
"""Builds the self-contained Colab-ready Jupyter notebook for Experiment 3 - Modules 4 & 5:
Interfacial Biophysical Proxies, Decoupled Z-Score Triage & 48-Target Wet-Lab Panel.

Combines biophysical_proxies_utils.py, mod_04_biophysical_proxies.py,
triage_panel_utils.py, and mod_05_decoupled_triage.py into one standalone notebook
and fixes TemStaPro GitHub installation, ProtTrans directory flags, and TSV parsing.
"""
import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
MOD4_DIR = HERE.parent / "module_4_biophysical_proxies"
OUTPUT_NB_PATH = HERE / "exp3_module_4_and_5_triage_and_panel.ipynb"

cells = []


def add_md(source: str):
    cells.append({
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in source.strip().split("\n")],
    })


def add_code(source: str):
    cells.append({
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in source.strip().split("\n")],
    })


def extract_module_body(
    path: pathlib.Path,
    strip_local_imports: tuple = (),
) -> str:
    """Strip shebang, module docstring, CLI main(), and local cross-file imports for notebook inlining."""
    text = path.read_text(encoding="utf-8")
    # Remove shebang and leading module docstring
    text = re.sub(r"^#![^\n]*\n", "", text)
    text = re.sub(r'^"""[\s\S]*?"""\n+', "", text)

    # Remove CLI main() and __main__ guard at bottom
    text = re.split(r"\ndef main\(\):", text, maxsplit=1)[0]

    # Remove CURRENT_DIR / EXP3_DIR / REPO_ROOT / sys.path boilerplate
    lines = text.splitlines()
    cleaned_lines = []
    skip_paren_block = False
    for line in lines:
        stripped = line.strip()
        if skip_paren_block:
            if stripped.startswith(")"):
                skip_paren_block = False
            continue
        if any(stripped.startswith(f"from {mod} import") for mod in strip_local_imports):
            if "(" in stripped and ")" not in stripped:
                skip_paren_block = True
            continue
        if any(
            stripped.startswith(prefix)
            for prefix in (
                "import argparse",
                "CURRENT_DIR =",
                "EXP3_DIR =",
                "REPO_ROOT =",
                "if str(CURRENT_DIR) not in sys.path:",
                "sys.path.insert(0, str(CURRENT_DIR))",
            )
        ):
            continue
        cleaned_lines.append(line)

    return "\n".join(cleaned_lines).strip()


mod4_utils_src = extract_module_body(MOD4_DIR / "biophysical_proxies_utils.py")
mod4_runner_src = extract_module_body(
    MOD4_DIR / "mod_04_biophysical_proxies.py",
    strip_local_imports=("biophysical_proxies_utils",),
)
mod5_utils_src = extract_module_body(HERE / "triage_panel_utils.py")
mod5_runner_src = extract_module_body(
    HERE / "mod_05_decoupled_triage.py",
    strip_local_imports=("triage_panel_utils",),
)

add_md("""# Experiment 3 — Modules 4 & 5: Interfacial Proxies, Decoupled Triage & 48-Target Wet-Lab Panel
### Self-Contained Colab Pipeline for Post-Docking Biophysical Filtering & Experimental Panel Assembly

This standalone notebook combines **Modules 4 & 5** in one place (no external Python module imports required) and runs directly on top of your **Module 3** outputs (`relaxed_pdbs.zip` / `exp3_module_3_gpu_checkpoint.zip` and TSV reports synced to Google Drive or present in `/content/exp3_module_3_workspace`):
1. **Component 4.1 (Interfacial Adsorption Proxies):** Computes solvent-accessible hydrophobic cleft area ($A_{\\text{cleft\\_hp}}$ for Trp/Phe/Tyr/Leu/Ile/Val within $8\\text{ \\AA}$ of catalytic Ser $O\\gamma$ via FreeSASA / Biopython `ShrakeRupley`) and local electrostatic cleft charge.
2. **Component 4.2 (Disulfide Topology Audit):** Audits C-terminal cutinase disulfides ($T_m > 70^\\circ\\text{C}$ determinant) and active-site `DS1`/`DS2` pairs.
3. **Component 4.3 (Thermostability Prediction):** Clones and runs **TemStaPro** (ProtT5-XL GPU embeddings) from GitHub when on GPU and combines it with a Ridge $T_m$ calibrator trained on the 139 experimentally annotated PETase pool enzymes.
4. **Component 4.4 (*E. coli* Solubility Proxy):** Evaluates soluble expression probability (`solubility_score >= 0.45`).
5. **Module 5 — Stage 1 (Hard Binary Elimination Gate):**
   $$\\text{Gate} = (\\text{pLDDT} \\ge 80.0) \\land (\\text{SeqTriad}_{\\text{Ser,Asp,His}} = \\text{True}) \\land (241 \\le L \\le 306) \\land (\\text{Solubility} \\ge 0.45)$$
6. **Module 5 — Stage 2 (Continuous Z-Score Composite Ranking):**
   $$\\text{Fitness Score} = 0.25\\,Z(\\text{pLDDT}) + 0.20\\,Z(\\text{TM}_{\\text{ref}}) + 0.20\\,Z(-\\Delta G_{\\text{bind}}) + 0.15\\,Z(\\text{NAC}) + 0.10\\,Z(\\hat{T}_m) + 0.10\\,Z(A_{\\text{cleft\\_hp}})$$
7. **Controlled 48-Target Wet-Lab Panel (Panels A–F):**
   - **Panel A (12):** Thermostable Structural Leads ($\\hat{T}_m \\ge 70^\\circ\\text{C}$, intact triad, $d_{\\text{attack}} \\le 3.5\\text{ \\AA}$ priority)
   - **Panel B (12):** Deep Sequence Novelty (farthest-point clustering, $50\\%\\text{–}65\\%$ pool identity priority)
   - **Panel C (8):** *Is*PETase Groove Rescues (`Trp159` groove + thermophilic core packing)
   - **Panel D (6):** Random Gate-Passers (in silico null control)
   - **Panel E (4):** Catalytic $\\text{Ser} \\to \\text{Ala}$ Knockouts of top 4 Panel A leads
   - **Panel F (6):** Natural & Engineered Reference Standards (`LCC`, `ICCG`, `PHL7`, `TfCut2`, *Is*PETase, `Fast-PETase`)""")

add_md("## 1. Environment, Drive Mount & Workspace Setup")
add_code("""import os, sys, pathlib, subprocess, shutil, zipfile

if "google.colab" in sys.modules:
    from google.colab import drive
    if not pathlib.Path("/content/drive/MyDrive").exists():
        drive.mount("/content/drive")

WORKSPACE = pathlib.Path("exp3_module_4_5_workspace")
WORKSPACE.mkdir(exist_ok=True)
RELAX_DIR = WORKSPACE / "relaxed_pdbs"
RELAX_DIR.mkdir(exist_ok=True)
OUT_DIR = WORKSPACE / "outputs"
OUT_DIR.mkdir(exist_ok=True)

try:
    gpu_out = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv"],
        capture_output=True, text=True,
    ).stdout.strip()
    print(gpu_out if gpu_out else "CPU runtime active.")
except Exception:
    print("CPU runtime active.")
print("Workspace:", WORKSPACE.resolve())""")

add_md("## 2. Install Dependencies & Clone TemStaPro (Biopython, FreeSASA, TemStaPro / ProtT5, Plotting)")
add_code("""%pip install -q biopython pandas numpy scipy matplotlib seaborn freesasa sentencepiece transformers

# TemStaPro is distributed via GitHub (not PyPI)
TEMSTAPRO_DIR = WORKSPACE / "TemStaPro"
if not (TEMSTAPRO_DIR / "temstapro").exists():
    res_clone = subprocess.run(
        ["git", "clone", "--depth", "1", "https://github.com/ievapudz/TemStaPro.git", str(TEMSTAPRO_DIR)],
        capture_output=True, text=True,
    )
    if res_clone.returncode == 0:
        print(f"Cloned TemStaPro into {TEMSTAPRO_DIR}")
    else:
        print("TemStaPro clone skipped/failed (will use 139-pool Ridge-calibrated Tm estimator):", res_clone.stderr.strip())
else:
    print(f"TemStaPro already present at {TEMSTAPRO_DIR}")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils.ProtParam import ProteinAnalysis
print("Core dependencies loaded.")""")

add_md("""## 3. Locate Module 2 & Module 3 Artifacts (Drive / Local / Uploaded)
Automatically finds your Module 3 Drive archive (`relaxed_pdbs.zip` or `exp3_module_3_gpu_checkpoint.zip`, TSV reports, `foldseek_vs_references.m8`) and Module 2/pool files.""")
add_code("""SEARCH_ROOTS = [
    pathlib.Path("."),
    pathlib.Path("outputs"),
    pathlib.Path("../outputs"),
    pathlib.Path("../../outputs"),
    pathlib.Path("../../data"),
    pathlib.Path("../../../data"),
    pathlib.Path("/content"),
    pathlib.Path("/content/exp3_module_3_workspace"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/generated_proteins"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_2_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_3_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3"),
    pathlib.Path("/content/drive/MyDrive/evo_2_try"),
]

def find_file(filename):
    for root in SEARCH_ROOTS:
        if not root.exists():
            continue
        direct = root / filename
        if direct.exists():
            return direct
        hits = list(root.glob(f"**/{filename}"))
        if hits:
            return hits[0]
    return None

# Extract relaxed PDBs (and any missing Module 3 TSVs from checkpoint zip if needed)
M3_EXTRACT_DIR = WORKSPACE / "m3_extracted"
ckpt_zip = find_file("exp3_module_3_gpu_checkpoint.zip")
if not list(RELAX_DIR.glob("*.pdb")):
    m3_relax_dir = pathlib.Path("/content/exp3_module_3_workspace/relaxed_pdbs")
    if m3_relax_dir.exists() and list(m3_relax_dir.glob("*.pdb")):
        for p in m3_relax_dir.glob("*.pdb"):
            shutil.copy(p, RELAX_DIR / p.name)
    else:
        rzip = find_file("relaxed_pdbs.zip") or ckpt_zip
        if rzip:
            print(f"Extracting relaxed PDBs from {rzip} -> {RELAX_DIR}...")
            with zipfile.ZipFile(rzip, "r") as zf:
                for m in zf.namelist():
                    if m.endswith(".pdb") and ("relaxed" in m or rzip.name == "relaxed_pdbs.zip"):
                        dest = RELAX_DIR / pathlib.Path(m).name
                        if not dest.exists():
                            with zf.open(m) as src, open(dest, "wb") as dst:
                                shutil.copyfileobj(src, dst)

if ckpt_zip:
    M3_EXTRACT_DIR.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(ckpt_zip, "r") as zf:
        for m in zf.namelist():
            if m.endswith((".tsv", ".m8")):
                dest = M3_EXTRACT_DIR / pathlib.Path(m).name
                if not dest.exists():
                    with zf.open(m) as src, open(dest, "wb") as dst:
                        shutil.copyfileobj(src, dst)
if M3_EXTRACT_DIR.exists() and M3_EXTRACT_DIR not in SEARCH_ROOTS:
    SEARCH_ROOTS.insert(1, M3_EXTRACT_DIR)

FASTA_PATH = find_file("designs_exp3_screened_novel.faa") or find_file("designs_exp3*.faa")
GRID_TSV = find_file("generated_continuations_grid.tsv") or find_file("generated_continuations*.tsv")
RERANK_TSV = find_file("contrastive_reranked_designs.tsv") or find_file("contrastive*.tsv")
POOL_FASTA = find_file("petase_pool.fasta")
POOL_META = find_file("metadata_pool_annotated.tsv")
PLDDT_TSV = find_file("esmfold_plddt_summary.tsv")
TRIAD_TSV = find_file("catalytic_triad_geometry_report.tsv")
FOLDSEEK_M8 = find_file("foldseek_vs_references.m8")
DOCKING_TSV = find_file("smina_flexible_docking_results.tsv")
DISULFIDE_TSV = find_file("disulfide_topology_report.tsv")

for label, p in [
    ("FASTA", FASTA_PATH), ("Grid TSV", GRID_TSV), ("Reranked TSV", RERANK_TSV),
    ("Pool FASTA", POOL_FASTA), ("Pool Meta", POOL_META), ("pLDDT TSV", PLDDT_TSV),
    ("Triad TSV", TRIAD_TSV), ("Foldseek M8", FOLDSEEK_M8), ("Docking TSV", DOCKING_TSV),
    ("Disulfide TSV", DISULFIDE_TSV),
]:
    print(f"  {label:<14}: {p if p else 'MISSING (will use fallback if optional)'}")
print(f"  Relaxed PDBs  : {len(list(RELAX_DIR.glob('*.pdb')))} files")""")

add_md("""## 4. Module 4 — Optional TemStaPro GPU Thermostability Run
Runs TemStaPro (ProtT5-XL embeddings) on GPU if available to obtain $P(T_m \\ge 65^\\circ\\text{C})$ predictions; seamlessly falls back to the 139-enzyme PETase pool Ridge calibrator if GPU or TemStaPro is unavailable.""")
add_code("""import re

try:
    import torch
    has_gpu = torch.cuda.is_available()
except ImportError:
    has_gpu = False

TEMSTAPRO_TSV = WORKSPACE / "temstapro_results.tsv"
TEMSTAPRO_SCRIPT = TEMSTAPRO_DIR / "temstapro"
FORCE_TEMSTAPRO_CPU = False  # Set True if you intentionally want ProtT5 inference on CPU

def estimate_tm_from_temstapro_probs(thresh_probs: dict):
    if len(thresh_probs) < 3:
        return None
    temps = sorted(thresh_probs.keys())
    probs = np.clip(np.array([float(thresh_probs[t]) for t in temps], dtype=float), 0.0, 1.0)
    s_left = np.minimum.accumulate(probs)
    s_right = np.maximum.accumulate(probs[::-1])[::-1]
    s = 0.5 * (s_left + s_right)
    trap_area = sum(0.5 * (s[i] + s[i + 1]) * (temps[i + 1] - temps[i]) for i in range(len(temps) - 1))
    tm_est = float(temps[0]) - 5.0 * (1.0 - float(s[0])) + float(trap_area) + 8.0 * float(s[-1])
    return round(float(np.clip(tm_est, 32.0, 92.0)), 2)

def parse_temstapro_mean_tsv(raw_tsv: pathlib.Path) -> pd.DataFrame:
    df_tp = pd.read_csv(raw_tsv, sep="\\t")
    if df_tp.empty:
        return pd.DataFrame(columns=["id", "temstapro_tm65_prob", "temstapro_tm"])
    id_col = next(
        (c for c in df_tp.columns if str(c).strip().lower() in {"id", "protein_id", "protein id", "header", "name"}),
        df_tp.columns[0],
    )
    clean_ids = df_tp[id_col].astype(str).str.strip().str.lstrip(">").str.split().str[0]

    def _pick_prob_col(thresh: int):
        pat = re.compile(rf"(?<!\\d){thresh}(?!\\d)")
        cand_cols = [
            c for c in df_tp.columns
            if c != id_col
            and pat.search(str(c))
            and not any(bad in str(c).lower() for bad in ("label", "clash", "length", "seq"))
        ]
        scored = []
        for c in cand_cols:
            vals = pd.to_numeric(df_tp[c], errors="coerce")
            valid = vals.dropna()
            if valid.empty or not ((valid >= 0.0) & (valid <= 1.0)).all():
                continue
            s = str(c).lower().strip()
            is_raw = ("raw" in s or "prob" in s or "score" in s or s in {str(thresh), f"t{thresh}"})
            is_bin = ("bin" in s or "pred" in s or "class" in s)
            is_non_binary = bool(((valid > 0.0) & (valid < 1.0)).any())
            prio = (0 if is_raw else (2 if is_bin else 1), 0 if is_non_binary else 1, len(s))
            scored.append((prio, c, vals))
        if not scored:
            return None
        scored.sort(key=lambda item: item[0])
        return scored[0][2]

    thresh_series = {}
    for t in (40, 45, 50, 55, 60, 65, 70, 75, 80):
        ser = _pick_prob_col(t)
        if ser is not None:
            thresh_series[t] = ser

    if not thresh_series:
        return pd.DataFrame(columns=["id", "temstapro_tm65_prob", "temstapro_tm"])

    print(f"Parsed TemStaPro thresholds: {sorted(thresh_series.keys())} from columns {list(df_tp.columns)}")
    rows = []
    for idx in df_tp.index:
        rid = clean_ids.loc[idx]
        t_probs = {t: float(ser.loc[idx]) for t, ser in thresh_series.items() if not pd.isna(ser.loc[idx])}
        if not t_probs:
            continue
        p65 = t_probs.get(65)
        tm_est = estimate_tm_from_temstapro_probs(t_probs)
        rows.append({
            "id": rid,
            "temstapro_tm65_prob": round(p65, 4) if p65 is not None else np.nan,
            "temstapro_tm": tm_est if tm_est is not None else np.nan,
        })
    return pd.DataFrame(rows)

cached_ok = False
if TEMSTAPRO_TSV.exists() and TEMSTAPRO_TSV.stat().st_size > 0:
    df_cached_tp = pd.read_csv(TEMSTAPRO_TSV, sep="\\t")
    if not df_cached_tp.empty and {"id", "temstapro_tm65_prob", "temstapro_tm"}.issubset(df_cached_tp.columns):
        cached_ok = True
        print(f"Using cached TemStaPro predictions ({len(df_cached_tp)} rows): {TEMSTAPRO_TSV}")

if not cached_ok and TEMSTAPRO_SCRIPT.exists() and FASTA_PATH and (has_gpu or FORCE_TEMSTAPRO_CPU):
    pt_dir = WORKSPACE / "ProtTrans"
    emb_dir = WORKSPACE / "temstapro_embeddings"
    tp_out = WORKSPACE / "temstapro_raw"
    pt_dir.mkdir(parents=True, exist_ok=True)
    emb_dir.mkdir(parents=True, exist_ok=True)
    tp_out.mkdir(parents=True, exist_ok=True)
    raw_tsv = tp_out / "temstapro_mean_predictions.tsv"

    tp_dir_abs = TEMSTAPRO_DIR.resolve()
    tp_script_abs = TEMSTAPRO_SCRIPT.resolve()
    pt_dir_abs = pt_dir.resolve()
    emb_dir_abs = emb_dir.resolve()
    raw_tsv_abs = raw_tsv.resolve()
    fasta_abs = FASTA_PATH.resolve()

    try:
        if not any(pt_dir_abs.iterdir()):
            print("Downloading ProtT5-XL weights for TemStaPro (one-time)...")
            dl = subprocess.run(
                [sys.executable, str(tp_script_abs), "-d", str(pt_dir_abs), "-t", str(tp_dir_abs), "--download-only"],
                cwd=str(tp_dir_abs), capture_output=True, text=True,
            )
            if dl.returncode != 0:
                print("ProtTrans download warning:", (dl.stderr or dl.stdout)[-800:])

        print(f"Running TemStaPro ({'GPU' if has_gpu else 'CPU'}) on {FASTA_PATH.name}...")
        res = subprocess.run(
            [
                sys.executable, str(tp_script_abs),
                "-f", str(fasta_abs),
                "-d", str(pt_dir_abs),
                "-t", str(tp_dir_abs),
                "-e", str(emb_dir_abs),
                "--mean-output", str(raw_tsv_abs),
                "--more-thresholds",
            ],
            cwd=str(tp_dir_abs), capture_output=True, text=True,
        )
        print("TemStaPro returncode:", res.returncode)
        if res.returncode != 0:
            print("TemStaPro stderr (tail):", (res.stderr or res.stdout)[-1000:])
        elif (not raw_tsv_abs.exists() or raw_tsv_abs.stat().st_size == 0) and res.stdout and "\\t" in res.stdout:
            raw_tsv_abs.write_text(res.stdout, encoding="utf-8")

        if raw_tsv_abs.exists() and raw_tsv_abs.stat().st_size > 0:
            shutil.copy(raw_tsv_abs, OUT_DIR / "temstapro_mean_predictions.tsv")
            parsed_tp = parse_temstapro_mean_tsv(raw_tsv_abs)
            if not parsed_tp.empty:
                parsed_tp.to_csv(TEMSTAPRO_TSV, sep="\\t", index=False)
                shutil.copy(TEMSTAPRO_TSV, OUT_DIR / "temstapro_results.tsv")
                print(f"Saved {len(parsed_tp)} TemStaPro predictions to {TEMSTAPRO_TSV} (mean Tm={parsed_tp['temstapro_tm'].mean():.1f} C)")
            else:
                print("TemStaPro TSV had no parseable threshold columns; falling back to 139-pool Ridge Tm estimator.")
        else:
            print("TemStaPro did not emit mean TSV; falling back to 139-pool Ridge Tm estimator.")
    except Exception as exc:
        print(f"TemStaPro execution skipped ({exc}); falling back to 139-pool Ridge Tm estimator.")
elif not cached_ok:
    reason = "no GPU runtime" if not has_gpu else ("FASTA missing" if not FASTA_PATH else "TemStaPro repo not found")
    print(f"Using 139-pool Ridge-calibrated Tm estimator ({reason}).")""")

add_md("""## 5. Module 4 Implementation (Biophysical Proxies, Disulfides, $\\hat{T}_m$ & Solubility)
Inlined directly from `biophysical_proxies_utils.py` and `mod_04_biophysical_proxies.py` so this notebook runs standalone.""")
add_code(mod4_utils_src + "\n\n\n" + mod4_runner_src)

add_md("""## 6. Module 5 Implementation (Stage 1 Gate, Stage 2 Z-Score Ranking & 48-Target Panel)
Inlined directly from `triage_panel_utils.py` and `mod_05_decoupled_triage.py` so this notebook runs standalone.""")
add_code(mod5_utils_src + "\n\n\n" + mod5_runner_src)

add_md("## 7. Run Module 4: 3D Cleft Hydrophobic SASA ($A_{\\text{cleft\\_hp}}$), Disulfides, $\\hat{T}_m$, & Solubility")
add_code("""df_m4 = run_module_4(
    fasta_path=FASTA_PATH,
    reranked_tsv=RERANK_TSV,
    grid_tsv=GRID_TSV,
    pool_fasta=POOL_FASTA,
    pool_metadata_tsv=POOL_META,
    out_dir=OUT_DIR,
    relaxed_pdb_dir=RELAX_DIR,
    plddt_tsv=PLDDT_TSV,
    triad_tsv=TRIAD_TSV,
    disulfide_tsv=DISULFIDE_TSV,
    external_tm_tsv=TEMSTAPRO_TSV if TEMSTAPRO_TSV.exists() else None,
)
df_m4.head(5)""")

add_md("## 8. Run Module 5: Stage 1 Binary Gate, Stage 2 Z-Score Ranking & 48-Target Wet-Lab Panel")
add_code("""summary_m5 = run_module_5(
    fasta_path=FASTA_PATH,
    reranked_tsv=RERANK_TSV,
    grid_tsv=GRID_TSV,
    mod4_features_tsv=OUT_DIR / "interfacial_and_stability_features.tsv",
    pool_fasta=POOL_FASTA,
    out_dir=OUT_DIR,
    plddt_tsv=PLDDT_TSV,
    triad_tsv=TRIAD_TSV,
    foldseek_m8=FOLDSEEK_M8,
    docking_tsv=DOCKING_TSV,
    seed=42,
)

df_ranked = pd.read_csv(OUT_DIR / "ranked_exp3_candidates.tsv", sep="\\t")
df_panel = pd.read_csv(OUT_DIR / "wetlab_panel_exp3_48targets.tsv", sep="\\t")
print("\\n48-Target Wet-Lab Panel Breakdown:")
print(df_panel["panel"].value_counts())
df_panel[df_panel["panel"] == "A_thermostable_lead"][["id", "fitness_score", "mean_plddt", "tm_ref", "combined_affinity", "min_attack_dist", "predicted_tm", "solubility_score"]]""")

add_md("## 9. Visualization: Stage 1 Elimination, Z-Score Pareto Space & 48-Target Panel")
add_code("""df_audit = pd.read_csv(OUT_DIR / "triage_elimination_audit.tsv", sep="\\t")
passers = df_ranked[df_ranked["passed_stage1_gate"]].copy()
if "max_pid" not in passers.columns:
    passers["max_pid"] = 70.0

fig, axes = plt.subplots(2, 2, figsize=(15, 11))

# 1. Stage 1 Funnel
funnel_counts = [
    len(df_audit),
    int(df_audit["gate_plddt80"].sum()),
    int((df_audit["gate_plddt80"] & df_audit["gate_seq_triad"]).sum()),
    int((df_audit["gate_plddt80"] & df_audit["gate_seq_triad"] & df_audit["gate_length"]).sum()),
    int(df_audit["passed_stage1_gate"].sum()),
]
funnel_labels = ["Input Novel", "pLDDT >= 80", "+ Seq Triad", "+ Len 241-306", "+ Sol >= 0.45"]
axes[0, 0].bar(funnel_labels, funnel_counts, color=["#4c72b0", "#55a868", "#8172b3", "#ccb974", "#2ca02c"])
axes[0, 0].set_title("Stage 1: Hard Binary Elimination Funnel")
axes[0, 0].set_ylabel("Candidate Count")
axes[0, 0].tick_params(axis="x", rotation=20)

# 2. Fitness Score vs Novelty (Max PID) highlighting Panel Arms
axes[0, 1].scatter(passers["max_pid"], passers["fitness_score"], c="lightgray", alpha=0.6, label="Gate-Passers")
arm_colors = {
    "A_thermostable_lead": ("crimson", "Panel A: Thermo Leads (12)"),
    "B_deep_novelty": ("royalblue", "Panel B: Deep Novelty (12)"),
    "C_ispetase_groove_rescue": ("darkorange", "Panel C: Groove Rescues (8)"),
    "D_random_control": ("seagreen", "Panel D: Random Control (6)"),
}
for arm, (col, lbl) in arm_colors.items():
    sub_arm = df_panel[df_panel["panel"] == arm]
    axes[0, 1].scatter(sub_arm["max_pid"], sub_arm["fitness_score"], c=col, s=75, edgecolors="black", label=lbl, zorder=5)
axes[0, 1].axvline(65.0, color="navy", linestyle="--", alpha=0.5)
axes[0, 1].set_title("Stage 2 Z-Score Fitness vs. Sequence Novelty")
axes[0, 1].set_xlabel("Max % Identity to Natural Pool")
axes[0, 1].set_ylabel("Composite Z-Score Fitness")
axes[0, 1].legend(fontsize=8)

# 3. Predicted Tm vs E. coli Solubility
sc = axes[1, 0].scatter(df_ranked["solubility_score"], df_ranked["predicted_tm"], c=df_ranked["mean_plddt"], cmap="viridis", alpha=0.8)
plt.colorbar(sc, ax=axes[1, 0], label="ESMFold pLDDT")
axes[1, 0].axvline(0.45, color="red", linestyle="--", label="Solubility Gate (0.45)")
axes[1, 0].axhline(65.0, color="orange", linestyle="--", label="Thermostable Target (65 C)")
axes[1, 0].set_title("Predicted Tm vs. E. coli Solubility Proxy")
axes[1, 0].set_xlabel("Solubility Score")
axes[1, 0].set_ylabel("Predicted Tm (C)")
axes[1, 0].legend()

# 4. Cleft Hydrophobic SASA vs Binding Affinity
axes[1, 1].scatter(passers["cleft_hydrophobic_sasa"], passers["combined_affinity"], c=passers["predicted_tm"], cmap="plasma", alpha=0.85)
axes[1, 1].axhline(-5.0, color="red", linestyle="--", label="Affinity Cutoff (-5.0 kcal/mol)")
axes[1, 1].set_title("Cleft Hydrophobic SASA vs. Binding Affinity")
axes[1, 1].set_xlabel("Cleft Hydrophobic SASA (A^2)")
axes[1, 1].set_ylabel("Combined Smina Affinity (kcal/mol)")
axes[1, 1].legend()

plt.tight_layout()
fig_path = OUT_DIR / "module_4_5_triage_summary.png"
plt.savefig(fig_path, dpi=300)
plt.show()""")

add_md("## 10. Export & Sync Modules 4 & 5 Artifacts to Google Drive")
add_code("""if "google.colab" in sys.modules:
    drive_out = pathlib.Path("/content/drive/MyDrive/experiment_3/module_4_5_results")
    drive_out.mkdir(parents=True, exist_ok=True)
    for f in OUT_DIR.glob("*"):
        if f.is_file():
            shutil.copy(f, drive_out / f.name)
    print(f"Synced all Modules 4 & 5 artifacts to: {drive_out}")
else:
    print(f"Local artifacts saved in: {OUT_DIR.resolve()}")""")

nb_json = {
    "cells": cells,
    "metadata": {
        "accelerator": "GPU",
        "colab": {"gpuType": "T4", "provenance": []},
        "kernelspec": {"display_name": "Python 3", "name": "python3"},
        "language_info": {"name": "python"},
    },
    "nbformat": 4,
    "nbformat_minor": 0,
}

with open(OUTPUT_NB_PATH, "w", encoding="utf-8") as f:
    json.dump(nb_json, f, indent=1)
print(f"Generated notebook: {OUTPUT_NB_PATH} ({len(cells)} cells)")
