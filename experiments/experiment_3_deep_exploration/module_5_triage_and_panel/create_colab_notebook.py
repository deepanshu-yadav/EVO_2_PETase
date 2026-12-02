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
3. **Component 4.3 (Structure-Aware Stability):** Compiles and runs **EvoEF2** (`RepairStructure` + `ComputeStability`, raw `-energy/res` in $\\text{kcal/mol/res}$) on all relaxed PDBs, retiring TemStaPro and avoiding unvalidated linear $T_m$ conversions. Note: EvoEF2 captures local enthalpic packing (revealing a mesophilic stability ceiling across the generated cohort) but is blind to covalent disulfide unfolded-state entropic stabilization (e.g., `LCC-ICCG` `D238C/S283C`).
4. **Component 4.4 (*E. coli* Solubility):** Runs **NetSolP-1.0** (`ESM12`, non-selective developability sanity check `>= 0.30` calibrated below `LCC-ICCG = 0.3575`) alongside **CamSol 3D** surface-corrected intrinsic solubility diagnostics.
5. **Module 5 — Stage 1 (Hard Binary Elimination Gate):**
   $$\\text{Gate} = (\\text{pLDDT} \\ge 80.0) \\land (\\text{SeqTriad}_{\\text{Ser,Asp,His}} = \\text{True}) \\land (241 \\le L \\le 306) \\land (\\text{NetSolP} \\ge 0.30 \\text{ sanity check}) \\land (\\text{ActiveSiteComplete} = \\text{True}) \\land (\\Delta G_{\\text{bind}} < 0)$$
6. **Module 5 — Stage 2 (Continuous Z-Score Composite Ranking):**
   $$\\text{Fitness Score} = 0.25\\,Z(\\text{pLDDT}) + 0.20\\,Z(\\text{TM}_{\\text{ref}}) + 0.20\\,Z(-\\Delta G_{\\text{bind}}) + 0.15\\,Z(\\text{NAC}_{\\text{dist}}) + 0.10\\,Z(\\text{Stability}_{\\text{EvoEF2}}) + 0.10\\,Z(A_{\\text{cleft\\_hp}})$$
7. **Controlled 48-Target Wet-Lab Panel (Panels A–F):**
   - **Panel A (12):** Top Structural & Functional Leads (`EvoEF2 >= PHL7` priority, else top Z-score + $d_{\\text{attack}} \\le 4.0\\text{ \\AA}$; mesophilic-to-moderate stability baseline)
   - **Panel B (12):** Deep Sequence Novelty (farthest-point clustering, $50\\%\\text{–}65\\%$ pool identity priority)
   - **Panel C (8):** *Is*PETase Groove Rescues (`Trp159` groove + highest EvoEF2 packing)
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

add_md("## 2. Install Dependencies & Build EvoEF2 + NetSolP-1.0 (Biopython, FreeSASA, EvoEF2, NetSolP-1.0, Plotting)")
add_code("""%pip install -q biopython pandas numpy scipy matplotlib seaborn freesasa fair-esm onnxruntime

TOOLS_DIR = WORKSPACE / "tools"
TOOLS_DIR.mkdir(exist_ok=True)

# 1. EvoEF2 (open-source physics stability energy)
EVOEF2_DIR = TOOLS_DIR / "EvoEF2"
EVOEF2_BIN = EVOEF2_DIR / "EvoEF2"
if not EVOEF2_BIN.exists():
    if not EVOEF2_DIR.exists():
        subprocess.run(["git", "clone", "-q", "https://github.com/tommyhuangthu/EvoEF2.git", str(EVOEF2_DIR)], check=True)
    subprocess.run("g++ -O3 -o EvoEF2 src/*.cpp", shell=True, cwd=str(EVOEF2_DIR), check=True)
print("EvoEF2 binary ready:", EVOEF2_BIN.exists())

# 2. NetSolP-1.0 (ESM12 ONNX solubility & usability)
NETSOLP_DIR = TOOLS_DIR / "NetSolP-1.0"
if not NETSOLP_DIR.exists():
    subprocess.run(["git", "clone", "-q", "https://github.com/tvinet/NetSolP-1.0.git", str(NETSOLP_DIR)], check=True)

def find_netsolp_onnx_dir():
    for search_base in (
        TOOLS_DIR,
        pathlib.Path("/content/drive/MyDrive/netsolp_models"),
        pathlib.Path("/content/exp3_module_6_pilot_workspace/tools"),
        pathlib.Path("/content"),
    ):
        if not search_base.exists():
            continue
        for fname in ("Solubility_ESM12_0_quantized.onnx", "Solubility_ESM1b_0_quantized.onnx"):
            hits = list(search_base.rglob(fname))
            if hits:
                return hits[0].parent
    return None

NETSOLP_ONNX_DIR = find_netsolp_onnx_dir()
if NETSOLP_ONNX_DIR is None:
    tar_path = TOOLS_DIR / "netsolp-1.0.ALL.tar.gz"
    drive_tar = pathlib.Path("/content/drive/MyDrive/netsolp-1.0.ALL.tar.gz")
    if drive_tar.exists() and not tar_path.exists():
        shutil.copy(drive_tar, tar_path)
    if not tar_path.exists() or tar_path.stat().st_size < 1_000_000:
        print("Downloading NetSolP-1.0 archive (~5.6 GB, one-time) with live progress (TIP: Module 4/5 runs fine on CPU runtime!)...")
        # Stream live curl progress instead of silent wget -q; -C - resumes partial downloads
        subprocess.run(
            ["curl", "-L", "-C", "-", "--progress-bar", "-o", str(tar_path), "https://services.healthtech.dtu.dk/services/NetSolP-1.0/netsolp-1.0.ALL.tar.gz"],
            check=False,
        )
    if tar_path.exists() and tar_path.stat().st_size > 1_000_000:
        extract_tmp = TOOLS_DIR / "netsolp_extract"
        extract_tmp.mkdir(exist_ok=True)
        print("Extracting only NetSolP ONNX models (skipping large training datasets)...")
        subprocess.run(["tar", "-xzf", str(tar_path), "-C", str(extract_tmp)], check=True)
        NETSOLP_ONNX_DIR = find_netsolp_onnx_dir()
        if NETSOLP_ONNX_DIR is not None and pathlib.Path("/content/drive/MyDrive").exists():
            drive_cache = pathlib.Path("/content/drive/MyDrive/netsolp_models")
            if not drive_cache.exists():
                shutil.copytree(NETSOLP_ONNX_DIR, drive_cache)
                print(f"Cached NetSolP ONNX models to Drive: {drive_cache} (future runs skip 5.6 GB download)")
print("NetSolP ONNX dir:", NETSOLP_ONNX_DIR)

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
    pathlib.Path("../module_3_structural_relaxation_and_docking/module_3_results"),
    pathlib.Path("experiments/experiment_3_deep_exploration/module_3_structural_relaxation_and_docking/module_3_results"),
    pathlib.Path("experiments/experiment_3_deep_exploration/outputs"),
    pathlib.Path("data"),
    pathlib.Path("../../data"),
    pathlib.Path("../../../data"),
    pathlib.Path("/content/exp3_module_3_workspace"),
    pathlib.Path("/content/evo_2_try/experiments/experiment_3_deep_exploration"),
    pathlib.Path("/content/evo_2_try/data"),
    pathlib.Path("/content/drive/MyDrive/evo_2_exp_3_mod_3"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/generated_proteins"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_2_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_3_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3"),
    pathlib.Path("/content/drive/MyDrive/evo_2_try/experiments/experiment_3_deep_exploration"),
    pathlib.Path("/content/drive/MyDrive/evo_2_try"),
]

def _is_excluded_exp_path(path_obj: pathlib.Path) -> bool:
    parts_lower = [part.lower() for part in path_obj.parts]
    return any("exp_2" in p or "experiment_2" in p for p in parts_lower)

def _iter_candidates(pattern: str):
    seen = set()
    # Direct flat uploads under /content (without recursively crawling /content/drive)
    if "*" not in pattern:
        flat_content = pathlib.Path("/content") / pattern
        if flat_content.exists() and not _is_excluded_exp_path(flat_content):
            rp = str(flat_content.resolve())
            seen.add(rp)
            yield flat_content
    for root in SEARCH_ROOTS:
        if not root.exists():
            continue
        if "*" not in pattern:
            direct = root / pattern
            if direct.exists() and not _is_excluded_exp_path(direct):
                rp = str(direct.resolve())
                if rp not in seen:
                    seen.add(rp)
                    yield direct
        for hit in sorted(root.glob(f"**/{pattern}")):
            if _is_excluded_exp_path(hit):
                continue
            rp = str(hit.resolve())
            if rp not in seen:
                seen.add(rp)
                yield hit

def find_file(filename):
    for hit in _iter_candidates(filename):
        return hit
    return None

def _extract_table_ids(path_obj: pathlib.Path, is_m8: bool = False):
    ids = set()
    id_col = 0
    try:
        with open(path_obj, "r", encoding="utf-8", errors="ignore") as fh:
            for idx, line in enumerate(fh):
                line = line.strip()
                if not line:
                    continue
                parts = line.split("\\t")
                if idx == 0 and not is_m8:
                    cols = [c.strip() for c in parts]
                    if "id" in cols:
                        id_col = cols.index("id")
                    continue
                val = parts[id_col].strip() if id_col < len(parts) else parts[0].strip()
                if is_m8:
                    for suf in ("_relaxed.pdb", ".pdb"):
                        if val.endswith(suf):
                            val = val[:-len(suf)]
                            break
                if val:
                    ids.add(val)
    except Exception:
        return set()
    return ids

def find_matching_table(filename: str, candidate_ids: set, is_m8: bool = False):
    best_path = None
    best_overlap = 0
    skipped = []
    for hit in _iter_candidates(filename):
        if not candidate_ids:
            return hit
        overlap = len(candidate_ids & _extract_table_ids(hit, is_m8=is_m8))
        if overlap > best_overlap:
            best_overlap = overlap
            best_path = hit
        elif overlap == 0:
            skipped.append(str(hit))
    if best_path is not None:
        if skipped:
            print(f"  [Info] Skipped {len(skipped)} mismatched {filename} file(s) with 0 Exp-3 ID overlap (e.g. {skipped[0]}).")
        return best_path
    if skipped:
        print(f"  [Warning] Found {filename} only with 0 Exp-3 ID overlap ({skipped[0]}); ignoring mismatched file.")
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
CANDIDATE_IDS = {rec.id for rec in SeqIO.parse(FASTA_PATH, "fasta")} if FASTA_PATH else set()
GRID_TSV = find_matching_table("generated_continuations_grid.tsv", CANDIDATE_IDS) or find_file("generated_continuations*.tsv")
RERANK_TSV = find_matching_table("contrastive_reranked_designs.tsv", CANDIDATE_IDS) or find_file("contrastive*.tsv")
POOL_FASTA = find_file("petase_pool.fasta")
POOL_META = find_file("metadata_pool_annotated.tsv")
PLDDT_TSV = find_matching_table("esmfold_plddt_summary.tsv", CANDIDATE_IDS)
TRIAD_TSV = find_matching_table("catalytic_triad_geometry_report.tsv", CANDIDATE_IDS)
FOLDSEEK_M8 = find_matching_table("foldseek_vs_references.m8", CANDIDATE_IDS, is_m8=True)
DOCKING_TSV = find_matching_table("smina_flexible_docking_results.tsv", CANDIDATE_IDS)
DISULFIDE_TSV = find_matching_table("disulfide_topology_report.tsv", CANDIDATE_IDS)

for label, p in [
    ("FASTA", FASTA_PATH), ("Grid TSV", GRID_TSV), ("Reranked TSV", RERANK_TSV),
    ("Pool FASTA", POOL_FASTA), ("Pool Meta", POOL_META), ("pLDDT TSV", PLDDT_TSV),
    ("Triad TSV", TRIAD_TSV), ("Foldseek M8", FOLDSEEK_M8), ("Docking TSV", DOCKING_TSV),
    ("Disulfide TSV", DISULFIDE_TSV),
]:
    print(f"  {label:<14}: {p if p else 'MISSING (will use fallback if optional)'}")
print(f"  Relaxed PDBs  : {len(list(RELAX_DIR.glob('*.pdb')))} files")

# Auto-generate foldseek_vs_references.m8 if missing from Drive/Module 3 sync and relaxed PDBs are present
if FOLDSEEK_M8 is None and list(RELAX_DIR.glob("*.pdb")):
    import urllib.request, tarfile
    print("\\nfoldseek_vs_references.m8 not found — running Foldseek vs 6EQE & 4EB0 on relaxed PDBs so Z(TM_ref) is non-zero...")
    fs_bin = TOOLS_DIR / "foldseek" / "bin" / "foldseek"
    if not fs_bin.exists():
        fs_tgz = TOOLS_DIR / "foldseek.tar.gz"
        urllib.request.urlretrieve("https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz", fs_tgz)
        with tarfile.open(fs_tgz, "r:gz") as tar:
            tar.extractall(TOOLS_DIR)
        os.chmod(fs_bin, 0o755)
    refs_dir = WORKSPACE / "refs_pdb"
    refs_dir.mkdir(exist_ok=True)
    for pid in ("6EQE", "4EB0"):
        rp = refs_dir / f"{pid}.pdb"
        if not rp.exists():
            urllib.request.urlretrieve(f"https://files.rcsb.org/download/{pid}.pdb", rp)
    fs_out = OUT_DIR / "foldseek_vs_references.m8"
    fs_tmp = WORKSPACE / "tmp_foldseek"
    fs_tmp.mkdir(exist_ok=True)
    fields = "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,alntmscore,rmsd,lddt"
    subprocess.run(
        [str(fs_bin), "easy-search", str(RELAX_DIR), str(refs_dir), str(fs_out), str(fs_tmp),
         "--format-output", fields, "-e", "1.0", "--alignment-type", "1"],
        check=True,
    )
    if fs_out.exists() and fs_out.stat().st_size > 0:
        FOLDSEEK_M8 = fs_out
        print(f"Generated Foldseek M8: {FOLDSEEK_M8}")""")

add_md("""## 4. Module 4 — NetSolP-1.0 Batch Solubility Inference
Runs **NetSolP-1.0 (`ESM12`, `--PREDICTION_TYPE SU`)** across all candidate FASTA sequences so Module 4 scores *E. coli* solubility (`solubility_score`) and purification usability (`netsolp_usability`) with the calibrated `>= 0.30` gate.""")
add_code("""NETSOLP_CSV = WORKSPACE / "netsolp_predictions.csv"
netsolp_script = (NETSOLP_DIR / "PredictionServer" / "predict.py").resolve()

if NETSOLP_CSV.exists() and NETSOLP_CSV.stat().st_size > 0:
    print(f"Using cached NetSolP predictions: {NETSOLP_CSV}")
elif FASTA_PATH and netsolp_script.exists() and NETSOLP_ONNX_DIR is not None:
    model_type = "ESM12" if (NETSOLP_ONNX_DIR / "Solubility_ESM12_0_quantized.onnx").exists() else "ESM1b"
    print(f"Running NetSolP-1.0 ({model_type}) on {FASTA_PATH.name}...")
    res_ns = subprocess.run(
        [
            sys.executable, str(netsolp_script),
            "--FASTA_PATH", str(FASTA_PATH.resolve()),
            "--OUTPUT_PATH", str(NETSOLP_CSV.resolve()),
            "--MODELS_PATH", str(NETSOLP_ONNX_DIR.resolve()),
            "--MODEL_TYPE", model_type,
            "--PREDICTION_TYPE", "SU",
        ],
        cwd=str(netsolp_script.parent.resolve()),
        capture_output=True, text=True,
    )
    if res_ns.returncode != 0:
        print("NetSolP warning:", (res_ns.stderr or res_ns.stdout)[-600:])
    elif NETSOLP_CSV.exists():
        shutil.copy(NETSOLP_CSV, OUT_DIR / "netsolp_predictions.csv")
        print(f"Saved NetSolP predictions to {NETSOLP_CSV}")
else:
    print("NetSolP weights unavailable; Module 4 will fall back to biophysical/CamSol proxies.")""")

add_md("""## 5. Module 4 Implementation (Biophysical Proxies, Disulfides, $\\hat{T}_m$ & Solubility)
Inlined directly from `biophysical_proxies_utils.py` and `mod_04_biophysical_proxies.py` so this notebook runs standalone.""")
add_code(mod4_utils_src + "\n\n\n" + mod4_runner_src)

add_md("""## 6. Module 5 Implementation (Stage 1 Gate, Stage 2 Z-Score Ranking & 48-Target Panel)
Inlined directly from `triage_panel_utils.py` and `mod_05_decoupled_triage.py` so this notebook runs standalone.""")
add_code(mod5_utils_src + "\n\n\n" + mod5_runner_src)

add_md("## 7. Run Module 4: 3D Cleft Hydrophobic SASA ($A_{\\text{cleft\\_hp}}$), Disulfides, EvoEF2 Stability & NetSolP Sanity Check")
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
    external_sol_tsv=NETSOLP_CSV if NETSOLP_CSV.exists() else None,
    evoef2_bin=EVOEF2_BIN if EVOEF2_BIN.exists() else None,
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
    require_foldseek=bool(list(RELAX_DIR.glob("*.pdb"))),
)

df_ranked = pd.read_csv(OUT_DIR / "ranked_exp3_candidates.tsv", sep="\\t")
df_panel = pd.read_csv(OUT_DIR / "wetlab_panel_exp3_48targets.tsv", sep="\\t")
passers_chk = df_ranked[df_ranked["passed_stage1_gate"]]
if FOLDSEEK_M8 is not None:
    assert passers_chk["tm_ref"].std(ddof=0) > 1e-12, "tm_ref has zero variance despite Foldseek M8!"
print("\\n48-Target Wet-Lab Panel Breakdown:")
print(df_panel["panel"].value_counts())
df_panel[df_panel["panel"] == "A_structural_lead"][["id", "fitness_score", "mean_plddt", "tm_ref", "combined_affinity", "min_attack_dist", "stability_score", "solubility_score"]]""")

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
    int((df_audit["gate_plddt80"] & df_audit["gate_seq_triad"] & df_audit["gate_length"] & df_audit["gate_solubility"]).sum()),
    int(df_audit["passed_stage1_gate"].sum()),
]
funnel_labels = ["Input Novel", "pLDDT >= 80", "+ Seq Triad", "+ Len & Sol", "+ ActiveSite & Docked"]
axes[0, 0].bar(funnel_labels, funnel_counts, color=["#4c72b0", "#55a868", "#8172b3", "#ccb974", "#2ca02c"])
axes[0, 0].set_title("Stage 1: Hard Binary Elimination Funnel")
axes[0, 0].set_ylabel("Candidate Count")
axes[0, 0].tick_params(axis="x", rotation=20)

# 2. Fitness Score vs Novelty (Max PID) highlighting Panel Arms
axes[0, 1].scatter(passers["max_pid"], passers["fitness_score"], c="lightgray", alpha=0.6, label="Gate-Passers")
arm_colors = {
    "A_structural_lead": ("crimson", "Panel A: Structural Leads (12)"),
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

# 3. EvoEF2 Stability Score vs NetSolP Solubility
sc = axes[1, 0].scatter(df_ranked["solubility_score"], df_ranked["stability_score"], c=df_ranked["mean_plddt"], cmap="viridis", alpha=0.8)
plt.colorbar(sc, ax=axes[1, 0], label="ESMFold pLDDT")
axes[1, 0].axvline(0.30, color="red", linestyle="--", label="NetSolP Sanity Check Floor (0.30)")
axes[1, 0].axhline(5.3735, color="orange", linestyle="--", label="PHL7 WT Thermo Boundary (5.374)")
axes[1, 0].axhline(5.3100, color="steelblue", linestyle=":", label="Fast-PETase Meso Baseline (5.310)")
axes[1, 0].set_title("EvoEF2 Stability Score vs. NetSolP Solubility")
axes[1, 0].set_xlabel("NetSolP Solubility Score")
axes[1, 0].set_ylabel("EvoEF2 Stability Score (-kcal/mol/res)")
axes[1, 0].legend(fontsize=8)

# 4. Cleft Hydrophobic SASA vs Binding Affinity
axes[1, 1].scatter(passers["cleft_hydrophobic_sasa"], passers["combined_affinity"], c=passers["stability_score"], cmap="plasma", alpha=0.85)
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
