#!/usr/bin/env python3
"""Builds the streamlined Colab-ready 6-Benchmark Pilot Validation Notebook for Experiment 3.

Evaluates:
- Stability: EvoEF2 (RepairStructure + ComputeStability, plus optional PyRosetta)
- Solubility: NetSolP-1.0 (ESM12/ESM1b ONNX) + CamSol-style 3D surface-corrected intrinsic scale
against the 6 canonical PETase benchmarks and their recorded experimental Tm values.
"""
import ast
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
OUTPUT_NB_PATH = HERE / "exp3_module_6_stability_solubility_pilot.ipynb"

cells = []


def add_md(source: str):
    lines = [line + "\n" for line in source.strip().split("\n")]
    if lines:
        lines[-1] = lines[-1].rstrip("\n")
    cells.append(
        {
            "cell_type": "markdown",
            "id": f"pilot-{len(cells):02d}",
            "metadata": {},
            "source": lines,
        }
    )


def add_code(source: str):
    lines = [line + "\n" for line in source.strip().split("\n")]
    if lines:
        lines[-1] = lines[-1].rstrip("\n")
    cells.append(
        {
            "cell_type": "code",
            "execution_count": None,
            "id": f"pilot-{len(cells):02d}",
            "metadata": {},
            "outputs": [],
            "source": lines,
        }
    )


add_md("""# Experiment 3 — 6-Benchmark Pilot Calibration: EvoEF2, NetSolP-1.0 & CamSol

Streamlined 6-sequence benchmark calibration validating **EvoEF2** (physics-based folding stability) and both solubility predictors (**NetSolP-1.0** + **CamSol**) on the **6 canonical Module 6 reference PETases**:

1. `003_LCC_ICCG` ($T_m = 94.0^\\circ\\text{C}$)
2. `004_PHL7` ($T_m = 79.0^\\circ\\text{C}$)
3. `003_LCC` ($T_m = 71.0^\\circ\\text{C}$)
4. `002_TfCut2` ($T_m = 71.0^\\circ\\text{C}$)
5. `001_IsPETase_FastPETase` ($T_m = 56.0^\\circ\\text{C}$)
6. `001_IsPETase` ($T_m = 48.0^\\circ\\text{C}$)""")

add_md("## 1. Environment, Drive Mount & Workspace Setup")
add_code("""import os, sys, pathlib, subprocess, shutil, zipfile, glob, re, math
import numpy as np
import pandas as pd

if "google.colab" in sys.modules:
    from google.colab import drive
    if not pathlib.Path("/content/drive/MyDrive").exists():
        drive.mount("/content/drive")

WORKSPACE = pathlib.Path("exp3_module_6_pilot_workspace")
WORKSPACE.mkdir(exist_ok=True)
PDB_DIR = WORKSPACE / "esmfold_pdbs"
RELAX_DIR = WORKSPACE / "relaxed_pdbs"
TOOLS_DIR = WORKSPACE / "tools"
OUT_DIR = WORKSPACE / "pilot_outputs"
for d in (PDB_DIR, RELAX_DIR, TOOLS_DIR, OUT_DIR):
    d.mkdir(exist_ok=True)

try:
    gpu_out = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv"],
        capture_output=True, text=True,
    ).stdout.strip()
    print("GPU:", gpu_out if gpu_out else "CPU runtime active")
except Exception:
    print("CPU runtime active")
print("Workspace:", WORKSPACE.resolve())""")

add_md("## 2. Load the 6 Benchmark Sequences & Restore/Generate Relaxed PDBs")
add_code("""BENCHMARK_RECORDS = [
    {
        "id": "003_LCC_ICCG", "label": "LCC-ICCG (4-mut)", "tm_exp": 94.0,
        "sequence": "MQSNPYQRGPNPTRSALTADGPFSVATYTVSRLSVSGFGGGVIYYPTGTSLTFGGIAMSPGYTADASSLAWLGRRLASHGFVVLVINTNSRFDGPDSRASQLSAALNYLRTSSPSAVRARLDANRLAVAGHSMGGGGTLRIAEQNPSLKAAVPLTPWHTDKTFNTSVPVLIVGAEADTVAPVSQHAIPFYQNLPSTTPKVYVELCNASHIAPNSNNAAISVYTISWMKLWVDNDTRYRQFLCNVNDPALCDFRTNNRHCQ",
    },
    {
        "id": "004_PHL7", "label": "PHL7 (WT)", "tm_exp": 79.0,
        "sequence": "MMANPYERGPDPTESSIEAVRGPFAVAQTTVSRLQADGFGGGTIYYPTDTSQGTFGAVAISPGFTAGQESIAWLGPRIASQGFVVITIDTITRLDQPDSRGRQLQAALDHLRTNSVVRNRIDPNRMAVMGHSMGGGGALSAAANNTSLEAAIPLQGWHTRKNWSSVRTPTLVVGAQLDTIAPVSSHSEAFYNSLPSDLDKAYMELRGASHLVSNTPDTTTAKYSIAWLKRFVDDDLRYEQFLCPAPDDFAISEYRSTCPF",
    },
    {
        "id": "003_LCC", "label": "LCC (WT)", "tm_exp": 71.0,
        "sequence": "MQSNPYQRGPNPTRSALTADGPFSVATYTVSRLSVSGFGGGVIYYPTGTSLTFGGIAMSPGYTADASSLAWLGRRLASHGFVVLVINTNSRFDYPDSRASQLSAALNYLRTSSPSAVRARLDANRLAVAGHSMGGGGTLRIAEQNPSLKAAVPLTPWHTDKTFNTSVPVLIVGAEADTVAPVSQHAIPFYQNLPSTTPKVYVELDNASHFAPNSNNAAISVYTISWMKLWVDNDTRYRQFLCNVNDPALSDFRTNNRHCQ",
    },
    {
        "id": "002_TfCut2", "label": "TfCut2 (WT)", "tm_exp": 71.0,
        "sequence": "MANPYERGPNPTDALLEASSGPFSVSEENVSRLSASGFGGGTIYYPRENNTYGAVAISPGYTGTEASIAWLGERIASHGFVVITIDTITTLDQPDSRAEQLNAALNHMINRASSTVRSRIDSSRLAVMGHSMGGGGTLRLASQRPDLKAAIPLTPWHLNKNWSSVTVPTLIIGADLDTIAPVATHAKPFYNSLPSSISKAYLELDGATHFAPNIPNKIIGKYSVAWLKRFVDNDTRYTQFLCPGPRDGLFGEVEEYRSTCPF",
    },
    {
        "id": "001_IsPETase_FastPETase", "label": "Fast-PETase (5-mut)", "tm_exp": 56.0,
        "sequence": "MQTNPYARGPNPTAASLEASAGPFTVRSFTVSRPSGYGAGTVYYPTNAGGTVGAIAIVPGYTARQSSIKWWGPRLASHGFVVITIDTNSTLDQPESRSSQQMAALRQVASLNGTSSSPIYGKVDTARMGVMGWSMGGGGSLISAANNPSLKAAAPQAPWHSSTNFSSVTVPTLIFACENDSIAPVNSSALPIYDSMSQNAKQFLEIKGGSHSCANSGNSNQALIGKKGVAWMKRFMDNDTRYSTFACENPNSTAVSDFRTANCS",
    },
    {
        "id": "001_IsPETase", "label": "IsPETase (WT)", "tm_exp": 48.0,
        "sequence": "MQTNPYARGPNPTAASLEASAGPFTVRSFTVSRPSGYGAGTVYYPTNAGGTVGAIAIVPGYTARQSSIKWWGPRLASHGFVVITIDTNSTLDQPSSRSSQQMAALRQVASLNGTSSSPIYGKVDTARMGVMGWSMGGGGSLISAANNPSLKAAAPQAPWDSSTNFSSVTVPTLIFACENDSIAPVNSSALPIYDSMSRNAKQFLEINGGSHSCANSGNSNQALIGKKGVAWMKRFMDNDTRYSTFACENPNSTRVSDFRTANCS",
    },
]
df_bench = pd.DataFrame(BENCHMARK_RECORDS)
BENCH_FASTA = OUT_DIR / "benchmarks_6.faa"
with open(BENCH_FASTA, "w", encoding="utf-8") as fh:
    for r in BENCHMARK_RECORDS:
        fh.write(f">{r['id']}\\n{r['sequence']}\\n")

zip_candidates = [
    pathlib.Path("module_6_benchmarks.zip"),
    pathlib.Path("/content/module_6_benchmarks.zip"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_6_benchmarks/module_6_benchmarks.zip"),
]
for zc in zip_candidates:
    if zc.exists():
        print(f"Extracting cached PDBs from {zc}...")
        with zipfile.ZipFile(zc, "r") as zf:
            for member in zf.namelist():
                if (member.startswith("relaxed_pdbs/") or member.startswith("esmfold_pdbs/")) and member.endswith(".pdb"):
                    zf.extract(member, WORKSPACE)
        break

missing_relaxed = [r for r in BENCHMARK_RECORDS if not (RELAX_DIR / f"{r['id']}_relaxed.pdb").exists()]
print(f"Found {6 - len(missing_relaxed)} / 6 relaxed benchmark PDBs locally.")

if missing_relaxed:
    print("Missing relaxed PDBs -> running ESMFold + OpenMM relaxation on missing benchmarks...")
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "transformers", "accelerate", "biopython", "openmm", "pdbfixer"], check=True)
    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding
    import openmm as mm
    import openmm.app as app
    import openmm.unit as unit
    from pdbfixer import PDBFixer

    device = "cuda" if torch.cuda.is_available() else "cpu"
    tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
    esm_model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1").to(device).eval()
    if device == "cuda":
        esm_model.esm = esm_model.esm.half()

    for r in missing_relaxed:
        qid, seq = r["id"], r["sequence"]
        raw_pdb = PDB_DIR / f"{qid}.pdb"
        rel_pdb = RELAX_DIR / f"{qid}_relaxed.pdb"
        if not raw_pdb.exists():
            inputs = tok([seq], return_tensors="pt", add_special_tokens=False).to(device)
            with torch.no_grad():
                out = esm_model(**inputs)
            raw_pdb.write_text(esm_model.output_to_pdb(out)[0], encoding="utf-8")

        fixer = PDBFixer(filename=str(raw_pdb))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)
        ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
        system = ff.createSystem(fixer.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
        restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        restraint.addGlobalParameter("k", 10.0 * unit.kilocalories_per_mole / unit.angstrom**2)
        for p_name in ("x0", "y0", "z0"):
            restraint.addPerParticleParameter(p_name)
        for atom in fixer.topology.atoms():
            if atom.name in ("N", "CA", "C", "O"):
                pos = fixer.positions[atom.index].value_in_unit(unit.nanometer)
                restraint.addParticle(atom.index, [pos[0], pos[1], pos[2]])
        system.addForce(restraint)
        sim = app.Simulation(fixer.topology, system, mm.LangevinMiddleIntegrator(300*unit.kelvin, 1/unit.picosecond, 0.002*unit.picoseconds))
        sim.context.setPositions(fixer.positions)
        sim.minimizeEnergy(maxIterations=200)
        with open(rel_pdb, "w", encoding="utf-8") as out_fh:
            app.PDBFile.writeFile(sim.topology, sim.context.getState(getPositions=True).getPositions(), out_fh)
        print(f"  Generated & relaxed {qid}")

CLEAN_PDB_DIR = WORKSPACE / "clean_pdbs"
CLEAN_PDB_DIR.mkdir(exist_ok=True)
for r in BENCHMARK_RECORDS:
    qid = r["id"]
    src = RELAX_DIR / f"{qid}_relaxed.pdb"
    dst = CLEAN_PDB_DIR / f"{qid}.pdb"
    lines_out = []
    with open(src, "r", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith("ATOM"):
                elem = ln[76:78].strip()
                aname = ln[12:16].strip()
                if elem == "H" or aname.startswith("H"):
                    continue
                lines_out.append(ln)
    lines_out.append("TER\\nEND\\n")
    dst.write_text("".join(lines_out), encoding="utf-8")

print("All 6 relaxed & clean benchmark PDBs ready.")""")

add_md("## 3. Install & Verify Tools (`EvoEF2`, `NetSolP-1.0`, `Biopython`, `FreeSASA`, `ONNX Runtime`)")
add_code("""subprocess.run([sys.executable, "-m", "pip", "install", "-q", "biopython", "freesasa", "fair-esm", "scipy", "seaborn", "onnxruntime"], check=False)

# 1. EvoEF2 (open-source physical energy function; compiles in seconds)
EVOEF2_DIR = TOOLS_DIR / "EvoEF2"
EVOEF2_BIN = EVOEF2_DIR / "EvoEF2"
if not EVOEF2_BIN.exists():
    if not EVOEF2_DIR.exists():
        subprocess.run(["git", "clone", "-q", "https://github.com/tommyhuangthu/EvoEF2.git", str(EVOEF2_DIR)], check=True)
    subprocess.run("g++ -O3 -o EvoEF2 src/*.cpp", shell=True, cwd=str(EVOEF2_DIR), check=True)
print("EvoEF2 binary ready:", EVOEF2_BIN.exists())

# 2. NetSolP-1.0 + exact ONNX model directory discovery
NETSOLP_DIR = TOOLS_DIR / "NetSolP-1.0"
if not NETSOLP_DIR.exists():
    subprocess.run(["git", "clone", "-q", "https://github.com/tvinet/NetSolP-1.0.git", str(NETSOLP_DIR)], check=True)

def find_netsolp_onnx_dir():
    for fname in ("Solubility_ESM12_0_quantized.onnx", "Solubility_ESM1b_0_quantized.onnx"):
        hits = list(TOOLS_DIR.rglob(fname))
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
        print("Downloading NetSolP-1.0 archive (~5.6 GB, one-time)...")
        subprocess.run(["wget", "-q", "-O", str(tar_path), "https://services.healthtech.dtu.dk/services/NetSolP-1.0/netsolp-1.0.ALL.tar.gz"], check=False)
    if tar_path.exists() and tar_path.stat().st_size > 1_000_000:
        extract_tmp = TOOLS_DIR / "netsolp_extract"
        extract_tmp.mkdir(exist_ok=True)
        print("Extracting NetSolP-1.0 archive...")
        subprocess.run(["tar", "-xzf", str(tar_path), "-C", str(extract_tmp)], check=True)
        NETSOLP_ONNX_DIR = find_netsolp_onnx_dir()

print("NetSolP ONNX dir:", NETSOLP_ONNX_DIR)
if NETSOLP_ONNX_DIR is not None:
    print("  ONNX count:", len(list(NETSOLP_ONNX_DIR.glob("*.onnx"))))""")

add_md("""## 4. Stability — `EvoEF2` Physics Folding Energy (`RepairStructure` + `ComputeStability`)
Computes all-atom physical folding stability (`evoef2_total`, `evoef2_per_res`, and `-evoef2_per_res`) on the 6 relaxed structures.""")
add_code("""def parse_evoef2_energy(stdout_text: str) -> float:
    for ln in reversed(stdout_text.splitlines()):
        m = re.search(r"Total\\s*=\\s*([-+]?\\d+\\.\\d+)", ln)
        if m:
            return float(m.group(1))
    return np.nan

evo_rows = []
EVO_OUT = OUT_DIR / "evoef2"
EVO_OUT.mkdir(exist_ok=True)
EVOEF2_BIN_ABS = EVOEF2_BIN.resolve()

for r in BENCHMARK_RECORDS:
    qid = r["id"]
    L = len(r["sequence"])
    pdb_src = CLEAN_PDB_DIR / f"{qid}.pdb"
    work_pdb = EVO_OUT / f"{qid}.pdb"
    shutil.copy(pdb_src, work_pdb)

    subprocess.run(
        [str(EVOEF2_BIN_ABS), "--command=RepairStructure", f"--pdb={work_pdb.name}"],
        cwd=str(EVO_OUT.resolve()), capture_output=True, text=True
    )
    repaired_pdb = EVO_OUT / f"{qid}_Repair.pdb"
    target_pdb = repaired_pdb if repaired_pdb.exists() else work_pdb

    res_stab = subprocess.run(
        [str(EVOEF2_BIN_ABS), "--command=ComputeStability", f"--pdb={target_pdb.name}"],
        cwd=str(EVO_OUT.resolve()), capture_output=True, text=True
    )
    tot_e = parse_evoef2_energy(res_stab.stdout)
    evo_rows.append({
        "id": qid,
        "evoef2_total": round(tot_e, 2) if not np.isnan(tot_e) else np.nan,
        "evoef2_per_res": round(tot_e / L, 4) if not np.isnan(tot_e) else np.nan,
    })

df_evo = pd.DataFrame(evo_rows)
print(df_evo.to_string(index=False))""")

add_md("""## 5. Solubility — `NetSolP-1.0` (`ESM12` / `ESM1b`) & `CamSol` (3D Surface-Corrected Intrinsic Scale)
Runs **NetSolP-1.0** pointing `--MODELS_PATH` directly to the discovered `.onnx` directory, and computes **CamSol** (`camsol_seq_proxy`, `camsol_3d_proxy`, `agg_hotspot_frac`).""")
add_code("""from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

# 1. NetSolP-1.0 run
netsolp_out_csv = OUT_DIR / "netsolp_6_preds.csv"
netsolp_pred_script = (NETSOLP_DIR / "PredictionServer" / "predict.py").resolve()
df_netsolp = pd.DataFrame([{"id": r["id"], "netsolp_sol": np.nan, "netsolp_use": np.nan} for r in BENCHMARK_RECORDS])

if netsolp_pred_script.exists() and NETSOLP_ONNX_DIR is not None:
    model_type = "ESM12" if (NETSOLP_ONNX_DIR / "Solubility_ESM12_0_quantized.onnx").exists() else "ESM1b"
    print(f"Running NetSolP-1.0 (--MODEL_TYPE {model_type}, --MODELS_PATH {NETSOLP_ONNX_DIR.resolve()})...")
    res_ns = subprocess.run(
        [
            sys.executable, str(netsolp_pred_script),
            "--FASTA_PATH", str(BENCH_FASTA.resolve()),
            "--OUTPUT_PATH", str(netsolp_out_csv.resolve()),
            "--MODELS_PATH", str(NETSOLP_ONNX_DIR.resolve()),
            "--MODEL_TYPE", model_type,
            "--PREDICTION_TYPE", "SU",
        ],
        cwd=str(netsolp_pred_script.parent.resolve()),
        capture_output=True, text=True,
    )
    if res_ns.returncode == 0 and netsolp_out_csv.exists():
        df_ns_raw = pd.read_csv(netsolp_out_csv)
        print("NetSolP raw columns:", list(df_ns_raw.columns))
        id_c = next((c for c in df_ns_raw.columns if "name" in c.lower() or "id" in c.lower() or "header" in c.lower()), df_ns_raw.columns[0])
        sol_c = next((c for c in df_ns_raw.columns if "sol" in c.lower() or "predicted_solubility" in c.lower()), None)
        use_c = next((c for c in df_ns_raw.columns if "usa" in c.lower() or "purif" in c.lower() or c.lower() == "u"), None)
        df_netsolp = pd.DataFrame({
            "id": df_ns_raw[id_c].astype(str).str.strip().str.lstrip(">").str.split().str[0],
            "netsolp_sol": pd.to_numeric(df_ns_raw[sol_c], errors="coerce").round(4) if sol_c else np.nan,
            "netsolp_use": pd.to_numeric(df_ns_raw[use_c], errors="coerce").round(4) if use_c else np.nan,
        })
    else:
        print("NetSolP warning:", (res_ns.stderr or res_ns.stdout)[-600:])
else:
    print("NetSolP weights unavailable; skipping NetSolP run.")

# 2. CamSol-style intrinsic & 3D SASA-corrected solubility profile
KD_HYDRO = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
CHARGE_PH7 = {"K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0}
GATEKEEPERS = {"K", "R", "D", "E", "P"}

def compute_camsol_proxy(seq: str, pdb_path: pathlib.Path) -> dict:
    raw_p = np.array([
        -0.35 * KD_HYDRO.get(aa, 0.0) + 1.2 * abs(CHARGE_PH7.get(aa, 0.0)) + (0.6 if aa in {"P", "G"} else 0.0)
        for aa in seq
    ], dtype=float)
    win = np.convolve(raw_p, np.ones(7) / 7.0, mode="same")
    for idx, aa in enumerate(seq):
        if aa in GATEKEEPERS:
            win[max(0, idx - 2):min(len(seq), idx + 3)] += 0.15

    seq_score = float(np.mean(win))
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("p", str(pdb_path))
    sr = ShrakeRupley()
    sr.compute(struct[0], level="R")
    res_list = [r for r in list(struct[0].get_chains())[0] if r.id[0] == " "]
    sasas = np.array([float(getattr(r, "sasa", 30.0)) for r in res_list[:len(win)]], dtype=float)
    rel_exp = np.clip(sasas / 120.0, 0.05, 1.0)
    surf_score = float(np.sum(win[:len(rel_exp)] * rel_exp) / np.sum(rel_exp))
    agg_hotspot_frac = float(np.mean((win[:len(rel_exp)] < -0.5) & (rel_exp > 0.35)))
    return {
        "camsol_seq_proxy": round(seq_score, 4),
        "camsol_3d_proxy": round(surf_score, 4),
        "agg_hotspot_frac": round(agg_hotspot_frac, 4),
    }

camsol_rows = [
    {"id": r["id"], **compute_camsol_proxy(r["sequence"], CLEAN_PDB_DIR / f"{r['id']}.pdb")}
    for r in BENCHMARK_RECORDS
]
df_camsol = pd.DataFrame(camsol_rows)

web_csv = pathlib.Path("camsol_web_results.csv")
if web_csv.exists():
    df_cw = pd.read_csv(web_csv)
    print("Loaded official CamSol web CSV:", df_cw.shape)
    df_camsol = df_camsol.merge(df_cw, left_on="id", right_on=df_cw.columns[0], how="left")

df_sol_all = df_netsolp.merge(df_camsol, on="id", how="outer")
print(df_sol_all.to_string(index=False))""")

add_md("""## 6. Final 6-Benchmark Calibration Scorecard (`EvoEF2` + `NetSolP` + `CamSol`)
Compares `EvoEF2` against the old `TemStaPro` baseline on $T_{m,\\text{exp}}$ (`94, 79, 71, 71, 56, 48 °C`) and compares `NetSolP-1.0` and `CamSol` against the old saturated solubility proxy (`0.798–0.845`).""")
add_code("""from scipy.stats import spearmanr, pearsonr
import matplotlib.pyplot as plt

OLD_BASELINE = pd.DataFrame([
    {"id": "003_LCC_ICCG",            "temstapro_tm": 57.78, "old_sol_proxy": 0.7984},
    {"id": "004_PHL7",                "temstapro_tm": 38.02, "old_sol_proxy": 0.8451},
    {"id": "003_LCC",                 "temstapro_tm": 52.65, "old_sol_proxy": 0.8151},
    {"id": "002_TfCut2",              "temstapro_tm": 48.23, "old_sol_proxy": 0.8363},
    {"id": "001_IsPETase_FastPETase", "temstapro_tm": 42.28, "old_sol_proxy": 0.8203},
    {"id": "001_IsPETase",            "temstapro_tm": 41.38, "old_sol_proxy": 0.8173},
])

df_cal = (
    df_bench[["id", "label", "tm_exp"]]
    .merge(OLD_BASELINE, on="id")
    .merge(df_evo, on="id")
    .merge(df_sol_all, on="id")
    .sort_values("tm_exp", ascending=False)
    .reset_index(drop=True)
)
df_cal["neg_evoef2_per_res"] = -df_cal["evoef2_per_res"]

df_cal.to_csv(OUT_DIR / "benchmark_6_pilot_calibration.tsv", sep="\\t", index=False)
print("=== 6-BENCHMARK PILOT CALIBRATION TABLE (Sorted by Experimental Tm) ===")
print(df_cal.to_string(index=False))

corr_rows = []
for col, name in [("neg_evoef2_per_res", "EvoEF2 (-energy / res)"), ("temstapro_tm", "TemStaPro (OLD BROKEN)")]:
    sub = df_cal[["tm_exp", col]].dropna()
    if len(sub) >= 4:
        rho, p_rho = spearmanr(sub["tm_exp"], sub[col])
        r_val, _ = pearsonr(sub["tm_exp"], sub[col])
        top2 = sub.iloc[:2][col].min()
        meso2 = sub.iloc[-2:][col].max()
        iccg_gt_lcc = float(df_cal.loc[df_cal["id"] == "003_LCC_ICCG", col].values[0]) > float(df_cal.loc[df_cal["id"] == "003_LCC", col].values[0])
        fast_gt_is = float(df_cal.loc[df_cal["id"] == "001_IsPETase_FastPETase", col].values[0]) > float(df_cal.loc[df_cal["id"] == "001_IsPETase", col].values[0])
        corr_rows.append({
            "predictor": name,
            "spearman_rho": round(float(rho), 3),
            "spearman_p": round(float(p_rho), 4),
            "pearson_r": round(float(r_val), 3),
            "ICCG>LCC": iccg_gt_lcc,
            "Fast>IsPET": fast_gt_is,
            "thermo_top2>meso": bool(top2 > meso2),
        })

print("\\n=== STABILITY CORRELATION SCORECARD VS EXPERIMENTAL Tm ===")
print(pd.DataFrame(corr_rows).to_string(index=False))

fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
for ax, (col, title) in zip(axes, [
    ("temstapro_tm", "OLD TemStaPro (Broken)"),
    ("neg_evoef2_per_res", "EvoEF2 (-Energy / res)"),
    ("netsolp_sol" if df_cal["netsolp_sol"].notna().any() else "camsol_3d_proxy",
     "NetSolP-1.0 Solubility" if df_cal["netsolp_sol"].notna().any() else "CamSol 3D Proxy"),
]):
    ax.scatter(df_cal["tm_exp"], df_cal[col], s=95, c=df_cal["tm_exp"], cmap="coolwarm", edgecolors="black")
    for _, row in df_cal.iterrows():
        if pd.notna(row[col]):
            ax.annotate(row["label"].split(" ")[0], (row["tm_exp"], row[col]), fontsize=8, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("Experimental Tm (C)")
    ax.set_ylabel(col)
    ax.set_title(title)
    ax.grid(alpha=0.25)

plt.tight_layout()
plt.savefig(OUT_DIR / "benchmark_6_pilot_plots.png", dpi=250)
plt.show()

if "google.colab" in sys.modules and pathlib.Path("/content/drive/MyDrive").exists():
    drive_out = pathlib.Path("/content/drive/MyDrive/experiment_3/module_6_pilot_calibration")
    drive_out.mkdir(parents=True, exist_ok=True)
    for f in OUT_DIR.glob("*"):
        if f.is_file():
            shutil.copy(f, drive_out / f.name)
    print(f"Synced pilot calibration outputs to: {drive_out}")""")

nb_json = {
    "cells": cells,
    "metadata": {
        "accelerator": "GPU",
        "colab": {"gpuType": "L4", "provenance": []},
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python"},
    },
    "nbformat": 4,
    "nbformat_minor": 5,
}

for idx, c in enumerate(cells):
    if c["cell_type"] == "code":
        src_lines = [l for l in "".join(c["source"]).splitlines() if not l.lstrip().startswith("!")]
        ast.parse("\n".join(src_lines))

OUTPUT_NB_PATH.write_text(json.dumps(nb_json, indent=2, ensure_ascii=False), encoding="utf-8")
print(f"Generated {OUTPUT_NB_PATH} ({len(cells)} cells), all Python syntax verified.")
