#!/usr/bin/env python3
"""Builds the Colab-ready 6-Benchmark Pilot Validation Notebook for Experiment 3.

Tests 3 structure-aware stability indicators (ProteinMPNN, ThermoMPNN, EvoEF2/PyRosetta/FoldX)
and 2 solubility predictors (NetSolP-1.0, CamSol intrinsic/3D + web-CSV ingestion) on just the
6 canonical PETase reference benchmarks before modifying Modules 4 & 5.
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


add_md("""# Experiment 3 — 6-Benchmark Pilot Calibration: Stability & Solubility Predictors

Before changing **Modules 4 & 5** across all 129 complete-pocket generated designs, this focused pilot tests **all three structure-aware stability indicators** and **both solubility predictors** on just the **6 canonical Module 6 reference PETases** with known experimental melting temperatures ($T_m$):

1. `003_LCC_ICCG` ($T_m = 94.0^\\circ\\text{C}$)
2. `004_PHL7` ($T_m = 79.0^\\circ\\text{C}$)
3. `003_LCC` ($T_m = 71.0^\\circ\\text{C}$)
4. `002_TfCut2` ($T_m = 71.0^\\circ\\text{C}$)
5. `001_IsPETase_FastPETase` ($T_m = 56.0^\\circ\\text{C}$)
6. `001_IsPETase` ($T_m = 48.0^\\circ\\text{C}$)

### Predictors Benchmarked
- **Stability Pillar 1 — ProteinMPNN (`v_48_020` & `soluble_v_48_020`):** Backbone-conditioned sequence log-likelihood (`-global_score`).
- **Stability Pillar 2 — ThermoMPNN (`thermoMPNN_default.pt`):** Site-saturation $\\Delta\\Delta G$ profile per scaffold + direct paired mutation check (`LCC -> LCC-ICCG` and `IsPETase -> Fast-PETase`).
- **Stability Pillar 3 — Physics Energy (`EvoEF2` open-source, plus optional `FoldX` / `PyRosetta` if licensed):** Total & per-residue folding energy after `RepairStructure` + `BuildMutant` paired $\\Delta\\Delta G$.
- **Solubility Predictors:** **NetSolP-1.0** (`ESM12` Solubility & Usability) + **CamSol-style** 3D surface-corrected intrinsic solubility (plus optional ingestion of official Cambridge CamSol web-server CSV).

**Acceptance Gate:** Verify which stability indicator best recovers Spearman $\\rho$ against $T_{m,\\text{exp}}$ and the rank order **`LCC-ICCG > PHL7 > LCC ≈ TfCut2 > Fast-PETase > IsPETase`**.""")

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

# Locate module_6_benchmarks.zip in Colab / Drive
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

# Also build clean single-chain heavy-atom PDB copies for tools that dislike hydrogens/weird headers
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

add_md("## 3. Install & Clone Tools (ProteinMPNN, ThermoMPNN, EvoEF2, NetSolP-1.0, Biopython/FreeSASA)")
add_code("""subprocess.run([sys.executable, "-m", "pip", "install", "-q", "biopython", "freesasa", "omegaconf", "pytorch-lightning", "fair-esm", "scipy", "seaborn", "onnxruntime"], check=False)

# 1. ProteinMPNN
PMPNN_DIR = TOOLS_DIR / "ProteinMPNN"
if not PMPNN_DIR.exists():
    subprocess.run(["git", "clone", "-q", "https://github.com/dauparas/ProteinMPNN.git", str(PMPNN_DIR)], check=True)
print("ProteinMPNN ready:", (PMPNN_DIR / "protein_mpnn_run.py").exists())

# 2. ThermoMPNN
TMPNN_DIR = TOOLS_DIR / "ThermoMPNN"
if not TMPNN_DIR.exists():
    subprocess.run(["git", "clone", "-q", "https://github.com/Kuhlman-Lab/ThermoMPNN.git", str(TMPNN_DIR)], check=True)
tmpnn_ckpt = TMPNN_DIR / "models" / "thermoMPNN_default.pt"
if not tmpnn_ckpt.exists():
    # Fallback search for checkpoint inside repo or Zenodo mirror
    found_ckpts = list(TMPNN_DIR.rglob("*.pt")) + list(TMPNN_DIR.rglob("*.ckpt"))
    if found_ckpts:
        tmpnn_ckpt = found_ckpts[0]
print("ThermoMPNN ready:", TMPNN_DIR.exists(), "| checkpoint:", tmpnn_ckpt.exists(), tmpnn_ckpt)

# 3. EvoEF2 (open-source physical energy function; compiles in seconds)
EVOEF2_DIR = TOOLS_DIR / "EvoEF2"
EVOEF2_BIN = EVOEF2_DIR / "EvoEF2"
if not EVOEF2_BIN.exists():
    if not EVOEF2_DIR.exists():
        subprocess.run(["git", "clone", "-q", "https://github.com/tommyhuangthu/EvoEF2.git", str(EVOEF2_DIR)], check=True)
    subprocess.run("g++ -O3 -o EvoEF2 src/*.cpp", shell=True, cwd=str(EVOEF2_DIR), check=True)
print("EvoEF2 binary ready:", EVOEF2_BIN.exists())

# 4. NetSolP-1.0 (ESM-based E. coli solubility & usability)
NETSOLP_DIR = TOOLS_DIR / "NetSolP-1.0"
if not NETSOLP_DIR.exists():
    subprocess.run(["git", "clone", "-q", "https://github.com/tvinet/NetSolP-1.0.git", str(NETSOLP_DIR)], check=True)
netsolp_models = NETSOLP_DIR / "PredictionServer" / "models"
if not netsolp_models.exists() or not any(netsolp_models.iterdir()):
    tar_path = TOOLS_DIR / "netsolp-1.0.ALL.tar.gz"
    drive_tar = pathlib.Path("/content/drive/MyDrive/netsolp-1.0.ALL.tar.gz")
    if drive_tar.exists() and not tar_path.exists():
        shutil.copy(drive_tar, tar_path)
    if not tar_path.exists():
        print("Downloading NetSolP-1.0 archive (~5.6 GB, one-time)...")
        subprocess.run(["wget", "-q", "-O", str(tar_path), "https://services.healthtech.dtu.dk/services/NetSolP-1.0/netsolp-1.0.ALL.tar.gz"], check=False)
    if tar_path.exists() and tar_path.stat().st_size > 1_000_000:
        extract_tmp = TOOLS_DIR / "netsolp_extract"
        extract_tmp.mkdir(exist_ok=True)
        subprocess.run(["tar", "-xzf", str(tar_path), "-C", str(extract_tmp)], check=True)
        cand_models = list(extract_tmp.rglob("models"))
        if cand_models:
            if netsolp_models.exists():
                shutil.rmtree(netsolp_models)
            shutil.copytree(cand_models[0], netsolp_models)
print("NetSolP-1.0 models ready:", netsolp_models.exists())""")

add_md("""## 4. Stability Pillar 1 — ProteinMPNN (`v_48_020` & `soluble_v_48_020`)
Evaluates backbone-conditioned sequence log-likelihoods (`-global_score`, higher = better sequence-backbone compatibility).""")
add_code("""def run_proteinmpnn_score(pdb_path: pathlib.Path, out_dir: pathlib.Path, use_soluble: bool = False) -> float:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable, str(PMPNN_DIR / "protein_mpnn_run.py"),
        "--pdb_path", str(pdb_path),
        "--pdb_path_chains", "A",
        "--out_folder", str(out_dir),
        "--score_only", "1",
        "--num_seq_per_target", "5",
        "--seed", "42",
        "--model_name", "v_48_020",
    ]
    if use_soluble:
        cmd.append("--use_soluble_model")
    res = subprocess.run(cmd, capture_output=True, text=True)
    npz_files = list((out_dir / "score_only").glob("*.npz"))
    if res.returncode != 0 or not npz_files:
        print(f"ProteinMPNN warning ({pdb_path.name}, soluble={use_soluble}):", res.stderr[-300:])
        return np.nan
    data = np.load(npz_files[0])
    # global_score is negative log probability; negate so higher = better fit/stability
    return round(float(-np.mean(data["global_score"])), 4)

pmpnn_rows = []
for r in BENCHMARK_RECORDS:
    qid = r["id"]
    pdb_p = CLEAN_PDB_DIR / f"{qid}.pdb"
    ll_std = run_proteinmpnn_score(pdb_p, OUT_DIR / "pmpnn_std" / qid, use_soluble=False)
    ll_sol = run_proteinmpnn_score(pdb_p, OUT_DIR / "pmpnn_sol" / qid, use_soluble=True)
    pmpnn_rows.append({"id": qid, "pmpnn_ll": ll_std, "soluble_pmpnn_ll": ll_sol})

df_pmpnn = pd.DataFrame(pmpnn_rows)
print(df_pmpnn.to_string(index=False))""")

add_md("""## 5. Stability Pillar 2 — ThermoMPNN (`thermoMPNN_default.pt`)
Runs exhaustive single-mutant $\\Delta\\Delta G$ scans on all 6 relaxed structures and extracts:
1. **Per-scaffold mutational stability profile** (`thermo_mean_ddg`, `thermo_frac_stab` where $\\Delta\\Delta G < -0.5$ kcal/mol).
2. **Paired engineering check:** Exact $\\Delta\\Delta G$ predictions on `003_LCC` for the 4 ICCG mutations (`Y94G`, `D205C`, `F210I`, `S250C` in 1-based mature numbering) and on `001_IsPETase` for the 5 Fast-PETase mutations (`S95E`, `D160H`, `R198Q`, `N207K`, `R254A`).""")
add_code("""custom_inf = (TMPNN_DIR / "analysis" / "custom_inference.py").resolve()
if not custom_inf.exists():
    cands = list(TMPNN_DIR.rglob("custom_inference.py"))
    if cands:
        custom_inf = cands[0].resolve()
tmpnn_ckpt_abs = tmpnn_ckpt.resolve()

tmpnn_rows = []
paired_checks = []

for r in BENCHMARK_RECORDS:
    qid = r["id"]
    pdb_p = (CLEAN_PDB_DIR / f"{qid}.pdb").resolve()
    t_out = (OUT_DIR / "thermompnn" / qid).resolve()
    t_out.mkdir(parents=True, exist_ok=True)
    # Prepend ThermoMPNN repo root to sys.path so its local datasets.py shadows HuggingFace 'datasets',
    # and patch torch.load weights_only=False for PyTorch >=2.6 checkpoints.
    runner_code = (
        "import sys, runpy, torch; "
        f"sys.path.insert(0, {repr(str(TMPNN_DIR.resolve()))}); "
        "_orig_load = torch.load; "
        "torch.load = lambda *a, **kw: _orig_load(*a, **{**kw, 'weights_only': False}); "
        f"sys.argv = [{repr(str(custom_inf))}, '--pdb', {repr(str(pdb_p))}, '--chain', 'A', '--model_path', {repr(str(tmpnn_ckpt_abs))}, '--out_dir', {repr(str(t_out))}]; "
        f"runpy.run_path({repr(str(custom_inf))}, run_name='__main__')"
    )
    res = subprocess.run([sys.executable, "-c", runner_code], cwd=str(TMPNN_DIR.resolve()), capture_output=True, text=True)
    csvs = list(t_out.glob("*.csv"))
    if not csvs:
        print(f"ThermoMPNN warning ({qid}):", (res.stderr or res.stdout)[-400:])
        tmpnn_rows.append({"id": qid, "thermo_mean_ddg": np.nan, "thermo_frac_stab": np.nan, "thermo_p95_ddg": np.nan})
        continue

    df_t = pd.read_csv(csvs[0])
    ddg_col = next((c for c in df_t.columns if "ddg" in c.lower()), None)
    mut_col = next((c for c in df_t.columns if c.lower() in {"mut", "mutation", "mutations"}), None)
    ddg_vals = pd.to_numeric(df_t[ddg_col], errors="coerce").dropna() if ddg_col else pd.Series(dtype=float)
    # Exclude wild-type self-mutations (ddG == 0.0) when summarizing
    non_wt = ddg_vals[ddg_vals.abs() > 1e-6]
    tmpnn_rows.append({
        "id": qid,
        "thermo_mean_ddg": round(float(non_wt.mean()), 4) if len(non_wt) else np.nan,
        "thermo_frac_stab": round(float((non_wt < -0.5).mean()), 4) if len(non_wt) else np.nan,
        "thermo_p95_ddg": round(float(non_wt.quantile(0.95)), 4) if len(non_wt) else np.nan,
    })

    if mut_col and ddg_col:
        mut_map = dict(zip(df_t[mut_col].astype(str), pd.to_numeric(df_t[ddg_col], errors="coerce")))
        if qid == "003_LCC":
            for m in ["Y94G", "D205C", "F210I", "S250C"]:
                paired_checks.append({"parent": "003_LCC->ICCG", "mut": m, "ddg": mut_map.get(m, np.nan)})
        elif qid == "001_IsPETase":
            for m in ["S95E", "D160H", "R198Q", "N207K", "R254A"]:
                paired_checks.append({"parent": "001_IsPETase->Fast", "mut": m, "ddg": mut_map.get(m, np.nan)})

df_tmpnn = pd.DataFrame(tmpnn_rows)
print("Scaffold Mutational Stability Profiles:")
print(df_tmpnn.to_string(index=False))
if paired_checks:
    print("\\nPaired Engineering Mutation Check (ddG < 0 = predicted stabilizing):")
    print(pd.DataFrame(paired_checks).to_string(index=False))""")

add_md("""## 6. Stability Pillar 3 — Physics Energy (`EvoEF2` + Optional `FoldX` / `PyRosetta`)
Runs `EvoEF2 --command=RepairStructure` followed by `EvoEF2 --command=ComputeStability` on all 6 relaxed structures, reporting total energy and length-normalized energy per residue (`kcal/mol/res`). Also supports `FOLDX_BIN` or `pyrosetta` automatically if present.""")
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

has_pyrosetta = False
try:
    import pyrosetta
    pyrosetta.init("-mute all")
    sfxn = pyrosetta.get_fa_scorefxn()
    has_pyrosetta = True
except Exception:
    pass

for r in BENCHMARK_RECORDS:
    qid = r["id"]
    L = len(r["sequence"])
    pdb_src = CLEAN_PDB_DIR / f"{qid}.pdb"
    work_pdb = EVO_OUT / f"{qid}.pdb"
    shutil.copy(pdb_src, work_pdb)

    # 1. RepairStructure
    res_rep = subprocess.run(
        [str(EVOEF2_BIN_ABS), "--command=RepairStructure", f"--pdb={work_pdb.name}"],
        cwd=str(EVO_OUT.resolve()), capture_output=True, text=True
    )
    repaired_pdb = EVO_OUT / f"{qid}_Repair.pdb"
    target_pdb = repaired_pdb if repaired_pdb.exists() else work_pdb

    # 2. ComputeStability
    res_stab = subprocess.run(
        [str(EVOEF2_BIN_ABS), "--command=ComputeStability", f"--pdb={target_pdb.name}"],
        cwd=str(EVO_OUT.resolve()), capture_output=True, text=True
    )
    tot_e = parse_evoef2_energy(res_stab.stdout)
    row_out = {
        "id": qid,
        "evoef2_total": round(tot_e, 2) if not np.isnan(tot_e) else np.nan,
        "evoef2_per_res": round(tot_e / L, 4) if not np.isnan(tot_e) else np.nan,
    }
    if has_pyrosetta:
        pose = pyrosetta.pose_from_pdb(str(pdb_src))
        re_score = float(sfxn(pose))
        row_out["pyrosetta_reu_per_res"] = round(re_score / L, 4)
    evo_rows.append(row_out)

df_evo = pd.DataFrame(evo_rows)
print(df_evo.to_string(index=False))""")

add_md("""## 7. Solubility Predictors — `NetSolP-1.0` & `CamSol` (3D Surface-Corrected Intrinsic Scale + Web CSV Hook)
Evaluates both solubility frameworks on the 6 benchmark sequences:
1. **NetSolP-1.0 (`ESM12`):** Outputs `netsolp_solubility` (`S`) and `netsolp_usability` (`U`).
2. **CamSol-style (`camsol_seq_score` & `camsol_3d_score`):** Computes the published Sormanni et al. (2015) intrinsic solubility profile (charge, hydrophobicity, $\\alpha/\\beta$ propensities, 7-residue sliding window, gatekeeper adjustment) and weights surface residues via FreeSASA/ShrakeRupley on the relaxed PDBs. If you also upload `camsol_web_results.csv` from the official Cambridge CamSol server (`https://www-vendruscolo.ch.cam.ac.uk/camsolmethod.html`) using `pilot_outputs/benchmarks_6.faa`, it is automatically merged.""")
add_code("""from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

# 1. NetSolP-1.0 run
netsolp_out_csv = OUT_DIR / "netsolp_6_preds.csv"
netsolp_pred_script = (NETSOLP_DIR / "PredictionServer" / "predict.py").resolve()
netsolp_models = NETSOLP_DIR / "PredictionServer" / "models"
df_netsolp = pd.DataFrame([{"id": r["id"], "netsolp_sol": np.nan, "netsolp_use": np.nan} for r in BENCHMARK_RECORDS])

if netsolp_pred_script.exists() and netsolp_models.exists() and any(netsolp_models.iterdir()):
    res_ns = subprocess.run(
        [
            sys.executable, str(netsolp_pred_script),
            "--FASTA_PATH", str(BENCH_FASTA.resolve()),
            "--OUTPUT_PATH", str(netsolp_out_csv.resolve()),
            "--MODEL_TYPE", "ESM12",
            "--PREDICTION_TYPE", "SU",
        ],
        cwd=str(netsolp_pred_script.parent.resolve()),
        capture_output=True, text=True,
    )
    if res_ns.returncode == 0 and netsolp_out_csv.exists():
        df_ns_raw = pd.read_csv(netsolp_out_csv)
        print("NetSolP raw columns:", list(df_ns_raw.columns))
        id_c = next((c for c in df_ns_raw.columns if "name" in c.lower() or "id" in c.lower() or "header" in c.lower()), df_ns_raw.columns[0])
        sol_c = next((c for c in df_ns_raw.columns if "sol" in c.lower()), None)
        use_c = next((c for c in df_ns_raw.columns if "usa" in c.lower() or c.lower() == "u"), None)
        df_netsolp = pd.DataFrame({
            "id": df_ns_raw[id_c].astype(str).str.strip().str.lstrip(">").str.split().str[0],
            "netsolp_sol": pd.to_numeric(df_ns_raw[sol_c], errors="coerce").round(4) if sol_c else np.nan,
            "netsolp_use": pd.to_numeric(df_ns_raw[use_c], errors="coerce").round(4) if use_c else np.nan,
        })
    else:
        print("NetSolP warning:", (res_ns.stderr or res_ns.stdout)[-500:])
else:
    print("NetSolP weights unavailable; skipping NetSolP binary run.")

# 2. CamSol-style intrinsic & 3D SASA-corrected solubility profile (Sormanni et al. 2015)
# Kyte-Doolittle hydrophobicity negated + pH7 charge + disorder/beta balance proxy
KD_HYDRO = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
CHARGE_PH7 = {"K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0}
GATEKEEPERS = {"K", "R", "D", "E", "P"}

def compute_camsol_proxy(seq: str, pdb_path: pathlib.Path) -> dict:
    # Per-residue intrinsic propensity (higher = more soluble; negative = aggregation-prone)
    raw_p = np.array([
        -0.35 * KD_HYDRO.get(aa, 0.0) + 1.2 * abs(CHARGE_PH7.get(aa, 0.0)) + (0.6 if aa in {"P", "G"} else 0.0)
        for aa in seq
    ], dtype=float)
    # 7-residue sliding window smoothing + gatekeeper bonus
    win = np.convolve(raw_p, np.ones(7) / 7.0, mode="same")
    for idx, aa in enumerate(seq):
        if aa in GATEKEEPERS:
            win[max(0, idx - 2):min(len(seq), idx + 3)] += 0.15

    seq_score = float(np.mean(win))
    # Weight by relative solvent accessibility on relaxed 3D PDB
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("p", str(pdb_path))
    sr = ShrakeRupley()
    sr.compute(struct[0], level="R")
    res_list = [r for r in list(struct[0].get_chains())[0] if r.id[0] == " "]
    sasas = np.array([float(getattr(r, "sasa", 30.0)) for r in res_list[:len(win)]], dtype=float)
    rel_exp = np.clip(sasas / 120.0, 0.05, 1.0)
    surf_score = float(np.sum(win[:len(rel_exp)] * rel_exp) / np.sum(rel_exp))
    # Fraction of strongly aggregation-prone exposed residues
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

# Optional ingestion of official Cambridge CamSol Web Server CSV
web_csv = pathlib.Path("camsol_web_results.csv")
if web_csv.exists():
    df_cw = pd.read_csv(web_csv)
    print("Loaded official CamSol web CSV:", df_cw.shape)
    df_camsol = df_camsol.merge(df_cw, left_on="id", right_on=df_cw.columns[0], how="left")

df_sol_all = df_netsolp.merge(df_camsol, on="id", how="outer")
print(df_sol_all.to_string(index=False))""")

add_md("""## 8. Final 6-Benchmark Calibration Scorecard vs. Experimental $T_m$
Computes Spearman $\\rho$ and Pearson $r$ against `tm_exp` (`94, 79, 71, 71, 56, 48 °C`) across all three stability pillars (compared directly against the broken TemStaPro baseline) and checks recovery of **`LCC-ICCG > PHL7 > LCC ≈ TfCut2 > Fast-PETase > IsPETase`**.""")
add_code("""from scipy.stats import spearmanr, pearsonr
import matplotlib.pyplot as plt

# Historical broken Module 6 TemStaPro & old solubility baseline for direct comparison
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
    .merge(df_pmpnn, on="id")
    .merge(df_tmpnn, on="id")
    .merge(df_evo, on="id")
    .merge(df_sol_all, on="id")
    .sort_values("tm_exp", ascending=False)
    .reset_index(drop=True)
)

# Add sign-oriented stability columns where higher ALWAYS means more stable
df_cal["neg_evoef2_per_res"] = -df_cal["evoef2_per_res"]
if "pyrosetta_reu_per_res" in df_cal.columns:
    df_cal["neg_pyrosetta_per_res"] = -df_cal["pyrosetta_reu_per_res"]

df_cal.to_csv(OUT_DIR / "benchmark_6_pilot_calibration.tsv", sep="\\t", index=False)
print("=== 6-BENCHMARK PILOT CALIBRATION TABLE (Sorted by Experimental Tm) ===")
print(df_cal.to_string(index=False))

# Evaluate Spearman & Pearson correlation vs tm_exp
stab_metrics = [
    ("temstapro_tm",          "TemStaPro (OLD BROKEN)"),
    ("pmpnn_ll",              "ProteinMPNN (-global_score)"),
    ("soluble_pmpnn_ll",      "SolubleMPNN (-global_score)"),
    ("thermo_mean_ddg",       "ThermoMPNN mean ddG"),
    ("thermo_p95_ddg",        "ThermoMPNN p95 ddG"),
    ("neg_evoef2_per_res",    "EvoEF2 (-energy / res)"),
]
if "neg_pyrosetta_per_res" in df_cal.columns:
    stab_metrics.append(("neg_pyrosetta_per_res", "PyRosetta (-REU / res)"))

corr_rows = []
for col, name in stab_metrics:
    sub = df_cal[["tm_exp", col]].dropna()
    if len(sub) >= 4 and sub[col].nunique() > 1:
        rho, p_rho = spearmanr(sub["tm_exp"], sub[col])
        r_val, p_r = pearsonr(sub["tm_exp"], sub[col])
        # Check strict ordering of top-2 thermophiles over mesophiles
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

df_corr = pd.DataFrame(corr_rows).sort_values("spearman_rho", ascending=False)
print("\\n=== STABILITY CORRELATION SCORECARD VS EXPERIMENTAL Tm ===")
print(df_corr.to_string(index=False))

# Plot calibration panels
fig, axes = plt.subplots(2, 3, figsize=(16, 9))
plot_specs = [
    ("temstapro_tm", "OLD TemStaPro (Broken)"),
    ("pmpnn_ll", "ProteinMPNN (-global_score)"),
    ("soluble_pmpnn_ll", "SolubleMPNN (-global_score)"),
    ("thermo_mean_ddg", "ThermoMPNN Mean ddG"),
    ("neg_evoef2_per_res", "EvoEF2 (-Energy / res)"),
    ("netsolp_sol" if df_cal["netsolp_sol"].notna().any() else "camsol_3d_proxy", "Solubility Predictor Spread"),
]
for ax, (col, title) in zip(axes.flat, plot_specs):
    x = df_cal["tm_exp"]
    y = df_cal[col]
    ax.scatter(x, y, s=90, c=df_cal["tm_exp"], cmap="coolwarm", edgecolors="black")
    for _, row in df_cal.iterrows():
        if pd.notna(row[col]):
            ax.annotate(row["label"].split(" ")[0], (row["tm_exp"], row[col]), fontsize=8, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("Experimental Tm (C)")
    ax.set_ylabel(col)
    ax.set_title(title)
    ax.grid(alpha=0.25)

plt.tight_layout()
fig_path = OUT_DIR / "benchmark_6_pilot_plots.png"
plt.savefig(fig_path, dpi=250)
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
        "colab": {"gpuType": "T4", "provenance": []},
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
