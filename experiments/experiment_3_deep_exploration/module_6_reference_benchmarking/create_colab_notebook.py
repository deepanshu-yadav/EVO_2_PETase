#!/usr/bin/env python3
"""Builds the standalone, end-to-end Colab notebook for Experiment 3 - Module 6:
Gold-Standard Reference Enzyme Benchmarking (Combining Modules 3, 4, and 5).

Evaluates the 6 canonical PETase/cutinase standards (WT IsPETase, Fast-PETase, WT LCC,
LCC-ICCG, PHL7, TfCut2) through the complete Module 3 + 4 + 5 pipeline and compares
them head-to-head against generated Evo 2 candidates.
"""
import ast
import json
import pathlib

OUT_DIR = pathlib.Path(__file__).parent
OUTPUT_NB_PATH = OUT_DIR / "exp3_module_6_reference_benchmarking.ipynb"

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


# ==============================================================================
# Cell 0: Title & Architecture Overview
# ==============================================================================
add_md("""# Experiment 3 — Module 6: Gold-Standard Reference Enzyme Benchmarking
### End-to-End Combined Pipeline (Module 3 + Module 4 + Module 5) for Known PETases

This standalone notebook runs the **6 canonical PETase / cutinase reference benchmarks** (Panel F) through the **exact same computational pipeline** used for your Evo 2 generated designs so you can perform a rigorous apples-to-apples performance comparison:

- **Reference Panel Evaluated:**
  1. `001_IsPETase` — *Ideonella sakaiensis* PETase (WT, $T_m = 48.0^\\circ\\text{C}$)
  2. `001_IsPETase_FastPETase` — Fast-PETase (`S121E/D186H/R224Q/N233K/R280A`, $T_m = 56.0^\\circ\\text{C}$)
  3. `003_LCC` — Leaf-branch compost cutinase (WT, $T_m = 71.0^\\circ\\text{C}$)
  4. `003_LCC_ICCG` — LCC-ICCG (`Y127G/D238C/F243I/S283C`, $T_m = 94.0^\\circ\\text{C}$)
  5. `004_PHL7` — Plant compost cutinase PHL7 (WT, $T_m = 79.0^\\circ\\text{C}$)
  6. `002_TfCut2` — *Thermobifida fusca* cutinase TfCut2 (WT, $T_m = 71.0^\\circ\\text{C}$)

- **Combined Pipeline Stages:**
  - **Module 3:** Tier 1 Sequence Gate → ESMFold v1 3D Folding & pLDDT → OpenMM (`AMBER14SB` + `OBC2`) Backbone-Constrained Relaxation → Foldseek Alignment vs `6EQE` & `4EB0` → 3D Active-Site Geometry Audit → Flexible Smina Docking (`--flexres`) with `2-HE(MHET)` & `3PET` & Multi-Mode NAC / Bürgi-Dunitz Angle.
  - **Module 4:** Cleft Hydrophobic SASA ($A_{\\text{cleft\\_hp}}$ via FreeSASA / ShrakeRupley), Cleft Net Charge, Disulfide Topology Audit (`DS1`/`DS2` & C-terminal disulfide), Thermostability ($\\hat{T}_m$ via TemStaPro / 139-pool Ridge Calibrator + vs. experimental $T_m$), and *E. coli* Solubility Proxy.
  - **Module 5:** Stage 1 Hard Binary Gate → Stage 2 Z-Score Composite Fitness (projected onto your generated cohort's $\\mu, \\sigma$ when available) → Head-to-Head Comparison Plots & Export.""")

# ==============================================================================
# Cell 1: Hardware, Drive & Workspace Setup
# ==============================================================================
add_md("## 1. Environment, Hardware Check & Workspace Setup")
add_code("""import os, sys, pathlib, subprocess, shutil, time, json, math, re, zipfile

try:
    gpu_info = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv"],
        capture_output=True, text=True
    ).stdout.strip()
    print("GPU Detected:\\n" + (gpu_info if gpu_info else "None (CPU mode active)"))
except Exception:
    print("No GPU detected (CPU mode active — 6 benchmarks will still run cleanly).")

N_CPUS = max(1, os.cpu_count() or 2)
print(f"Available CPU threads: {N_CPUS}")

if "google.colab" in sys.modules:
    from google.colab import drive
    if not pathlib.Path("/content/drive/MyDrive").exists():
        drive.mount("/content/drive")
    print("Google Drive mounted.")

WORKSPACE = pathlib.Path("exp3_module_6_workspace")
PDB_DIR = WORKSPACE / "esmfold_pdbs"
RELAX_DIR = WORKSPACE / "relaxed_pdbs"
RECEPTOR_PDBQT_DIR = WORKSPACE / "receptor_pdbqts"
DOCK_DIR = WORKSPACE / "docking_results"
LIGAND_DIR = WORKSPACE / "docking_ligands"
REFS_DIR = WORKSPACE / "references"
OUT_DIR = WORKSPACE / "outputs"

for d in [WORKSPACE, PDB_DIR, RELAX_DIR, RECEPTOR_PDBQT_DIR, DOCK_DIR, LIGAND_DIR, REFS_DIR, OUT_DIR]:
    d.mkdir(parents=True, exist_ok=True)

print("Module 6 workspace initialized:", WORKSPACE.resolve())""")

# ==============================================================================
# Cell 2: Install Dependencies (Modules 3 + 4 + 5)
# ==============================================================================
add_md("## 2. Install All Dependencies (OpenMM, PDBFixer, Foldseek, Smina, RDKit, FreeSASA, Biopython)")
add_code("""!apt-get update -qq
!apt-get install -y -qq libboost-all-dev swig openbabel curl wget

!pip install -q vina
!pip install -q transformers accelerate torch biopython matplotlib seaborn pandas numpy rdkit "meeko<=0.4.0" scipy openmm pdbfixer freesasa sentencepiece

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
        print("TemStaPro clone skipped/failed (will use 139-pool Ridge/biophysical Tm estimator):", res_clone.stderr.strip())

import urllib.request, tarfile

# 1. Static Foldseek binary (Linux AVX2)
FOLDSEEK_URL = "https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz"
foldseek_bin = pathlib.Path("foldseek/bin/foldseek")
if not foldseek_bin.exists():
    print("Downloading Foldseek static Linux binary...")
    urllib.request.urlretrieve(FOLDSEEK_URL, "foldseek.tar.gz")
    with tarfile.open("foldseek.tar.gz", "r:gz") as tar:
        tar.extractall(".")
    print("Foldseek installed.")
!chmod +x foldseek/bin/foldseek
!foldseek/bin/foldseek version

# 2. Static Smina binary
smina_dest = pathlib.Path("/usr/local/bin/smina")
if not smina_dest.exists():
    print("Downloading static Smina binary...")
    !curl -fsSL "https://sourceforge.net/projects/smina/files/smina.static/download" -o /usr/local/bin/smina
    !chmod +x /usr/local/bin/smina
!/usr/local/bin/smina --version
print("All Module 3 + 4 + 5 tools verified.")""")

# ==============================================================================
# Cell 3: Benchmark Sequences, Crystal Standards & Generated Cohort Locator
# ==============================================================================
add_md("""## 3. Load Gold-Standard Reference PETases, Crystal Standards (`6EQE`, `4EB0`) & Generated Cohort
Embeds the exact 6 Panel F benchmark sequences so this notebook runs **100% standalone**, and automatically searches local/Google Drive folders for your generated Module 3/4/5 results (plus `petase_pool.fasta` / `metadata_pool_annotated.tsv` for the 139-pool $T_m$ calibrator).""")
add_code("""import numpy as np
import pandas as pd

# 1. Fetch crystal alignment standards 6EQE (IsPETase) and 4EB0 (LCC)
refs = {
    "6EQE": "https://files.rcsb.org/download/6EQE.pdb",
    "4EB0": "https://files.rcsb.org/download/4EB0.pdb",
}
for pdb_id, url in refs.items():
    dest = REFS_DIR / f"{pdb_id}.pdb"
    if not dest.exists():
        print(f"Fetching {pdb_id} from RCSB PDB...")
        urllib.request.urlretrieve(url, dest)

# 2. Canonical mature benchmark sequences (matching data/petase_pool.fasta & Module 5 Panel F)
DEFAULT_BENCHMARKS = {
    "001_IsPETase": (
        "MQTNPYARGPNPTAASLEASAGPFTVRSFTVSRPSGYGAGTVYYPTNAGGTVGAIAIVPG"
        "YTARQSSIKWWGPRLASHGFVVITIDTNSTLDQPSSRSSQQMAALRQVASLNGTSSSPIY"
        "GKVDTARMGVMGWSMGGGGSLISAANNPSLKAAAPQAPWDSSTNFSSVTVPTLIFACEND"
        "SIAPVNSSALPIYDSMSRNAKQFLEINGGSHSCANSGNSNQALIGKKGVAWMKRFMDNDT"
        "RYSTFACENPNSTRVSDFRTANCS"
    ),
    "002_TfCut2": (
        "MANPYERGPNPTDALLEASSGPFSVSEENVSRLSASGFGGGTIYYPRENNTYGAVAISPG"
        "YTGTEASIAWLGERIASHGFVVITIDTITTLDQPDSRAEQLNAALNHMINRASSTVRSRI"
        "DSSRLAVMGHSMGGGGTLRLASQRPDLKAAIPLTPWHLNKNWSSVTVPTLIIGADLDTIA"
        "PVATHAKPFYNSLPSSISKAYLELDGATHFAPNIPNKIIGKYSVAWLKRFVDNDTRYTQF"
        "LCPGPRDGLFGEVEEYRSTCPF"
    ),
    "003_LCC": (
        "MQSNPYQRGPNPTRSALTADGPFSVATYTVSRLSVSGFGGGVIYYPTGTSLTFGGIAMSP"
        "GYTADASSLAWLGRRLASHGFVVLVINTNSRFDYPDSRASQLSAALNYLRTSSPSAVRAR"
        "LDANRLAVAGHSMGGGGTLRIAEQNPSLKAAVPLTPWHTDKTFNTSVPVLIVGAEADTVA"
        "PVSQHAIPFYQNLPSTTPKVYVELDNASHFAPNSNNAAISVYTISWMKLWVDNDTRYRQF"
        "LCNVNDPALSDFRTNNRHCQ"
    ),
    "004_PHL7": (
        "MMANPYERGPDPTESSIEAVRGPFAVAQTTVSRLQADGFGGGTIYYPTDTSQGTFGAVAI"
        "SPGFTAGQESIAWLGPRIASQGFVVITIDTITRLDQPDSRGRQLQAALDHLRTNSVVRNR"
        "IDPNRMAVMGHSMGGGGALSAAANNTSLEAAIPLQGWHTRKNWSSVRTPTLVVGAQLDTI"
        "APVSSHSEAFYNSLPSDLDKAYMELRGASHLVSNTPDTTTAKYSIAWLKRFVDDDLRYEQ"
        "FLCPAPDDFAISEYRSTCPF"
    ),
}

# Construct LCC-ICCG (Y127G/D238C/F243I/S283C -> 0-based 93, 204, 209, 249)
lcc_chars = list(DEFAULT_BENCHMARKS["003_LCC"])
for idx0, exp_aa, new_aa in [(93, "Y", "G"), (204, "D", "C"), (209, "F", "I"), (249, "S", "C")]:
    assert lcc_chars[idx0] == exp_aa, f"LCC-ICCG mismatch at {idx0}: {lcc_chars[idx0]}"
    lcc_chars[idx0] = new_aa
lcc_iccg_seq = "".join(lcc_chars)

# Construct Fast-PETase (S121E/D186H/R224Q/N233K/R280A -> 0-based 94, 159, 197, 206, 253)
isp_chars = list(DEFAULT_BENCHMARKS["001_IsPETase"])
for idx0, exp_aa, new_aa in [(94, "S", "E"), (159, "D", "H"), (197, "R", "Q"), (206, "N", "K"), (253, "R", "A")]:
    assert isp_chars[idx0] == exp_aa, f"Fast-PETase mismatch at {idx0}: {isp_chars[idx0]}"
    isp_chars[idx0] = new_aa
fast_petase_seq = "".join(isp_chars)

BENCHMARK_RECORDS = [
    {"id": "001_IsPETase", "label": "IsPETase (WT)", "clade": "meso", "tm_exp": 48.0, "sequence": DEFAULT_BENCHMARKS["001_IsPETase"]},
    {"id": "001_IsPETase_FastPETase", "label": "Fast-PETase (5-mut)", "clade": "meso_eng", "tm_exp": 56.0, "sequence": fast_petase_seq},
    {"id": "003_LCC", "label": "LCC (WT)", "clade": "thermo", "tm_exp": 71.0, "sequence": DEFAULT_BENCHMARKS["003_LCC"]},
    {"id": "003_LCC_ICCG", "label": "LCC-ICCG (4-mut)", "clade": "thermo_eng", "tm_exp": 94.0, "sequence": lcc_iccg_seq},
    {"id": "004_PHL7", "label": "PHL7 (WT)", "clade": "thermo", "tm_exp": 79.0, "sequence": DEFAULT_BENCHMARKS["004_PHL7"]},
    {"id": "002_TfCut2", "label": "TfCut2 (WT)", "clade": "thermo", "tm_exp": 71.0, "sequence": DEFAULT_BENCHMARKS["002_TfCut2"]},
]
for rec in BENCHMARK_RECORDS:
    rec["length"] = len(rec["sequence"])

BENCH_FASTA = WORKSPACE / "benchmark_references.faa"
with open(BENCH_FASTA, "w", encoding="utf-8") as fh:
    for rec in BENCHMARK_RECORDS:
        fh.write(f">{rec['id']} {rec['label']} | Tm_exp={rec['tm_exp']}C\\n{rec['sequence']}\\n")

# 3. Restore cached Module 6 structures/docking from Google Drive if available (avoids re-folding/re-docking)
M6_CACHE_ZIP = pathlib.Path("/content/drive/MyDrive/experiment_3/module_6_benchmarks/module_6_benchmarks.zip")
if not M6_CACHE_ZIP.exists() and pathlib.Path("module_6_benchmarks.zip").exists():
    M6_CACHE_ZIP = pathlib.Path("module_6_benchmarks.zip")
if M6_CACHE_ZIP.exists() and not list(RELAX_DIR.glob("*.pdb")):
    print(f"Restoring cached Module 6 PDBs & docking SDFs from {M6_CACHE_ZIP}...")
    with zipfile.ZipFile(M6_CACHE_ZIP, "r") as zf:
        for member in zf.namelist():
            if any(member.startswith(prefix) for prefix in ("esmfold_pdbs/", "relaxed_pdbs/", "docking_results/", "receptor_pdbqts/")) and not member.endswith("/"):
                dest = WORKSPACE / member
                dest.parent.mkdir(parents=True, exist_ok=True)
                if not dest.exists():
                    with zf.open(member) as src, open(dest, "wb") as dst:
                        shutil.copyfileobj(src, dst)

# 4. Locate optional generated-cohort files and pool files for head-to-head comparison
SEARCH_ROOTS = [
    pathlib.Path("."),
    pathlib.Path("outputs"),
    pathlib.Path("../outputs"),
    pathlib.Path("../../outputs"),
    pathlib.Path("data"),
    pathlib.Path("../../data"),
    pathlib.Path("../../../data"),
    pathlib.Path("/content/exp3_module_3_workspace"),
    pathlib.Path("/content/exp3_module_4_5_workspace/outputs"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_4_5_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3/module_3_results"),
    pathlib.Path("/content/drive/MyDrive/experiment_3"),
    pathlib.Path("/content/drive/MyDrive/evo2_petase"),
    pathlib.Path("/content/drive/MyDrive/evo_2_try"),
]

def find_optional_file(filename):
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

POOL_FASTA = find_optional_file("petase_pool.fasta")
POOL_META = find_optional_file("metadata_pool_annotated.tsv")
GEN_RANKED_TSV = find_optional_file("ranked_exp3_candidates.tsv")
GEN_PLDDT_TSV = find_optional_file("esmfold_plddt_summary.tsv")
GEN_TRIAD_TSV = find_optional_file("catalytic_triad_geometry_report.tsv")
GEN_DOCKING_TSV = find_optional_file("smina_flexible_docking_results.tsv")
GEN_MOD4_TSV = find_optional_file("interfacial_and_stability_features.tsv")

print(f"Prepared {len(BENCHMARK_RECORDS)} benchmark enzymes -> {BENCH_FASTA}")
print("Optional files discovered:")
for name, path_obj in [
    ("petase_pool.fasta", POOL_FASTA),
    ("metadata_pool_annotated.tsv", POOL_META),
    ("ranked_exp3_candidates.tsv", GEN_RANKED_TSV),
    ("smina_flexible_docking_results.tsv", GEN_DOCKING_TSV),
    ("interfacial_and_stability_features.tsv", GEN_MOD4_TSV),
]:
    print(f"  {name:<36}: {path_obj if path_obj else 'Not found (standalone mode)'}")""")

# ==============================================================================
# Cell 4: Module 3 Tier 1 - Sequence Quality Gate
# ==============================================================================
add_md("""## 4. Module 3 (Tier 1): Sequence Quality Gate
Checks every benchmark for the canonical nucleophilic elbow motif (`[GWA]-x-[SMG]-x-G` / `G-x-S-x-G`) plus essential `Asp` and `His` catalytic residues.""")
add_code("""tier1_passed = []
for r in BENCHMARK_RECORDS:
    seq = r["sequence"]
    motif = re.search(r"G[HWYFQ]S.G", seq) or re.search(r"[GWA].[SMG].G", seq) or re.search(r"G.S.G", seq)
    has_d = "D" in seq
    has_h = "H" in seq
    passed = (motif is not None) and has_d and has_h
    r["motif_found"] = bool(motif)
    r["motif_match"] = motif.group(0) if motif else "None"
    r["seq_triad_intact"] = bool(passed)
    if passed:
        tier1_passed.append(r)

df_tier1 = pd.DataFrame(BENCHMARK_RECORDS)
print("Tier 1 Sequence Gate Results:")
print(df_tier1[["id", "label", "length", "motif_match", "seq_triad_intact", "tm_exp"]].to_string(index=False))""")

# ==============================================================================
# Cell 5: Module 3 Tier 2 - ESMFold Prediction & pLDDT
# ==============================================================================
add_md("""## 5. Module 3 (Tier 2): ESMFold Tertiary Prediction & pLDDT Evaluation
Predicts 3D structures via `facebook/esmfold_v1` on GPU (automatically falling back to the ESM Atlas API on CPU instances) and caches PDBs in `esmfold_pdbs/`.""")
add_code("""import torch
from transformers import AutoTokenizer, EsmForProteinFolding

needed_ids = [r["id"] for r in tier1_passed]
existing_ids = {p.stem for p in PDB_DIR.glob("*.pdb") if p.stat().st_size > 0}
missing_ids = [qid for qid in needed_ids if qid not in existing_ids]

use_hf = False
tokenizer = None
model = None
device = "cuda" if torch.cuda.is_available() else "cpu"

if len(missing_ids) == 0:
    print(f"All {len(needed_ids)} benchmark PDBs already cached in {PDB_DIR}.")
elif device == "cuda":
    print(f"Loading ESMFold v1 on {device} for {len(missing_ids)} benchmark(s)...")
    try:
        tokenizer = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
        model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True).to(device)
        model.eval()
        use_hf = True
    except Exception as e:
        print(f"HuggingFace ESMFold fallback notice: {e}. Using ESM Atlas API...")
else:
    print(f"CPU instance detected ({len(missing_ids)} PDBs needed); using ESM Atlas API for fast folding...")

def fold_sequence(seq, qid):
    pdb_path = PDB_DIR / f"{qid}.pdb"
    if pdb_path.exists() and pdb_path.stat().st_size > 0:
        return pdb_path.read_text(encoding="utf-8")
    if use_hf and model is not None:
        with torch.no_grad():
            inputs = tokenizer([seq], return_tensors="pt", add_special_tokens=False)
            inputs = {k: v.to(device) for k, v in inputs.items()}
            outputs = model(**inputs)
            pdb_str = model.output_to_pdb(outputs)[0]
            pdb_path.write_text(pdb_str, encoding="utf-8")
            return pdb_str
    req = urllib.request.Request(
        "https://api.esmatlas.com/v1/fold/",
        data=seq.encode("utf-8"),
        headers={"Content-Type": "text/plain"},
    )
    with urllib.request.urlopen(req, timeout=120) as resp:
        pdb_str = resp.read().decode("utf-8")
        pdb_path.write_text(pdb_str, encoding="utf-8")
        return pdb_str

t0 = time.time()
for idx, r in enumerate(tier1_passed):
    pdb_content = fold_sequence(r["sequence"], r["id"])
    bfactors = []
    for line in pdb_content.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                bfactors.append(float(line[60:66].strip()))
            except ValueError:
                pass
    mean_plddt = sum(bfactors) / max(len(bfactors), 1)
    if 0.0 < mean_plddt <= 1.05:
        mean_plddt *= 100.0
    r["mean_plddt"] = round(mean_plddt, 2)
    r["passed_plddt80"] = r["mean_plddt"] >= 80.0
    print(f"  [{idx+1}/{len(tier1_passed)}] {r['id']:<26} len={r['length']} mean_pLDDT={r['mean_plddt']:.1f} ({time.time()-t0:.1f}s)")

df_plddt = pd.DataFrame(tier1_passed)
df_plddt.to_csv(OUT_DIR / "benchmark_esmfold_plddt_summary.tsv", sep="\\t", index=False)
passed_plddt_df = df_plddt[df_plddt["passed_plddt80"]].copy()
print(f"High-confidence benchmarks (pLDDT >= 80.0): {len(passed_plddt_df)} / {len(df_plddt)}")""")

# ==============================================================================
# Cell 6: Module 3 Tier 3 - OpenMM Constrained Relaxation
# ==============================================================================
add_md("""## 6. Module 3 (Tier 3): OpenMM / AMBER14SB Constrained Local Relaxation
Reconstructs terminal `OXT` & hydrogens with `PDBFixer` and runs `AMBER14SB + OBC2` energy minimization (`maxIterations=500`) with harmonic backbone restraints ($k = 10\\text{ kcal/mol}\\cdot\\text{\\AA}^2$). Uses `CUDA` on GPU or `CPU` platform automatically for these 6 structures.""")
add_code("""from pdbfixer import PDBFixer
from openmm.app import PDBFile, ForceField, Simulation, NoCutoff
from openmm import CustomExternalForce, LangevinIntegrator, Platform
from openmm.unit import kelvin, picosecond, kilocalories_per_mole, angstrom

available_platforms = [Platform.getPlatform(i).getName() for i in range(Platform.getNumPlatforms())]
if "CUDA" in available_platforms:
    omm_platform = Platform.getPlatformByName("CUDA")
elif "OpenCL" in available_platforms:
    omm_platform = Platform.getPlatformByName("OpenCL")
elif "CPU" in available_platforms:
    omm_platform = Platform.getPlatformByName("CPU")
else:
    omm_platform = Platform.getPlatformByName("Reference")

print(f"OpenMM platform selected: {omm_platform.getName()} (available: {available_platforms})")

forcefield = ForceField("amber14/protein.ff14SB.xml", "implicit/obc2.xml")
backbone_names = {"N", "CA", "C", "O"}
FORCE_RELAX = False
relaxation_records = []
t_relax = time.time()

for idx, (_, row) in enumerate(passed_plddt_df.iterrows()):
    qid = row["id"]
    in_pdb = PDB_DIR / f"{qid}.pdb"
    out_pdb = RELAX_DIR / f"{qid}_relaxed.pdb"

    if out_pdb.exists() and out_pdb.stat().st_size > 0 and not FORCE_RELAX:
        relaxation_records.append({"id": qid, "relaxation_success": True, "backbone_rmsd": 0.0, "status": "cached"})
        print(f"  [{idx+1}/{len(passed_plddt_df)}] {qid:<26} cached")
        continue

    try:
        fixer = PDBFixer(filename=str(in_pdb))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(7.0)

        system = forcefield.createSystem(fixer.topology, nonbondedMethod=NoCutoff, constraints=None)
        k_restraint = 10.0 * kilocalories_per_mole / (angstrom ** 2)
        restraint = CustomExternalForce("0.5 * k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
        restraint.addGlobalParameter("k", k_restraint)
        restraint.addPerParticleParameter("x0")
        restraint.addPerParticleParameter("y0")
        restraint.addPerParticleParameter("z0")

        initial_bb = []
        for atom in fixer.topology.atoms():
            if atom.name in backbone_names:
                pos = fixer.positions[atom.index]
                restraint.addParticle(atom.index, [pos[0], pos[1], pos[2]])
                initial_bb.append(np.array([pos[0]._value, pos[1]._value, pos[2]._value]))
        system.addForce(restraint)

        integrator = LangevinIntegrator(300 * kelvin, 1.0 / picosecond, 0.002 * picosecond)
        sim = Simulation(fixer.topology, system, integrator, omm_platform)
        sim.context.setPositions(fixer.positions)
        sim.minimizeEnergy(maxIterations=500)

        final_positions = sim.context.getState(getPositions=True).getPositions()
        with open(out_pdb, "w", encoding="utf-8") as f:
            PDBFile.writeFile(fixer.topology, final_positions, f)

        final_bb = [
            np.array([final_positions[a.index][0]._value, final_positions[a.index][1]._value, final_positions[a.index][2]._value])
            for a in fixer.topology.atoms() if a.name in backbone_names
        ]
        bb_rmsd = float(np.sqrt(np.mean(np.sum(((np.array(initial_bb) - np.array(final_bb)) * 10.0) ** 2, axis=1))))
        relaxation_records.append({"id": qid, "relaxation_success": True, "backbone_rmsd": round(bb_rmsd, 3), "status": "minimized"})
        print(f"  [{idx+1}/{len(passed_plddt_df)}] {qid:<26} bb_RMSD={bb_rmsd:.3f} A ({time.time()-t_relax:.1f}s)")
    except Exception as e:
        print(f"  Relaxation warning for {qid}: {e}. Copying unrelaxed PDB.")
        shutil.copy(in_pdb, out_pdb)
        relaxation_records.append({"id": qid, "relaxation_success": False, "backbone_rmsd": 0.0, "status": "failed"})

df_relax = pd.DataFrame(relaxation_records)
df_relax.to_csv(OUT_DIR / "benchmark_relaxation_results.tsv", sep="\\t", index=False)""")

# ==============================================================================
# Cell 7: Module 3 Tier 4 - Foldseek Structural Alignment
# ==============================================================================
add_md("""## 7. Module 3 (Tier 4): Foldseek Structural Alignment vs `6EQE` & `4EB0`
Aligns each relaxed benchmark structure against crystallographic `6EQE` (*Is*PETase) and `4EB0` (LCC) in TM-score mode (`--alignment-type 1`).""")
add_code("""FOLDSEEK = pathlib.Path("foldseek/bin/foldseek").resolve()
ALIGN_OUT = OUT_DIR / "benchmark_foldseek_vs_references.m8"
TMP_FS = WORKSPACE / "tmp_foldseek"
TMP_FS.mkdir(exist_ok=True)

FIELDS = "query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,alntmscore,rmsd,lddt"
cmd = [
    str(FOLDSEEK), "easy-search",
    str(RELAX_DIR), str(REFS_DIR),
    str(ALIGN_OUT), str(TMP_FS),
    "--format-output", FIELDS,
    "-e", "1.0",
    "--alignment-type", "1",
]
res = subprocess.run(cmd, capture_output=True, text=True)
if res.returncode != 0:
    print("Foldseek stderr:", res.stderr)

df_fs_raw = pd.read_csv(ALIGN_OUT, sep="\\t", names=FIELDS.split(","))
df_fs_raw["id"] = df_fs_raw["query"].astype(str).str.replace(".pdb", "", regex=False).str.replace("_relaxed", "", regex=False)
df_fs_raw["target_clean"] = df_fs_raw["target"].astype(str).str.replace(".pdb", "", regex=False)

f6 = df_fs_raw[df_fs_raw["target_clean"].str.contains("6EQE", na=False)].sort_values("alntmscore", ascending=False).drop_duplicates("id")[["id", "alntmscore", "rmsd"]].rename(columns={"alntmscore": "tm_6eqe", "rmsd": "rmsd_6eqe"})
f4 = df_fs_raw[df_fs_raw["target_clean"].str.contains("4EB0", na=False)].sort_values("alntmscore", ascending=False).drop_duplicates("id")[["id", "alntmscore"]].rename(columns={"alntmscore": "tm_4eb0"})
df_fs = pd.merge(f6, f4, on="id", how="outer")
df_fs["tm_ref"] = df_fs[["tm_6eqe", "tm_4eb0"]].max(axis=1)
print("Foldseek Structural Alignment vs 6EQE & 4EB0:")
print(df_fs.to_string(index=False))""")

# ==============================================================================
# Cell 8: Module 3 Tier 5 - 3D Active-Site Architecture Audit
# ==============================================================================
add_md("""## 8. Module 3 (Tier 5): 3D Active-Site & Groove Architecture Audit vs `6EQE`
Evaluates catalytic triad spatial distances (`Ser OG - His NE2 <= 3.5 A`, `His ND1 - Asp OD <= 3.2 A`), oxyanion donor (`Tyr87`), aromatic clamp (`Trp159`/`Trp185`), and extracts native `ser_og_coord` & `--flexres` targets.""")
add_code("""from Bio.PDB import PDBParser, Superimposer
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1

pdb_parser = PDBParser(QUIET=True)
ref_chain = pdb_parser.get_structure("6EQE", str(REFS_DIR / "6EQE.pdb"))[0]["A"]

aligner = Align.PairwiseAligner()
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.mode = "global"
aligner.open_gap_score = -10.0
aligner.extend_gap_score = -0.5

def chain_seq_and_res(chain):
    res_list = [r for r in chain if r.id[0] == " " and "CA" in r]
    return "".join(seq1(r.get_resname()) for r in res_list), res_list

ref_seq, ref_res = chain_seq_and_res(ref_chain)

def audit_active_site(pdb_path):
    qry_struct = pdb_parser.get_structure("qry", str(pdb_path))[0]
    qry_chain = list(qry_struct.get_chains())[0]
    qry_seq, qry_res = chain_seq_and_res(qry_chain)
    aln = aligner.align(ref_seq, qry_seq)[0]

    ref_ca_pairs, qry_ca_pairs, resnum_to_qry = [], [], {}
    for (rs, re_), (qs, qe) in zip(*aln.aligned):
        for k in range(re_ - rs):
            rr, qr = ref_res[rs + k], qry_res[qs + k]
            ref_ca_pairs.append(rr["CA"])
            qry_ca_pairs.append(qr["CA"])
            resnum_to_qry[rr.id[1]] = qr

    qry_ser = resnum_to_qry.get(160)
    qry_asp = resnum_to_qry.get(206)
    qry_his = resnum_to_qry.get(237)
    qry_w159 = resnum_to_qry.get(159)
    qry_w185 = resnum_to_qry.get(185)

    native_ser_og = (
        qry_ser["OG"].get_coord().copy().tolist()
        if (qry_ser is not None and qry_ser.get_resname() == "SER" and "OG" in qry_ser)
        else None
    )
    seq_triad_intact = (
        qry_ser is not None and qry_ser.get_resname() == "SER"
        and qry_asp is not None and qry_asp.get_resname() == "ASP"
        and qry_his is not None and qry_his.get_resname() == "HIS"
    )

    flex_res_ids = []
    if qry_his is not None:
        flex_res_ids.append(f"{qry_chain.id}:{qry_his.id[1]}")
    if qry_w159 is not None and qry_w159.get_resname() in ["TRP", "TYR", "PHE"]:
        flex_res_ids.append(f"{qry_chain.id}:{qry_w159.id[1]}")
    elif qry_w185 is not None and qry_w185.get_resname() in ["TRP", "TYR", "PHE"]:
        flex_res_ids.append(f"{qry_chain.id}:{qry_w185.id[1]}")
    flexres_str = ",".join(flex_res_ids) if flex_res_ids else None

    if not seq_triad_intact or "OG" not in qry_ser or "NE2" not in qry_his:
        return {
            "seq_triad_intact": seq_triad_intact, "triad_intact": False,
            "d_ser_his": 99.0, "d_his_asp": 99.0,
            "has_oxyanion_tyr": False, "has_groove_w159": False, "has_groove_w185": False,
            "active_site_complete": False, "ser_og_coord": native_ser_og, "flexres_str": flexres_str,
        }

    ser_og = qry_ser["OG"].get_coord()
    his_ne2 = qry_his["NE2"].get_coord()
    his_nd1 = qry_his["ND1"].get_coord() if "ND1" in qry_his else his_ne2
    asp_od = qry_asp["OD1"].get_coord() if "OD1" in qry_asp else (qry_asp["OD2"].get_coord() if "OD2" in qry_asp else None)
    d_ser_his = float(np.linalg.norm(ser_og - his_ne2))
    d_his_asp = float(np.linalg.norm(his_nd1 - asp_od)) if asp_od is not None else 99.0
    triad_intact = (d_ser_his <= 3.5) and (d_his_asp <= 3.2)

    sup = Superimposer()
    sup.set_atoms(ref_ca_pairs, qry_ca_pairs)
    sup.apply(qry_struct.get_atoms())
    ref_y87_ca = ref_chain[87]["CA"].get_coord()
    ref_w159_ca = ref_chain[159]["CA"].get_coord()
    ref_w185_ca = ref_chain[185]["CA"].get_coord()
    qry_residues = [r for r in qry_chain if r.id[0] == " " and "CA" in r]

    has_oxyanion_tyr = any(r.get_resname() in ["TYR", "PHE", "TRP", "HIS"] and np.linalg.norm(r["CA"].get_coord() - ref_y87_ca) < 3.5 for r in qry_residues)
    has_w159 = any(r.get_resname() in ["TRP", "TYR", "PHE"] and np.linalg.norm(r["CA"].get_coord() - ref_w159_ca) < 3.5 for r in qry_residues)
    has_w185 = any(r.get_resname() in ["TRP", "TYR", "PHE"] and np.linalg.norm(r["CA"].get_coord() - ref_w185_ca) < 3.8 for r in qry_residues)

    return {
        "seq_triad_intact": True, "triad_intact": triad_intact,
        "d_ser_his": round(d_ser_his, 2), "d_his_asp": round(d_his_asp, 2),
        "has_oxyanion_tyr": has_oxyanion_tyr, "has_groove_w159": has_w159, "has_groove_w185": has_w185,
        "active_site_complete": triad_intact and has_oxyanion_tyr and (has_w159 or has_w185),
        "ser_og_coord": native_ser_og, "flexres_str": flexres_str,
    }

triad_rows = []
for _, row in passed_plddt_df.iterrows():
    qid = row["id"]
    pdb_path = RELAX_DIR / f"{qid}_relaxed.pdb"
    if not pdb_path.exists():
        pdb_path = PDB_DIR / f"{qid}.pdb"
    res = audit_active_site(pdb_path)
    res["id"] = qid
    res["mean_plddt"] = row["mean_plddt"]
    triad_rows.append(res)

df_triads = pd.DataFrame(triad_rows)
df_triads.to_csv(OUT_DIR / "benchmark_catalytic_triad_geometry_report.tsv", sep="\\t", index=False)
print(df_triads[["id", "triad_intact", "d_ser_his", "d_his_asp", "has_oxyanion_tyr", "has_groove_w159", "active_site_complete", "flexres_str"]].to_string(index=False))""")

# ==============================================================================
# Cell 9: Module 3 Tier 6 - Ligand Prep & Flexible Smina Docking
# ==============================================================================
add_md("""## 9. Module 3 (Tier 6): Ligand Prep (`2-HE(MHET)` & `3PET`) & Smina Induced-Fit Docking
Generates 3D SDF/PDBQT conformers and runs Smina docking on all 6 benchmarks for both `2-HE(MHET)` and `3PET`, evaluating all 5 output modes within $1.5\\text{ kcal/mol}$ for strict Near-Attack Conformation (NAC) and Bürgi-Dunitz trajectory angle ($\\theta \\in [95^\\circ, 115^\\circ]$, $d_{\\text{attack}} \\in [2.5, 3.5]\\text{ \\AA}$, $\\Delta G_{\\text{bind}} \\le -5.0\\text{ kcal/mol}$).""")
add_code("""from rdkit import Chem
from rdkit.Chem import AllChem

ligands_config = {
    "2he_mhet": {
        "smiles": "O=C(O)c1ccc(C(=O)OCCO)cc1",
        "sdf": LIGAND_DIR / "2he_mhet.sdf",
        "pdbqt": LIGAND_DIR / "2he_mhet.pdbqt",
        "ester_smarts": "[CX3](=O)[OX2][CH2]",
    },
    "3pet": {
        "smiles": "O=C(O)c1ccc(C(=O)OCCOc2ccc(C(=O)OCCOc3ccc(C(=O)OCCO)cc3)cc2)cc1",
        "sdf": LIGAND_DIR / "3pet.sdf",
        "pdbqt": LIGAND_DIR / "3pet.pdbqt",
        "ester_smarts": "[CX3](=O)[OX2][CH2]",
    },
}

for name, conf in ligands_config.items():
    mol = Chem.AddHs(Chem.MolFromSmiles(conf["smiles"]))
    AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
    AllChem.MMFFOptimizeMolecule(mol)
    Chem.MolToMolFile(mol, str(conf["sdf"]))
    patt = Chem.MolFromSmarts(conf["ester_smarts"])
    matches = mol.GetSubstructMatches(patt)
    conf["ester_c_indices"] = [m[0] for m in matches]
    conf["carbonyl_o_indices"] = [m[1] for m in matches]

SMINA_EXE = shutil.which("smina") or "/usr/local/bin/smina"
OBABEL_EXE = shutil.which("obabel")

def prepare_receptor_pdbqt(pdb_path):
    pdbqt_path = RECEPTOR_PDBQT_DIR / f"{pdb_path.stem}.pdbqt"
    if pdbqt_path.exists() and pdbqt_path.stat().st_size > 0:
        return pdbqt_path
    if OBABEL_EXE:
        res = subprocess.run([OBABEL_EXE, str(pdb_path), "-O", str(pdbqt_path), "-xr"], capture_output=True, text=True)
        if res.returncode == 0 and pdbqt_path.exists() and pdbqt_path.stat().st_size > 0:
            return pdbqt_path
    return pdb_path

def select_flexres_for_ligand(flexres_str, lig_name):
    if not flexres_str or (isinstance(flexres_str, float) and np.isnan(flexres_str)):
        return None
    parts = [p.strip() for p in str(flexres_str).split(",") if p.strip()]
    if not parts:
        return None
    if len(parts) >= 3:
        parts = [parts[0], parts[-1]]
    return parts[-1] if lig_name == "3pet" else ",".join(parts[:2])

def calc_bd_angle(ser_og, ester_c, carbonyl_o):
    v_c_to_ser = ser_og - ester_c
    v_c_to_o = carbonyl_o - ester_c
    n_ser, n_o = np.linalg.norm(v_c_to_ser), np.linalg.norm(v_c_to_o)
    if n_ser < 1e-6 or n_o < 1e-6:
        return 0.0
    return round(math.degrees(math.acos(np.clip(np.dot(v_c_to_ser, v_c_to_o) / (n_ser * n_o), -1.0, 1.0))), 2)

DEFAULT_DOCK_RES = {
    "affinity": 0.0, "attack_dist": 99.0, "burgi_dunitz_angle": 0.0,
    "nac_score": 0.0, "is_nac": False, "clash": False, "best_mode": 1,
}

def parse_all_docking_modes_sdf(out_sdf_path, ser_og, ester_smarts, max_energy_diff=1.5):
    if not out_sdf_path.exists() or out_sdf_path.stat().st_size == 0:
        return dict(DEFAULT_DOCK_RES)
    patt = Chem.MolFromSmarts(ester_smarts)
    mols = [m for m in Chem.SDMolSupplier(str(out_sdf_path), removeHs=False) if m is not None]
    if not mols:
        return dict(DEFAULT_DOCK_RES)

    def get_aff(mol):
        for prop in ("minimizedAffinity", "score", "vina_affinity"):
            if mol.HasProp(prop):
                try:
                    return float(mol.GetProp(prop))
                except ValueError:
                    pass
        return 0.0

    top_aff = get_aff(mols[0])
    evaluated = []
    for mode_idx, mol in enumerate(mols, start=1):
        aff = get_aff(mol)
        conf = mol.GetConformer()
        min_d, best_ang = 99.0, 0.0
        for m in mol.GetSubstructMatches(patt):
            c_pos = np.array(conf.GetAtomPosition(m[0]))
            o_pos = np.array(conf.GetAtomPosition(m[1]))
            d = float(np.linalg.norm(c_pos - ser_og))
            if d < min_d:
                min_d, best_ang = d, calc_bd_angle(ser_og, c_pos, o_pos)

        attack_dist = round(min_d, 2)
        nac_score = round(1.0 / (1.0 + (2.5 - attack_dist) * 2.0), 3) if attack_dist < 2.5 else round(1.0 / (1.0 + max(0.0, attack_dist - 3.2)), 3)
        evaluated.append({
            "mode": mode_idx, "affinity": aff, "attack_dist": attack_dist,
            "burgi_dunitz_angle": best_ang, "nac_score": nac_score,
            "is_nac": (2.5 <= attack_dist <= 3.5) and (95.0 <= best_ang <= 115.0) and (aff <= -5.0),
            "clash": attack_dist < 2.2, "within_window": (aff <= top_aff + max_energy_diff),
        })

    nac_modes = [em for em in evaluated if em["is_nac"] and em["within_window"]]
    if nac_modes:
        best = sorted(nac_modes, key=lambda x: (x["attack_dist"], -x["nac_score"]))[0]
    else:
        win_modes = [em for em in evaluated if em["within_window"]]
        best = sorted(win_modes, key=lambda x: x["attack_dist"])[0] if win_modes else evaluated[0]

    return {
        "affinity": best["affinity"], "attack_dist": best["attack_dist"],
        "burgi_dunitz_angle": best["burgi_dunitz_angle"], "nac_score": best["nac_score"],
        "is_nac": best["is_nac"], "clash": best["clash"], "best_mode": best["mode"],
    }

def run_smina_job(receptor_path, ser_coord, flexres_str, lig_conf, out_sdf, box_size, exhaustiveness, timeout_s):
    ser_og = np.array(ser_coord)
    if out_sdf.exists() and out_sdf.stat().st_size > 0:
        return parse_all_docking_modes_sdf(out_sdf, ser_og, lig_conf["ester_smarts"], 1.5)

    def build_cmd(flex_arg, exh):
        c = [
            str(SMINA_EXE), "-r", str(receptor_path), "-l", str(lig_conf["sdf"]),
            "--center_x", f"{ser_coord[0]:.2f}", "--center_y", f"{ser_coord[1]:.2f}", "--center_z", f"{ser_coord[2]:.2f}",
            "--size_x", f"{box_size:.1f}", "--size_y", f"{box_size:.1f}", "--size_z", f"{box_size:.1f}",
            "--exhaustiveness", str(exh), "--num_modes", "5", "--cpu", str(N_CPUS), "--seed", "42", "-o", str(out_sdf),
        ]
        if flex_arg:
            c.extend(["--flexres", flex_arg])
        return c

    ran_ok = False
    try:
        res = subprocess.run(build_cmd(flexres_str, exhaustiveness), capture_output=True, text=True, timeout=timeout_s)
        ran_ok = (res.returncode == 0 and out_sdf.exists() and out_sdf.stat().st_size > 0)
    except subprocess.TimeoutExpired:
        print(f"  Smina timeout after {timeout_s}s ({out_sdf.name}); falling back to rigid relaxed receptor...")
        out_sdf.unlink(missing_ok=True)
    if not ran_ok and flexres_str:
        out_sdf.unlink(missing_ok=True)
        try:
            subprocess.run(build_cmd(None, min(exhaustiveness, 4)), capture_output=True, text=True, timeout=240)
        except Exception:
            out_sdf.unlink(missing_ok=True)
    return parse_all_docking_modes_sdf(out_sdf, ser_og, lig_conf["ester_smarts"], 1.5)

# Auto-scale exhaustiveness so 6 benchmarks finish cleanly on both 2-vCPU and multi-core instances
EXH_2HE = 4 if N_CPUS <= 2 else 8
EXH_3PET = 2 if N_CPUS <= 2 else 4
FLEX_3PET = False if N_CPUS <= 2 else True

print(f"Docking {len(df_triads)} benchmarks on {N_CPUS} CPU thread(s) (2HE exh={EXH_2HE}, 3PET exh={EXH_3PET}, FLEX_3PET={FLEX_3PET})...")
docking_results = []
t_dock = time.time()

for idx, (_, row) in enumerate(df_triads.iterrows()):
    qid = row["id"]
    ser_coord = row["ser_og_coord"]
    flexres_raw = row.get("flexres_str")
    if ser_coord is None:
        continue
    pdb_path = RELAX_DIR / f"{qid}_relaxed.pdb"
    receptor_path = prepare_receptor_pdbqt(pdb_path if pdb_path.exists() else (PDB_DIR / f"{qid}.pdb"))

    t_one = time.time()
    entry = {"id": qid}

    # 2-HE(MHET) with flexible His+Trp
    res_2he = run_smina_job(
        receptor_path, ser_coord, select_flexres_for_ligand(flexres_raw, "2he_mhet"),
        ligands_config["2he_mhet"], DOCK_DIR / f"{qid}_2he_mhet_docked.sdf",
        box_size=18.0, exhaustiveness=EXH_2HE, timeout_s=360
    )
    for k, v in res_2he.items():
        entry[f"2he_mhet_{k}"] = v

    # 3PET trimer
    flex_3pet = select_flexres_for_ligand(flexres_raw, "3pet") if FLEX_3PET else None
    res_3pet = run_smina_job(
        receptor_path, ser_coord, flex_3pet,
        ligands_config["3pet"], DOCK_DIR / f"{qid}_3pet_docked.sdf",
        box_size=20.0, exhaustiveness=EXH_3PET, timeout_s=480
    )
    for k, v in res_3pet.items():
        entry[f"3pet_{k}"] = v

    docking_results.append(entry)
    print(
        f"  [{idx+1}/{len(df_triads)}] {qid:<26} ({time.time()-t_one:.1f}s) "
        f"2HE: aff={entry['2he_mhet_affinity']:.2f}, d={entry['2he_mhet_attack_dist']:.2f}A, BD={entry['2he_mhet_burgi_dunitz_angle']:.1f}deg, NAC={entry['2he_mhet_is_nac']} | "
        f"3PET: aff={entry['3pet_affinity']:.2f}, d={entry['3pet_attack_dist']:.2f}A"
    )

df_docking = pd.DataFrame(docking_results)
df_docking.to_csv(OUT_DIR / "benchmark_smina_flexible_docking_results.tsv", sep="\\t", index=False)""")

# ==============================================================================
# Cell 10: Module 4 - Cleft Hydrophobic SASA, Disulfides, Tm, & Solubility
# ==============================================================================
add_md("""## 10. Module 4: Interfacial Adsorption, Disulfide Topology, Thermostability & Solubility
Computes the exact Module 4 biophysical characteristics for all 6 reference benchmarks:
- **Component 4.1:** 3D Cleft Hydrophobic SASA ($A_{\\text{cleft\\_hp}}$ within $8\\text{ \\AA}$ of Ser $O\\gamma$ via FreeSASA / ShrakeRupley) and local cleft net charge.
- **Component 4.2:** Disulfide bond count (`SG-SG <= 3.0 A`), C-terminal disulfide, and active-site `DS1`/`DS2` topology.
- **Component 4.3:** Optional TemStaPro GPU run + 139-pool Ridge-calibrated $\\hat{T}_m$ (or biophysical heuristic fallback), compared directly against known experimental $T_m$.
- **Component 4.4:** *E. coli* soluble expression proxy (`solubility_score >= 0.45`).""")
add_code("""from Bio import SeqIO
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils.ProtParam import ProteinAnalysis

HYDROPHOBIC_RESIDUES = {"TRP", "PHE", "TYR", "LEU", "ILE", "VAL"}
HYDROPHOBIC_1LETTER = set("WFYLIV")
STD_AA = set("ACDEFGHIKLMNPQRSTVWY")

def clean_seq(seq):
    return "".join(c for c in seq.upper().strip() if c in STD_AA)

def locate_catalytic_ser_index(seq):
    s = clean_seq(seq)
    for pat in (r"G[HWYFQ]S.G", r"G.S.G", r"[GWA].[SMG].G"):
        m = re.search(pat, s)
        if m:
            return m.start() + 2
    return len(s) // 2

def extract_sequence_biophysical_features(seq):
    s = clean_seq(seq)
    n = max(len(s), 1)
    pa = ProteinAnalysis(s)
    aa_frac = {aa: s.count(aa) / n for aa in STD_AA}
    aliphatic_idx = 100.0 * (aa_frac["A"] + 2.9 * aa_frac["V"] + 3.9 * (aa_frac["I"] + aa_frac["L"]))
    r_frac, k_frac = aa_frac["R"], aa_frac["K"]
    d_frac, e_frac = aa_frac["D"], aa_frac["E"]
    ser_idx = locate_catalytic_ser_index(s)
    cleft_win = s[max(0, ser_idx - 28):min(n, ser_idx + 28)]
    cleft_hp_frac = sum(1 for c in cleft_win if c in HYDROPHOBIC_1LETTER) / max(len(cleft_win), 1)
    cleft_net_charge = float(cleft_win.count("R") + cleft_win.count("K") + 0.1 * cleft_win.count("H") - cleft_win.count("D") - cleft_win.count("E"))
    return {
        "length": float(n),
        "aliphatic_index": round(aliphatic_idx, 3),
        "gravy": round(float(pa.gravy()), 4),
        "aromaticity": round(float(pa.aromaticity()), 4),
        "instability_index": round(float(pa.instability_index()), 3),
        "charge_ph7": round(float(pa.charge_at_pH(7.0)), 3),
        "isoelectric_point": round(float(pa.isoelectric_point()), 3),
        "arg_lys_ratio": round(r_frac / max(r_frac + k_frac, 1e-6), 4),
        "charged_frac": round(r_frac + k_frac + d_frac + e_frac, 4),
        "charge_asymmetry": round(abs((r_frac + k_frac) - (d_frac + e_frac)), 4),
        "pro_frac": round(aa_frac["P"], 4),
        "gly_frac": round(aa_frac["G"], 4),
        "cys_count": float(s.count("C")),
        "has_cterm_cys_pair": 1.0 if s[max(0, int(0.78 * n)):].count("C") >= 2 else 0.0,
        "cleft_hp_frac": round(cleft_hp_frac, 4),
        "cleft_net_charge_seq": round(cleft_net_charge, 2),
    }

def compute_cleft_interface_proxies(pdb_path, sequence, ser_og_coord=None, cleft_radius=8.0):
    structure = pdb_parser.get_structure("design", str(pdb_path))
    model = structure[0]
    chain = list(model.get_chains())[0]
    center = np.array(ser_og_coord, dtype=float) if ser_og_coord is not None else np.mean([r["CA"].get_coord() for r in chain if r.id[0] == " " and "CA" in r], axis=0)

    sasa_method = "biopython_shrake_rupley"
    res_sasa_map = {}
    try:
        import freesasa
        fs_res = freesasa.calc(freesasa.Structure(str(pdb_path)))
        for ch_id, res_dict in fs_res.residueAreas().items():
            for res_num_str, area_obj in res_dict.items():
                try:
                    res_sasa_map[(ch_id, int(re.sub(r"[^0-9-]", "", str(res_num_str))))] = float(area_obj.total)
                except ValueError:
                    continue
        sasa_method = "freesasa"
    except Exception:
        sr = ShrakeRupley()
        sr.compute(model, level="R")
        for r in chain:
            if r.id[0] == " ":
                res_sasa_map[(chain.id, r.id[1])] = float(getattr(r, "sasa", 0.0))

    cleft_hp_sasa, cleft_hp_count, net_charge = 0.0, 0, 0.0
    for r in chain:
        if r.id[0] != " ":
            continue
        coords = [a.get_coord() for a in r.get_atoms() if not a.get_name().startswith("H")]
        if not coords or min(np.linalg.norm(c - center) for c in coords) > cleft_radius:
            continue
        resname = r.get_resname().strip()
        if resname in HYDROPHOBIC_RESIDUES:
            cleft_hp_sasa += res_sasa_map.get((chain.id, r.id[1]), float(getattr(r, "sasa", 0.0)))
            cleft_hp_count += 1
        if resname in {"ARG", "LYS"}:
            net_charge += 1.0
        elif resname in {"ASP", "GLU"}:
            net_charge -= 1.0
        elif resname == "HIS":
            net_charge += 0.1

    return {
        "cleft_hydrophobic_sasa": round(cleft_hp_sasa, 2),
        "net_charge_cleft": round(net_charge, 2),
        "cleft_hp_res_count": cleft_hp_count,
        "cleft_sasa_method": sasa_method,
    }

def audit_disulfide_topology(pdb_path, sequence, max_s_s_dist=3.0):
    s = clean_seq(sequence)
    n = len(s)
    cys_sg = []
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("ATOM") and line[17:20].strip() == "CYS" and line[12:16].strip() == "SG":
                try:
                    cys_sg.append((int(line[22:26].strip()), np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
                except ValueError:
                    continue
    pairs, has_cterm, has_active_ds = [], False, False
    for i in range(len(cys_sg)):
        for j in range(i + 1, len(cys_sg)):
            r1, c1 = cys_sg[i]
            r2, c2 = cys_sg[j]
            dist = float(np.linalg.norm(c1 - c2))
            if dist <= max_s_s_dist:
                pairs.append((r1, r2, round(dist, 2)))
                if max(r1, r2) >= int(0.75 * n) and abs(r1 - r2) >= 10:
                    has_cterm = True
                if int(0.40 * n) <= min(r1, r2) <= int(0.85 * n):
                    has_active_ds = True
    return {
        "disulfide_count": len(pairs), "has_cterm_disulfide": has_cterm,
        "has_active_site_disulfide": has_active_ds, "disulfide_pairs": str(pairs),
    }

def fit_pool_tm_calibrator(pool_fasta, metadata_tsv):
    if pool_fasta is None or metadata_tsv is None or not pool_fasta.exists() or not metadata_tsv.exists():
        return None
    import csv
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(str(pool_fasta), "fasta")}
    tm_map = {}
    with open(metadata_tsv, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\\t"):
            rid, tm_val, src = row.get("id", ""), row.get("t_m", ""), row.get("source", "")
            if rid in seqs and tm_val:
                try:
                    val = float(tm_val)
                    if src == "PANDA" or val >= 60.0:
                        tm_map[rid] = val
                except ValueError:
                    pass
    if len(tm_map) < 20:
        return None
    fkeys = ["aliphatic_index", "gravy", "arg_lys_ratio", "charged_frac", "pro_frac", "gly_frac", "aromaticity", "has_cterm_cys_pair", "instability_index"]
    X = np.array([[extract_sequence_biophysical_features(seqs[rid])[k] for k in fkeys] for rid in tm_map], dtype=float)
    y = np.array(list(tm_map.values()), dtype=float)
    mu, sd = X.mean(axis=0), np.where(X.std(axis=0) < 1e-8, 1.0, X.std(axis=0))
    Xn = (X - mu) / sd
    y_mean = float(y.mean())
    w = np.linalg.solve(Xn.T @ Xn + 5.0 * np.eye(Xn.shape[1]), Xn.T @ (y - y_mean))
    return {"feature_keys": fkeys, "mu": mu, "sd": sd, "w": w, "y_mean": y_mean, "n_samples": len(y)}

# Optional TemStaPro GPU run on the 6 benchmark FASTA records
def estimate_tm_from_temstapro_probs(thresh_probs):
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

def parse_temstapro_mean_tsv(raw_tsv):
    df_tp = pd.read_csv(raw_tsv, sep="\\t")
    if df_tp.empty:
        return {}
    id_col = next(
        (c for c in df_tp.columns if str(c).strip().lower() in {"id", "protein_id", "protein id", "header", "name"}),
        df_tp.columns[0],
    )
    clean_ids = df_tp[id_col].astype(str).str.strip().str.lstrip(">").str.split().str[0]

    def _pick_prob_col(thresh):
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
        return {}
    print(f"Parsed TemStaPro thresholds: {sorted(thresh_series.keys())} from columns {list(df_tp.columns)}")
    out = {}
    for idx in df_tp.index:
        rid = clean_ids.loc[idx]
        t_probs = {t: float(ser.loc[idx]) for t, ser in thresh_series.items() if not pd.isna(ser.loc[idx])}
        if not t_probs:
            continue
        p65 = t_probs.get(65)
        tm_est = estimate_tm_from_temstapro_probs(t_probs)
        out[rid] = {
            "temstapro_tm65_prob": round(p65, 4) if p65 is not None else np.nan,
            "temstapro_tm": tm_est if tm_est is not None else np.nan,
        }
    return out

temstapro_preds = {}
TEMSTAPRO_SCRIPT = WORKSPACE / "TemStaPro" / "temstapro"
FORCE_TEMSTAPRO_CPU = False
try:
    import torch
    has_gpu = torch.cuda.is_available()
except ImportError:
    has_gpu = False
if TEMSTAPRO_SCRIPT.exists() and (has_gpu or FORCE_TEMSTAPRO_CPU):
    pt_dir = WORKSPACE / "ProtTrans"
    emb_dir = WORKSPACE / "temstapro_embeddings"
    tp_out = WORKSPACE / "temstapro_raw"
    pt_dir.mkdir(parents=True, exist_ok=True)
    emb_dir.mkdir(parents=True, exist_ok=True)
    tp_out.mkdir(parents=True, exist_ok=True)
    raw_tsv = tp_out / "temstapro_mean_predictions.tsv"

    tp_script_abs = TEMSTAPRO_SCRIPT.resolve()
    tp_dir_abs = tp_script_abs.parent
    pt_dir_abs = pt_dir.resolve()
    emb_dir_abs = emb_dir.resolve()
    raw_tsv_abs = raw_tsv.resolve()
    bench_fasta_abs = BENCH_FASTA.resolve()

    try:
        if not any(pt_dir_abs.iterdir()):
            print("Downloading ProtT5-XL weights for TemStaPro (one-time)...")
            dl_tp = subprocess.run(
                [sys.executable, str(tp_script_abs), "-d", str(pt_dir_abs), "-t", str(tp_dir_abs), "--download-only"],
                cwd=str(tp_dir_abs), capture_output=True, text=True,
            )
            if dl_tp.returncode != 0:
                print("ProtTrans download warning:", (dl_tp.stderr or dl_tp.stdout)[-600:])
        print(f"Running TemStaPro ({'GPU' if has_gpu else 'CPU'}) on {BENCH_FASTA.name}...")
        res_tp = subprocess.run(
            [
                sys.executable, str(tp_script_abs),
                "-f", str(bench_fasta_abs),
                "-d", str(pt_dir_abs),
                "-t", str(tp_dir_abs),
                "-e", str(emb_dir_abs),
                "--mean-output", str(raw_tsv_abs),
                "--more-thresholds",
            ],
            cwd=str(tp_dir_abs), capture_output=True, text=True,
        )
        print("TemStaPro returncode:", res_tp.returncode)
        if res_tp.returncode == 0 and (not raw_tsv_abs.exists() or raw_tsv_abs.stat().st_size == 0) and res_tp.stdout and "\\t" in res_tp.stdout:
            raw_tsv_abs.write_text(res_tp.stdout, encoding="utf-8")
        if res_tp.returncode == 0 and raw_tsv_abs.exists() and raw_tsv_abs.stat().st_size > 0:
            shutil.copy(raw_tsv_abs, OUT_DIR / "benchmark_temstapro_mean_predictions.tsv")
            temstapro_preds = parse_temstapro_mean_tsv(raw_tsv_abs)
            print(f"TemStaPro predicted {len(temstapro_preds)} benchmark sequences.")
        elif res_tp.returncode != 0:
            print("TemStaPro warning (falling back to Ridge/heuristic):", (res_tp.stderr or res_tp.stdout)[-600:])
    except Exception as exc:
        print(f"TemStaPro skipped ({exc}); using Ridge/heuristic.")

calibrator = fit_pool_tm_calibrator(POOL_FASTA, POOL_META)
print("Tm Calibrator:", f"139-pool Ridge ({calibrator['n_samples']} samples)" if calibrator else "Biophysical heuristic fallback")

triad_lookup = df_triads.set_index("id").to_dict(orient="index")
plddt_lookup = df_plddt.set_index("id").to_dict(orient="index")
mod4_rows = []

for rec in BENCHMARK_RECORDS:
    qid, seq = rec["id"], rec["sequence"]
    pdb_path = RELAX_DIR / f"{qid}_relaxed.pdb"
    if not pdb_path.exists():
        pdb_path = PDB_DIR / f"{qid}.pdb"
    ser_coord = triad_lookup.get(qid, {}).get("ser_og_coord")
    cleft = compute_cleft_interface_proxies(pdb_path, seq, ser_og_coord=ser_coord, cleft_radius=8.0)
    ds = audit_disulfide_topology(pdb_path, seq)
    feats = extract_sequence_biophysical_features(seq)
    mean_plddt = plddt_lookup.get(qid, {}).get("mean_plddt", 85.0)

    if calibrator is not None:
        x = np.array([feats[k] for k in calibrator["feature_keys"]], dtype=float)
        base_tm = float(calibrator["y_mean"] + ((x - calibrator["mu"]) / calibrator["sd"]) @ calibrator["w"])
        tm_src = "pool_ridge_calibrated"
    else:
        base_tm = 44.0 + 0.35 * (feats["aliphatic_index"] - 70.0) + 14.0 * (feats["arg_lys_ratio"] - 0.5) + 120.0 * (feats["pro_frac"] - 0.06) + (6.5 if ds["has_cterm_disulfide"] else 0.0)
        tm_src = "biophysical_heuristic"
    ds_bonus = (2.5 if (ds["has_cterm_disulfide"] and feats["has_cterm_cys_pair"] == 0.0) else 0.0) + (1.5 if ds["disulfide_count"] >= 2 else 0.0)
    ridge_tm = float(np.clip(base_tm + ds_bonus, 32.0, 92.0))

    tp_info = temstapro_preds.get(qid, {})
    tp_tm = tp_info.get("temstapro_tm")
    tp_prob = tp_info.get("temstapro_tm65_prob")
    if tp_tm is not None and not pd.isna(tp_tm):
        pred_tm = round(float(np.clip(float(tp_tm), 32.0, 92.0)), 2)
        tm_src = "temstapro"
    elif tp_prob is not None and not pd.isna(tp_prob):
        p_clip = float(np.clip(float(tp_prob), 0.02, 0.98))
        implied_tm = 65.0 + 4.5 * math.log(p_clip / (1.0 - p_clip))
        pred_tm = round(float(np.clip(0.6 * implied_tm + 0.4 * ridge_tm, 32.0, 92.0)), 2)
        tm_src = f"{tm_src}+temstapro_p65"
    else:
        pred_tm = round(ridge_tm, 2)

    if tp_prob is not None and not pd.isna(tp_prob):
        prob_65 = round(float(np.clip(float(tp_prob), 0.0, 1.0)), 4)
    else:
        prob_65 = round(float(1.0 / (1.0 + math.exp(-(pred_tm - 65.0) / 4.5))), 4)

    sol_logit = (
        0.55 - 1.65 * feats["gravy"] + 2.40 * feats["charged_frac"] - 1.80 * feats["charge_asymmetry"]
        - 0.018 * max(0.0, feats["instability_index"] - 40.0) - 3.50 * max(0.0, feats["aromaticity"] - 0.12)
        + 1.20 * (feats["gly_frac"] + feats["pro_frac"] - 0.15) + 0.025 * (mean_plddt - 82.0)
    )
    sol_score = round(float(1.0 / (1.0 + math.exp(-sol_logit))), 4)

    mod4_rows.append({
        "id": qid, "label": rec["label"], "clade": rec["clade"], "tm_exp": rec["tm_exp"],
        "length": int(feats["length"]), **cleft, **ds,
        "predicted_tm": pred_tm, "temstapro_tm65_prob": prob_65, "passed_tm65": pred_tm >= 65.0, "tm_source": tm_src,
        "solubility_score": sol_score, "passed_solubility_gate": sol_score >= 0.45,
        "aliphatic_index": feats["aliphatic_index"], "gravy": feats["gravy"],
        "isoelectric_point": feats["isoelectric_point"], "instability_index": feats["instability_index"],
    })

df_m4 = pd.DataFrame(mod4_rows)
df_m4.to_csv(OUT_DIR / "benchmark_interfacial_and_stability_features.tsv", sep="\\t", index=False)
print(df_m4[["id", "cleft_hydrophobic_sasa", "net_charge_cleft", "disulfide_count", "has_cterm_disulfide", "tm_exp", "predicted_tm", "solubility_score"]].to_string(index=False))""")

# ==============================================================================
# Cell 11: Module 5 - Stage 1 Gate, Stage 2 Z-Score & Cohort Comparison
# ==============================================================================
add_md("""## 11. Module 5: Stage 1 Binary Gate, Stage 2 Z-Score Fitness & Comparison vs. Generated Cohort
Merges all Module 3 + Module 4 metrics for the 6 benchmark enzymes, applies Stage 1 gates, and computes the exact Module 5 Stage 2 Fitness equation:
$$\\text{Fitness Score} = 0.25\\,Z(\\text{pLDDT}) + 0.20\\,Z(\\text{TM}_{\\text{ref}}) + 0.20\\,Z(-\\Delta G_{\\text{bind}}) + 0.15\\,Z(\\text{NAC}) + 0.10\\,Z(\\hat{T}_m) + 0.10\\,Z(A_{\\text{cleft\\_hp}})$$
If your generated designs' `ranked_exp3_candidates.tsv` (or Module 3+4 TSVs) is found, benchmark Z-scores are standardized using the **generated cohort's $\\mu, \\sigma$** for an exact apples-to-apples ranking comparison.""")
add_code("""# Merge all Module 3 + Module 4 benchmark data
df_bench = df_plddt[["id", "sequence", "mean_plddt", "passed_plddt80", "seq_triad_intact"]].merge(
    df_m4, on="id", how="left"
).merge(
    df_triads[["id", "triad_intact", "d_ser_his", "d_his_asp", "has_oxyanion_tyr", "has_groove_w159", "has_groove_w185", "active_site_complete"]],
    on="id", how="left"
).merge(
    df_fs[["id", "tm_6eqe", "tm_4eb0", "tm_ref", "rmsd_6eqe"]],
    on="id", how="left"
).merge(
    df_docking, on="id", how="left"
)

# Module 5 Stage 1 Binary Gate
df_bench["gate_plddt80"] = df_bench["mean_plddt"] >= 80.0
df_bench["gate_seq_triad"] = df_bench["seq_triad_intact"].astype(bool)
df_bench["gate_length"] = df_bench["length"].between(241, 306)
df_bench["gate_solubility"] = df_bench["solubility_score"] >= 0.45
df_bench["passed_stage1_gate"] = df_bench["gate_plddt80"] & df_bench["gate_seq_triad"] & df_bench["gate_length"] & df_bench["gate_solubility"]

# Unified docking metrics (matching triage_panel_utils.py)
aff_2he = pd.to_numeric(df_bench["2he_mhet_affinity"], errors="coerce").fillna(0.0)
aff_3pet = pd.to_numeric(df_bench["3pet_affinity"], errors="coerce").fillna(0.0)
df_bench["combined_affinity"] = np.round(np.where((aff_2he < 0.0) & (aff_3pet < 0.0), 0.5 * aff_2he + 0.5 * aff_3pet, np.where(aff_2he < 0.0, aff_2he, aff_3pet)), 3)
df_bench["neg_dg_bind"] = -df_bench["combined_affinity"]
df_bench["combined_nac_score"] = np.round(0.5 * df_bench["2he_mhet_nac_score"].fillna(0.0) + 0.5 * df_bench["3pet_nac_score"].fillna(0.0), 4)
df_bench["min_attack_dist"] = np.minimum(df_bench["2he_mhet_attack_dist"].fillna(99.0), df_bench["3pet_attack_dist"].fillna(99.0))
df_bench["any_strict_nac"] = df_bench["2he_mhet_is_nac"].fillna(False).astype(bool) | df_bench["3pet_is_nac"].fillna(False).astype(bool)

# Load generated cohort if available for apples-to-apples Z-score calibration & summary
gen_passers = None
if GEN_RANKED_TSV and GEN_RANKED_TSV.exists():
    df_gen = pd.read_csv(GEN_RANKED_TSV, sep="\\t")
    gen_passers = df_gen[df_gen["passed_stage1_gate"].astype(str).str.lower() == "true"].copy()
    print(f"Loaded generated cohort ({len(gen_passers)} Stage-1 passers) from {GEN_RANKED_TSV} for direct Z-score projection.")
elif GEN_DOCKING_TSV and GEN_DOCKING_TSV.exists() and GEN_MOD4_TSV and GEN_MOD4_TSV.exists():
    df_gm4 = pd.read_csv(GEN_MOD4_TSV, sep="\\t")
    df_gdk = pd.read_csv(GEN_DOCKING_TSV, sep="\\t")
    df_gen = df_gm4.merge(df_gdk, on="id", how="left")
    if GEN_PLDDT_TSV and GEN_PLDDT_TSV.exists():
        df_gen = df_gen.merge(pd.read_csv(GEN_PLDDT_TSV, sep="\\t")[["id", "mean_plddt"]], on="id", how="left")
    gen_passers = df_gen.copy()
    print(f"Reconstructed generated cohort ({len(gen_passers)} rows) from Module 3 & 4 TSVs.")
else:
    print("WARNING: ranked_exp3_candidates.tsv not found! Z-scores below are standardized against the 6 benchmarks only (run Module 4+5 first or sync module_4_5_results to Drive).")

z_cols = ["mean_plddt", "tm_ref", "neg_dg_bind", "combined_nac_score", "predicted_tm", "cleft_hydrophobic_sasa"]
z_names = ["z_plddt", "z_tm_ref", "z_neg_dg", "z_nac", "z_tm_hat", "z_cleft_hp"]
ref_df = gen_passers if (gen_passers is not None and all(c in gen_passers.columns for c in z_cols)) else df_bench

for src_c, z_c in zip(z_cols, z_names):
    vals_ref = pd.to_numeric(ref_df[src_c], errors="coerce")
    mu, sd = vals_ref.mean(), vals_ref.std(ddof=0)
    vals_b = pd.to_numeric(df_bench[src_c], errors="coerce")
    df_bench[z_c] = np.round(0.0 if (pd.isna(sd) or sd < 1e-12) else (vals_b - mu) / sd, 4)

df_bench["fitness_score"] = np.round(
    0.25 * df_bench["z_plddt"] + 0.20 * df_bench["z_tm_ref"] + 0.20 * df_bench["z_neg_dg"]
    + 0.15 * df_bench["z_nac"] + 0.10 * df_bench["z_tm_hat"] + 0.10 * df_bench["z_cleft_hp"],
    4,
)
df_bench = df_bench.sort_values("fitness_score", ascending=False).reset_index(drop=True)
df_bench.to_csv(OUT_DIR / "benchmark_master_table.tsv", sep="\\t", index=False)

summary_cols = [
    "id", "label", "passed_stage1_gate", "fitness_score", "mean_plddt", "tm_ref",
    "2he_mhet_affinity", "2he_mhet_attack_dist", "2he_mhet_burgi_dunitz_angle", "2he_mhet_is_nac",
    "3pet_affinity", "3pet_attack_dist", "cleft_hydrophobic_sasa", "has_cterm_disulfide",
    "tm_exp", "predicted_tm", "solubility_score"
]
print("\\n=== BENCHMARK MASTER TABLE (Modules 3 + 4 + 5) ===")
print(df_bench[summary_cols].to_string(index=False))

if gen_passers is not None:
    print("\\n=== HEAD-TO-HEAD: BENCHMARKS vs GENERATED COHORT ===")
    comp_rows = []
    for metric in ["mean_plddt", "tm_ref", "combined_affinity", "min_attack_dist", "combined_nac_score", "cleft_hydrophobic_sasa", "predicted_tm", "solubility_score", "fitness_score"]:
        if metric in gen_passers.columns and metric in df_bench.columns:
            g_vals = pd.to_numeric(gen_passers[metric], errors="coerce").dropna()
            b_vals = pd.to_numeric(df_bench[metric], errors="coerce").dropna()
            comp_rows.append({
                "metric": metric,
                "bench_mean": round(float(b_vals.mean()), 3),
                "bench_best": round(float(b_vals.min() if "affinity" in metric or "dist" in metric else b_vals.max()), 3),
                "gen_mean": round(float(g_vals.mean()), 3),
                "gen_top10_mean": round(float((g_vals.nsmallest(10) if "affinity" in metric or "dist" in metric else g_vals.nlargest(10)).mean()), 3),
            })
    df_comp = pd.DataFrame(comp_rows)
    df_comp.to_csv(OUT_DIR / "benchmark_vs_generated_comparison.tsv", sep="\\t", index=False)
    print(df_comp.to_string(index=False))""")

# ==============================================================================
# Cell 12: Visualization
# ==============================================================================
add_md("## 12. Visualization: Reference Benchmarks vs. Generated Designs")
add_code("""import matplotlib.pyplot as plt
import seaborn as sns

fig, axes = plt.subplots(2, 2, figsize=(15, 11))

# 1. Binding Affinity (2-HE & 3PET) per Benchmark + Generated Cohort Baseline
x_idx = np.arange(len(df_bench))
w = 0.35
axes[0, 0].bar(x_idx - w / 2, df_bench["2he_mhet_affinity"], width=w, label="2-HE(MHET)", color="#1f77b4")
axes[0, 0].bar(x_idx + w / 2, df_bench["3pet_affinity"], width=w, label="3PET Trimer", color="#ff7f0e")
if gen_passers is not None and "combined_affinity" in gen_passers.columns:
    axes[0, 0].axhline(gen_passers["combined_affinity"].mean(), color="green", linestyle="--", label="Generated Mean")
axes[0, 0].axhline(-5.0, color="red", linestyle=":", label="Affinity Cutoff (-5.0)")
axes[0, 0].set_xticks(x_idx)
axes[0, 0].set_xticklabels(df_bench["label"], rotation=25, ha="right", fontsize=8)
axes[0, 0].set_ylabel("Smina Affinity (kcal/mol)")
axes[0, 0].set_title("Benchmark Docking Affinities")
axes[0, 0].legend(fontsize=8)

# 2. NAC Geometry: Attack Distance vs Burgi-Dunitz Angle
if gen_passers is not None and {"2he_mhet_attack_dist", "2he_mhet_burgi_dunitz_angle"}.issubset(gen_passers.columns):
    axes[0, 1].scatter(gen_passers["2he_mhet_attack_dist"], gen_passers["2he_mhet_burgi_dunitz_angle"], c="lightgray", alpha=0.5, label="Generated Cohort")
axes[0, 1].scatter(df_bench["2he_mhet_attack_dist"], df_bench["2he_mhet_burgi_dunitz_angle"], c="crimson", s=95, edgecolors="black", zorder=5, label="Reference Benchmarks")
for _, r in df_bench.iterrows():
    if r["2he_mhet_attack_dist"] < 20.0:
        axes[0, 1].annotate(r["label"].split(" ")[0], (r["2he_mhet_attack_dist"], r["2he_mhet_burgi_dunitz_angle"]), fontsize=8, xytext=(4, 4), textcoords="offset points")
axes[0, 1].axvline(3.5, color="red", linestyle="--")
axes[0, 1].axhspan(95.0, 115.0, color="orange", alpha=0.12, label="BD Window [95-115 deg]")
axes[0, 1].set_xlabel("2-HE(MHET) Attack Distance (A)")
axes[0, 1].set_ylabel("Burgi-Dunitz Angle (deg)")
axes[0, 1].set_title("Near-Attack Conformation Space")
axes[0, 1].legend(fontsize=8)

# 3. Experimental Tm vs Predicted Tm
axes[1, 0].scatter(df_bench["tm_exp"], df_bench["predicted_tm"], c=df_bench["solubility_score"], cmap="viridis", s=110, edgecolors="black")
for _, r in df_bench.iterrows():
    axes[1, 0].annotate(r["label"].split(" ")[0], (r["tm_exp"], r["predicted_tm"]), fontsize=8, xytext=(4, 4), textcoords="offset points")
lims = [40, 100]
axes[1, 0].plot(lims, lims, "k--", alpha=0.5, label="Ideal y = x")
axes[1, 0].set_xlabel("Experimental Tm (C)")
axes[1, 0].set_ylabel("Module 4 Predicted Tm (C)")
axes[1, 0].set_title("Thermostability Predictor Validation on Standards")
axes[1, 0].legend(fontsize=8)

# 4. Cleft Hydrophobic SASA vs Composite Fitness Score
if gen_passers is not None and {"cleft_hydrophobic_sasa", "fitness_score"}.issubset(gen_passers.columns):
    axes[1, 1].scatter(gen_passers["cleft_hydrophobic_sasa"], gen_passers["fitness_score"], c="lightgray", alpha=0.55, label="Generated Cohort")
axes[1, 1].scatter(df_bench["cleft_hydrophobic_sasa"], df_bench["fitness_score"], c="royalblue", s=100, edgecolors="black", zorder=5, label="Reference Benchmarks")
for _, r in df_bench.iterrows():
    axes[1, 1].annotate(r["label"].split(" ")[0], (r["cleft_hydrophobic_sasa"], r["fitness_score"]), fontsize=8, xytext=(4, 4), textcoords="offset points")
axes[1, 1].set_xlabel("Cleft Hydrophobic SASA A_cleft_hp (A^2)")
axes[1, 1].set_ylabel("Module 5 Composite Fitness Score")
axes[1, 1].set_title("Interfacial Hydrophobicity vs. Composite Fitness")
axes[1, 1].legend(fontsize=8)

plt.tight_layout()
fig_path = OUT_DIR / "module_6_benchmark_comparison.png"
plt.savefig(fig_path, dpi=300)
plt.show()""")

# ==============================================================================
# Cell 13: Export & Google Drive Sync
# ==============================================================================
add_md("## 13. Export Benchmark Archives & Sync to Google Drive")
add_code("""shutil.make_archive("module_6_benchmarks", "zip", WORKSPACE)
print("Created module_6_benchmarks.zip")

if "google.colab" in sys.modules and pathlib.Path("/content/drive/MyDrive").exists():
    drive_out = pathlib.Path("/content/drive/MyDrive/experiment_3/module_6_benchmarks")
    drive_out.mkdir(parents=True, exist_ok=True)
    shutil.copy("module_6_benchmarks.zip", drive_out / "module_6_benchmarks.zip")
    for f in OUT_DIR.glob("*"):
        if f.is_file():
            shutil.copy(f, drive_out / f.name)
    print(f"Synced all Module 6 benchmark artifacts to: {drive_out}")
else:
    print(f"Local artifacts stored in: {OUT_DIR.resolve()}")""")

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

# Validate syntax of every code cell (skipping IPython ! magics)
for idx, c in enumerate(cells):
    if c["cell_type"] == "code":
        src_lines = [l for l in "".join(c["source"]).splitlines() if not l.lstrip().startswith("!")]
        ast.parse("\n".join(src_lines))

OUTPUT_NB_PATH.write_text(json.dumps(nb_json, indent=1), encoding="utf-8")
print(f"Generated {OUTPUT_NB_PATH} ({len(cells)} cells), all syntax verified.")
