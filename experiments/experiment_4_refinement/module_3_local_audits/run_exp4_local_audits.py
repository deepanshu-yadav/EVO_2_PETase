#!/usr/bin/env python3
"""Experiment 4 — Local Audits on Experiment 3 Data (Zero-GPU).

Executes three quantitative refinements on existing Experiment 3 datasets:
  1. Failure-Mode & Error Taxonomy of Stage-1 Rejections (13/140 dropped + borderline His-Asp).
  2. Stage-2 Composite Fitness Sensitivity & Weight-Perturbation Check (Spearman rho, Kendall tau,
     Top-12 Panel A overlap, Goodhart-free ablation, and 1,000 Dirichlet weight perturbations).
  3. Sequence-Length, Loop/Indel & N-/C-Terminal Extension Sensitivity across context depth n and T.
"""
import json
import pathlib
import re
from typing import Dict, List, Any, Tuple

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAS_MPL = True
except ImportError:
    plt = None
    HAS_MPL = False
import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from scipy import stats


REPO_ROOT = pathlib.Path(__file__).resolve().parents[3]
EXP3_DIR = REPO_ROOT / "experiments" / "experiment_3_deep_exploration"
M3_DIR = EXP3_DIR / "module_3_structural_relaxation_and_docking" / "module_3_results"
M5_DIR = EXP3_DIR / "module_5_triage_and_panel" / "module_5_results"
M6_DIR = EXP3_DIR / "module_6_reference_benchmarking" / "benchmark_results"
OUT_DIR = pathlib.Path(__file__).resolve().parent / "outputs"


def make_global_aligner() -> Align.PairwiseAligner:
    al = Align.PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.mode = "global"
    al.open_gap_score = -10.0
    al.extend_gap_score = -0.5
    al.end_gap_score = 0.0
    return al


def extract_lipase_motif(seq: str) -> str:
    s = str(seq).upper().replace("*", "").strip()
    for pat in (r"G[HWYFQ]S.G", r"[GWA].[SMG].G", r"G.S.G"):
        m = re.search(pat, s)
        if m:
            return m.group(0)
    return "NONE"


def standardize_z(series: pd.Series) -> pd.Series:
    vals = pd.to_numeric(series, errors="coerce")
    mu = vals.mean()
    sd = vals.std(ddof=0)
    if pd.isna(sd) or sd < 1e-12:
        return pd.Series(0.0, index=series.index)
    return (vals - mu) / sd


def run_stage1_error_taxonomy(
    df_ranked: pd.DataFrame,
    df_plddt: pd.DataFrame,
    df_triad_m3: pd.DataFrame,
    df_audit: pd.DataFrame,
    pool_seqs: Dict[str, str],
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Audit all 13 Stage-1 rejections + M3/M5 borderline His-Asp cases."""
    merged = df_ranked.merge(
        df_plddt[["id", "motif_found", "motif_match", "has_triad_residues"]],
        on="id",
        how="left",
        suffixes=("", "_m3"),
    ).merge(
        df_triad_m3[["id", "d_his_asp", "d_ser_his", "active_site_complete"]].rename(
            columns={
                "d_his_asp": "d_his_asp_m3",
                "d_ser_his": "d_ser_his_m3",
                "active_site_complete": "active_site_complete_m3",
            }
        ),
        on="id",
        how="left",
    )

    rejected = merged[~merged["passed_stage1_gate"].astype(bool)].copy()
    borderline = merged[
        merged["passed_stage1_gate"].astype(bool)
        & (pd.to_numeric(merged["d_his_asp"], errors="coerce") > 3.15)
    ].copy()

    # Also include cases where M3 passed active_site_complete but M5 re-audit failed
    m3_vs_m5_diff = merged[
        (merged["active_site_complete_m3"].astype(str).str.lower() == "true")
        & (~merged["active_site_complete"].astype(bool))
    ].copy()

    def classify_failure(row: pd.Series) -> str:
        reasons = str(row.get("stage1_drop_reasons", ""))
        motif = str(row.get("motif_match", ""))
        if "plddt" in reasons:
            return "Fold collapse (ESMFold pLDDT < 80)"
        if "seq_triad" in reasons:
            return f"Mutated catalytic motif/triad (motif={motif})"
        if "active_site_incomplete" in reasons:
            if not bool(row.get("triad_intact", True)):
                d_ha = row.get("d_his_asp")
                return f"3D triad geometry distortion (d_His-Asp={d_ha} A)"
            missing = []
            if not bool(row.get("has_oxyanion_tyr", True)):
                missing.append("oxyanion_Tyr")
            if not bool(row.get("has_groove_w185", True)):
                missing.append("groove_W185")
            return f"Missing binding-groove/oxyanion pocket ({', '.join(missing) or 'pocket_incomplete'})"
        return reasons

    rejected["taxonomy_class"] = rejected.apply(classify_failure, axis=1)
    rejected["audit_category"] = "stage1_rejected"

    borderline["taxonomy_class"] = borderline["d_his_asp"].apply(
        lambda d: f"Borderline passer (d_His-Asp={d:.2f} A > 3.15 A)"
    )
    borderline["audit_category"] = "borderline_passer"

    out_df = pd.concat([rejected, borderline], ignore_index=True)
    cols = [
        "audit_category", "id", "n_examples", "temperature", "length", "max_pid",
        "mean_plddt", "motif_match", "seq_triad_intact", "triad_intact",
        "d_ser_his", "d_his_asp", "d_his_asp_m3",
        "has_oxyanion_tyr", "has_groove_w159", "has_groove_w185",
        "has_cterm_disulfide", "combined_affinity",
        "stage1_drop_reasons", "taxonomy_class",
    ]
    out_df = out_df[[c for c in cols if c in out_df.columns]].sort_values(
        ["audit_category", "id"], ascending=[False, True]
    )

    # Motif breakdown across full 140 cohort
    full_motifs = merged["sequence"].apply(extract_lipase_motif).value_counts().to_dict()
    rej_summary = {
        "total_evaluated": int(len(merged)),
        "stage1_passed": int(merged["passed_stage1_gate"].sum()),
        "stage1_rejected": int(len(rejected)),
        "rejection_taxonomy_counts": rejected["taxonomy_class"].value_counts().to_dict(),
        "m3_vs_m5_audit_delta_ids": m3_vs_m5_diff["id"].tolist(),
        "borderline_passers_count": int(len(borderline)),
        "cohort_motif_distribution": full_motifs,
        "rejected_by_depth": rejected["n_examples"].value_counts().to_dict(),
        "rejected_by_temp": rejected["temperature"].value_counts().to_dict(),
    }
    return out_df, rej_summary


def run_stage2_weight_sensitivity(
    df_ranked: pd.DataFrame,
    df_bench: pd.DataFrame,
    df_panel: pd.DataFrame,
    seed: int = 42,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Perturb Stage-2 composite Z-score weights and measure rank stability & Panel A overlap."""
    passers = df_ranked[df_ranked["passed_stage1_gate"].astype(bool)].copy().reset_index(drop=True)
    panel_a_ids = set(df_panel[df_panel["panel"] == "A_structural_lead"]["id"].tolist())

    # Baseline Z columns (already computed on passers)
    z_cols = ["z_plddt", "z_tm_ref", "z_neg_dg", "z_nac", "z_tm_hat", "z_cleft_hp"]
    for c in z_cols:
        passers[c] = pd.to_numeric(passers[c], errors="coerce").fillna(0.0)
    passers["baseline_fitness"] = pd.to_numeric(passers["fitness_score"], errors="coerce")
    baseline_top12 = set(passers.sort_values("baseline_fitness", ascending=False).head(12)["id"].tolist())

    # Also evaluate benchmarks projected onto passers' Z-space
    bench = df_bench.copy()
    for c in z_cols:
        bench[c] = pd.to_numeric(bench[c], errors="coerce").fillna(0.0)

    baseline_weights = {
        "z_plddt": 0.25,
        "z_tm_ref": 0.20,
        "z_neg_dg": 0.20,
        "z_nac": 0.15,
        "z_tm_hat": 0.10,
        "z_cleft_hp": 0.10,
    }

    scenarios = [
        ("baseline_exp3", baseline_weights),
        ("drop_docking_and_nac", {"z_plddt": 0.25/0.65, "z_tm_ref": 0.20/0.65, "z_neg_dg": 0.0, "z_nac": 0.0, "z_tm_hat": 0.10/0.65, "z_cleft_hp": 0.10/0.65}),
        ("drop_cleft_sasa", {"z_plddt": 0.25/0.90, "z_tm_ref": 0.20/0.90, "z_neg_dg": 0.20/0.90, "z_nac": 0.15/0.90, "z_tm_hat": 0.10/0.90, "z_cleft_hp": 0.0}),
        ("goodhart_free_struct_stab_only", {"z_plddt": 0.35, "z_tm_ref": 0.35, "z_neg_dg": 0.0, "z_nac": 0.0, "z_tm_hat": 0.30, "z_cleft_hp": 0.0}),
        ("equal_weights", {k: 1.0 / 6.0 for k in z_cols}),
        ("stability_heavy_evoef2", {"z_plddt": 0.20, "z_tm_ref": 0.15, "z_neg_dg": 0.15, "z_nac": 0.10, "z_tm_hat": 0.35, "z_cleft_hp": 0.05}),
    ]
    # Leave-one-out scenarios
    for drop_col in z_cols:
        rem = {k: (0.0 if k == drop_col else v) for k, v in baseline_weights.items()}
        tot = sum(rem.values())
        rem = {k: v / tot for k, v in rem.items()}
        scenarios.append((f"loo_drop_{drop_col}", rem))

    scenario_rows = []
    for name, w in scenarios:
        scores = sum(w[c] * passers[c] for c in z_cols)
        rho, _ = stats.spearmanr(passers["baseline_fitness"], scores)
        tau, _ = stats.kendalltau(passers["baseline_fitness"], scores)

        passers_tmp = passers.assign(_score=scores).sort_values("_score", ascending=False)
        top12_cur = set(passers_tmp.head(12)["id"].tolist())
        # Panel A was filtered by coarse d <= 4.0 A; evaluate both overall top-12 and coarse top-12 overlap
        coarse = passers_tmp[pd.to_numeric(passers_tmp["min_attack_dist"], errors="coerce") <= 4.0]
        top12_coarse_cur = set(coarse.head(12)["id"].tolist())

        # Benchmark projection scores
        b_scores = sum(w[c] * bench[c] for c in z_cols)
        bench_tmp = bench.assign(_bscore=b_scores).sort_values("_bscore", ascending=False)
        lcc_score = float(bench_tmp.loc[bench_tmp["id"] == "003_LCC", "_bscore"].iloc[0])
        iccg_score = float(bench_tmp.loc[bench_tmp["id"] == "003_LCC_ICCG", "_bscore"].iloc[0])
        top_gen_score = float(passers_tmp["_score"].iloc[0])
        top_gen_id = str(passers_tmp["id"].iloc[0])
        n_gen_above_lcc = int((passers_tmp["_score"] > lcc_score).sum())
        iccg_rank_among_bench = int((bench_tmp["_bscore"] > iccg_score).sum() + 1)

        scenario_rows.append({
            "scenario": name,
            **{f"w_{k}": round(v, 4) for k, v in w.items()},
            "spearman_rho_vs_base": round(float(rho), 4),
            "kendall_tau_vs_base": round(float(tau), 4),
            "top12_overall_overlap": len(baseline_top12 & top12_cur),
            "panel_a_coarse_overlap": len(panel_a_ids & top12_coarse_cur),
            "top_gen_id": top_gen_id,
            "top_gen_score": round(top_gen_score, 4),
            "lcc_wt_score": round(lcc_score, 4),
            "lcc_iccg_score": round(iccg_score, 4),
            "lcc_iccg_bench_rank": iccg_rank_among_bench,
            "gen_designs_beating_lcc": n_gen_above_lcc,
        })

    # Monte Carlo +/-50% weight perturbation (1000 trials)
    rng = np.random.default_rng(seed)
    base_vec = np.array([baseline_weights[c] for c in z_cols])
    mc_rows = []
    Z_mat = passers[z_cols].to_numpy()
    base_scores = passers["baseline_fitness"].to_numpy()
    coarse_mask = (pd.to_numeric(passers["min_attack_dist"], errors="coerce") <= 4.0).to_numpy()

    for trial in range(1000):
        mult = rng.uniform(0.5, 1.5, size=len(z_cols))
        w_vec = base_vec * mult
        w_vec = w_vec / w_vec.sum()
        s = Z_mat @ w_vec
        rho = float(stats.spearmanr(base_scores, s).statistic)
        top12_idx = np.argsort(-s)[:12]
        top12_ids_t = set(passers.iloc[top12_idx]["id"].tolist())
        coarse_idx = np.where(coarse_mask)[0]
        coarse_top12 = set(passers.iloc[coarse_idx[np.argsort(-s[coarse_idx])[:12]]]["id"].tolist())
        mc_rows.append({
            "trial": trial,
            "spearman_rho": rho,
            "top12_overall_overlap": len(baseline_top12 & top12_ids_t),
            "panel_a_overlap": len(panel_a_ids & coarse_top12),
        })

    df_scen = pd.DataFrame(scenario_rows)
    df_mc = pd.DataFrame(mc_rows)
    sens_summary = {
        "mc_trials": 1000,
        "mc_spearman_mean": round(float(df_mc["spearman_rho"].mean()), 4),
        "mc_spearman_min": round(float(df_mc["spearman_rho"].min()), 4),
        "mc_spearman_p05": round(float(df_mc["spearman_rho"].quantile(0.05)), 4),
        "mc_panel_a_overlap_mean": round(float(df_mc["panel_a_overlap"].mean()), 2),
        "mc_panel_a_overlap_min": int(df_mc["panel_a_overlap"].min()),
        "goodhart_free_spearman": float(df_scen.loc[df_scen["scenario"] == "goodhart_free_struct_stab_only", "spearman_rho_vs_base"].iloc[0]),
        "goodhart_free_panel_a_overlap": int(df_scen.loc[df_scen["scenario"] == "goodhart_free_struct_stab_only", "panel_a_coarse_overlap"].iloc[0]),
        "goodhart_free_iccg_bench_rank": int(df_scen.loc[df_scen["scenario"] == "goodhart_free_struct_stab_only", "lcc_iccg_bench_rank"].iloc[0]),
    }
    return df_scen, df_mc, sens_summary


def run_length_indel_audit(
    df_ranked: pd.DataFrame,
    pool_seqs: Dict[str, str],
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Quantify N-/C-terminal extensions, truncations, and internal indels vs best pool hit."""
    aligner = make_global_aligner()
    pool_items = list(pool_seqs.items())

    records = []
    for _, row in df_ranked.iterrows():
        qseq = str(row["sequence"]).upper().replace("*", "").strip()
        best_pid = -1.0
        best_id = ""
        best_aln = None
        best_pseq = ""

        for pid, pseq in pool_items:
            aln = aligner.align(qseq, pseq)[0]
            q_blocks, t_blocks = aln.aligned
            matches = sum(
                sum(1 for k in range(ea - sa) if qseq[sa + k] == pseq[sb + k])
                for (sa, ea), (sb, eb) in zip(q_blocks, t_blocks)
            )
            ident = matches / max(min(len(qseq), len(pseq)), 1)
            if ident > best_pid:
                best_pid = ident
                best_id = pid
                best_aln = aln
                best_pseq = pseq

        q_blocks, t_blocks = best_aln.aligned
        # N-terminal overhang (>0 means query has extra N-term residues; <0 means query is N-truncated)
        n_term_delta = int(q_blocks[0][0] - t_blocks[0][0])
        # C-terminal overhang (>0 means query has extra C-term residues; <0 means query is C-truncated)
        q_c_tail = len(qseq) - q_blocks[-1][1]
        t_c_tail = len(best_pseq) - t_blocks[-1][1]
        c_term_delta = int(q_c_tail - t_c_tail)

        # Internal insertions and deletions between aligned blocks
        internal_ins = 0
        internal_del = 0
        for idx in range(len(q_blocks) - 1):
            internal_ins += int(q_blocks[idx + 1][0] - q_blocks[idx][1])
            internal_del += int(t_blocks[idx + 1][0] - t_blocks[idx][1])

        records.append({
            "id": row["id"],
            "n_examples": int(row["n_examples"]),
            "temperature": float(row["temperature"]),
            "length": int(row["length"]),
            "best_pool_hit": best_id,
            "best_pool_len": len(best_pseq),
            "length_diff_vs_hit": len(qseq) - len(best_pseq),
            "aligned_pid_pct": round(best_pid * 100.0, 2),
            "n_term_delta": n_term_delta,
            "c_term_delta": c_term_delta,
            "internal_ins_aa": internal_ins,
            "internal_del_aa": internal_del,
            "total_internal_indels": internal_ins + internal_del,
            "mean_plddt": float(row["mean_plddt"]),
            "d_his_asp": pd.to_numeric(row["d_his_asp"], errors="coerce"),
            "active_site_complete": bool(row["active_site_complete"]),
            "has_cterm_disulfide": bool(row["has_cterm_disulfide"]),
            "passed_stage1_gate": bool(row["passed_stage1_gate"]),
            "combined_affinity": pd.to_numeric(row["combined_affinity"], errors="coerce"),
            "min_attack_dist": pd.to_numeric(row["min_attack_dist"], errors="coerce"),
        })

    df_indel = pd.DataFrame(records)
    by_ctx = (
        df_indel.groupby(["n_examples", "temperature"])
        .agg(
            count=("id", "count"),
            mean_len=("length", "mean"),
            std_len=("length", "std"),
            mean_abs_nterm=("n_term_delta", lambda s: np.mean(np.abs(s))),
            mean_abs_cterm=("c_term_delta", lambda s: np.mean(np.abs(s))),
            mean_internal_indels=("total_internal_indels", "mean"),
            cterm_disulfide_pct=("has_cterm_disulfide", lambda s: s.mean() * 100.0),
            stage1_pass_pct=("passed_stage1_gate", lambda s: s.mean() * 100.0),
        )
        .reset_index()
        .round(2)
    )

    # Correlations with structural/geometric failure modes
    valid_dha = df_indel.dropna(subset=["d_his_asp"])
    corr_stats = {}
    for feat in ("length", "total_internal_indels", "n_term_delta", "c_term_delta"):
        r_plddt = stats.spearmanr(df_indel[feat], df_indel["mean_plddt"])
        r_dha = stats.spearmanr(valid_dha[feat], valid_dha["d_his_asp"])
        corr_stats[feat] = {
            "spearman_plddt": round(float(r_plddt.statistic), 4),
            "p_plddt": round(float(r_plddt.pvalue), 4),
            "spearman_d_his_asp": round(float(r_dha.statistic), 4),
            "p_d_his_asp": round(float(r_dha.pvalue), 4),
        }

    # Compare C-term disulfide retention vs C-term truncation
    ds_true = df_indel[df_indel["has_cterm_disulfide"]]
    ds_false = df_indel[~df_indel["has_cterm_disulfide"]]
    indel_summary = {
        "cohort_len_min": int(df_indel["length"].min()),
        "cohort_len_max": int(df_indel["length"].max()),
        "cohort_len_mean": round(float(df_indel["length"].mean()), 2),
        "pool_len_min": int(min(len(s) for s in pool_seqs.values())),
        "pool_len_max": int(max(len(s) for s in pool_seqs.values())),
        "mean_internal_indels_passers": round(float(df_indel.loc[df_indel["passed_stage1_gate"], "total_internal_indels"].mean()), 2),
        "mean_internal_indels_rejected": round(float(df_indel.loc[~df_indel["passed_stage1_gate"], "total_internal_indels"].mean()), 2),
        "cterm_delta_with_disulfide_mean": round(float(ds_true["c_term_delta"].mean()), 2),
        "cterm_delta_without_disulfide_mean": round(float(ds_false["c_term_delta"].mean()), 2),
        "correlations": corr_stats,
    }
    return df_indel, by_ctx, indel_summary


def plot_summary(
    df_rej: pd.DataFrame,
    df_scen: pd.DataFrame,
    df_mc: pd.DataFrame,
    df_indel: pd.DataFrame,
    out_png: pathlib.Path,
) -> None:
    if not HAS_MPL:
        print("Skipping matplotlib PNG plot (matplotlib not installed in venv).")
        return
    fig, axes = plt.subplots(2, 2, figsize=(13, 9.5), dpi=220)

    # Panel A: Stage-1 Rejection Taxonomy
    ax = axes[0, 0]
    rej_only = df_rej[df_rej["audit_category"] == "stage1_rejected"]
    counts = rej_only["taxonomy_class"].value_counts()
    y_pos = np.arange(len(counts))
    ax.barh(y_pos, counts.values, color="#d62728", alpha=0.85)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl[:44] for lbl in counts.index], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Rejected Candidates (out of 13)")
    ax.set_title("A: Stage-1 Rejection Taxonomy (13 / 140 Dropped)", fontweight="bold")

    # Panel B: Stage-2 Weight Perturbation Spearman rho (Monte Carlo)
    ax = axes[0, 1]
    ax.hist(df_mc["spearman_rho"], bins=25, color="#1f77b4", alpha=0.8, edgecolor="white")
    gf_rho = float(df_scen.loc[df_scen["scenario"] == "goodhart_free_struct_stab_only", "spearman_rho_vs_base"].iloc[0])
    ax.axvline(gf_rho, color="#ff7f0e", linestyle="--", linewidth=2, label=f"Goodhart-free ({gf_rho:.3f})")
    ax.set_xlabel("Spearman rho vs Baseline Z-Score")
    ax.set_ylabel("Monte Carlo Trials (n=1,000)")
    ax.set_title("B: Stage-2 Rank Stability (±50% Weight Perturbations)", fontweight="bold")
    ax.legend(fontsize=8.5)

    # Panel C: Indels vs Stage-1 Pass / Failure
    ax = axes[1, 0]
    passed = df_indel[df_indel["passed_stage1_gate"]]["total_internal_indels"]
    failed = df_indel[~df_indel["passed_stage1_gate"]]["total_internal_indels"]
    ax.boxplot([passed, failed], tick_labels=["Stage-1 Pass\n(n=127)", "Stage-1 Drop\n(n=13)"], widths=0.5)
    ax.set_ylabel("Total Internal Indels vs Best Pool Hit (aa)")
    ax.set_title("C: Internal Indels in Passing vs Rejected Designs", fontweight="bold")

    # Panel D: Length Distribution Across Context Depth n
    ax = axes[1, 1]
    depths = sorted(df_indel["n_examples"].unique())
    data_by_n = [df_indel[df_indel["n_examples"] == n]["length"].values for n in depths]
    ax.boxplot(data_by_n, tick_labels=[f"n={n}" for n in depths], widths=0.5)
    ax.axhspan(241, 306, color="#2ca02c", alpha=0.08, label="Natural Pool Range (241-306 aa)")
    ax.set_ylabel("Mature Protein Length (aa)")
    ax.set_title("D: Generated Length vs Context Depth n", fontweight="bold")
    ax.legend(fontsize=8.5)

    plt.tight_layout()
    plt.savefig(out_png)
    plt.close(fig)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_ranked = pd.read_csv(M5_DIR / "ranked_exp3_candidates.tsv", sep="\t")
    df_audit = pd.read_csv(M5_DIR / "triage_elimination_audit.tsv", sep="\t")
    df_panel = pd.read_csv(M5_DIR / "wetlab_panel_exp3_48targets.tsv", sep="\t")
    df_plddt = pd.read_csv(M3_DIR / "esmfold_plddt_summary.tsv", sep="\t")
    df_triad_m3 = pd.read_csv(M3_DIR / "catalytic_triad_geometry_report.tsv", sep="\t")
    df_bench = pd.read_csv(M6_DIR / "benchmark_master_table.tsv", sep="\t")
    pool_seqs = {r.id: str(r.seq).upper().replace("*", "") for r in SeqIO.parse(REPO_ROOT / "data" / "petase_pool.fasta", "fasta")}

    df_rej, rej_summary = run_stage1_error_taxonomy(df_ranked, df_plddt, df_triad_m3, df_audit, pool_seqs)
    df_scen, df_mc, sens_summary = run_stage2_weight_sensitivity(df_ranked, df_bench, df_panel)
    df_indel, df_ctx, indel_summary = run_length_indel_audit(df_ranked, pool_seqs)

    df_rej.to_csv(OUT_DIR / "stage1_failure_taxonomy.tsv", sep="\t", index=False)
    df_scen.to_csv(OUT_DIR / "stage2_weight_sensitivity.tsv", sep="\t", index=False)
    df_mc.to_csv(OUT_DIR / "stage2_monte_carlo_sensitivity.tsv", sep="\t", index=False)
    df_indel.to_csv(OUT_DIR / "sequence_length_indel_audit.tsv", sep="\t", index=False)
    df_ctx.to_csv(OUT_DIR / "length_by_context_summary.tsv", sep="\t", index=False)

    plot_summary(df_rej, df_scen, df_mc, df_indel, OUT_DIR / "exp4_local_audits_summary.png")

    full_summary = {
        "stage1_error_taxonomy": rej_summary,
        "stage2_weight_sensitivity": sens_summary,
        "length_indel_audit": indel_summary,
    }
    (OUT_DIR / "local_audits_summary.json").write_text(json.dumps(full_summary, indent=2), encoding="utf-8")

    print("=== 1. STAGE-1 REJECTION TAXONOMY ===")
    print(json.dumps(rej_summary, indent=2))
    print("\n=== 2. STAGE-2 WEIGHT SENSITIVITY ===")
    print(df_scen[["scenario", "spearman_rho_vs_base", "kendall_tau_vs_base", "top12_overall_overlap", "panel_a_coarse_overlap", "lcc_iccg_bench_rank", "gen_designs_beating_lcc"]].to_string(index=False))
    print("Monte Carlo Summary:", json.dumps(sens_summary, indent=2))
    print("\n=== 3. SEQUENCE LENGTH & INDEL AUDIT ===")
    print(df_ctx.to_string(index=False))
    print("Indel Summary:", json.dumps(indel_summary, indent=2))


if __name__ == "__main__":
    main()
