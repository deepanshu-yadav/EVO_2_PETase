#!/usr/bin/env python3
"""Experiment 4 — Module 1: Thermally Stratified & Extended-Context Prompt Engineering.

Extends Experiment 3 Module 1 with:
  - n in {8, 16, 32, 64, 128} curriculum prompt suite (prompts_thermo_curriculum.json)
  - Prompt-composition ablation suite at n=64 (prompts_ablation_n064.json)
  - Paired contrastive prompts (prompts_contrastive.json)

Usage:
  python mod_01_stratified_prompts.py \
      --fasta ../../../data/petase_pool.fasta \
      --codons ../../../data/petase_codons.json \
      --panda ../../../data/panda.xlsx \
      --report ../../../data/petase_pool_report.tsv \
      --out ../outputs
"""
import argparse
import json
import pathlib
import sys
from typing import Dict, Any

from Bio import SeqIO

CURRENT_DIR = pathlib.Path(__file__).resolve().parent
EXP4_DIR = CURRENT_DIR.parent
REPO_ROOT = EXP4_DIR.parent.parent
if str(CURRENT_DIR) not in sys.path:
    sys.path.insert(0, str(CURRENT_DIR))

from thermal_metadata import annotate_petase_pool, export_metadata_tsv
from cluster_balancer import cluster_pool
from prompt_sampler import generate_all_prompt_suites


def run_module_1(
    fasta_path: pathlib.Path,
    codons_path: pathlib.Path,
    panda_path: pathlib.Path,
    report_path: pathlib.Path,
    out_dir: pathlib.Path,
    k_draws: int = 50,
    seed: int = 1337,
    force_recompute_clusters: bool = False,
) -> Dict[str, Any]:
    """Execute Experiment 4 Module 1 prompt engineering."""
    out_dir.mkdir(parents=True, exist_ok=True)
    print("=" * 78)
    print("EXPERIMENT 4 — MODULE 1: EXTENDED CONTEXT (n=8..128) & ABLATION PROMPTS")
    print("=" * 78)

    print("\n[1/4] Loading FASTA and codon cache...")
    cache = json.loads(codons_path.read_text(encoding="utf-8"))
    pool_records = list(SeqIO.parse(fasta_path, "fasta"))
    assert len(pool_records) == len(cache["proteins"]), (
        f"Mismatch: {len(pool_records)} FASTA sequences vs {len(cache['proteins'])} codon cache proteins"
    )
    assert all(str(r.seq) == p for r, p in zip(pool_records, cache["proteins"])), (
        "FASTA protein sequences do not match codon cache proteins exactly!"
    )
    dna_of = {r.id: d for r, d in zip(pool_records, cache["dna"])}
    print(f"  Loaded {len(pool_records)} sequences from {fasta_path.name}")

    print("\n[2/4] Annotating thermal metadata (Tm, Topt, taxonomy)...")
    metadata = annotate_petase_pool(fasta_path, panda_path, report_path)
    meta_tsv = out_dir / "metadata_pool_annotated.tsv"
    export_metadata_tsv(metadata, meta_tsv)

    counts = {"thermo": 0, "meso": 0, "intermediate": 0}
    for v in metadata.values():
        counts[v["thermal_class"]] += 1
    print(f"  Thermal Stratification: {counts['thermo']} Thermo | {counts['meso']} Meso | {counts['intermediate']} Intermediate")

    print("\n[3/4] Loading/computing 70% sequence identity clustering...")
    clusters_cache_path = out_dir / "clusters_70pct.json"
    exp3_clusters = REPO_ROOT / "experiments" / "experiment_3_deep_exploration" / "outputs" / "clusters_70pct.json"
    clustering_res = cluster_pool(
        fasta_path=fasta_path,
        min_seq_id=0.70,
        min_cov=0.80,
        cache_path=clusters_cache_path,
        force_recompute=force_recompute_clusters,
        seed_cache_path=exp3_clusters if exp3_clusters.exists() else None,
    )
    print(f"  Clustering ready: {clustering_res['num_clusters']} clusters from {len(pool_records)} sequences "
          f"(Method: {clustering_res['method']})")

    print(f"\n[4/4] Generating prompt suites (n in [8, 16, 32, 64, 128], K={k_draws} draws/cell, seed={seed})...")
    suites = generate_all_prompt_suites(
        metadata=metadata,
        clustering_info=clustering_res,
        dna_of=dna_of,
        k_draws=k_draws,
        base_seed=seed,
    )

    manifest = {}
    for suite_key, suite_data in suites.items():
        out_file = out_dir / f"{suite_key}.json"
        out_file.write_text(json.dumps(suite_data, indent=2), encoding="utf-8")
        manifest[suite_key] = str(out_file)
        if "cells" in suite_data:
            total_prompts = sum(len(c["draws"]) for c in suite_data["cells"])
            max_ctx = max(max(d["prompt_length_nt"] for d in c["draws"]) for c in suite_data["cells"])
            n_vals = [c["n_examples"] for c in suite_data["cells"]]
            print(f"  Wrote {out_file.name:<32} | cells={n_vals} | {total_prompts:4d} prompts | max ctx {max_ctx:,} nt")
        elif "pairs" in suite_data:
            print(f"  Wrote {out_file.name:<32} | {len(suite_data['pairs']):4d} contrastive pairs")

    summary = {
        "pool_size": len(pool_records),
        "thermal_counts": counts,
        "num_clusters_70pct": clustering_res["num_clusters"],
        "clustering_method": clustering_res["method"],
        "n_curriculum_grid": [c["n_examples"] for c in suites["prompts_thermo_curriculum"]["cells"]],
        "k_draws": k_draws,
        "base_seed": seed,
        "manifest": manifest,
    }
    (out_dir / "module_1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nModule 1 complete. Outputs saved to {out_dir}")
    print("=" * 78)
    return summary


def main():
    parser = argparse.ArgumentParser(description="Experiment 4 - Module 1: Prompt Engineering")
    parser.add_argument("--fasta", default=str(REPO_ROOT / "data" / "petase_pool.fasta"))
    parser.add_argument("--codons", default=str(REPO_ROOT / "data" / "petase_codons.json"))
    parser.add_argument("--panda", default=str(REPO_ROOT / "data" / "panda.xlsx"))
    parser.add_argument("--report", default=str(REPO_ROOT / "data" / "petase_pool_report.tsv"))
    parser.add_argument("--out", default=str(EXP4_DIR / "outputs"))
    parser.add_argument("--k_draws", type=int, default=50)
    parser.add_argument("--seed", type=int, default=1337)
    parser.add_argument("--recluster", action="store_true")
    args = parser.parse_args()

    run_module_1(
        fasta_path=pathlib.Path(args.fasta).resolve(),
        codons_path=pathlib.Path(args.codons).resolve(),
        panda_path=pathlib.Path(args.panda).resolve(),
        report_path=pathlib.Path(args.report).resolve(),
        out_dir=pathlib.Path(args.out).resolve(),
        k_draws=args.k_draws,
        seed=args.seed,
        force_recompute_clusters=args.recluster,
    )


if __name__ == "__main__":
    main()
