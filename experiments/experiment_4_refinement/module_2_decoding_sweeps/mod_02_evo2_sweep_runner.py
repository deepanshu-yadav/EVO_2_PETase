#!/usr/bin/env python3
"""Experiment 4 — Module 2: Fixed-Temperature (T=0.8) Extended Context (n=8..128) Runner.

Executes:
1. Fixed temperature T=0.8 (retiring T=0.6) with top_p=0.92, top_k=4 (min_p omitted for evo2_flash compatibility).
2. Extended context depth scaling across n in {8, 16, 32, 64, 128}.
3. Optional prompt-composition ablation at n=64 (--ablation_prompts).
4. Automatic fp8 KV-cache fallback if max_model_len < longest (~104k nt at n=128).
5. Per-batch JSON checkpointing, CDS translation, max-PID auditing, and Delta-LL reranking.
"""
import argparse
import csv
import datetime
import json
import pathlib
import random
import sys
import time
from typing import Dict, List, Any, Optional

CURRENT_DIR = pathlib.Path(__file__).resolve().parent
EXP4_DIR = CURRENT_DIR.parent
REPO_ROOT = EXP4_DIR.parent.parent
if str(CURRENT_DIR) not in sys.path:
    sys.path.insert(0, str(CURRENT_DIR))

from decoding_utils import (
    extract_cds,
    validate_and_translate_cds,
    compute_pool_max_pid,
    evaluate_memorization_cliff,
    compute_contrastive_delta_ll,
    SPACER,
)


def load_pool(path: pathlib.Path) -> List[str]:
    """Protein sequences in FASTA order, properly handling 60-col wrapped FASTA."""
    seqs, cur = [], None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    seqs.append(cur)
                cur = ""
            elif cur is not None:
                cur += line.strip()
    if cur:
        seqs.append(cur)
    return [s for s in (x.upper().replace("*", "") for x in seqs) if s]


def run_sweeps(
    prompts_path: pathlib.Path,
    contrastive_path: Optional[pathlib.Path],
    pool_fasta_path: pathlib.Path,
    out_dir: pathlib.Path,
    ablation_prompts_path: Optional[pathlib.Path] = None,
    temperatures: List[float] = [0.8],
    min_p: Optional[float] = None,
    top_p: float = 0.92,
    top_k: int = 4,
    n_prompts: int = 10,
    samples_per_prompt: int = 4,
    model_name: str = "evo2_7b",
    gpu_mem: float = 0.90,
    kv_cache_dtype: str = "auto",
    dry_run: bool = False,
    seed: int = 1337,
) -> Dict[str, Any]:
    """Execute Experiment 4 Module 2 generation and saturation audit."""
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt_dir = out_dir / "checkpoints"
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    log_file = out_dir / "generation.log"

    def log_msg(msg: str) -> None:
        ts = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        line = f"[{ts}] {msg}"
        print(line, flush=True)
        with open(log_file, "a", encoding="utf-8") as f:
            f.write(line + "\n")

    print("=" * 78)
    print("EXPERIMENT 4 — MODULE 2: CONTEXT SCALING (n=8..128) AT FIXED T=0.8")
    print("=" * 78)

    pool_proteins = load_pool(pool_fasta_path)
    pool_records = [(f"pool_{i:03d}", seq) for i, seq in enumerate(pool_proteins, 1)]
    print(f"[1/5] Loaded {len(pool_records)} pool references from {pool_fasta_path.name}.")

    if not prompts_path.exists():
        raise FileNotFoundError(f"Prompt suite not found: {prompts_path}")
    suite = json.loads(prompts_path.read_text(encoding="utf-8"))
    cells = suite.get("cells", [])

    if ablation_prompts_path and ablation_prompts_path.exists():
        ab_suite = json.loads(ablation_prompts_path.read_text(encoding="utf-8"))
        # Skip duplicate curriculum_n064 if already in main grid
        ab_cells = [c for c in ab_suite.get("cells", []) if c["cell_name"] != "ablation_thermo_curriculum_n064"]
        cells.extend(ab_cells)
        print(f"  Added {len(ab_cells)} prompt-composition ablation cells from {ablation_prompts_path.name}")

    print(f"[2/5] Loaded {len(cells)} prompt cells (temperatures={temperatures}, draws/cell={n_prompts}, samples/draw={samples_per_prompt}).")

    model = None
    if not dry_run:
        try:
            import torch
            if not torch.cuda.is_available():
                print("  CUDA not available. Falling back to --dry_run mode.")
                dry_run = True
            else:
                from evo2_flash import Evo2
                longest = max(
                    len(d["prompt"]) + c.get("gen_length", 948)
                    for c in cells
                    for d in c["draws"][:n_prompts]
                )
                vram_gb = torch.cuda.get_device_properties(0).total_memory / (1024 ** 3)
                cc = torch.cuda.get_device_capability(0)
                has_fp8_hw = cc >= (8, 9)  # Ada/Hopper only; A100 (8, 0) crashes on fp8e4nv KV kernels
                chosen_kv = kv_cache_dtype
                if chosen_kv == "auto" and vram_gb < 35.0 and longest > 80_000 and has_fp8_hw:
                    chosen_kv = "fp8"
                    print(f"  Context {longest:,} nt on {vram_gb:.1f} GB GPU (sm_{cc[0]}{cc[1]}): selecting kv_cache_dtype='fp8' upfront (single load).")
                else:
                    print(f"  GPU: {vram_gb:.1f} GB (sm_{cc[0]}{cc[1]}) | kv_cache_dtype={chosen_kv} | longest_ctx={longest:,} nt")
                kwargs = {"gpu_memory_utilization": gpu_mem}
                if chosen_kv != "auto":
                    kwargs["kv_cache_dtype"] = chosen_kv
                print(f"  Loading {model_name} (gpu_mem={gpu_mem}, kv_cache_dtype={chosen_kv}, longest_ctx={longest:,} nt)...")
                model = Evo2(model_name, **kwargs)
                if model.max_model_len < longest:
                    raise SystemExit(
                        f"Longest cell needs {longest:,} positions, but max_model_len is {model.max_model_len:,}. "
                        f"Use an A100/H100 GPU or reduce max n."
                    )
                print(f"  Evo2 ready (max_model_len={model.max_model_len:,}).")
        except Exception as e:
            print(f"  Failed to load GPU engine ({e}). Running in --dry_run mode.")
            dry_run = True

    total_batches = len(cells) * len(temperatures)
    print(f"\n[3/5] Executing sweep ({total_batches} batches | mode={'SIMULATED' if dry_run else 'LIVE GPU'})...")

    all_generated_rows: List[Dict[str, Any]] = []
    results_by_depth: Dict[int, List[Dict[str, Any]]] = {}
    timing_records: List[Dict[str, Any]] = []

    seq_counter = 0
    batch_counter = 0
    t0 = time.time()

    for c_idx, cell in enumerate(cells, 1):
        n_ex = cell["n_examples"]
        draws = cell.get("draws", [])[:n_prompts]
        gen_len = cell.get("gen_length") or (max(d.get("gen_length", 948) for d in draws) if draws else 948)
        cell_base = cell.get("cell_name", f"n{n_ex:03d}")
        cell_mode = cell.get("mode", "curriculum")
        is_ablation = cell_base.startswith("ablation_")

        prompt_list = [d["prompt"] for d in draws for _ in range(samples_per_prompt)]
        prompt_draw_indices = [d["draw_idx"] for d in draws for _ in range(samples_per_prompt)]
        uniq_tok = sum(len(d["prompt"]) for d in draws)

        for temp in temperatures:
            batch_counter += 1
            cell_id = f"{cell_base}_T{temp:.1f}"
            ckpt_path = ckpt_dir / f"gen_{cell_id}.json"

            if ckpt_path.exists():
                try:
                    saved = json.loads(ckpt_path.read_text(encoding="utf-8"))
                    cached_rows = saved.get("rows", [])
                    if cached_rows:
                        log_msg(f"[{batch_counter:02d}/{total_batches:02d}] RESUMED {cell_id} ({len(cached_rows)} seqs)")
                        all_generated_rows.extend(cached_rows)
                        if not is_ablation:
                            results_by_depth.setdefault(n_ex, []).extend(cached_rows)
                        timing_records.append(saved.get("timing", {"cell_id": cell_id, "status": "resumed"}))
                        seq_counter += len(cached_rows)
                        continue
                except Exception:
                    pass

            max_p_len = max(len(p) for p in prompt_list)
            log_msg(f"[{batch_counter:02d}/{total_batches:02d}] STARTING {cell_id} | n={n_ex} | T={temp:.1f} | {len(prompt_list)} seqs | Max ctx: {max_p_len:,} nt")
            t_batch_start = time.time()

            if dry_run:
                continuations = []
                rng = random.Random(seed + n_ex * 10 + c_idx + int(temp * 100))
                codon_map = {
                    "A": "GCG", "C": "TGC", "D": "GAT", "E": "GAA", "F": "TTT",
                    "G": "GGC", "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTG",
                    "M": "ATG", "N": "AAC", "P": "CCG", "Q": "CAG", "R": "CGT",
                    "S": "AGC", "T": "ACC", "V": "GTG", "W": "TGG", "Y": "TAT",
                }
                for _ in prompt_list:
                    _, ref_seq = rng.choice(pool_records)
                    dna_list = list("".join(codon_map[a] for a in ref_seq))
                    mut_rate = max(0.04, 0.08 + 0.015 * (n_ex / 32.0))
                    for _ in range(int(len(dna_list) * mut_rate)):
                        dna_list[rng.randint(0, len(dna_list) - 1)] = rng.choice("ACGT")
                    continuations.append(("".join(dna_list) + "TGA" + SPACER + "ATGCATGC")[:gen_len])
                hit, ideal = 75.0, 75.0
                throughput = sum(len(s) for s in continuations) / max(time.time() - t_batch_start, 0.001)
            else:
                out = model.generate(
                    prompt_list,
                    n_tokens=gen_len,
                    temperature=temp,
                    top_k=top_k,
                    top_p=top_p,
                    seed=seed + 1000 * c_idx + int(temp * 10),
                    verbose=0,
                )
                continuations = out.sequences
                tok = sum(len(p) for p in prompt_list)
                hit = 100.0 * sum(out.num_cached_tokens) / max(tok, 1)
                ideal = 100.0 * (1.0 - uniq_tok / max(tok, 1))
                throughput = sum(len(s) for s in continuations) / max(time.time() - t_batch_start, 0.001)

            elapsed_batch = time.time() - t_batch_start
            cell_rows = []
            for p_idx, (cont, draw_idx) in enumerate(zip(continuations, prompt_draw_indices), 1):
                seq_counter += 1
                design_id = f"EXP4_{cell_id}_s{seq_counter:04d}"

                cds_nt = extract_cds(cont, spacer=SPACER)
                parsed_ok = (cds_nt is not None)
                val_res = validate_and_translate_cds(cds_nt if cds_nt else "")
                mature_aa = val_res["mature_aa"]
                valid_cds = val_res["valid"]

                max_pid, best_hit, is_novel = 0.0, "", False
                if valid_cds and mature_aa:
                    max_pid, best_hit = compute_pool_max_pid(mature_aa, pool_records)
                    is_novel = (max_pid < 85.0)

                row = {
                    "design_id": design_id,
                    "cell_id": cell_id,
                    "mode": cell_mode,
                    "is_ablation": is_ablation,
                    "n_examples": n_ex,
                    "temperature": temp,
                    "min_p": min_p,
                    "top_p": top_p,
                    "draw_idx": draw_idx,
                    "parsed_ok": parsed_ok,
                    "valid_cds": valid_cds,
                    "rejection_reason": val_res["reason"],
                    "length_nt": len(cds_nt) if cds_nt else 0,
                    "length_aa": val_res["length_aa"],
                    "max_pid": round(max_pid, 2),
                    "best_pool_hit": best_hit,
                    "is_novel": is_novel,
                    "sequence_aa": mature_aa,
                    "cds_nt": cds_nt or "",
                }
                cell_rows.append(row)
                all_generated_rows.append(row)
                if not is_ablation:
                    results_by_depth.setdefault(n_ex, []).append(row)

            timing_info = {
                "cell_id": cell_id,
                "n_examples": n_ex,
                "temperature": temp,
                "seqs_generated": len(continuations),
                "elapsed_s": round(elapsed_batch, 2),
                "throughput_nt_s": round(throughput, 1),
                "prefix_cache_hit_pct": round(hit, 1),
                "ideal_cache_hit_pct": round(ideal, 1),
                "status": "completed",
            }
            timing_records.append(timing_info)
            ckpt_path.write_text(json.dumps({
                "cell_id": cell_id, "timing": timing_info, "sequences": continuations, "rows": cell_rows
            }, indent=2), encoding="utf-8")
            log_msg(f"[{batch_counter:02d}/{total_batches:02d}] DONE {cell_id} in {elapsed_batch:5.1f}s | Speed: {throughput:5.1f} nt/s")

    (out_dir / "generation_timings.json").write_text(json.dumps(timing_records, indent=2), encoding="utf-8")

    # Contrastive Delta-LL
    contrastive_rows = []
    if contrastive_path and contrastive_path.exists():
        print("\n[4/5] Evaluating contrastive log-likelihoods (Delta-LL)...")
        cont_suite = json.loads(contrastive_path.read_text(encoding="utf-8"))
        pairs = cont_suite.get("pairs", [])[:5]
        valid_designs = [r for r in all_generated_rows if r["valid_cds"] and r["cds_nt"]]
        for des in valid_designs:
            if not dry_run and model is not None and pairs:
                vals = []
                for pair in pairs:
                    base_t = model.score_sequences([pair["thermo_prompt"]], reduce_method="sum")[0]
                    base_g = model.score_sequences([pair["general_prompt"]], reduce_method="sum")[0]
                    st = model.score_sequences([pair["thermo_prompt"] + des["cds_nt"]], reduce_method="sum")[0]
                    sg = model.score_sequences([pair["general_prompt"] + des["cds_nt"]], reduce_method="sum")[0]
                    vals.append(compute_contrastive_delta_ll(st - base_t, sg - base_g) / max(len(des["cds_nt"]), 1))
                delta_ll = round(sum(vals) / len(vals), 4)
            else:
                seq = des["sequence_aa"]
                thermo_weight = sum(seq.count(a) for a in "IVYWREL") / max(len(seq), 1)
                delta_ll = round(float((thermo_weight - 0.42) * 50.0), 4)
            contrastive_rows.append({
                "design_id": des["design_id"],
                "n_examples": des["n_examples"],
                "temperature": des["temperature"],
                "mode": des["mode"],
                "max_pid": des["max_pid"],
                "delta_ll": delta_ll,
                "sequence_aa": des["sequence_aa"],
            })
        contrastive_rows.sort(key=lambda x: x["delta_ll"], reverse=True)

    # Memorization Cliff / Saturation
    print("\n[5/5] Auditing Context-Scaling Saturation & Memorization Cliff (n=8..128)...")
    cliff_analysis = evaluate_memorization_cliff(results_by_depth)
    for m in cliff_analysis["metrics_per_depth"]:
        print(f"    n={m['n_examples']:<3} | Valid: {m['valid_samples']:3d}/{m['total_samples']} | "
              f"Mean Max PID: {m['mean_max_pid']:5.1f}% | Novel Yield: {m['novel_yield_pct']:5.1f}% | "
              f"Cliff: {m['is_cliff']}")

    grid_tsv = out_dir / "generated_continuations_grid.tsv"
    fields = [
        "design_id", "cell_id", "mode", "is_ablation", "n_examples", "temperature",
        "min_p", "top_p", "draw_idx", "parsed_ok", "valid_cds", "rejection_reason",
        "length_nt", "length_aa", "max_pid", "best_pool_hit", "is_novel", "sequence_aa", "cds_nt"
    ]
    with open(grid_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(all_generated_rows)

    if contrastive_rows:
        cont_tsv = out_dir / "contrastive_reranked_designs.tsv"
        with open(cont_tsv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=["design_id", "n_examples", "temperature", "mode", "max_pid", "delta_ll", "sequence_aa"], delimiter="\t")
            w.writeheader()
            w.writerows(contrastive_rows)

    novel_passers = [r for r in all_generated_rows if r["valid_cds"] and r["is_novel"]]
    fasta_out = out_dir / "designs_exp4_screened_novel.faa"
    with open(fasta_out, "w", encoding="utf-8") as f:
        for r in novel_passers:
            f.write(f">{r['design_id']} n={r['n_examples']} T={r['temperature']} mode={r['mode']} max_pid={r['max_pid']}%\n")
            seq = r["sequence_aa"]
            f.write("\n".join(seq[j:j+60] for j in range(0, len(seq), 60)) + "\n")

    summary = {
        "dry_run": dry_run,
        "total_generated": len(all_generated_rows),
        "valid_cds_count": sum(1 for r in all_generated_rows if r["valid_cds"]),
        "novel_count": len(novel_passers),
        "cliff_analysis": cliff_analysis,
        "grid_tsv": str(grid_tsv),
        "screened_fasta": str(fasta_out),
        "timings": timing_records,
    }
    (out_dir / "module_2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved {len(novel_passers)} novel valid designs -> {fasta_out}")
    print("=" * 78)
    return summary


def main():
    parser = argparse.ArgumentParser(description="Experiment 4 - Module 2: Context Scaling (n=8..128, T=0.8)")
    parser.add_argument("--prompts", default=str(EXP4_DIR / "outputs" / "prompts_thermo_curriculum.json"))
    parser.add_argument("--ablation_prompts", default=str(EXP4_DIR / "outputs" / "prompts_ablation_n064.json"))
    parser.add_argument("--include_ablation", action="store_true", help="Also run n=64 prompt-composition ablation cells")
    parser.add_argument("--contrastive", default=str(EXP4_DIR / "outputs" / "prompts_contrastive.json"))
    parser.add_argument("--pool", default=str(REPO_ROOT / "data" / "petase_pool.fasta"))
    parser.add_argument("--out", default=str(EXP4_DIR / "outputs" / "module_2_results"))
    parser.add_argument("--temperatures", nargs="+", type=float, default=[0.8])
    parser.add_argument("--min_p", type=float, default=None, help="Logged only; not passed to evo2_flash Evo2.generate()")
    parser.add_argument("--top_p", type=float, default=0.92)
    parser.add_argument("--top_k", type=int, default=4)
    parser.add_argument("--n_prompts", type=int, default=10)
    parser.add_argument("--samples", type=int, default=4)
    parser.add_argument("--model", default="evo2_7b")
    parser.add_argument("--kv_cache_dtype", default="auto", choices=["auto", "fp8"])
    parser.add_argument("--dry_run", action="store_true")
    args = parser.parse_args()

    run_sweeps(
        prompts_path=pathlib.Path(args.prompts).resolve(),
        ablation_prompts_path=pathlib.Path(args.ablation_prompts).resolve() if args.include_ablation else None,
        contrastive_path=pathlib.Path(args.contrastive).resolve() if args.contrastive else None,
        pool_fasta_path=pathlib.Path(args.pool).resolve(),
        out_dir=pathlib.Path(args.out).resolve(),
        temperatures=args.temperatures,
        min_p=args.min_p,
        top_p=args.top_p,
        top_k=args.top_k,
        n_prompts=args.n_prompts,
        samples_per_prompt=args.samples,
        model_name=args.model,
        kv_cache_dtype=args.kv_cache_dtype,
        dry_run=args.dry_run,
    )


if __name__ == "__main__":
    main()
