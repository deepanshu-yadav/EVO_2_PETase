#!/usr/bin/env python3
"""Stratified, Cluster-Balanced Prompt Sampler for Experiment 4 (Refinement).

Extends Experiment 3 Module 1 to support:
1. Context depths n in {8, 16, 32, 64, 128} while preserving zero duplicate sequences.
   - For n <= num_clusters (81), strictly enforces 1 exemplar per 70% sequence cluster.
   - For n > num_clusters (e.g., n=128 out of 139 sequences), samples 1 exemplar from all
     81 clusters first (100% cluster coverage), then fills the remaining (n - 81) slots
     round-robin across multi-member clusters without sequence duplication.
2. Curriculum / Recency ordering: ascending Tm / Topt so thermophilic cutinases occupy
   the recency positions immediately preceding the continuation prefix.
3. Prompt-Composition Ablation Suite at n=64 (random vs cluster-balanced-unordered vs
   thermo-curriculum vs thermo-enriched) to isolate ICL conditioning effects.
"""
import random
from typing import Dict, List, Any, Optional

SPACER = "GGGGGGGG"


def compose_prompt(dna_seqs: List[str], spacer: str = SPACER) -> str:
    """Format prompt with spacer before each exemplar and a trailing spacer for continuation."""
    return "".join(spacer + s for s in dna_seqs) + spacer


def sample_cluster_balanced(
    candidate_ids: List[str],
    id_to_cluster: Dict[str, int],
    n: int,
    rng: random.Random,
) -> List[str]:
    """Select n unique exemplars maximizing 70% cluster diversity.

    When n <= number of available clusters, enforces strictly <= 1 exemplar per cluster.
    When num_clusters < n <= len(candidate_ids), takes 1 exemplar per cluster first and
    fills remaining slots round-robin across multi-member clusters without sequence repeats.
    """
    if n > len(candidate_ids):
        raise ValueError(f"Requested n={n} exemplars, but pool only has {len(candidate_ids)} sequences.")

    clusters_to_cands: Dict[int, List[str]] = {}
    for cid_str in candidate_ids:
        c_idx = id_to_cluster[cid_str]
        clusters_to_cands.setdefault(c_idx, []).append(cid_str)

    available_clusters = list(clusters_to_cands.keys())
    if n <= len(available_clusters):
        selected_clusters = rng.sample(available_clusters, n)
        return [rng.choice(clusters_to_cands[c_idx]) for c_idx in selected_clusters]

    # Two-pass round-robin across clusters when n > num_clusters (e.g. n=128 > 81)
    chosen: List[str] = []
    remaining_by_cluster: Dict[int, List[str]] = {}
    shuffled_clusters = list(available_clusters)
    rng.shuffle(shuffled_clusters)
    for c_idx in shuffled_clusters:
        members = list(clusters_to_cands[c_idx])
        rng.shuffle(members)
        chosen.append(members[0])
        if len(members) > 1:
            remaining_by_cluster[c_idx] = members[1:]

    while len(chosen) < n:
        round_clusters = list(remaining_by_cluster.keys())
        if not round_clusters:
            break
        rng.shuffle(round_clusters)
        for c_idx in round_clusters:
            if len(chosen) >= n:
                break
            chosen.append(remaining_by_cluster[c_idx].pop(0))
            if not remaining_by_cluster[c_idx]:
                del remaining_by_cluster[c_idx]

    return chosen


def sample_curriculum_stratified(
    candidate_ids: List[str],
    id_to_cluster: Dict[str, int],
    metadata: Dict[str, Dict[str, Any]],
    n: int,
    rng: random.Random,
    thermo_enriched: bool = False,
) -> List[str]:
    """Sample n exemplars ensuring thermophilic representation and maximum cluster diversity.

    For n <= available clusters (81), strictly 1 exemplar per cluster (identical to Exp 3).
    For n = 128 (> 81 clusters), covers all 81 clusters first (prioritizing thermo members in
    thermo clusters), then fills the remaining (n - 81) slots round-robin across multi-member
    clusters without sequence duplication.
    """
    if n > len(candidate_ids):
        raise ValueError(f"Requested n={n} exemplars, but pool only has {len(candidate_ids)} sequences.")

    clusters_to_cands: Dict[int, List[str]] = {}
    for cid_str in candidate_ids:
        c_idx = id_to_cluster[cid_str]
        clusters_to_cands.setdefault(c_idx, []).append(cid_str)

    thermo_cluster_ids = []
    other_cluster_ids = []
    for c_idx, members in clusters_to_cands.items():
        if any(metadata[m].get("thermal_class") == "thermo" for m in members):
            thermo_cluster_ids.append(c_idx)
        else:
            other_cluster_ids.append(c_idx)

    total_clusters = len(clusters_to_cands)

    if n <= total_clusters:
        if thermo_enriched:
            n_thermo = min(len(thermo_cluster_ids), n)
        else:
            n_thermo = max(1, min(max(1, n // 4), len(thermo_cluster_ids)))
        n_other = n - n_thermo

        if n_other > len(other_cluster_ids):
            n_other = len(other_cluster_ids)
            n_thermo = min(n - n_other, len(thermo_cluster_ids))

        selected_thermo = rng.sample(thermo_cluster_ids, n_thermo)
        selected_other = rng.sample(other_cluster_ids, n_other)

        chosen_exemplars: List[str] = []
        for c_idx in selected_other:
            cands = [m for m in clusters_to_cands[c_idx] if metadata[m].get("thermal_class") != "thermo"]
            chosen_exemplars.append(rng.choice(cands if cands else clusters_to_cands[c_idx]))

        for c_idx in selected_thermo:
            cands = [m for m in clusters_to_cands[c_idx] if metadata[m].get("thermal_class") == "thermo"]
            chosen_exemplars.append(rng.choice(cands if cands else clusters_to_cands[c_idx]))

        return chosen_exemplars

    # Extended context regime (n > total_clusters, e.g. n=128 > 81 clusters)
    # Pass 1: Take 1 representative from every single 70% cluster (all 81 clusters)
    chosen: List[str] = []
    chosen_set = set()
    remaining_by_cluster: Dict[int, List[str]] = {}

    for c_idx in thermo_cluster_ids:
        members = list(clusters_to_cands[c_idx])
        thermo_m = [m for m in members if metadata[m].get("thermal_class") == "thermo"]
        pick = rng.choice(thermo_m if thermo_m else members)
        chosen.append(pick)
        chosen_set.add(pick)
        rem = [m for m in members if m != pick]
        if rem:
            rng.shuffle(rem)
            remaining_by_cluster[c_idx] = rem

    for c_idx in other_cluster_ids:
        members = list(clusters_to_cands[c_idx])
        non_thermo = [m for m in members if metadata[m].get("thermal_class") != "thermo"]
        pick = rng.choice(non_thermo if non_thermo else members)
        chosen.append(pick)
        chosen_set.add(pick)
        rem = [m for m in members if m != pick]
        if rem:
            rng.shuffle(rem)
            remaining_by_cluster[c_idx] = rem

    # Pass 2: First add any remaining thermo exemplars, then round-robin across clusters
    remaining_thermo_clusters = [
        c_idx for c_idx, rem in remaining_by_cluster.items()
        if any(metadata[m].get("thermal_class") == "thermo" for m in rem)
    ]
    rng.shuffle(remaining_thermo_clusters)
    for c_idx in remaining_thermo_clusters:
        if len(chosen) >= n:
            break
        t_rem = [m for m in remaining_by_cluster[c_idx] if metadata[m].get("thermal_class") == "thermo"]
        for m in t_rem:
            if len(chosen) >= n:
                break
            chosen.append(m)
            chosen_set.add(m)
            remaining_by_cluster[c_idx].remove(m)
        if not remaining_by_cluster[c_idx]:
            del remaining_by_cluster[c_idx]

    while len(chosen) < n and remaining_by_cluster:
        round_clusters = list(remaining_by_cluster.keys())
        rng.shuffle(round_clusters)
        for c_idx in round_clusters:
            if len(chosen) >= n:
                break
            pick = remaining_by_cluster[c_idx].pop(0)
            if pick not in chosen_set:
                chosen.append(pick)
                chosen_set.add(pick)
            if not remaining_by_cluster[c_idx]:
                del remaining_by_cluster[c_idx]

    return chosen


def sort_by_curriculum(
    exemplar_ids: List[str],
    metadata: Dict[str, Dict[str, Any]],
) -> List[str]:
    """Sort exemplars in ascending order of thermostability (T_m, with T_opt fallback)."""
    def get_temp_key(eid: str) -> float:
        info = metadata.get(eid, {})
        tm = info.get("t_m")
        if tm is not None:
            return float(tm)
        t_opt = info.get("t_opt")
        if t_opt is not None:
            return float(t_opt) + 6.0
        return 35.0

    return sorted(exemplar_ids, key=get_temp_key)


def build_stratified_prompt_cell(
    cell_name: str,
    family_label: str,
    n_examples: int,
    k_draws: int,
    mode: str,
    candidate_pool_ids: List[str],
    id_to_cluster: Dict[str, int],
    metadata: Dict[str, Dict[str, Any]],
    dna_of: Dict[str, str],
    base_seed: int = 1337,
    spacer: str = SPACER,
) -> Dict[str, Any]:
    """Construct an experimental prompt cell containing K independent draws."""
    available_clusters = len(set(id_to_cluster[eid] for eid in candidate_pool_ids))
    draws = []

    for p in range(k_draws):
        rng = random.Random(base_seed + p * 1000 + n_examples)

        if mode == "curriculum":
            selected_ids = sample_curriculum_stratified(
                candidate_ids=candidate_pool_ids,
                id_to_cluster=id_to_cluster,
                metadata=metadata,
                n=n_examples,
                rng=rng,
                thermo_enriched=False,
            )
        elif mode == "thermo_enriched":
            selected_ids = sample_curriculum_stratified(
                candidate_ids=candidate_pool_ids,
                id_to_cluster=id_to_cluster,
                metadata=metadata,
                n=n_examples,
                rng=rng,
                thermo_enriched=True,
            )
        elif mode == "uniform_random":
            selected_ids = rng.sample(candidate_pool_ids, min(n_examples, len(candidate_pool_ids)))
        else:
            selected_ids = sample_cluster_balanced(
                candidate_ids=candidate_pool_ids,
                id_to_cluster=id_to_cluster,
                n=n_examples,
                rng=rng,
            )

        if mode in ("curriculum", "thermo", "ascending", "thermo_enriched"):
            selected_ids = sort_by_curriculum(selected_ids, metadata)

        dna_seqs = [dna_of[eid] for eid in selected_ids]
        prompt = compose_prompt(dna_seqs, spacer=spacer)

        assert prompt.startswith(spacer) and prompt.endswith(spacer), "Prompt spacer boundary error"
        assert prompt.count(spacer) == n_examples + 1, (
            f"Expected {n_examples+1} spacers, found {prompt.count(spacer)}"
        )
        assert len(set(selected_ids)) == n_examples, "Duplicate exemplar sequence detected in draw!"

        chosen_clusters = [id_to_cluster[eid] for eid in selected_ids]
        if mode != "uniform_random" and n_examples <= available_clusters:
            assert len(set(chosen_clusters)) == len(chosen_clusters), "Cluster collision in draw!"

        draws.append({
            "draw_idx": p,
            "seed": base_seed + p * 1000 + n_examples,
            "exemplar_ids": selected_ids,
            "temperatures": [metadata[eid].get("t_m") or metadata[eid].get("t_opt") for eid in selected_ids],
            "cluster_ids": chosen_clusters,
            "unique_clusters": len(set(chosen_clusters)),
            "prompt": prompt,
            "prompt_length_nt": len(prompt),
            "max_exemplar_aa_len": max(metadata[eid]["length_aa"] for eid in selected_ids),
        })

    max_aa = max(d["max_exemplar_aa_len"] for d in draws)
    gen_length = max_aa * 3 + 30

    return {
        "cell_name": cell_name,
        "family": family_label,
        "mode": mode,
        "n_examples": n_examples,
        "k_draws": k_draws,
        "gen_length": gen_length,
        "draws": draws,
    }


def generate_all_prompt_suites(
    metadata: Dict[str, Dict[str, Any]],
    clustering_info: Dict[str, Any],
    dna_of: Dict[str, str],
    k_draws: int = 50,
    base_seed: int = 1337,
    n_curriculum_grid: Optional[List[int]] = None,
    n_thermo_grid: Optional[List[int]] = None,
    n_meso_grid: Optional[List[int]] = None,
) -> Dict[str, Any]:
    """Generate Experiment 4 prompt suites including n=128 curriculum & n=64 composition ablations."""
    id_to_cluster = clustering_info["id_to_cluster"]
    all_pool_ids = list(metadata.keys())

    thermo_ids = [k for k, v in metadata.items() if v["thermal_class"] == "thermo"]
    meso_ids = [k for k, v in metadata.items() if v["thermal_class"] == "meso"]
    general_ids = [k for k, v in metadata.items() if v["thermal_class"] in ("meso", "intermediate")]

    thermo_clusters = len(set(id_to_cluster[k] for k in thermo_ids))
    meso_clusters = len(set(id_to_cluster[k] for k in meso_ids))
    all_clusters = len(set(id_to_cluster[k] for k in all_pool_ids))

    print(f"Available 70% clusters: Total={all_clusters}, Thermo={thermo_clusters}, Meso={meso_clusters}")

    if n_curriculum_grid is None:
        n_curriculum_grid = [n for n in [8, 16, 32, 64, 128] if n <= len(all_pool_ids)]
    if n_thermo_grid is None:
        n_thermo_grid = [n for n in [4, 8, 12, 16] if n <= thermo_clusters]
    if n_meso_grid is None:
        n_meso_grid = [n for n in [4, 8, 16, 32] if n <= meso_clusters]

    suites: Dict[str, Any] = {}

    # 1. Thermo Curriculum Suite (n in {8, 16, 32, 64, 128})
    curriculum_cells = []
    for n in n_curriculum_grid:
        cell = build_stratified_prompt_cell(
            cell_name=f"curriculum_n{n:03d}",
            family_label="petase_curriculum",
            n_examples=n,
            k_draws=k_draws,
            mode="curriculum",
            candidate_pool_ids=all_pool_ids,
            id_to_cluster=id_to_cluster,
            metadata=metadata,
            dna_of=dna_of,
            base_seed=base_seed,
        )
        curriculum_cells.append(cell)
    suites["prompts_thermo_curriculum"] = {
        "suite_name": "prompts_thermo_curriculum",
        "description": "Experiment 4 thermally stratified curriculum suite (n in {8, 16, 32, 64, 128})",
        "cells": curriculum_cells,
    }

    # 2. Prompt-Composition Ablation Suite at n=64 (Random vs Balanced-Unordered vs Thermo-Curriculum vs Thermo-Enriched)
    ablation_specs = [
        ("ablation_uniform_random_n064", "uniform_random", 64),
        ("ablation_balanced_unordered_n064", "balanced_unordered", 64),
        ("ablation_thermo_curriculum_n064", "curriculum", 64),
        ("ablation_thermo_enriched_n064", "thermo_enriched", 64),
    ]
    ablation_cells = []
    for cname, mode_name, n_val in ablation_specs:
        ablation_cells.append(
            build_stratified_prompt_cell(
                cell_name=cname,
                family_label="petase_ablation",
                n_examples=n_val,
                k_draws=k_draws,
                mode=mode_name,
                candidate_pool_ids=all_pool_ids,
                id_to_cluster=id_to_cluster,
                metadata=metadata,
                dna_of=dna_of,
                base_seed=base_seed,
            )
        )
    suites["prompts_ablation_n064"] = {
        "suite_name": "prompts_ablation_n064",
        "description": "Prompt-composition ablation at n=64: uniform_random vs balanced_unordered vs curriculum vs thermo_enriched",
        "cells": ablation_cells,
    }

    # 3. Pure Thermophilic & Pure Mesophilic Suites (matching Exp 3)
    thermo_cells = [
        build_stratified_prompt_cell(
            cell_name=f"thermo_n{n:03d}",
            family_label="petase_thermo",
            n_examples=n,
            k_draws=k_draws,
            mode="thermo",
            candidate_pool_ids=thermo_ids,
            id_to_cluster=id_to_cluster,
            metadata=metadata,
            dna_of=dna_of,
            base_seed=base_seed,
        )
        for n in n_thermo_grid
    ]
    suites["prompts_thermo"] = {
        "suite_name": "prompts_thermo",
        "description": "Pure thermophilic cutinase exemplars (Tm >= 70 C, Topt >= 65 C)",
        "cells": thermo_cells,
    }

    meso_cells = [
        build_stratified_prompt_cell(
            cell_name=f"meso_n{n:03d}",
            family_label="petase_meso",
            n_examples=n,
            k_draws=k_draws,
            mode="meso",
            candidate_pool_ids=meso_ids,
            id_to_cluster=id_to_cluster,
            metadata=metadata,
            dna_of=dna_of,
            base_seed=base_seed,
        )
        for n in n_meso_grid
    ]
    suites["prompts_meso"] = {
        "suite_name": "prompts_meso",
        "description": "Pure mesophilic PETase exemplars (IsPETase scaffold, Tm <= 57 C)",
        "cells": meso_cells,
    }

    # 4. Contrastive Evaluation Suite (paired thermo vs general background for Delta-LL)
    contrastive_pairs = []
    n_contrast = min(thermo_clusters, 8)
    for p in range(min(k_draws, 25)):
        rng_t = random.Random(base_seed + p * 1000 + n_contrast)
        rng_g = random.Random(base_seed + 9999 + p * 1000 + n_contrast)

        t_ids = sample_cluster_balanced(thermo_ids, id_to_cluster, n_contrast, rng_t)
        t_ids = sort_by_curriculum(t_ids, metadata)
        g_ids = sample_cluster_balanced(general_ids, id_to_cluster, n_contrast, rng_g)

        contrastive_pairs.append({
            "pair_idx": p,
            "n_examples": n_contrast,
            "thermo_exemplars": t_ids,
            "thermo_prompt": compose_prompt([dna_of[i] for i in t_ids]),
            "general_exemplars": g_ids,
            "general_prompt": compose_prompt([dna_of[i] for i in g_ids]),
        })
    suites["prompts_contrastive"] = {
        "suite_name": "prompts_contrastive",
        "description": "Paired thermophilic vs general background prompts for delta-LL reranking",
        "n_examples": n_contrast,
        "pairs": contrastive_pairs,
    }

    return suites
