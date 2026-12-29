#!/usr/bin/env python3
"""
Sensitivity of the chronologies to a tolerance on the estimated causal effects.

Reviewer request (second report): the causal relations retained for the
chronology are currently selected on positivity of the estimated effect alone,
"which sounds a bit too permissive"; imposing instead that they exceed a low
tolerance score "induced by, e.g., numerical noise introduced by imputation"
could make the pipeline more robust.

Method
------
Step 2 of the pipeline keeps, for each outcome, the incoming relation with the
largest estimated effect among those with a *strictly positive* effect. Here the
selection rule is replaced by

    keep the strongest incoming relation among those with effect > tau

for a grid of tolerances tau, and the resulting chronology is compared with the
published one (tau = 0).

The tolerance grid includes a *data-driven* value: the largest absolute placebo
effect observed in the refutation analyses of the manuscript
(`Tables_Causal_Inference/Tables_Refutation_Estimates/*`). Under the placebo
refuter the treatment is replaced by an independent variable, so the effects it
produces are an empirical scale for "indistinguishable from noise" on these
data. An edge whose estimated effect is below that value cannot be told apart
from a spurious one.

Standard library only (no pandas, no pgmpy), like the other scripts here.

Run:  python3 comparisons/ablation/run_tolerance.py
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_ablation as ra  # noqa: E402
import run_scores as rs  # noqa: E402
import run_scores_imputed as rsi  # noqa: E402

OUT = ra.OUT
REFUT = ra.CI / "Tables_Refutation_Estimates"

# fixed part of the tolerance grid; the placebo-based value is added per gene
TAU_GRID = [0.0, 0.01, 0.02, 0.05, 0.10]


def placebo_scale(gene, suffix):
    """Largest absolute placebo effect over the four methods for one dataset."""
    worst = 0.0
    for method in ra.METHODS:
        path = REFUT / f"refutation_estimates_{method}_{gene}{suffix}.csv"
        if not path.exists():
            continue
        with open(path) as fh:
            for row in csv.DictReader(fh):
                raw = row.get("Refutation TE_Placebo")
                if raw is None:
                    continue
                text = str(raw).strip()
                if not text or text.upper() == "NA":
                    continue
                match = re.search(r"New effect\s*:\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)",
                                  text, flags=re.IGNORECASE)
                try:
                    value = float(match.group(1)) if match else float(text)
                except (TypeError, ValueError):
                    continue
                worst = max(worst, abs(value))
    return worst


def chronology(relations, tau):
    """Strongest incoming relation per outcome, among those with effect > tau.

    At tau = 0 this is the selection rule of the manuscript (strictly positive
    effects). Ties are broken by cause name, as in `run_ablation.keep_topk`.
    """
    best = {}
    for cause, outcome, effect in relations:
        if effect != effect or effect <= tau:   # NaN or below tolerance
            continue
        current = best.get(outcome)
        if current is None or (effect, cause) > (current[1], current[0]):
            best[outcome] = (cause, effect)
    return {(cause, outcome) for outcome, (cause, effect) in best.items()}


def main():
    rows = []
    for gene, suffix, key in ra.DATASETS:
        nodes, data = rsi.load_imputed(key)
        nodes = list(nodes)
        tau_placebo = placebo_scale(gene, suffix)
        grid = sorted(set(TAU_GRID) | {round(tau_placebo, 6)})
        print(f"\n== {key}  (largest absolute placebo effect: {tau_placebo:.6f})")

        for method in ra.METHODS:
            relations = ra.read_causal_relations(
                ra.CI / f"causal_relations_{method}_{gene}{suffix}.csv")
            _, published = ra.read_adj(
                ra.CI / f"chron_AdjMatrix_{method}_{gene}{suffix}.csv")
            published = ra.restrict(set(nodes), published)

            for tau in grid:
                edges = ra.restrict(set(nodes), chronology(relations, tau))
                logL, _, bic = rs.count_bic(data, nodes, edges)
                dropped = sorted(a + "->" + b for a, b in published - edges)
                rows.append(dict(
                    dataset=key, method=method,
                    tau=tau,
                    is_placebo_scale=int(abs(tau - round(tau_placebo, 6)) < 1e-12
                                         and tau > 0),
                    n_edges=len(edges),
                    n_dropped_vs_published=len(published - edges),
                    same_as_published=int(edges == published),
                    dropped_edges="; ".join(dropped),
                    BIC=round(bic, 3), logL=round(logL, 3)))
                flag = "" if edges == published else "  <-- differs"
                print(f"   {method:8s} tau={tau:<9.6f} edges={len(edges):3d} "
                      f"BIC={bic:11.3f}{flag}")

    with open(OUT / "tolerance_sensitivity.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\nwrote {OUT / 'tolerance_sensitivity.csv'} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
