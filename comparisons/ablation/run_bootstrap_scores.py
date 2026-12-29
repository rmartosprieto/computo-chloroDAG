#!/usr/bin/env python3
"""
Bootstrap of the Bayesian scores of the causal-chronology models.

Reviewer request (first report): report error bars / box or violin plots instead
of single-value bar charts for the score comparison.

Method
------
The structures (the four causal chronologies and the reference chronology) and
the imputed working dataset are held fixed; the reads are resampled with
replacement (B resamples), and every model is re-scored on each resample, on the
same common node set used in the manuscript (cf. `rem-scoring`).

For every resample we also record the difference

    delta = BIC(model) - BIC(reference)

which is the quantity the comparison of the manuscript is about: it is positive
when the causal model fits better than the reference. Reporting the bootstrap
distribution of `delta` is more informative than two independent distributions
of scores, because the same reads are used for both terms (paired resampling).

What this does and does not measure
-----------------------------------
This quantifies the *sampling* uncertainty of the scores, i.e. how much they
would vary had we sequenced another sample of reads of the same size. It does
NOT propagate the uncertainty of the causal discovery step nor that of the
imputation: the graphs and the completed dataset are taken as given. A fuller
assessment would relearn the graph on every resample, which requires the causal
discovery stack (not a render dependency of this repository).

Standard library only (no pandas, no pgmpy), like the other scripts here.

Run:  python3 comparisons/ablation/run_bootstrap_scores.py [B] [seed]
      (defaults: B = 500, seed = 20261221)
"""
from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_ablation as ra  # noqa: E402
import run_scores as rs  # noqa: E402
import run_scores_imputed as rsi  # noqa: E402

OUT = ra.OUT


def quantile(sorted_values, q):
    """Empirical quantile of an already sorted list (linear interpolation)."""
    if not sorted_values:
        return float("nan")
    if len(sorted_values) == 1:
        return sorted_values[0]
    pos = q * (len(sorted_values) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(sorted_values) - 1)
    frac = pos - lo
    return sorted_values[lo] * (1 - frac) + sorted_values[hi] * frac


def models_of(gene, suffix, key, nodes):
    """The four causal chronologies plus the reference, on the common node set."""
    models = {}
    for method in ra.METHODS:
        _, edges = ra.read_adj(ra.CI / f"chron_AdjMatrix_{method}_{gene}{suffix}.csv")
        models[method] = ra.restrict(set(nodes), edges)
    _, ref_edges = ra.read_adj(ra.REF_DIR / ra.REFERENCE_FILE[key])
    models["Reference"] = ra.restrict(set(nodes), ref_edges)
    return models


def main():
    B = int(sys.argv[1]) if len(sys.argv) > 1 else 500
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261221

    draws = []    # one row per (dataset, model, replicate): for the violins
    summary = []  # one row per (dataset, model): point estimate and interval

    for gene, suffix, key in ra.DATASETS:
        nodes, data = rsi.load_imputed(key)
        nodes = list(nodes)
        models = models_of(gene, suffix, key, nodes)

        # scores on the full sample: these reproduce Tables_Scoring/*
        full = {}
        for name, edges in models.items():
            logL, _, bic = rs.count_bic(data, nodes, edges)
            full[name] = (bic, logL)

        boot = {name: {"BIC": [], "logL": []} for name in models}
        rng = random.Random(seed)
        n = len(data)
        for b in range(B):
            idx = [rng.randrange(n) for _ in range(n)]
            resample = [data[i] for i in idx]
            for name, edges in models.items():
                logL, _, bic = rs.count_bic(resample, nodes, edges)
                boot[name]["BIC"].append(bic)
                boot[name]["logL"].append(logL)
            for name in models:
                draws.append(dict(
                    dataset=key, model=name, replicate=b,
                    BIC=round(boot[name]["BIC"][-1], 3),
                    logL=round(boot[name]["logL"][-1], 3),
                    delta_BIC=round(boot[name]["BIC"][-1]
                                    - boot["Reference"]["BIC"][-1], 3),
                    delta_logL=round(boot[name]["logL"][-1]
                                     - boot["Reference"]["logL"][-1], 3)))

        for name in models:
            row = dict(dataset=key, model=name, n_reads=n, B=B,
                       n_edges=len(models[name]))
            for metric in ("BIC", "logL"):
                values = sorted(boot[name][metric])
                deltas = sorted(v - r for v, r in
                                zip(boot[name][metric], boot["Reference"][metric]))
                point = full[name][0 if metric == "BIC" else 1]
                ref_point = full["Reference"][0 if metric == "BIC" else 1]
                row[metric] = round(point, 3)
                row[f"{metric}_lo"] = round(quantile(values, 0.025), 3)
                row[f"{metric}_hi"] = round(quantile(values, 0.975), 3)
                row[f"delta_{metric}"] = round(point - ref_point, 3)
                row[f"delta_{metric}_lo"] = round(quantile(deltas, 0.025), 3)
                row[f"delta_{metric}_hi"] = round(quantile(deltas, 0.975), 3)
                # share of resamples in which the model beats the reference
                row[f"p_better_{metric}"] = round(
                    sum(1 for d in deltas if d > 0) / len(deltas), 3)
            summary.append(row)
            print(f"{key:16s} {name:9s} BIC={row['BIC']:11.1f} "
                  f"dBIC={row['delta_BIC']:8.1f} "
                  f"[{row['delta_BIC_lo']:8.1f}, {row['delta_BIC_hi']:8.1f}] "
                  f"P(better)={row['p_better_BIC']:.3f}")

    with open(OUT / "bootstrap_scores.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(draws[0].keys()))
        w.writeheader()
        w.writerows(draws)
    with open(OUT / "bootstrap_scores_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()))
        w.writeheader()
        w.writerows(summary)
    print(f"\nwrote {OUT / 'bootstrap_scores.csv'} ({len(draws)} rows)")
    print(f"wrote {OUT / 'bootstrap_scores_summary.csv'} ({len(summary)} rows)")


if __name__ == "__main__":
    main()
