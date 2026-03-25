#!/usr/bin/env python3
"""
SNV Panel Validation Script for 18-SNV Prediction Model
========================================================
Task 7: Address overfitting concerns for the 18-SNV balanced panel model.

Performs:
  1. Permutation test (1000 permutations) — tests whether observed AUC
     significantly exceeds chance.
  2. Repeated stratified 10-fold CV (100 repeats) — robust estimate of
     generalisation performance with uncertainty.
  3. Leave-One-Out CV (LOOCV) — nearly unbiased estimate for small n.

Model: Random Forest (n_estimators=500, max_depth=3) chosen to limit
       complexity given n=37, p=18.

CRASH FIX HISTORY:
  v1 (2026-02-19 attempt 1): Original — nested parallelism fork-bomb.
  v2 (2026-02-19 attempt 2): Set spawn + reduced n_jobs=4. Still crashed
     because sklearn/loky ignores multiprocessing.set_start_method.
  v3 (2026-02-19 attempt 3): Same as v2, still crashed.
  v4 (2026-02-19 CURRENT): Complete rewrite — ALL parallelism eliminated:
     - Environment variables lock ALL BLAS/OpenMP threads to 1 BEFORE imports
     - n_jobs=1 everywhere (no loky/multiprocessing involved at all)
     - Manual permutation loop replaces sklearn's permutation_test_score
     - Checkpoint saves every 100 permutations (resumable on crash)
     - Dry-run mode (10 perms) to verify stability before full run
     - Memory monitoring via resource module
"""

# ╔══════════════════════════════════════════════════════════════════════════╗
# ║  CRITICAL: Thread/process safety for Apple Silicon (M4 Max)            ║
# ║  These MUST be set BEFORE importing numpy/scipy/sklearn.               ║
# ╚══════════════════════════════════════════════════════════════════════════╝
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
# Constrain loky to single process
os.environ["LOKY_MAX_CPU_COUNT"] = "1"

import sys
import gc
import time
import json
import argparse
import resource
import warnings

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import (
    LeaveOneOut,
    RepeatedStratifiedKFold,
    StratifiedKFold,
    cross_val_score,
)
from sklearn.metrics import roc_auc_score
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore", category=UserWarning)

# ── Paths ────────────────────────────────────────────────────────────────
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MATRIX_PATH = os.path.join(BASE, "T1_snv_binary_matrix.csv")
PANEL_PATH = os.path.join(BASE, "T1_BALANCED_PANEL.csv")
RESULTS_DIR = os.path.join(BASE, "results")
FIGURES_DIR = os.path.join(BASE, "figures")
CHECKPOINT_PATH = os.path.join(RESULTS_DIR, "_permutation_checkpoint.json")
os.makedirs(RESULTS_DIR, exist_ok=True)
os.makedirs(FIGURES_DIR, exist_ok=True)

RANDOM_STATE = 42


# ── Helpers ──────────────────────────────────────────────────────────────
def get_memory_mb():
    """Current process RSS in MB (macOS/Linux)."""
    usage = resource.getrusage(resource.RUSAGE_SELF)
    # ru_maxrss is in bytes on macOS, KB on Linux
    if sys.platform == "darwin":
        return usage.ru_maxrss / (1024 * 1024)
    return usage.ru_maxrss / 1024


def print_mem(label=""):
    """Print current memory usage."""
    mb = get_memory_mb()
    print(f"  [MEM] {label}: {mb:.1f} MB peak RSS")


def make_model():
    """Create a constrained RF — fully serial, no parallelism."""
    return RandomForestClassifier(
        n_estimators=500,
        max_depth=3,
        min_samples_leaf=3,
        max_features="sqrt",
        class_weight="balanced",
        random_state=RANDOM_STATE,
        n_jobs=1,  # CRITICAL: must be 1
    )


def manual_cv_auc(model_fn, X, y, cv_splitter):
    """
    Compute mean AUC across CV folds — fully serial, no joblib.
    Returns mean AUC across folds.
    """
    aucs = []
    for train_idx, test_idx in cv_splitter.split(X, y):
        m = model_fn()
        m.fit(X[train_idx], y[train_idx])
        y_prob = m.predict_proba(X[test_idx])[:, 1]
        try:
            auc = roc_auc_score(y[test_idx], y_prob)
            aucs.append(auc)
        except ValueError:
            # Single-class fold (can happen with small n) — skip
            pass
    return np.mean(aucs) if aucs else 0.5


def save_checkpoint(perm_scores_so_far, observed_auc, completed):
    """Save permutation progress to disk for crash recovery."""
    data = {
        "perm_scores": [float(s) for s in perm_scores_so_far],
        "observed_auc": float(observed_auc),
        "completed": completed,
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    with open(CHECKPOINT_PATH, "w") as f:
        json.dump(data, f)


def load_checkpoint():
    """Load checkpoint if it exists. Returns (perm_scores, completed) or None."""
    if os.path.exists(CHECKPOINT_PATH):
        with open(CHECKPOINT_PATH) as f:
            data = json.load(f)
        print(f"  Found checkpoint: {data['completed']} permutations completed "
              f"at {data['timestamp']}")
        return data["perm_scores"], data["completed"]
    return None, 0


# ── CLI arguments ────────────────────────────────────────────────────────
parser = argparse.ArgumentParser(description="18-SNV panel validation")
parser.add_argument(
    "--dry-run",
    action="store_true",
    help="Run only 10 permutations to verify stability before full run",
)
parser.add_argument(
    "--resume",
    action="store_true",
    help="Resume from checkpoint if previous run was interrupted",
)
parser.add_argument(
    "--n-permutations",
    type=int,
    default=1000,
    help="Number of permutations (default: 1000)",
)
args = parser.parse_args()

N_PERMUTATIONS = 10 if args.dry_run else args.n_permutations

print("=" * 60)
print("18-SNV Panel Validation — SAFE MODE (fully serial)")
print("=" * 60)
print(f"  Platform:       {sys.platform} / {os.uname().machine}")
print(f"  Python:         {sys.version.split()[0]}")
print(f"  Mode:           {'DRY RUN (10 perms)' if args.dry_run else f'FULL ({N_PERMUTATIONS} perms)'}")
print(f"  Resume:         {args.resume}")
print(f"  OMP_NUM_THREADS={os.environ.get('OMP_NUM_THREADS')}")
print(f"  OPENBLAS_NUM_THREADS={os.environ.get('OPENBLAS_NUM_THREADS')}")
print()

# ── 1. Load data ─────────────────────────────────────────────────────────
print("Loading data...")
panel = pd.read_csv(PANEL_PATH)
snv_ids = panel["snv_id"].tolist()

# Only read the columns we need (sample_id + outcome + 18 SNVs)
usecols = ["sample_id", "outcome"] + snv_ids
matrix = pd.read_csv(MATRIX_PATH, usecols=usecols)

missing = [s for s in snv_ids if s not in matrix.columns]
if missing:
    print(f"  ERROR: Missing SNVs in matrix: {missing}")
    sys.exit(1)

X = matrix[snv_ids].values.copy()
y = matrix["outcome"].values.copy()
n_samples, n_features = X.shape
print(f"  Samples: {n_samples}  (outcome=1: {int(y.sum())}, outcome=0: {int((1-y).sum())})")
print(f"  Features (SNVs): {n_features}")

# Free the DataFrame
del matrix, panel
gc.collect()
print_mem("after data load")

# ── 2. Full-data AUC (resubstitution, for reference only) ───────────────
print("\n── Full-data (resubstitution) AUC ──")
model_full = make_model()
model_full.fit(X, y)
y_prob_full = model_full.predict_proba(X)[:, 1]
auc_full = roc_auc_score(y, y_prob_full)
print(f"  Resubstitution AUC: {auc_full:.4f}")
print_mem("after resubstitution")

# ── 3. Permutation test — MANUAL SERIAL LOOP ────────────────────────────
# This replaces sklearn's permutation_test_score which uses joblib/loky
# and caused system crashes on Apple Silicon.
print(f"\n── Permutation test ({N_PERMUTATIONS} permutations, 10-fold CV) ──")
print("  Running fully serial — no multiprocessing, no thread spawning.")

cv_splitter = StratifiedKFold(n_splits=10, shuffle=True, random_state=RANDOM_STATE)

# Step 3a: Observed AUC (true labels)
print("  Computing observed CV AUC...")
score_observed = manual_cv_auc(make_model, X, y, cv_splitter)
print(f"  Observed CV AUC: {score_observed:.4f}")

# Step 3b: Check for checkpoint (resume support)
perm_scores = []
start_from = 0
if args.resume:
    loaded_scores, loaded_count = load_checkpoint()
    if loaded_scores is not None and loaded_count > 0:
        perm_scores = loaded_scores
        start_from = loaded_count
        print(f"  Resuming from permutation {start_from + 1}")

# Step 3c: Permutation loop
rng = np.random.RandomState(RANDOM_STATE)
# Advance RNG state to match checkpoint position
for _ in range(start_from):
    rng.permutation(n_samples)

t_start = time.time()
checkpoint_interval = 100  # save every 100 permutations
progress_interval = 50     # print progress every 50

for i in range(start_from, N_PERMUTATIONS):
    # Permute outcome labels
    y_perm = y[rng.permutation(n_samples)]

    # Compute CV AUC with permuted labels
    auc_perm = manual_cv_auc(make_model, X, y_perm, cv_splitter)
    perm_scores.append(auc_perm)

    # Progress reporting
    done = i + 1
    if done % progress_interval == 0 or done == N_PERMUTATIONS:
        elapsed = time.time() - t_start
        rate = (done - start_from) / elapsed if elapsed > 0 else 0
        eta = (N_PERMUTATIONS - done) / rate if rate > 0 else 0
        print(f"  [{done}/{N_PERMUTATIONS}] "
              f"elapsed={elapsed:.0f}s  rate={rate:.1f}/s  ETA={eta:.0f}s  "
              f"perm_mean={np.mean(perm_scores):.3f}")

    # Checkpoint
    if done % checkpoint_interval == 0:
        save_checkpoint(perm_scores, score_observed, done)

# Final checkpoint
save_checkpoint(perm_scores, score_observed, N_PERMUTATIONS)

perm_scores = np.array(perm_scores)
p_value = (np.sum(perm_scores >= score_observed) + 1) / (N_PERMUTATIONS + 1)

print(f"\n  Observed CV AUC:       {score_observed:.4f}")
print(f"  Permutation mean AUC:  {perm_scores.mean():.4f} ± {perm_scores.std():.4f}")
print(f"  Permutation p-value:   {p_value:.4f}")
print_mem("after permutation test")

# ── 4. Repeated 10-fold CV (100 repeats) — serial ───────────────────────
print("\n── Repeated 10-fold CV (100 repeats) ──")
print("  Running fully serial...")
rcv = RepeatedStratifiedKFold(
    n_splits=10, n_repeats=100, random_state=RANDOM_STATE
)
# Use sklearn's cross_val_score with n_jobs=1 (safe, no parallelism)
rcv_scores = cross_val_score(
    make_model(), X, y, cv=rcv, scoring="roc_auc", n_jobs=1
)
rcv_mean = rcv_scores.mean()
rcv_sd = rcv_scores.std()
rcv_median = np.median(rcv_scores)
rcv_ci_lower = np.percentile(rcv_scores, 2.5)
rcv_ci_upper = np.percentile(rcv_scores, 97.5)
print(f"  Mean AUC:   {rcv_mean:.4f} ± {rcv_sd:.4f}")
print(f"  Median AUC: {rcv_median:.4f}")
print(f"  95% CI:     [{rcv_ci_lower:.4f}, {rcv_ci_upper:.4f}]")
print_mem("after repeated CV")

# ── 5. Leave-One-Out CV ─────────────────────────────────────────────────
print("\n── Leave-One-Out CV ──")
loo = LeaveOneOut()
y_pred_loo = np.zeros(n_samples)
for train_idx, test_idx in loo.split(X, y):
    m = make_model()
    m.fit(X[train_idx], y[train_idx])
    y_pred_loo[test_idx] = m.predict_proba(X[test_idx])[:, 1]

auc_loo = roc_auc_score(y, y_pred_loo)
print(f"  LOOCV AUC: {auc_loo:.4f}")
print_mem("after LOOCV")

# ── 6. Save results CSV ─────────────────────────────────────────────────
results = pd.DataFrame(
    [
        {
            "method": "resubstitution",
            "auc_mean": round(auc_full, 4),
            "auc_sd": None,
            "auc_median": None,
            "ci_lower_95": None,
            "ci_upper_95": None,
            "p_value": None,
            "n_permutations": None,
            "n_folds": None,
            "n_repeats": None,
        },
        {
            "method": "permutation_test_10foldCV",
            "auc_mean": round(score_observed, 4),
            "auc_sd": None,
            "auc_median": None,
            "ci_lower_95": None,
            "ci_upper_95": None,
            "p_value": round(p_value, 4),
            "n_permutations": N_PERMUTATIONS,
            "n_folds": 10,
            "n_repeats": None,
        },
        {
            "method": "repeated_10fold_CV",
            "auc_mean": round(rcv_mean, 4),
            "auc_sd": round(rcv_sd, 4),
            "auc_median": round(rcv_median, 4),
            "ci_lower_95": round(rcv_ci_lower, 4),
            "ci_upper_95": round(rcv_ci_upper, 4),
            "p_value": None,
            "n_permutations": None,
            "n_folds": 10,
            "n_repeats": 100,
        },
        {
            "method": "LOOCV",
            "auc_mean": round(auc_loo, 4),
            "auc_sd": None,
            "auc_median": None,
            "ci_lower_95": None,
            "ci_upper_95": None,
            "p_value": None,
            "n_permutations": None,
            "n_folds": n_samples,
            "n_repeats": 1,
        },
    ]
)

results_path = os.path.join(RESULTS_DIR, "snv_panel_validation_results.csv")
results.to_csv(results_path, index=False)
print(f"\nResults saved to: {results_path}")

# ── 7. Permutation null distribution plot ────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 4.5))

ax.hist(
    perm_scores,
    bins=40,
    density=True,
    color="#7fb3d8",
    edgecolor="white",
    linewidth=0.5,
    alpha=0.85,
    label="Permutation null",
)
ax.axvline(
    score_observed,
    color="#c0392b",
    linewidth=2,
    linestyle="--",
    label=f"Observed AUC = {score_observed:.3f}",
)

# Shade area >= observed
mask = perm_scores >= score_observed
if mask.any():
    ax.hist(
        perm_scores[mask],
        bins=40,
        density=True,
        color="#e74c3c",
        edgecolor="white",
        linewidth=0.5,
        alpha=0.5,
    )

# Annotation
if p_value < 0.001:
    p_text = "P < 0.001"
else:
    p_text = f"P = {p_value:.3f}"

ax.text(
    0.97,
    0.93,
    f"{p_text}\n"
    f"n = {n_samples} subjects\n"
    f"18-SNV balanced panel\n"
    f"{N_PERMUTATIONS} permutations",
    transform=ax.transAxes,
    fontsize=9,
    verticalalignment="top",
    horizontalalignment="right",
    bbox=dict(boxstyle="round,pad=0.4", facecolor="white", edgecolor="grey", alpha=0.9),
)

ax.set_xlabel("AUC (10-fold CV)", fontsize=11)
ax.set_ylabel("Density", fontsize=11)
ax.set_title("Permutation Test: 18-SNV Panel Prediction Model", fontsize=12, fontweight="bold")
ax.legend(loc="upper left", fontsize=9)
ax.set_xlim(0, 1.05)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

plt.tight_layout()

# Save both PDF and PNG
for ext in ("pdf", "png"):
    fig_path = os.path.join(FIGURES_DIR, f"permutation_null_distribution.{ext}")
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    print(f"Figure saved to: {fig_path}")
plt.close(fig)

# Clean up checkpoint file on successful completion
if os.path.exists(CHECKPOINT_PATH):
    os.remove(CHECKPOINT_PATH)
    print("Checkpoint file removed (run completed successfully).")

# ── 8. Summary ───────────────────────────────────────────────────────────
total_time = time.time() - t_start
print("\n" + "=" * 60)
print("VALIDATION SUMMARY — 18-SNV Balanced Panel")
print("=" * 60)
print(f"  Samples:                {n_samples} (outcome=1: {int(y.sum())}, outcome=0: {int((1-y).sum())})")
print(f"  Features:               {n_features} SNVs")
print(f"  Model:                  Random Forest (max_depth=3, n_estimators=500)")
print(f"  Resubstitution AUC:     {auc_full:.4f}")
print(f"  Permutation test AUC:   {score_observed:.4f}  (P = {p_value:.4f}, {N_PERMUTATIONS} perms)")
print(f"  Repeated 10-fold CV:    {rcv_mean:.4f} ± {rcv_sd:.4f}  (95% CI: [{rcv_ci_lower:.4f}, {rcv_ci_upper:.4f}])")
print(f"  LOOCV AUC:              {auc_loo:.4f}")
print(f"  Overfitting gap:        {auc_full - rcv_mean:.4f} (resubstitution − repeated CV)")
print(f"  Total time:             {total_time:.0f}s")
print(f"  Mode:                   {'DRY RUN' if args.dry_run else 'FULL'}")
print_mem("final")
print("=" * 60)
