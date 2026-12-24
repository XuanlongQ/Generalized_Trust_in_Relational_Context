"""
Appendix F (R1): Node-Label Permutation Test for Structural Stability (H1)

QAP-style node-label permutation. Tests whether the *correct* alignment of
trust targets produces higher structural similarity than expected under random
target alignment. Unit of inference is the aggregate statistic (mean Pearson r
across the 41 within-country W6-W7 comparisons for temporal persistence, and
across all unique country pairs within each wave for cross-country similarity),
NOT individual edges or country pairs.

Primary analysis: GT node held fixed (it is a binary indicator differing from
the six target-specific indicators in referential specificity and response
format); the other six target-specific node labels are independently permuted
within each network. Robustness check: all seven node labels permuted.

Self-contained: reads country_edge_weights_weighted.csv and writes
TableF1/F2 CSVs, FigureF1 (pdf+png), and appendixF_summary.txt.
"""
import os
import numpy as np
import pandas as pd
from itertools import combinations
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

try:
    from statsmodels.stats.multitest import multipletests
    HAVE_SM = True
except Exception:
    HAVE_SM = False

# ----------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------
from paths import DERIVED, FIGURES, TABLES
BASE = str(DERIVED)
CSV = str(DERIVED / "country_edge_weights_weighted.csv")
TBL = str(TABLES)
FIG = str(FIGURES)
OD = str(TABLES)

SEED = 20260830
B = 10000

# Canonical node order (matches the CSV's upper-triangular edge ordering).
NODES = ['GT', 'Family', 'Neighborhood', 'Know', 'Stranger',
         'OtherReligion', 'OtherNationality']
N = len(NODES)  # 7
GT_IDX = 0      # GT is node 1 (index 0); held fixed in primary analysis

# ----------------------------------------------------------------------
# Load data and build 7x7 symmetric matrices
# ----------------------------------------------------------------------
ed = pd.read_csv(CSV)
edges_csv = list(ed.edge.unique())   # 21 edges, upper-tri row-major order
countries = list(ed.country.unique())
assert len(countries) == 41
assert len(edges_csv) == 21

# Map each node pair (i<j) to the edge label string "NameA-NameB".
# CSV labels use the node names in the canonical order above.
def edge_label(i, j):
    return f'{NODES[i]}-{NODES[j]}'

# Build (i,j) -> label map and verify it reproduces the CSV edge order.
triu_idx = list(zip(*np.triu_indices(N, k=1)))
expected_order = [edge_label(i, j) for (i, j) in triu_idx]
if expected_order != edges_csv:
    # Diagnose mismatch for the user rather than silently failing.
    raise RuntimeError(
        "Node order does not reproduce the CSV edge ordering.\n"
        f"  expected: {expected_order}\n  csv:      {edges_csv}"
    )

# Precompute label -> (i,j) for fast matrix fill.
label_to_ij = {edge_label(i, j): (i, j) for (i, j) in triu_idx}


def build_matrix(country, wave):
    """Return a 7x7 symmetric matrix (diag=0) for a country/wave."""
    sub = ed[ed.country == country].set_index('edge')
    M = np.zeros((N, N), dtype=float)
    for lab, (i, j) in label_to_ij.items():
        val = float(sub.at[lab, wave])
        M[i, j] = val
        M[j, i] = val
    return M


# networks[wave] -> array of shape (C, 7, 7)
networks = {
    'wvs6': np.stack([build_matrix(c, 'wvs6') for c in countries]),
    'wvs7': np.stack([build_matrix(c, 'wvs7') for c in countries]),
}
C = len(countries)

# Round-trip consistency check: upper.tri of reconstructed matrix must equal
# the original 21-vector in CSV order.
_iu = np.triu_indices(N, k=1)
for c_idx, c in enumerate(countries):
    sub = ed[ed.country == c].set_index('edge')
    orig = np.array([float(sub.at[e, 'wvs6']) for e in edges_csv])
    rec = networks['wvs6'][c_idx][_iu]
    assert np.allclose(orig, rec), f"reconstruction mismatch for {c}"
print(f"[check] node-order reconstruction consistent for all {C} countries.")

# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
_iu7 = np.triu_indices(N, k=1)            # 21 edge indices (tuple of arrays)


def edge_vector(M):
    """21-edge vector = upper triangle of the 7x7 matrix."""
    return M[_iu7]


def edge_vectors(stack):
    """Return (C, 21) array of upper-triangular edge vectors for a (C,7,7) stack."""
    return stack[:, _iu7[0], _iu7[1]]


def mean_row_corr(A, B):
    """Mean Pearson r across the C rows of two (C,7,7) matrix stacks,
    correlating each country's 21-edge vector in A with that in B."""
    Av = edge_vectors(A)   # (C, 21)
    Bv = edge_vectors(B)   # (C, 21)
    Ac = Av - Av.mean(axis=1, keepdims=True)
    Bc = Bv - Bv.mean(axis=1, keepdims=True)
    num = (Ac * Bc).sum(axis=1)
    den = np.sqrt((Ac ** 2).sum(axis=1) * (Bc ** 2).sum(axis=1))
    den[den == 0] = np.nan
    return np.nanmean(num / den)


def mean_pairwise_corr(A):
    """Mean Pearson r across all C(C,2) country pairs within one (C,7,7)
    stack, correlating 21-edge vectors."""
    Av = edge_vectors(A)   # (C, 21)
    Ac = Av - Av.mean(axis=1, keepdims=True)
    An = Ac / np.sqrt((Ac ** 2).sum(axis=1, keepdims=True))
    An = np.where(np.isfinite(An), An, 0.0)
    R = An @ An.T                      # (C, C) correlation matrix
    iu = np.triu_indices(C, k=1)
    return np.nanmean(R[iu])


# ----------------------------------------------------------------------
# Observed statistics
# ----------------------------------------------------------------------
T_temporal_obs = mean_row_corr(networks['wvs6'], networks['wvs7'])
T_W6_obs = mean_pairwise_corr(networks['wvs6'])
T_W7_obs = mean_pairwise_corr(networks['wvs7'])
print(f"[obs] temporal={T_temporal_obs:.4f}  W6={T_W6_obs:.4f}  W7={T_W7_obs:.4f}")


# ----------------------------------------------------------------------
# Node-label permutation
# ----------------------------------------------------------------------
def permute_stack(stack, rng, fix_gt=True):
    """Independently permute node labels within each country's matrix.
    stack: (C,7,7). fix_gt=True keeps GT (index 0) fixed and permutes nodes
    1..6; fix_gt=False permutes all 7 nodes. Returns a new (C,7,7) array."""
    out = np.empty_like(stack)
    for c in range(C):
        if fix_gt:
            p = np.concatenate(([GT_IDX], rng.permutation(np.arange(1, N))))
        else:
            p = rng.permutation(N)
        out[c] = stack[c][np.ix_(p, p)]
    return out


def run_null(fix_gt, rng):
    """Run B permutations for one scheme. Returns dict of null arrays."""
    null_temporal = np.empty(B)
    null_W6 = np.empty(B)
    null_W7 = np.empty(B)
    for i in range(B):
        # Temporal: W6 fixed, each country's W7 independently node-permuted.
        W7p = permute_stack(networks['wvs7'], rng, fix_gt=fix_gt)
        null_temporal[i] = mean_row_corr(networks['wvs6'], W7p)
        # Cross-country: each country's matrix independently node-permuted.
        W6p = permute_stack(networks['wvs6'], rng, fix_gt=fix_gt)
        null_W6[i] = mean_pairwise_corr(W6p)
        W7p2 = permute_stack(networks['wvs7'], rng, fix_gt=fix_gt)
        null_W7[i] = mean_pairwise_corr(W7p2)
        if (i + 1) % 1000 == 0:
            print(f"  [{('GT-fixed' if fix_gt else 'all-7')}] rep {i+1}/{B}")
    return {'temporal': null_temporal, 'W6': null_W6, 'W7': null_W7}


def perm_p(null, obs):
    """One-sided (greater) plus-one corrected p-value."""
    return (1 + int(np.sum(null >= obs))) / (len(null) + 1)


def holm(ps):
    if HAVE_SM:
        _, holt, _, _ = multipletests(ps, method='holm')
        return list(holt)
    # Manual Holm fallback.
    ps = np.asarray(ps, dtype=float)
    m = len(ps)
    order = np.argsort(ps)
    h = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        adj = (m - rank) * ps[idx]
        running = max(running, adj)   # enforce monotonicity
        h[idx] = min(running, 1.0)
    return list(h)


def summarize(obs, null):
    return {
        'Observed mean r': obs,
        'Permutation mean': np.mean(null),
        'Null SD': np.std(null, ddof=1),
        '95% null interval': f"[{np.quantile(null, .025):.3f}, {np.quantile(null, .975):.3f}]",
        'p (raw)': perm_p(null, obs),
    }


print("\n[primary] GT-fixed, permuting 6 target-specific nodes...")
rng = np.random.default_rng(SEED)
primary = run_null(fix_gt=True, rng=rng)

print("\n[robustness] permuting all 7 nodes...")
rng2 = np.random.default_rng(SEED + 1)
robust = run_null(fix_gt=False, rng=rng2)


def build_table(nulls, obs_vals):
    tests = ['Within-country (W6-W7)', 'Cross-country (W6)', 'Cross-country (W7)']
    keys = ['temporal', 'W6', 'W7']
    raw_p = [perm_p(nulls[k], obs_vals[k]) for k in keys]
    holm_p = holm(raw_p)
    rows = []
    for t, k in zip(tests, keys):
        s = summarize(obs_vals[k], nulls[k])
        rows.append({
            'Comparison': t,
            'Observed mean r': round(s['Observed mean r'], 2),
            'Permutation mean': round(s['Permutation mean'], 3),
            'Null SD': round(s['Null SD'], 3),
            '95% null interval': s['95% null interval'],
            'p (raw)': s['p (raw)'],
            'p (Holm)': holm_p[keys.index(k)],
        })
    return pd.DataFrame(rows), raw_p, holm_p


obs_vals = {'temporal': T_temporal_obs, 'W6': T_W6_obs, 'W7': T_W7_obs}

tbl1, raw1, holm1 = build_table(primary, obs_vals)
tbl2, raw2, holm2 = build_table(robust, obs_vals)


def fmt_p(p):
    return '< 0.001' if p < 0.001 else f'{p:.3f}'


for df in (tbl1, tbl2):
    df['p (raw)'] = df['p (raw)'].map(fmt_p)
    df['p (Holm)'] = df['p (Holm)'].map(fmt_p)

tbl1.to_csv(f'{TBL}/TableF1_node_label_permutation_primary.csv', index=False)
tbl2.to_csv(f'{TBL}/TableF2_node_label_permutation_robustness.csv', index=False)
print("\nTableF1 (primary):\n", tbl1.to_string(index=False))
print("\nTableF2 (robustness):\n", tbl2.to_string(index=False))

# ----------------------------------------------------------------------
# FigureF1: null distributions (primary), observed marked
# ----------------------------------------------------------------------
panels = [
    ('Within-country (W6-W7)', primary['temporal'], T_temporal_obs),
    ('Cross-country (W6)', primary['W6'], T_W6_obs),
    ('Cross-country (W7)', primary['W7'], T_W7_obs),
]
fig, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, (title, null, obs) in zip(axes, panels):
    ax.hist(null, bins=40, color='#5B8DB8', alpha=0.75, edgecolor='white')
    ax.axvline(obs, color='#C0392B', linestyle='--', linewidth=2,
               label=f'Observed = {obs:.2f}')
    ax.axvline(0, color='gray', linestyle='-', linewidth=0.5)
    ax.set_title(title, fontweight='bold')
    ax.set_xlabel('Permutation mean r')
    ax.set_ylabel('Frequency')
    ax.legend(loc='upper left')
fig.suptitle('Figure F1. Node-Label Permutation Null Distributions (GT-fixed)',
             fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(f'{FIG}/FigureF1.pdf', dpi=300, bbox_inches='tight')
plt.savefig(f'{FIG}/FigureF1.png', dpi=300, bbox_inches='tight')
plt.close()
print(f"\nSaved FigureF1.")

# ----------------------------------------------------------------------
# Summary text
# ----------------------------------------------------------------------
with open(f'{OD}/appendixF_summary.txt', 'w') as f:
    f.write("Appendix F (R1): Node-Label Permutation Test for H1\n")
    f.write("=" * 60 + "\n\n")
    f.write(f"Nodes (canonical order): {NODES}\n")
    f.write(f"Countries: {C} | Edges: 21 | Permutations: {B} | Seed: {SEED}\n")
    f.write(f"Observed -> temporal={T_temporal_obs:.4f}  W6={T_W6_obs:.4f}  W7={T_W7_obs:.4f}\n\n")
    f.write("--- Primary (GT fixed, permute 6 target nodes) ---\n")
    f.write(tbl1.to_string(index=False) + "\n\n")
    f.write("--- Robustness (permute all 7 nodes) ---\n")
    f.write(tbl2.to_string(index=False) + "\n\n")
    f.write("Inference unit = aggregate statistic (mean r over 41 within-country\n")
    f.write("comparisons, or over all 820 country pairs within a wave). Country\n")
    f.write("pairs are NOT treated as independent; their dependency is preserved\n")
    f.write("inside the aggregate statistic recomputed each permutation.\n")
print(f"\nSaved appendixF_summary.txt")
print("\n=== Appendix F complete ===")
