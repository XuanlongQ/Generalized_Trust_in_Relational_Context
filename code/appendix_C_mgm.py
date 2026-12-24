"""Appendix C for the author-selected mixed MGM: binary GT and Gaussian
approximations to six ordinal targets. Recompute correspondence, estimator
agreement and GT-fixed permutation tests from the newly estimated signed edges.
"""
import os
import numpy as np
import pandas as pd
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
TBL = str(TABLES)
FIG = str(FIGURES)
OD = str(TABLES)

SEED = 20260913
B = 10000

NODES = ['GT', 'Family', 'Neighborhood', 'Know', 'Stranger',
         'OtherReligion', 'OtherNationality']
N = len(NODES)
GT_IDX = 0

# Chrome (light surface) — validated 2-slot palette: EBICglasso = slot-1 blue,
# MGM = slot-2 orange. Worst adjacent CVD dE 24.7, normal-vision 33.6.
C_EBIC = '#2a78d6'
C_MGM = '#eb6834'
INK = '#0b0b0b'
INK2 = '#52514e'
MUTED = '#898781'
GRID = '#e1e0d9'

# ----------------------------------------------------------------------
# Load edge data and build (C, 7, 7) matrix stacks
# ----------------------------------------------------------------------
def load_stack(path):
    """Read a country_edge_weights csv; return (countries, edges, stack dict)."""
    ed = pd.read_csv(path)
    edges = list(ed.edge.unique())
    countries = list(ed.country.unique())
    assert len(countries) == 41 and len(edges) == 21

    # The CSV edge order is upper-triangular row-major in NODES order
    # (GT-Family, GT-Neighborhood, ..., OtherReligion-OtherNationality).
    triu = list(zip(*np.triu_indices(N, k=1)))
    expected = [f'{NODES[i]}-{NODES[j]}' for i, j in triu]
    if expected != edges:
        raise RuntimeError(f'edge ordering mismatch in {path}')

    def build(country, wave):
        sub = ed[ed.country == country].set_index('edge')
        M = np.zeros((N, N))
        for (i, j), lab in zip(triu, edges):
            M[i, j] = M[j, i] = float(sub.at[lab, wave])
        return M

    stack = {w: np.stack([build(c, w) for c in countries])
             for w in ('wvs6', 'wvs7')}
    return countries, edges, stack


countries, edges, mgm = load_stack(f'{BASE}/country_edge_weights_mgm.csv')
_, _, ebic = load_stack(f'{BASE}/country_edge_weights_weighted.csv')
C = len(countries)

_iu = np.triu_indices(N, k=1)


def edge_vectors(stack):
    """(C, 21) upper-triangular edge vectors from a (C, 7, 7) stack."""
    return stack[:, _iu[0], _iu[1]]


# ----------------------------------------------------------------------
# The three H1 statistics (identical to Appendix F's definitions)
# ----------------------------------------------------------------------
def row_corr_means(A, B):
    """Per-country Pearson r between rows of A and B; then their mean."""
    Av = edge_vectors(A)
    Bv = edge_vectors(B)
    Ac = Av - Av.mean(axis=1, keepdims=True)
    Bc = Bv - Bv.mean(axis=1, keepdims=True)
    num = (Ac * Bc).sum(axis=1)
    den = np.sqrt((Ac ** 2).sum(axis=1) * (Bc ** 2).sum(axis=1))
    den[den == 0] = np.nan
    return num / den


def pairwise_corr_matrix(A):
    """(C, C) Pearson-r matrix between country edge vectors."""
    Av = edge_vectors(A)
    Ac = Av - Av.mean(axis=1, keepdims=True)
    An = Ac / np.sqrt((Ac ** 2).sum(axis=1, keepdims=True))
    An = np.where(np.isfinite(An), An, 0.0)
    return An @ An.T


def observed_stats(stack):
    temporal = row_corr_means(stack['wvs6'], stack['wvs7'])
    R6 = pairwise_corr_matrix(stack['wvs6'])
    R7 = pairwise_corr_matrix(stack['wvs7'])
    iu = np.triu_indices(C, k=1)
    return {
        'temporal': temporal,
        'temporal_mean': np.nanmean(temporal),
        'W6': R6[iu],
        'W6_mean': np.nanmean(R6[iu]),
        'W7': R7[iu],
        'W7_mean': np.nanmean(R7[iu]),
    }


obs = {'mgm': observed_stats(mgm), 'ebic': observed_stats(ebic)}

# ----------------------------------------------------------------------
# Node-label permutation nulls for MGM (mirrors Appendix F, GT fixed)
# ----------------------------------------------------------------------
def permute_stack(stack, rng, fix_gt=True):
    out = np.empty_like(stack)
    for c in range(C):
        if fix_gt:
            p = np.concatenate(([GT_IDX], rng.permutation(np.arange(1, N))))
        else:
            p = rng.permutation(N)
        out[c] = stack[c][np.ix_(p, p)]
    return out


def perm_p(null, obs_val):
    return (1 + int(np.sum(null >= obs_val))) / (len(null) + 1)


def holm(ps):
    if HAVE_SM:
        _, h, _, _ = multipletests(ps, method='holm')
        return list(h)
    ps = np.asarray(ps, dtype=float)
    m = len(ps)
    order = np.argsort(ps)
    h = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * ps[idx])
        h[idx] = min(running, 1.0)
    return list(h)


rng = np.random.default_rng(SEED)
nulls = {'temporal': np.empty(B), 'W6': np.empty(B), 'W7': np.empty(B)}
for i in range(B):
    W7p = permute_stack(mgm['wvs7'], rng, fix_gt=True)
    nulls['temporal'][i] = np.nanmean(row_corr_means(mgm['wvs6'], W7p))
    W6p = permute_stack(mgm['wvs6'], rng, fix_gt=True)
    nulls['W6'][i] = np.nanmean(pairwise_corr_matrix(W6p)[np.triu_indices(C, k=1)])
    W7p2 = permute_stack(mgm['wvs7'], rng, fix_gt=True)
    nulls['W7'][i] = np.nanmean(pairwise_corr_matrix(W7p2)[np.triu_indices(C, k=1)])
    if (i + 1) % 2000 == 0:
        print(f'  permutation rep {i + 1}/{B}')

# ----------------------------------------------------------------------
# TableC1: the three H1 statistics, MGM vs EBICglasso
# ----------------------------------------------------------------------
raw_p = [perm_p(nulls[k], obs['mgm'][f'{k}_mean']) for k in ('temporal', 'W6', 'W7')]
holm_p = holm(raw_p)

rows = []
labels = [('temporal', 'Within-country temporal (W6-W7)', '41 country comparisons'),
          ('W6', 'Cross-country within Wave 6', '820 country pairs'),
          ('W7', 'Cross-country within Wave 7', '820 country pairs')]
for (k, lab, unit), hp in zip(labels, holm_p):
    d_m = obs['mgm'][k]
    d_e = obs['ebic'][k]
    rows.append({
        'Comparison': lab,
        'Unit': unit,
        'MGM mean r': round(obs['mgm'][f'{k}_mean'], 3),
        'MGM SD': round(np.nanstd(d_m, ddof=1), 3),
        'EBICglasso mean r': round(obs['ebic'][f'{k}_mean'], 3),
        'EBICglasso SD': round(np.nanstd(d_e, ddof=1), 3),
        'MGM perm null M': round(np.mean(nulls[k]), 3),
        'MGM perm null SD': round(np.std(nulls[k], ddof=1), 3),
        'MGM p (Holm)': '< 0.001' if hp < 0.001 else f'{hp:.3f}',
    })
tbl1 = pd.DataFrame(rows)
tbl1.to_csv(f'{TBL}/TableC1_structural_correspondence_mgm_vs_ebicglasso.csv', index=False)
print('\nTableC1:\n', tbl1.to_string(index=False))

# ----------------------------------------------------------------------
# TableC2: estimator agreement — what ".88" was, now decomposed
# ----------------------------------------------------------------------
rm = pd.read_csv(f'{BASE}/network_analysis_results_mgm.csv')
re_ = pd.read_csv(f'{BASE}/network_analysis_results_weighted.csv')
mm = rm.merge(re_, on='country', suffixes=('_mgm', '_ebic'))

r_gs6 = np.corrcoef(mm['gt_stranger_wvs6_mgm'], mm['gt_stranger_wvs6_ebic'])[0, 1]
r_gs7 = np.corrcoef(mm['gt_stranger_wvs7_mgm'], mm['gt_stranger_wvs7_ebic'])[0, 1]
r_gsd = np.corrcoef(mm['gt_stranger_diff_mgm'], mm['gt_stranger_diff_ebic'])[0, 1]
r_ss = np.corrcoef(mm['structural_similarity_mgm'], mm['structural_similarity_ebic'])[0, 1]

# Per-country 21-edge-vector correspondence between estimators, per wave.
def cross_method_rowcorr(wave):
    M = edge_vectors(mgm[wave])
    E = edge_vectors(ebic[wave])
    Mc = M - M.mean(axis=1, keepdims=True)
    Ec = E - E.mean(axis=1, keepdims=True)
    num = (Mc * Ec).sum(axis=1)
    den = np.sqrt((Mc ** 2).sum(axis=1) * (Ec ** 2).sum(axis=1))
    return num / den


x6 = cross_method_rowcorr('wvs6')
x7 = cross_method_rowcorr('wvs7')

rows2 = [
    ('GT-Stranger edge weight, Wave 6', 'Country-level r (N=41)', r_gs6),
    ('GT-Stranger edge weight, Wave 7', 'Country-level r (N=41)', r_gs7),
    ('GT-Stranger change (W7-W6)', 'Country-level r (N=41)', r_gsd),
    ('Within-country temporal similarity (W6-W7)', 'Country-level r (N=41)', r_ss),
    ('Full 21-edge network, Wave 6', 'Mean per-country r (41 countries)', x6.mean()),
    ('Full 21-edge network, Wave 7', 'Mean per-country r (41 countries)', x7.mean()),
]
tbl2 = pd.DataFrame(
    [{'Quantity': q, 'Statistic': s, 'MGM vs EBICglasso': round(v, 3)}
     for q, s, v in rows2])
tbl2.to_csv(f'{TBL}/TableC2_estimator_agreement_decomposed.csv', index=False)
print('\nTableC2:\n', tbl2.to_string(index=False))

# Per-country detail table for the temporal statistic under both estimators.
detail = pd.DataFrame({
    'country': mm['country_name_mgm'],
    'temporal_r_mgm': np.round(obs['mgm']['temporal'], 3),
    'temporal_r_ebicglasso': np.round(obs['ebic']['temporal'], 3),
})
detail.to_csv(f'{TBL}/TableC3_temporal_correspondence_by_country.csv', index=False)

# ----------------------------------------------------------------------
# Summary text
# ----------------------------------------------------------------------
with open(f'{OD}/appendixC_correspondence_summary.txt', 'w') as f:
    f.write('Appendix C addendum: structural correspondence, MGM vs EBICglasso\n')
    f.write('=' * 66 + '\n\n')
    f.write(f'Seed {SEED}, {B} permutations (GT fixed).\n\n')
    f.write('--- TableC1: three H1 statistics, per estimator ---\n')
    f.write(tbl1.to_string(index=False) + '\n\n')
    f.write('--- TableC2: estimator agreement (what ".88" referred to) ---\n')
    f.write(tbl2.to_string(index=False) + '\n\n')
    f.write('Raw MGM permutation p-values (pre-Holm): '
            + ', '.join(f'{p:.4f}' for p in raw_p) + '\n')
print('Saved appendixC_correspondence_summary.txt')
print('\n=== Appendix C correspondence analysis complete ===')
