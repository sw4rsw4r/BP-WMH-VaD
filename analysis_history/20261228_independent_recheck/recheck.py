# -*- coding: utf-8 -*-
"""Independent recheck of the BP -> WMH -> VaD Mendelian randomization analyses.

Estimators were written from the Methods text and the supplement notes only
(multiplicative random-effects IVW, delta-method products, Q / Qhet minimisation,
conditional F, 22-autosome delete-one jackknife with t(21) intervals).

Usage:
    python recheck.py REPO_ROOT [LD_PREFIX] [section,section,...]

REPO_ROOT   repository root that contains analysis_history/
LD_PREFIX   optional PLINK prefix of the 1000 Genomes EUR panel (EUR.bed/.bim/.fam, GRCh37);
            needed only for the stroke models (eTable 9), whose instrument set is re-pruned here.
sections    default: all. marginal, mvmr_DBP, mvmr_SBP, mvmr_both, joint, ukb, s9, mappp, ldsc, gera,
            stroke_AS, stroke_AIS

Outputs (next to this script): computed_<section>.tsv, then recheck_results.tsv, which compares
every computed value with the value printed in the supplement / manuscript.
Keys such as S8B are working labels. etable() converts them to the published table numbers.
"""
import sys, os, re, io, glob, time
import numpy as np
import pandas as pd
from scipy import optimize, stats

"""Independent estimators written from the Methods text and supplement notes."""

T21 = stats.t.ppf(0.975, 21)


def ivw_mre(bx, by, sy):
    """Multiplicative random-effects IVW through the origin (phi floored at 1)."""
    bx, by, sy = map(np.asarray, (bx, by, sy))
    w = 1.0 / sy**2
    b = np.sum(w * bx * by) / np.sum(w * bx * bx)
    q = np.sum(w * (by - b * bx) ** 2)
    n = len(bx)
    phi = max(1.0, q / (n - 1))
    se = np.sqrt(phi / np.sum(w * bx * bx))
    return dict(b=b, se=se, q=q, df=n - 1, pq=stats.chi2.sf(q, n - 1), n=n)


def _sigma(sx, R):
    """Per-variant exposure covariance matrices, shape (n,k,k)."""
    return sx[:, :, None] * R[None, :, :] * sx[:, None, :]


def mv_ivw(X, y, sy):
    w = 1.0 / sy**2
    A = (X * w[:, None]).T @ X
    return np.linalg.solve(A, (X * w[:, None]).T @ y)


def _qfun(beta, X, y, sy, S, cxy, tau2):
    r = y - X @ beta
    v = sy**2 + tau2 + np.einsum("i,nij,j->n", beta, S, beta)
    if cxy is not None:
        v = v - 2.0 * cxy @ beta
    return np.sum(r * r / v)


def _minq(X, y, sy, S, cxy, tau2, start):
    f = lambda b: _qfun(b, X, y, sy, S, cxy, tau2)
    best = None
    for s0 in (start, mv_ivw(X, y, sy)):
        r = optimize.minimize(f, s0, method="BFGS", options=dict(gtol=1e-10, maxiter=2000))
        r2 = optimize.minimize(f, r.x, method="Nelder-Mead",
                               options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000, maxfev=20000))
        if r2.fun < r.fun:
            r = r2
        if best is None or r.fun < best.fun - 1e-12:
            best = r
    return best.x, best.fun


def qfit(X, y, sy, sx, R, cxy=None, het=True, start=None):
    """Q minimisation allowing exposure error; with het=True, additive residual
    variance tau2 is raised until min Q equals n - k (Qhet)."""
    X, y, sy, sx = map(np.asarray, (X, y, sy, sx))
    n, k = X.shape
    S = _sigma(sx, np.asarray(R, float))
    if start is None:
        start = mv_ivw(X, y, sy)
    b0, q0 = _minq(X, y, sy, S, cxy, 0.0, start)
    if (not het) or q0 <= n - k:
        return b0, 0.0, q0
    g = lambda t: _minq(X, y, sy, S, cxy, t, b0)[1] - (n - k)
    hi = np.mean(sy**2)
    while g(hi) > 0:
        hi *= 2
    tau2 = optimize.brentq(g, 0.0, hi, xtol=1e-14, rtol=1e-12)
    b, q = _minq(X, y, sy, S, cxy, tau2, b0)
    return b, tau2, q


def cond_f(X, sx, R):
    """Sanderson-Windmeijer conditional F for each column of X."""
    X, sx, R = np.asarray(X), np.asarray(sx), np.asarray(R, float)
    n, k = X.shape
    out = []
    for j in range(k):
        o = [i for i in range(k) if i != j]
        Xo, xj = X[:, o], X[:, j]
        So = _sigma(sx[:, o], R[np.ix_(o, o)])
        cjo = sx[:, [j]] * sx[:, o] * R[j, o][None, :]

        def f(d):
            r = xj - Xo @ d
            v = sx[:, j] ** 2 + np.einsum("i,nij,j->n", d, So, d) - 2 * cjo @ d
            return np.sum(r * r / v)
        d0 = np.linalg.lstsq(Xo / sx[:, [j]], xj / sx[:, j], rcond=None)[0]
        r = optimize.minimize(f, d0, method="BFGS", options=dict(gtol=1e-10))
        r2 = optimize.minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12, maxiter=20000))
        out.append(min(r.fun, r2.fun) / (n - (k - 1)))
    return out


def jack_se(reps):
    """Delete-one-group jackknife SE; reps has one row per omitted autosome."""
    reps = np.asarray(reps, float)
    g = reps.shape[0]
    return np.sqrt((g - 1) / g * np.sum((reps - reps.mean(0)) ** 2, axis=0))


def ci_t(est, se, df=21):
    t = stats.t.ppf(0.975, df)
    return est - t * se, est + t * se, 2 * stats.t.sf(abs(est / se), df)


def cond_f_ols(X, sx, R, weighted=False):
    """Conditional F as in the MVMR R package: delta from a no-intercept
    least-squares regression of exposure j on the others, then
    Q_j / (n - (k - 1)) with the error variance of the residual."""
    X, sx, R = np.asarray(X), np.asarray(sx), np.asarray(R, float)
    n, k = X.shape
    out = []
    for j in range(k):
        o = [i for i in range(k) if i != j]
        Xo, xj = X[:, o], X[:, j]
        if weighted:
            d = np.linalg.lstsq(Xo / sx[:, [j]], xj / sx[:, j], rcond=None)[0]
        else:
            d = np.linalg.lstsq(Xo, xj, rcond=None)[0]
        So = _sigma(sx[:, o], R[np.ix_(o, o)])
        cjo = sx[:, [j]] * sx[:, o] * R[j, o][None, :]
        v = sx[:, j] ** 2 + np.einsum("i,nij,j->n", d, So, d) - 2 * cjo @ d
        out.append(np.sum((xj - Xo @ d) ** 2 / v) / (n - (k - 1)))
    return out


"""Minimal PLINK .bed reader for r2 between selected variants (independent of project code)."""
class Panel:
    def __init__(self, prefix):
        self.bim = pd.read_csv(prefix + '.bim', sep='\t', header=None, names=['chr','rsid','cm','pos','a1','a2'], dtype={'chr':str})
        self.n = sum(1 for _ in open(prefix + '.fam'))
        self.bed = prefix + '.bed'; self.bpl = (self.n + 3) // 4
        self.byrs = pd.Series(self.bim.index.values, index=self.bim.rsid.values)
        self.byrs = self.byrs[~self.byrs.index.duplicated()]
        self.bypos = pd.Series(self.bim.index.values, index=(self.bim.chr + ':' + self.bim.pos.astype(str)).values)
        self.bypos = self.bypos[~self.bypos.index.duplicated()]
    def index(self, rsid, chr, pos):
        if rsid in self.byrs.index: return int(self.byrs[rsid])
        k = '%s:%s' % (chr, pos)
        return int(self.bypos[k]) if k in self.bypos.index else -1
    def geno(self, i):
        with open(self.bed, 'rb') as f:
            f.seek(3 + i * self.bpl); raw = np.frombuffer(f.read(self.bpl), dtype=np.uint8)
        g = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=1).ravel()[: self.n]
        return np.array([2.0, np.nan, 1.0, 0.0])[g]
    def r2(self, gi, gj):
        ok = ~np.isnan(gi) & ~np.isnan(gj)
        if ok.sum() < 3 or gi[ok].std() == 0 or gj[ok].std() == 0: return 0.0
        return float(np.corrcoef(gi[ok], gj[ok])[0, 1] ** 2)


"""Sections of the independent recheck. Each returns rows (quantity, outcome, est, lo, hi, note)."""

Z = stats.norm.ppf(0.975)
GRID = {'full': 'Full set', '200': 'Top 200', '100': 'Top 100', '50': 'Top 50', '25': 'Top 25',
        'nonpal': 'Nonpalindromic', 'no17q': 'No 17q21.31', 'screened': 'Six regions'}
SIX = ['rs4953671', 'rs275350', 'rs17149723', 'rs4630220', 'rs4793173', 'rs3744020']
CHRS = range(1, 23)


def load(root):
    H = root + '/analysis_history/'
    D = dict(H=H)
    D['l'] = pd.read_csv(H + '20261112_claude_if_checks/results/lookup_harmonized.tsv', sep='\t')
    D['m'] = pd.read_csv(H + '20261215_bp_wmh_mvmr/results/matrices.tsv', sep='\t', dtype={'grid': str})
    D['al'] = pd.read_csv(H + '20261215_bp_wmh_mvmr/results/aligned.tsv', sep='\t')
    D['sel'] = pd.read_csv(H + '20261215_bp_wmh_mvmr/results/bp_only_selection.tsv', sep='\t')
    D['iu'] = pd.read_csv(H + '20260830_twostep_bp_wmh_vad_apoe_excl/results/instruments_used.tsv', sep='\t')
    return D


def orn(b, se, t=False, df=21):
    """OR with normal or t interval."""
    if t:
        lo, hi, _ = ci_t(b, se, df)
    else:
        lo, hi = b - Z * se, b + Z * se
    return np.exp(b), np.exp(lo), np.exp(hi)


def rmat(k, pairs):
    R = np.eye(k)
    for (i, j), v in pairs.items():
        R[i, j] = R[j, i] = v
    return R


def first_step(D, e, grid='full'):
    """First-step instruments (BP -> WMH), per 10 mmHg, with the exclusion matching a grid."""
    l, m = D['l'], D['m']
    fs = l[(l.role == 'first_step') & (l.exposure == e)].copy()
    fs['bx10'] = fs.bx / 10.0
    if grid == 'nonpal':
        fs = fs[~fs.palindromic]
    elif grid == 'no17q':
        iu = D['iu']; iu = iu[(iu.exposure == e) & (iu.outcome == 'WMH')]
        bad = iu[(iu.chrom_hg19 == 17) & iu.pos_hg19.between(43e6, 46e6)].rsid
        fs = fs[~fs.rsid.isin(bad)]
    elif grid == 'screened':
        w = m[m.rsid.isin(SIX)].drop_duplicates('rsid')
        bad = np.zeros(len(fs), bool)
        for _, r in w.iterrows():
            bad |= ((fs.chrom == r.chrom) & ((fs.position - r.position).abs() <= 10_000_000)).values
        fs = fs[~bad]
    return fs


def sec_marginal(D):
    l = D['l']; out = []; a = {}
    for e in ['DBP', 'SBP', 'PP']:
        fs = first_step(D, e); r = ivw_mre(fs.bx10, fs.by, fs.byse); a[e] = r
        out.append(('S1A|%s|APOE|coefficient' % e, 'WMH', r['b'], r['b'] - Z * r['se'], r['b'] + Z * r['se'], 'n=%d' % r['n']))
        out.append(('S1A|%s|APOE|variants' % e, 'WMH', r['n'], None, None, ''))
    for rel in ['R12', 'R13']:
        for e in ['DBP', 'SBP', 'PP', 'WMH']:
            d = l[(l.role == 'twostep') & (l.exposure == e) & (l.source == rel)]
            r = ivw_mre(d.bx / (1 if e == 'WMH' else 10), d.by, d.byse)
            out.append(('S3A|%s|OR' % e, rel, *orn(r['b'], r['se']), 'n=%d' % r['n']))
            out.append(('S3A|%s|variants' % e, rel, r['n'], None, None, ''))
            out.append(('S3A|%s|Q' % e, rel, r['q'], None, None, ''))
            out.append(('S3A|%s|P for Q' % e, rel, r['pq'], None, None, ''))
            if e == 'WMH':
                b = r
                d10 = d[~d.rsid.isin(SIX)]; b10 = ivw_mre(d10.bx, d10.by, d10.byse)
                dn = d[~d.palindromic]; bn = ivw_mre(dn.bx, dn.by, dn.byse)
                out.append(('S4B|10|WMH -> VaD', rel, *orn(b10['b'], b10['se']), 'n=%d' % b10['n']))
                out.append(('S4A|WMH marginal', rel, *orn(bn['b'], bn['se']), 'n=%d' % bn['n']))
            else:
                dn = d[~d.palindromic]; rn = ivw_mre(dn.bx / 10, dn.by, dn.byse)
                out.append(('S4A|%s total' % e, rel, *orn(rn['b'], rn['se']), 'n=%d' % rn['n']))
        for e in ['DBP', 'SBP', 'PP']:
            fsn = first_step(D, e, 'nonpal'); an = ivw_mre(fsn.bx10, fsn.by, fsn.byse)
            for key, aa, bb in [('S3B|%s|indirect' % e, a[e], b), ('S4B|10|%s indirect' % e, a[e], b10),
                                ('S4A|%s indirect' % e, an, bn)]:
                ab = aa['b'] * bb['b']; se = np.sqrt(aa['b'] ** 2 * bb['se'] ** 2 + bb['b'] ** 2 * aa['se'] ** 2)
                out.append((key, rel, *orn(ab, se), 'delta, zero covariance; first-step n=%d' % aa['n']))
    return out


def _attach(d, look, ea, oa, name):
    """Add an outcome aligned to allele `ea`; look has chrom, position, ref, alt, beta (for alt), se."""
    u = look.dropna(subset=['beta']).rename(columns={'beta': '_b', 'se': '_s', 'ref': '_ref', 'alt': '_alt'})[
        ['chrom', 'position', '_ref', '_alt', '_b', '_s']]
    x = d.merge(u, on=['chrom', 'position'], how='left')
    same = (x[ea] == x._alt) & (x[oa] == x._ref); flip = (x[ea] == x._ref) & (x[oa] == x._alt)
    x = x[same | flip].copy()
    x[name] = np.where(x[ea] == x._alt, x._b, -x._b); x['s' + name] = x._s
    return x.drop(columns=['_ref', '_alt', '_b', '_s']).drop_duplicates(['chrom', 'position'])


def sec_mvmr(D, model, grids=None, outcomes=('R12', 'R13'), tag=None, extra=True, look=None):
    """Second-step models from matrices.tsv. look: optional (name, table) of another outcome."""
    l, m = D['l'], D['m']; out = []
    bps = model.split('+'); k = 1 + len(bps)
    panel = {'DBP': 'S5A', 'SBP': 'S5B', 'DBP+SBP': 'S5C'}[model]
    mname = 'Both' if k == 3 else model
    for grid in (grids or GRID):
        d = m[(m.model == model) & (m.grid == grid)]
        if look is not None:
            d = _attach(d, look[1], 'ea', 'oa', look[0])
        X = d[['WMH'] + bps].values; sx = d[['sWMH'] + ['s' + b for b in bps]].values
        R = rmat(k, {(1, 2): 0.5} if k == 3 else {})
        F = cond_f_ols(X, sx, R); g = GRID[grid]
        pre = '%s|%s' % (tag or panel, g)
        oc0 = outcomes[0] if look is not None else ''
        out.append((pre + '|count', oc0, len(d), None, None, 'WMH variants=%d' % (d.source == 'WMH').sum()))
        out.append((pre + '|WMH variants', oc0, (d.source == 'WMH').sum(), None, None, ''))
        for i, nm in enumerate(['WMH'] + bps):
            out.append((pre + '|%s F' % nm, oc0, F[i], None, None, 'delta by unweighted least squares'))
        fs = None
        if k == 2:
            fs = first_step(D, bps[0], grid); a = ivw_mre(fs.bx10, fs.by, fs.byse)['b']
        for rel in outcomes:
            y = d[rel].values; sy = d['s' + rel].values
            b, tau2, q = qfit(X, y, sy, sx, R)
            tt = None
            if k == 2 and grid == 'full' and look is None:
                tt = l[(l.role == 'twostep') & (l.exposure == bps[0]) & (l.source == rel)]
                tot = ivw_mre(tt.bx / 10, tt.by, tt.byse)['b']
            alts = {}
            if extra and grid == 'full' and look is None:
                alts['IVW|0.000'] = lambda Xk, yk, syk, sxk: mv_ivw(Xk, yk, syk)
                alts['Q|0.000'] = lambda Xk, yk, syk, sxk: qfit(Xk, yk, syk, sxk, R, het=False)[0]
                rhos = {'DBP': [0.045, 0.138], 'SBP': [0.045, 0.042], 'DBP+SBP': [0.045]}[model]
                for rho in rhos:
                    Rr = R.copy(); Rr[0, 1:] = rho; Rr[1:, 0] = rho
                    alts['Qhet|%.3f' % rho] = (lambda Rr: lambda Xk, yk, syk, sxk: qfit(Xk, yk, syk, sxk, Rr)[0])(Rr)
                    out.append(('S6A|%s|Qhet|%.3f|WMH F' % (mname, rho), '', cond_f_ols(X, sx, Rr)[0], None, None, ''))
                if k == 3:
                    for r_ in [0.0, 0.75]:
                        Rr = rmat(3, {(1, 2): r_})
                        alts['Qhet|0.000|r=%.2f' % r_] = (lambda Rr: lambda Xk, yk, syk, sxk: qfit(Xk, yk, syk, sxk, Rr)[0])(Rr)
            altfull = {kk: f(X, y, sy, sx) for kk, f in alts.items()}
            reps = []; altreps = {kk: [] for kk in alts}
            for c in CHRS:
                kp = (d.chrom != c).values
                bj = qfit(X[kp], y[kp], sy[kp], sx[kp], R, start=b)[0]
                row = list(bj)
                if k == 2:
                    f1 = fs[fs.chrom != c]; row.append(ivw_mre(f1.bx10, f1.by, f1.byse)['b'] * bj[0])
                    if tt is not None:
                        t1 = tt[tt.chrom != c]; row.append(ivw_mre(t1.bx / 10, t1.by, t1.byse)['b'] - bj[1])
                reps.append(row)
                for kk, f in alts.items():
                    altreps[kk].append(f(X[kp], y[kp], sy[kp], sx[kp])[0])
            se = jack_se(reps)
            out.append((pre + '|WMH OR', rel, *orn(b[0], se[0], True), 'Qhet tau2=%.3g' % tau2))
            for i, bp in enumerate(bps):
                out.append((pre + '|%s direct OR' % bp, rel, *orn(b[i + 1], se[i + 1], True), ''))
            if k == 2:
                out.append((pre + '|indirect OR', rel, *orn(a * b[0], se[k], True), 'first-step IVW n=%d' % len(fs)))
                if tt is not None:
                    dd = tot - b[1]
                    out.append(('S7C|%s|difference OR' % bps[0], rel, *orn(dd, se[k + 1], True), ''))
                    out.append(('S7C|%s|P' % bps[0], rel, ci_t(dd, se[k + 1])[2], None, None, ''))
            for kk in alts:
                s_ = jack_se(np.array(altreps[kk])[:, None])[0]
                out.append(('S6A|%s|%s|WMH OR' % (mname, kk), rel, *orn(altfull[kk][0], s_, True), ''))
    return out


def _joint_first(D, which):
    al, sel, m = D['al'], D['sel'], D['m']
    if which == '479':
        return al.drop_duplicates('rsid').set_index('rsid').loc[sel[sel.keep].rsid].reset_index()
    d = m[(m.model == 'DBP+SBP') & (m.grid == 'full')]
    return d[d.source != 'WMH']


def sec_joint(D, second=None, outcomes=('R12', 'R13'), tag=None, rs=(0.5, 0.75, 0.0), which=('479', '458')):
    """Both pressures in both steps (Table S7A/B)."""
    m = D['m']; out = []
    d = second if second is not None else m[(m.model == 'DBP+SBP') & (m.grid == 'full')]
    X2 = d[['WMH', 'DBP', 'SBP']].values; sx2 = d[['sWMH', 'sDBP', 'sSBP']].values
    for w in which:
        S = _joint_first(D, w)
        X1 = S[['DBP', 'SBP']].values; s1 = S[['sDBP', 'sSBP']].values; y1 = S.WMH.values; sy1 = S.sWMH.values
        for r_ in rs:
            R2 = rmat(2, {(0, 1): r_}); R3 = rmat(3, {(1, 2): r_})
            a = qfit(X1, y1, sy1, s1, R2)[0]; F = cond_f_ols(X1, s1, R2)
            pre = '%s|%s|r=%.2f' % (tag or ('S7A' if w == '479' else 'S7B'), '%s', r_)
            done_coef = False
            for rel in outcomes:
                y = d[rel].values; sy = d['s' + rel].values
                b = qfit(X2, y, sy, sx2, R3)[0]
                reps = []
                for c in CHRS:
                    k1 = (S.chrom != c).values; k2 = (d.chrom != c).values
                    aj = qfit(X1[k1], y1[k1], sy1[k1], s1[k1], R2, start=a)[0]
                    bj = qfit(X2[k2], y[k2], sy[k2], sx2[k2], R3, start=b)[0]
                    reps.append([aj[0], aj[1], aj[0] * bj[0], aj[1] * bj[0]])
                se = jack_se(reps)
                for i, bp in enumerate(['DBP', 'SBP']):
                    if not done_coef:
                        lo, hi, _ = ci_t(a[i], se[i])
                        out.append((pre % bp + '|first-step coefficient', 'WMH', a[i], lo, hi, 'n=%d' % len(S)))
                        out.append((pre % bp + '|BP F', 'WMH', F[i], None, None, ''))
                    out.append((pre % bp + '|indirect OR', rel, *orn(a[i] * b[0], se[2 + i], True), ''))
                done_coef = True
    return out


def sec_ukb(D):
    l, m = D['l'], D['m']; out = []
    u = pd.read_csv(D['H'] + '20261216_reviewer_analyses/results/fg_UKB_VaD.tsv', sep='\t')
    for e in ['DBP', 'SBP', 'WMH']:
        d = l[(l.role == 'twostep') & (l.exposure == e) & (l.source == 'R13')]
        x = _attach(d, u, 'effect', 'other', 'UKB')
        r = ivw_mre(x.bx / (1 if e == 'WMH' else 10), x.UKB, x.sUKB)
        nm = 'WMH, marginal' if e == 'WMH' else e + ' total'
        out.append(('S11|%s|OR' % nm, 'UKB', *orn(r['b'], r['se']), 'n=%d' % r['n']))
        out.append(('S11|%s|variants' % nm, 'UKB', r['n'], None, None, ''))
    for model in ['DBP', 'SBP', 'DBP+SBP']:
        o = sec_mvmr(D, model, grids=['full'], outcomes=('UKB',), tag='S11u|' + model, extra=False, look=('UKB', u))
        out += o
    d = _attach(m[(m.model == 'DBP+SBP') & (m.grid == 'full')], u, 'ea', 'oa', 'UKB')
    out += sec_joint(D, second=d, outcomes=('UKB',), tag='S11u|joint', rs=(0.5,), which=('479',))
    return out


def sec_s9(D):
    l, m = D['l'], D['m']; out = []
    for oc in ['Dementia', 'AD', 'Stroke']:
        u = pd.read_csv(D['H'] + '20261216_reviewer_analyses/results/fg_R13_%s.tsv' % oc, sep='\t')
        for e in ['DBP', 'SBP', 'WMH']:
            d = l[(l.role == 'twostep') & (l.exposure == e) & (l.source == 'R13')]
            x = _attach(d, u, 'effect', 'other', oc)
            r = ivw_mre(x.bx / (1 if e == 'WMH' else 10), x[oc], x['s' + oc])
            out.append(('S9|%s' % ('WMH, marginal' if e == 'WMH' else e + ' total'), oc, *orn(r['b'], r['se']), 'n=%d' % r['n']))
        for model in ['DBP', 'SBP', 'DBP+SBP']:
            out += sec_mvmr(D, model, grids=['full'], outcomes=(oc,), tag='S9u|' + model, extra=False, look=(oc, u))
    return out


def sec_mappp(D):
    M = pd.read_csv(D['H'] + '20261217_panukb_map_pp/results/matrix.tsv', sep='\t'); out = []
    R2 = rmat(2, {(0, 1): .5}); R3 = rmat(3, {(1, 2): .5})

    def run(F1, S2, co, tag):
        X1 = F1[['MAP', 'PP']].values; s1 = F1[['sMAP', 'sPP']].values; y1 = F1.WMH.values; sy1 = F1.sWMH.values
        a = qfit(X1, y1, sy1, s1, R2)[0]; Fa = cond_f_ols(X1, s1, R2)
        S = S2[S2[co].notna()]
        X = S[['WMH', 'MAP', 'PP']].values; sx = S[['sWMH', 'sMAP', 'sPP']].values; y = S[co].values; sy = S['s' + co].values
        b = qfit(X, y, sy, sx, R3)[0]; Fb = cond_f_ols(X, sx, R3)
        reps = []; present = [c for c in CHRS if ((F1.chr == c).any() or (S.chr == c).any())]
        for c in present:
            k1 = (F1.chr != c).values; k = (S.chr != c).values
            aj = qfit(X1[k1], y1[k1], sy1[k1], s1[k1], R2, start=a)[0]; bj = qfit(X[k], y[k], sy[k], sx[k], R3, start=b)[0]
            reps.append([aj[0], aj[1], bj[0], aj[0] * bj[0], aj[1] * bj[0], (aj[0] - aj[1]) * bj[0]])
        se = jack_se(reps); df = len(present) - 1
        o = []
        for i, nm in enumerate(['MAP', 'PP']):
            lo, hi, p = ci_t(a[i], se[i], df)
            o.append(('%s|first step|%s coefficient' % (tag, nm), 'WMH', a[i], lo, hi, 'n=%d, P=%.4f' % (len(F1), p)))
            o.append(('%s|first step|%s F' % (tag, nm), 'WMH', Fa[i], None, None, ''))
            o.append(('%s|indirect|%s' % (tag, nm), co, *orn(a[i] * b[0], se[3 + i], True, df), 'P=%.4f' % ci_t(a[i] * b[0], se[3 + i], df)[2]))
        o.append(('%s|first step|variants' % tag, 'WMH', len(F1), None, None, ''))
        o.append(('%s|second step|WMH OR' % tag, co, *orn(b[0], se[2], True, df), 'n=%d, WMH=%d' % (len(S), S.wasWMH.sum())))
        o.append(('%s|second step|variants' % tag, co, len(S), None, None, ''))
        for i, nm in enumerate(['WMH', 'MAP', 'PP']):
            o.append(('%s|second step|%s F' % (tag, nm), co, Fb[i], None, None, ''))
        dd = (a[0] - a[1]) * b[0]
        o.append(('%s|ratio of indirect ORs' % tag, co, *orn(dd, se[5], True, df), 'P=%.4f' % ci_t(dd, se[5], df)[2]))
        return o
    F1 = M[M['first']]; S2 = M[M['second']]
    top1 = F1.sort_values('priority', ascending=False).head(100)
    bp2 = S2[~S2.wasWMH].sort_values('priority', ascending=False).head(100)
    top2 = pd.concat([S2[S2.wasWMH], bp2])
    for co in ['R13', 'UKB']:
        out += run(F1, S2, co, 'S13')
        out += run(F1, top2, co, 'S14B|Full/Top100')
        out += run(top1, S2, co, 'S14B|Top100/Full')
        out += run(top1, top2, co, 'S14B|Top100/Top100')
    return out


LDSC = dict(DS=0.7568, DW=0.0279, SW=0.0252,
            R13=dict(D=0.0114, S=0.0096, W=0.0062), R12=dict(D=0.0091, S=0.0098, W=0.0035))


def sec_ldsc(D):
    """Table S15B: Qhet with LDSC-based error correlations (rounded values as printed in S15A)."""
    m = D['m']; out = []
    for rel in ['R13', 'R12']:
        c = LDSC[rel]
        for bp in ['DBP', 'SBP']:
            d = m[(m.model == bp) & (m.grid == 'full')]
            rbw = LDSC['DW' if bp == 'DBP' else 'SW']
            X = d[['WMH', bp]].values; sx = d[['sWMH', 's' + bp]].values; y = d[rel].values; sy = d['s' + rel].values
            R = rmat(2, {(0, 1): rbw}); cxy = sx * sy[:, None] * np.array([c['W'], c[bp[0]]])[None, :]
            b = qfit(X, y, sy, sx, R, cxy=cxy)[0]
            fs = first_step(D, bp); a = ivw_mre(fs.bx10, fs.by, fs.byse)['b']
            reps = []
            for ch in CHRS:
                k = (d.chrom != ch).values; f1 = fs[fs.chrom != ch]
                reps.append([ivw_mre(f1.bx10, f1.by, f1.byse)['b'] * qfit(X[k], y[k], sy[k], sx[k], R, cxy=cxy[k], start=b)[0][0]])
            out.append(('S15B|%s alone|LDSC' % bp, rel, *orn(a * b[0], jack_se(reps)[0], True), ''))
        d = m[(m.model == 'DBP+SBP') & (m.grid == 'full')]; S = _joint_first(D, '479')
        X1 = S[['DBP', 'SBP']].values; s1 = S[['sDBP', 'sSBP']].values; y1 = S.WMH.values; sy1 = S.sWMH.values
        R2 = rmat(2, {(0, 1): LDSC['DS']}); c1 = s1 * sy1[:, None] * np.array([LDSC['DW'], LDSC['SW']])[None, :]
        X = d[['WMH', 'DBP', 'SBP']].values; sx = d[['sWMH', 'sDBP', 'sSBP']].values; y = d[rel].values; sy = d['s' + rel].values
        R3 = rmat(3, {(0, 1): LDSC['DW'], (0, 2): LDSC['SW'], (1, 2): LDSC['DS']})
        c2 = sx * sy[:, None] * np.array([c['W'], c['D'], c['S']])[None, :]
        a = qfit(X1, y1, sy1, s1, R2, cxy=c1)[0]; b = qfit(X, y, sy, sx, R3, cxy=c2)[0]
        reps = []
        for ch in CHRS:
            k1 = (S.chrom != ch).values; k = (d.chrom != ch).values
            aj = qfit(X1[k1], y1[k1], sy1[k1], s1[k1], R2, cxy=c1[k1], start=a)[0]
            bj = qfit(X[k], y[k], sy[k], sx[k], R3, cxy=c2[k], start=b)[0]
            reps.append([aj[0] * bj[0], aj[1] * bj[0]])
        se = jack_se(reps)
        out.append(('S15B|DBP at fixed SBP|LDSC', rel, *orn(a[0] * b[0], se[0], True), ''))
        out.append(('S15B|SBP at fixed DBP|LDSC', rel, *orn(a[1] * b[0], se[1], True), ''))
    return out


def _orient(df, ref, eaR, oaR, bcol, scol, on_l, on_r, name):
    """Add ref[bcol] aligned to df.ea; requires both alleles to agree."""
    x = df.merge(ref, left_on=on_l, right_on=on_r, how='left')
    same = (x.ea == x[eaR]) & (x.oa == x[oaR]); flip = (x.ea == x[oaR]) & (x.oa == x[eaR])
    x[name] = np.where(same, x[bcol], np.where(flip, -x[bcol], np.nan)); x['s' + name] = np.where(same | flip, x[scol], np.nan)
    x = x.sort_values(name, na_position='last').drop_duplicates(on_l)
    return x.drop(columns=[c for c in ref.columns if c in x.columns and c not in df.columns])


def sec_stroke(D, ldref, trait='AS'):
    """Table S8: rebuild the jointly pruned set (WMH, then stroke, then BP; r2 >= 0.001 within 10 Mb,
    1000 Genomes EUR) from the raw panel, then fit Qhet models with and without stroke liability."""
    RV = D['H'] + '20261216_reviewer_analyses/results/'; m = D['m']; out = []
    d = m[(m.model == 'DBP+SBP') & (m.grid == 'full')].copy()
    s = pd.read_csv(RV + 'stroke_ivs.tsv', sep='\t'); s = s[s.trait == trait].copy()
    g = pd.read_csv(RV + 'giga_%s.tsv' % trait, sep='\t').rename(
        columns={'chr': 'gchr', 'pos': 'gpos', 'ea': 'gea', 'oa': 'goa', 'beta': 'gb', 'se': 'gs'})[['gchr', 'gpos', 'gea', 'goa', 'gb', 'gs']]
    d = _orient(d, g, 'gea', 'goa', 'gb', 'gs', ['chr', 'pos'], ['gchr', 'gpos'], 'STR')
    d['cls'] = np.where(d.source == 'WMH', 0, 2); d['prio'] = -d.score
    s['STR'] = s.beta; s['sSTR'] = s.se
    for bp in ['DBP', 'SBP']:
        e = pd.read_csv(RV + 'evangelou_%s_strokeivs.tsv' % bp, sep='\t').rename(
            columns={'chr': 'echr', 'pos': 'epos', 'ea': 'eea', 'oa': 'eoa', 'beta': 'eb', 'se': 'es'})[['echr', 'epos', 'eea', 'eoa', 'eb', 'es']]
        s = _orient(s, e, 'eea', 'eoa', 'eb', 'es', ['chr', 'pos'], ['echr', 'epos'], bp)
    for rel in ['R12', 'R13']:
        f = pd.read_csv(RV + 'fg_%s_VaDall.tsv' % rel, sep='\t').dropna(subset=['beta']).rename(
            columns={'chrom': 'fc', 'position': 'fp', 'beta': 'fb', 'se': 'fse', 'ref': 'fref', 'alt': 'falt'})[['fc', 'fp', 'fref', 'falt', 'fb', 'fse']]
        s = _orient(s, f, 'falt', 'fref', 'fb', 'fse', ['chrom', 'position'], ['fc', 'fp'], rel)
    s['cls'] = 1; s['prio'] = s.p; s['source'] = 'STR'
    cols = ['rsid', 'chr', 'pos', 'chrom', 'position', 'WMH', 'sWMH', 'DBP', 'sDBP', 'SBP', 'sSBP', 'STR', 'sSTR',
            'R12', 'sR12', 'R13', 'sR13', 'cls', 'prio', 'source']
    allv = pd.concat([d[cols], s[cols]]).sort_values(['cls', 'prio']).reset_index(drop=True)
    P = Panel(ldref)
    allv['idx'] = [P.index(r, c, p) for r, c, p in zip(allv.rsid, allv.chr, allv.pos)]
    G = {i: P.geno(i) for i in allv.idx if i >= 0}
    kept = []
    for i, r in allv.iterrows():
        ok = r.idx >= 0
        if ok:
            for j in kept:
                q = allv.loc[j]
                if q.chr == r.chr and abs(q.pos - r.pos) <= 10_000_000 and P.r2(G[r.idx], G[q.idx]) >= 0.001:
                    ok = False; break
        if ok:
            kept.append(i)
    K = allv.loc[kept]
    note = 'pruning rebuilt from EUR panel: kept WMH %d, stroke %d, BP %d' % tuple((K.cls == c).sum() for c in (0, 1, 2))
    K = K[K[['WMH', 'DBP', 'SBP', 'STR', 'R12', 'R13']].notna().all(axis=1)]
    tab = 'S8A' if trait == 'AS' else 'S8B'

    def run(dd, ex, label):
        k = len(ex); R = np.eye(k)
        if 'DBP' in ex:
            i, j = ex.index('DBP'), ex.index('SBP'); R[i, j] = R[j, i] = .5
        X = dd[ex].values; sx = dd[['s' + e for e in ex]].values; F = cond_f_ols(X, sx, R)
        for i, e in enumerate(ex):
            nm = trait if e == 'STR' else e
            out.append(('%s|%s|%s|F' % (tab, label, nm), '', F[i], None, None, ''))
            out.append(('%s|%s|%s|variants' % (tab, label, nm), '', len(dd), None, None, note))
        for rel in ['R12', 'R13']:
            y = dd[rel].values; sy = dd['s' + rel].values
            b = qfit(X, y, sy, sx, R)[0]
            reps = [qfit(X[kk], y[kk], sy[kk], sx[kk], R, start=b)[0] for kk in [(dd.chrom != c).values for c in CHRS]]
            se = jack_se(reps)
            for i, e in enumerate(ex):
                out.append(('%s|%s|%s|OR' % (tab, label, trait if e == 'STR' else e), rel, *orn(b[i], se[i], True), ''))
    run(K[K.cls != 1], ['WMH', 'DBP', 'SBP'], 'Without stroke')
    run(K, ['WMH', 'STR', 'DBP', 'SBP'], 'With stroke')
    run(K[K.cls != 2], ['WMH', 'STR'], 'WMH and stroke only')
    return out


def sec_gera(D):
    """Table S12B: first step from GERA (non-palindromic instruments, per 10 mmHg), delta-method product
    with the WMH coefficient adjusted for the same pressure (jackknife SE), independent steps."""
    RV = D['H'] + '20261216_reviewer_analyses/results/'; out = []
    w = pd.read_csv(RV + 'wmh1_newrows.tsv', sep='\t').rename(columns={'ea': 'wea', 'oa': 'woa', 'beta': 'wb', 'se': 'ws'})[['rsid', 'wea', 'woa', 'wb', 'ws']]
    t = stats.t.ppf(.975, 21)
    for bp in ['DBP', 'SBP']:
        g = pd.read_csv(RV + 'gera_%s_ivs.tsv' % bp, sep='\t')
        x = g[~(g.ea + g.oa).isin(['AT', 'TA', 'CG', 'GC'])].merge(w, on='rsid')
        x = x[((x.ea == x.wea) & (x.oa == x.woa)) | ((x.ea == x.woa) & (x.oa == x.wea))].copy()
        x['by'] = np.where(x.ea == x.wea, x.wb, -x.wb)
        r = ivw_mre(x.beta / 10, x.by, x.ws)
        out.append(('S12B|%s|GERA first-step coefficient' % bp, 'WMH', r['b'], r['b'] - Z * r['se'], r['b'] + Z * r['se'], 'n=%d' % r['n']))
        for q in sec_mvmr(D, bp, grids=['full'], extra=False):
            if q[0].endswith('|WMH OR'):
                b = np.log(q[2]); sb = (np.log(q[4]) - np.log(q[3])) / (2 * t)
                ab = r['b'] * b; se = np.sqrt(r['b'] ** 2 * sb ** 2 + b ** 2 * r['se'] ** 2)
                out.append(('S12B|%s|GERA indirect OR' % bp, q[1], *orn(ab, se), 'delta, independent steps, normal quantile'))
    return out


def nums(s):
    s = s.replace('\u2212', '-').replace('\u2013', ' ; ').replace(' to ', ' ; ').replace('\u00a0', ' ')
    m = re.match(r'^\s*(-?[\d.]+) × 10-(\d+)\s*$', s)
    if m: return [(float(m.group(1)) * 10 ** -int(m.group(2)), None)]
    out = []
    for t in re.findall(r'-?\d+\.?\d*', s):
        out.append((float(t), len(t.split('.')[1]) if '.' in t else 0))
    return out
def compare(comp, printed):
    comp = comp.copy(); comp['outcome'] = comp.outcome.fillna('')
    comp = comp.drop_duplicates(['quantity', 'outcome']).set_index(['quantity', 'outcome'])
    rows = []
    for r in printed.drop_duplicates(['quantity', 'outcome']).itertuples():
        if (r.quantity, r.outcome) not in comp.index:
            rows.append((r.quantity, r.outcome, '', '', '', r.printed, 'not computed', '')); continue
        c = comp.loc[(r.quantity, r.outcome)]
        pv = nums(r.printed); cv = [c.estimate, c.lower, c.upper][:len(pv)]
        ok = True
        for (p, d), v in zip(pv, cv):
            if d is None: ok &= abs(v - p) <= 0.006 * abs(p)
            else: ok &= abs(v - p) <= 0.5 * 10 ** -d * 1.0001 + 1e-12
        f = lambda v: '' if pd.isna(v) else ('%d' % v if float(v).is_integer() and abs(v) > 3 else '%.5g' % v)
        rows.append((r.quantity, r.outcome, f(c.estimate), f(c.lower), f(c.upper), r.printed, 'yes' if ok else 'NO', '' if pd.isna(c.note) else c.note))
    return pd.DataFrame(rows, columns=['quantity', 'outcome', 'computed_estimate', 'lower', 'upper', 'printed_value', 'match', 'note'])


PRINTED = """quantity	outcome	printed
S1A|DBP|APOE|coefficient	WMH	0.176 (0.115–0.236)
S1A|DBP|APOE|variants	WMH	454
S1A|SBP|APOE|coefficient	WMH	0.091 (0.058–0.124)
S1A|SBP|APOE|variants	WMH	449
S1A|PP|APOE|coefficient	WMH	0.048 (−0.004 to 0.100)
S1A|PP|APOE|variants	WMH	403
S3A|DBP|OR	R12	1.364 (1.171–1.588)
S3A|DBP|variants	R12	446
S3A|DBP|Q	R12	488.00
S3A|DBP|P for Q	R12	0.078
S3A|SBP|OR	R12	1.117 (1.021–1.221)
S3A|SBP|variants	R12	441
S3A|SBP|Q	R12	470.41
S3A|SBP|P for Q	R12	0.153
S3A|PP|OR	R12	1.005 (0.867–1.165)
S3A|PP|variants	R12	397
S3A|PP|Q	R12	468.50
S3A|PP|P for Q	R12	0.0070
S3A|WMH|OR	R12	1.741 (1.273–2.382)
S3A|WMH|variants	R12	16
S3A|WMH|Q	R12	24.20
S3A|WMH|P for Q	R12	0.062
S3A|DBP|OR	R13	1.358 (1.180–1.563)
S3A|DBP|variants	R13	446
S3A|DBP|Q	R13	487.45
S3A|DBP|P for Q	R13	0.080
S3A|SBP|OR	R13	1.102 (1.014–1.197)
S3A|SBP|variants	R13	441
S3A|SBP|Q	R13	477.94
S3A|SBP|P for Q	R13	0.103
S3A|PP|OR	R13	1.005 (0.876–1.154)
S3A|PP|variants	R13	397
S3A|PP|Q	R13	478.68
S3A|PP|P for Q	R13	0.0027
S3A|WMH|OR	R13	1.791 (1.273–2.521)
S3A|WMH|variants	R13	16
S3A|WMH|Q	R13	33.77
S3A|WMH|P for Q	R13	0.0037
S3B|DBP|indirect	R12	1.102 (1.033–1.176)
S3B|SBP|indirect	R12	1.052 (1.017–1.088)
S3B|PP|indirect	R12	1.027 (0.994–1.061)
S3B|DBP|indirect	R13	1.108 (1.033–1.188)
S3B|SBP|indirect	R13	1.055 (1.017–1.094)
S3B|PP|indirect	R13	1.029 (0.994–1.065)
S4A|DBP total	R12	1.384 (1.180–1.623)
S4A|DBP total	R13	1.352 (1.168–1.566)
S4A|SBP total	R12	1.106 (1.006–1.217)
S4A|SBP total	R13	1.088 (0.996–1.188)
S4A|PP total	R12	0.964 (0.824–1.129)
S4A|PP total	R13	0.961 (0.830–1.112)
S4A|WMH marginal	R12	1.767 (1.285–2.430)
S4A|WMH marginal	R13	1.865 (1.347–2.581)
S4A|DBP indirect	R12	1.103 (1.033–1.178)
S4A|DBP indirect	R13	1.113 (1.039–1.192)
S4A|SBP indirect	R12	1.051 (1.016–1.088)
S4A|SBP indirect	R13	1.056 (1.019–1.095)
S4A|PP indirect	R12	1.023 (0.988–1.059)
S4A|PP indirect	R13	1.025 (0.988–1.064)
S4B|10|WMH -> VaD	R12	1.450 (0.970–2.167)
S4B|10|WMH -> VaD	R13	1.534 (1.012–2.324)
S4B|10|DBP indirect	R12	1.067 (0.991–1.149)
S4B|10|DBP indirect	R13	1.078 (0.998–1.165)
S4B|10|SBP indirect	R12	1.035 (0.995–1.075)
S4B|10|SBP indirect	R13	1.040 (0.999–1.083)
S4B|10|PP indirect	R12	1.018 (0.991–1.046)
S4B|10|PP indirect	R13	1.021 (0.991–1.052)
S5A|Full set|count		408
S5A|Full set|WMH variants		15
S5A|Full set|WMH F		4.21
S5A|Full set|WMH OR	R12	1.677 (1.161–2.421)
S5A|Full set|WMH OR	R13	1.699 (1.177–2.451)
S5A|Full set|indirect OR	R12	1.095 (1.027–1.167)
S5A|Full set|indirect OR	R13	1.097 (1.028–1.172)
S5A|Top 200|count		215
S5A|Top 200|WMH variants		15
S5A|Top 200|WMH F		6.26
S5A|Top 200|WMH OR	R12	1.542 (1.068–2.225)
S5A|Top 200|WMH OR	R13	1.622 (1.085–2.425)
S5A|Top 200|indirect OR	R12	1.079 (1.012–1.151)
S5A|Top 200|indirect OR	R13	1.089 (1.011–1.172)
S5A|Top 100|count		115
S5A|Top 100|WMH variants		15
S5A|Top 100|WMH F		10.23
S5A|Top 100|WMH OR	R12	1.572 (1.043–2.371)
S5A|Top 100|WMH OR	R13	1.665 (1.050–2.641)
S5A|Top 100|indirect OR	R12	1.083 (1.005–1.166)
S5A|Top 100|indirect OR	R13	1.094 (1.005–1.191)
S5A|Top 50|count		65
S5A|Top 50|WMH variants		15
S5A|Top 50|WMH F		16.26
S5A|Top 50|WMH OR	R12	1.778 (1.274–2.481)
S5A|Top 50|WMH OR	R13	1.879 (1.267–2.787)
S5A|Top 50|indirect OR	R12	1.106 (1.037–1.180)
S5A|Top 50|indirect OR	R13	1.117 (1.035–1.206)
S5A|Top 25|count		40
S5A|Top 25|WMH variants		15
S5A|Top 25|WMH F		24.98
S5A|Top 25|WMH OR	R12	1.856 (1.323–2.603)
S5A|Top 25|WMH OR	R13	1.953 (1.320–2.891)
S5A|Top 25|indirect OR	R12	1.115 (1.045–1.190)
S5A|Top 25|indirect OR	R13	1.125 (1.043–1.214)
S5A|Nonpalindromic|count		368
S5A|Nonpalindromic|WMH variants		13
S5A|Nonpalindromic|WMH F		4.16
S5A|Nonpalindromic|WMH OR	R12	1.659 (1.114–2.470)
S5A|Nonpalindromic|WMH OR	R13	1.713 (1.197–2.450)
S5A|Nonpalindromic|indirect OR	R12	1.091 (1.025–1.161)
S5A|Nonpalindromic|indirect OR	R13	1.097 (1.036–1.161)
S5A|No 17q21.31|count		407
S5A|No 17q21.31|WMH variants		14
S5A|No 17q21.31|WMH F		4.04
S5A|No 17q21.31|WMH OR	R12	1.620 (1.147–2.289)
S5A|No 17q21.31|WMH OR	R13	1.618 (1.154–2.269)
S5A|No 17q21.31|indirect OR	R12	1.096 (1.022–1.176)
S5A|No 17q21.31|indirect OR	R13	1.096 (1.022–1.175)
S5A|Six regions|count		397
S5A|Six regions|WMH variants		8
S5A|Six regions|WMH F		3.12
S5A|Six regions|WMH OR	R12	1.517 (1.040–2.211)
S5A|Six regions|WMH OR	R13	1.523 (1.061–2.185)
S5A|Six regions|indirect OR	R12	1.086 (1.006–1.172)
S5A|Six regions|indirect OR	R13	1.087 (1.010–1.170)
S5B|Full set|count		410
S5B|Full set|WMH variants		15
S5B|Full set|WMH F		3.93
S5B|Full set|WMH OR	R12	1.726 (1.270–2.346)
S5B|Full set|WMH OR	R13	1.808 (1.354–2.415)
S5B|Full set|indirect OR	R12	1.051 (1.016–1.087)
S5B|Full set|indirect OR	R13	1.056 (1.019–1.093)
S5B|Top 200|count		215
S5B|Top 200|WMH variants		15
S5B|Top 200|WMH F		6.28
S5B|Top 200|WMH OR	R12	1.677 (1.167–2.410)
S5B|Top 200|WMH OR	R13	1.776 (1.232–2.559)
S5B|Top 200|indirect OR	R12	1.048 (1.012–1.086)
S5B|Top 200|indirect OR	R13	1.054 (1.015–1.095)
S5B|Top 100|count		115
S5B|Top 100|WMH variants		15
S5B|Top 100|WMH F		10.14
S5B|Top 100|WMH OR	R12	1.708 (1.148–2.542)
S5B|Top 100|WMH OR	R13	1.796 (1.176–2.744)
S5B|Top 100|indirect OR	R12	1.050 (1.010–1.092)
S5B|Top 100|indirect OR	R13	1.055 (1.010–1.102)
S5B|Top 50|count		65
S5B|Top 50|WMH variants		15
S5B|Top 50|WMH F		16.29
S5B|Top 50|WMH OR	R12	1.790 (1.239–2.587)
S5B|Top 50|WMH OR	R13	1.850 (1.209–2.830)
S5B|Top 50|indirect OR	R12	1.055 (1.016–1.095)
S5B|Top 50|indirect OR	R13	1.058 (1.012–1.105)
S5B|Top 25|count		40
S5B|Top 25|WMH variants		15
S5B|Top 25|WMH F		25.61
S5B|Top 25|WMH OR	R12	1.761 (1.187–2.610)
S5B|Top 25|WMH OR	R13	1.861 (1.208–2.867)
S5B|Top 25|indirect OR	R12	1.053 (1.012–1.095)
S5B|Top 25|indirect OR	R13	1.058 (1.012–1.107)
S5B|Nonpalindromic|count		377
S5B|Nonpalindromic|WMH variants		13
S5B|Nonpalindromic|WMH F		3.76
S5B|Nonpalindromic|WMH OR	R12	1.747 (1.269–2.406)
S5B|Nonpalindromic|WMH OR	R13	1.811 (1.407–2.331)
S5B|Nonpalindromic|indirect OR	R12	1.050 (1.015–1.086)
S5B|Nonpalindromic|indirect OR	R13	1.054 (1.023–1.086)
S5B|No 17q21.31|count		409
S5B|No 17q21.31|WMH variants		14
S5B|No 17q21.31|WMH F		3.76
S5B|No 17q21.31|WMH OR	R12	1.666 (1.226–2.262)
S5B|No 17q21.31|WMH OR	R13	1.721 (1.288–2.298)
S5B|No 17q21.31|indirect OR	R12	1.050 (1.014–1.088)
S5B|No 17q21.31|indirect OR	R13	1.053 (1.016–1.092)
S5B|Six regions|count		397
S5B|Six regions|WMH variants		8
S5B|Six regions|WMH F		2.83
S5B|Six regions|WMH OR	R12	1.547 (1.093–2.188)
S5B|Six regions|WMH OR	R13	1.649 (1.191–2.283)
S5B|Six regions|indirect OR	R12	1.047 (1.004–1.091)
S5B|Six regions|indirect OR	R13	1.054 (1.011–1.098)
S5C|Full set|count		473
S5C|Full set|WMH variants		15
S5C|Full set|WMH F		3.74
S5C|Full set|WMH OR	R12	1.773 (1.294–2.429)
S5C|Full set|WMH OR	R13	1.757 (1.309–2.359)
S5C|Full set|DBP F		14.66
S5C|Full set|SBP F		15.63
S5C|Top 200|count		215
S5C|Top 200|WMH variants		15
S5C|Top 200|WMH F		6.17
S5C|Top 200|WMH OR	R12	1.664 (1.112–2.491)
S5C|Top 200|WMH OR	R13	1.730 (1.140–2.626)
S5C|Top 200|DBP F		20.76
S5C|Top 200|SBP F		21.39
S5C|Top 100|count		115
S5C|Top 100|WMH variants		15
S5C|Top 100|WMH F		10.15
S5C|Top 100|WMH OR	R12	1.719 (1.146–2.579)
S5C|Top 100|WMH OR	R13	1.782 (1.132–2.805)
S5C|Top 100|DBP F		29.37
S5C|Top 100|SBP F		29.83
S5C|Top 50|count		65
S5C|Top 50|WMH variants		15
S5C|Top 50|WMH F		16.27
S5C|Top 50|WMH OR	R12	1.791 (1.236–2.597)
S5C|Top 50|WMH OR	R13	1.847 (1.203–2.836)
S5C|Top 50|DBP F		25.72
S5C|Top 50|SBP F		26.41
S5C|Top 25|count		40
S5C|Top 25|WMH variants		15
S5C|Top 25|WMH F		23.84
S5C|Top 25|WMH OR	R12	1.799 (1.266–2.556)
S5C|Top 25|WMH OR	R13	1.870 (1.256–2.783)
S5C|Top 25|DBP F		22.34
S5C|Top 25|SBP F		23.36
S5C|Nonpalindromic|count		430
S5C|Nonpalindromic|WMH variants		13
S5C|Nonpalindromic|WMH F		3.65
S5C|Nonpalindromic|WMH OR	R12	1.815 (1.319–2.499)
S5C|Nonpalindromic|WMH OR	R13	1.797 (1.373–2.352)
S5C|Nonpalindromic|DBP F		14.31
S5C|Nonpalindromic|SBP F		15.22
S5C|No 17q21.31|count		472
S5C|No 17q21.31|WMH variants		14
S5C|No 17q21.31|WMH F		3.60
S5C|No 17q21.31|WMH OR	R12	1.717 (1.268–2.326)
S5C|No 17q21.31|WMH OR	R13	1.673 (1.270–2.204)
S5C|No 17q21.31|DBP F		14.68
S5C|No 17q21.31|SBP F		15.65
S5C|Six regions|count		458
S5C|Six regions|WMH variants		8
S5C|Six regions|WMH F		2.81
S5C|Six regions|WMH OR	R12	1.639 (1.181–2.275)
S5C|Six regions|WMH OR	R13	1.604 (1.203–2.139)
S5C|Six regions|DBP F		14.65
S5C|Six regions|SBP F		15.94
S6A|DBP|IVW|0.000|WMH OR	R12	1.470 (1.096–1.972)
S6A|DBP|IVW|0.000|WMH OR	R13	1.485 (1.100–2.004)
S6A|DBP|Q|0.000|WMH OR	R12	1.693 (1.157–2.477)
S6A|DBP|Q|0.000|WMH OR	R13	1.730 (1.179–2.539)
S6A|DBP|Qhet|0.045|WMH OR	R12	1.677 (1.163–2.420)
S6A|DBP|Qhet|0.045|WMH OR	R13	1.699 (1.179–2.450)
S6A|DBP|Qhet|0.045|WMH F		4.23
S6A|DBP|Qhet|0.138|WMH OR	R12	1.679 (1.166–2.417)
S6A|DBP|Qhet|0.138|WMH OR	R13	1.701 (1.182–2.447)
S6A|DBP|Qhet|0.138|WMH F		4.27
S6A|SBP|IVW|0.000|WMH OR	R12	1.482 (1.174–1.872)
S6A|SBP|IVW|0.000|WMH OR	R13	1.528 (1.215–1.923)
S6A|SBP|Q|0.000|WMH OR	R12	1.740 (1.265–2.393)
S6A|SBP|Q|0.000|WMH OR	R13	1.831 (1.351–2.482)
S6A|SBP|Qhet|0.045|WMH OR	R12	1.727 (1.271–2.345)
S6A|SBP|Qhet|0.045|WMH OR	R13	1.808 (1.355–2.414)
S6A|SBP|Qhet|0.045|WMH F		3.95
S6A|SBP|Qhet|0.042|WMH OR	R12	1.727 (1.271–2.345)
S6A|SBP|Qhet|0.042|WMH OR	R13	1.808 (1.355–2.414)
S6A|SBP|Qhet|0.042|WMH F		3.95
S6A|Both|IVW|0.000|WMH OR	R12	1.506 (1.175–1.930)
S6A|Both|IVW|0.000|WMH OR	R13	1.497 (1.173–1.911)
S6A|Both|Q|0.000|WMH OR	R12	1.787 (1.294–2.469)
S6A|Both|Q|0.000|WMH OR	R13	1.773 (1.311–2.399)
S6A|Both|Qhet|0.045|WMH OR	R12	1.773 (1.296–2.427)
S6A|Both|Qhet|0.045|WMH OR	R13	1.758 (1.310–2.358)
S6A|Both|Qhet|0.045|WMH F		3.76
S6A|Both|Qhet|0.000|r=0.00|WMH OR	R12	1.773 (1.295–2.428)
S6A|Both|Qhet|0.000|r=0.00|WMH OR	R13	1.758 (1.310–2.359)
S6A|Both|Qhet|0.000|r=0.75|WMH OR	R12	1.773 (1.294–2.429)
S6A|Both|Qhet|0.000|r=0.75|WMH OR	R13	1.757 (1.309–2.359)
S7A|DBP|r=0.50|BP F	WMH	15.91
S7A|DBP|r=0.50|first-step coefficient	WMH	0.094 (−0.097 to 0.286)
S7A|DBP|r=0.50|indirect OR	R12	1.056 (0.943–1.182)
S7A|DBP|r=0.50|indirect OR	R13	1.055 (0.943–1.179)
S7A|SBP|r=0.50|BP F	WMH	15.76
S7A|SBP|r=0.50|first-step coefficient	WMH	0.059 (−0.056 to 0.175)
S7A|SBP|r=0.50|indirect OR	R12	1.034 (0.965–1.109)
S7A|SBP|r=0.50|indirect OR	R13	1.034 (0.967–1.106)
S7A|DBP|r=0.75|BP F	WMH	31.66
S7A|DBP|r=0.75|first-step coefficient	WMH	0.095 (−0.090 to 0.279)
S7A|DBP|r=0.75|indirect OR	R12	1.056 (0.947–1.177)
S7A|DBP|r=0.75|indirect OR	R13	1.055 (0.947–1.174)
S7A|SBP|r=0.75|BP F	WMH	30.68
S7A|SBP|r=0.75|first-step coefficient	WMH	0.059 (−0.052 to 0.170)
S7A|SBP|r=0.75|indirect OR	R12	1.034 (0.967–1.107)
S7A|SBP|r=0.75|indirect OR	R13	1.034 (0.969–1.103)
S7A|DBP|r=0.00|BP F	WMH	7.97
S7A|DBP|r=0.00|first-step coefficient	WMH	0.094 (−0.114 to 0.302)
S7A|DBP|r=0.00|indirect OR	R12	1.055 (0.934–1.192)
S7A|DBP|r=0.00|indirect OR	R13	1.054 (0.935–1.189)
S7A|SBP|r=0.00|BP F	WMH	7.99
S7A|SBP|r=0.00|first-step coefficient	WMH	0.059 (−0.066 to 0.184)
S7A|SBP|r=0.00|indirect OR	R12	1.034 (0.959–1.115)
S7A|SBP|r=0.00|indirect OR	R13	1.034 (0.961–1.112)
S7B|DBP|r=0.50|BP F	WMH	15.84
S7B|DBP|r=0.50|first-step coefficient	WMH	0.083 (−0.128 to 0.293)
S7B|DBP|r=0.50|indirect OR	R12	1.048 (0.927–1.186)
S7B|DBP|r=0.50|indirect OR	R13	1.048 (0.930–1.181)
S7B|SBP|r=0.50|BP F	WMH	15.80
S7B|SBP|r=0.50|first-step coefficient	WMH	0.081 (−0.032 to 0.195)
S7B|SBP|r=0.50|indirect OR	R12	1.048 (0.970–1.132)
S7B|SBP|r=0.50|indirect OR	R13	1.047 (0.971–1.129)
S7B|DBP|r=0.75|BP F	WMH	31.56
S7B|DBP|r=0.75|first-step coefficient	WMH	0.084 (−0.119 to 0.287)
S7B|DBP|r=0.75|indirect OR	R12	1.049 (0.932–1.181)
S7B|DBP|r=0.75|indirect OR	R13	1.048 (0.934–1.176)
S7B|SBP|r=0.75|BP F	WMH	30.58
S7B|SBP|r=0.75|first-step coefficient	WMH	0.081 (−0.028 to 0.190)
S7B|SBP|r=0.75|indirect OR	R12	1.047 (0.972–1.129)
S7B|SBP|r=0.75|indirect OR	R13	1.047 (0.973–1.126)
S7B|DBP|r=0.00|BP F	WMH	7.93
S7B|DBP|r=0.00|first-step coefficient	WMH	0.080 (−0.148 to 0.308)
S7B|DBP|r=0.00|indirect OR	R12	1.047 (0.916–1.196)
S7B|DBP|r=0.00|indirect OR	R13	1.046 (0.919–1.191)
S7B|SBP|r=0.00|BP F	WMH	8.03
S7B|SBP|r=0.00|first-step coefficient	WMH	0.082 (−0.042 to 0.207)
S7B|SBP|r=0.00|indirect OR	R12	1.048 (0.964–1.140)
S7B|SBP|r=0.00|indirect OR	R13	1.048 (0.966–1.137)
S5A|Full set|DBP direct OR	R12	1.216 (1.013–1.460)
S7C|DBP|difference OR	R12	1.122 (0.991–1.270)
S7C|DBP|P	R12	0.068
S5B|Full set|SBP direct OR	R12	1.071 (0.957–1.197)
S7C|SBP|difference OR	R12	1.043 (0.998–1.091)
S7C|SBP|P	R12	0.062
S5A|Full set|DBP direct OR	R13	1.230 (1.040–1.454)
S7C|DBP|difference OR	R13	1.104 (0.986–1.237)
S7C|DBP|P	R13	0.083
S5B|Full set|SBP direct OR	R13	1.060 (0.964–1.166)
S7C|SBP|difference OR	R13	1.040 (0.994–1.087)
S7C|SBP|P	R13	0.083
S8A|Without stroke|WMH|variants		441
S8A|Without stroke|WMH|F		3.87
S8A|Without stroke|WMH|OR	R12	1.811 (1.315–2.493)
S8A|Without stroke|WMH|OR	R13	1.818 (1.349–2.450)
S8A|Without stroke|DBP|variants		441
S8A|Without stroke|DBP|F		13.90
S8A|Without stroke|DBP|OR	R12	1.138 (0.732–1.769)
S8A|Without stroke|DBP|OR	R13	1.219 (0.829–1.792)
S8A|Without stroke|SBP|variants		441
S8A|Without stroke|SBP|F		14.57
S8A|Without stroke|SBP|OR	R12	0.970 (0.721–1.304)
S8A|Without stroke|SBP|OR	R13	0.945 (0.731–1.221)
S8A|With stroke|WMH|variants		460
S8A|With stroke|WMH|F		3.43
S8A|With stroke|WMH|OR	R12	1.711 (1.190–2.462)
S8A|With stroke|WMH|OR	R13	1.725 (1.259–2.365)
S8A|With stroke|AS|variants		460
S8A|With stroke|AS|F		3.36
S8A|With stroke|AS|OR	R12	1.536 (1.126–2.097)
S8A|With stroke|AS|OR	R13	1.575 (1.157–2.143)
S8A|With stroke|DBP|variants		460
S8A|With stroke|DBP|F		14.97
S8A|With stroke|DBP|OR	R12	1.072 (0.657–1.748)
S8A|With stroke|DBP|OR	R13	1.154 (0.756–1.762)
S8A|With stroke|SBP|variants		460
S8A|With stroke|SBP|F		12.87
S8A|With stroke|SBP|OR	R12	0.900 (0.704–1.152)
S8A|With stroke|SBP|OR	R13	0.866 (0.708–1.061)
S8A|WMH and stroke only|WMH|variants		34
S8A|WMH and stroke only|WMH|F		25.06
S8A|WMH and stroke only|WMH|OR	R12	1.787 (1.273–2.510)
S8A|WMH and stroke only|WMH|OR	R13	1.884 (1.296–2.739)
S8A|WMH and stroke only|AS|variants		34
S8A|WMH and stroke only|AS|F		24.68
S8A|WMH and stroke only|AS|OR	R12	1.463 (1.022–2.095)
S8A|WMH and stroke only|AS|OR	R13	1.532 (1.111–2.113)
S8B|Without stroke|WMH|variants		436
S8B|Without stroke|WMH|F		3.88
S8B|Without stroke|WMH|OR	R12	1.856 (1.340–2.571)
S8B|Without stroke|WMH|OR	R13	1.862 (1.379–2.513)
S8B|Without stroke|DBP|variants		436
S8B|Without stroke|DBP|F		14.78
S8B|Without stroke|DBP|OR	R12	1.144 (0.675–1.940)
S8B|Without stroke|DBP|OR	R13	1.215 (0.787–1.878)
S8B|Without stroke|SBP|variants		436
S8B|Without stroke|SBP|F		15.71
S8B|Without stroke|SBP|OR	R12	0.993 (0.700–1.407)
S8B|Without stroke|SBP|OR	R13	0.963 (0.720–1.287)
S8B|With stroke|WMH|variants		457
S8B|With stroke|WMH|F		3.51
S8B|With stroke|WMH|OR	R12	1.767 (1.228–2.544)
S8B|With stroke|WMH|OR	R13	1.779 (1.304–2.426)
S8B|With stroke|AIS|variants		457
S8B|With stroke|AIS|F		3.47
S8B|With stroke|AIS|OR	R12	1.426 (1.123–1.810)
S8B|With stroke|AIS|OR	R13	1.427 (1.136–1.792)
S8B|With stroke|DBP|variants		457
S8B|With stroke|DBP|F		15.10
S8B|With stroke|DBP|OR	R12	1.147 (0.689–1.909)
S8B|With stroke|DBP|OR	R13	1.215 (0.786–1.878)
S8B|With stroke|SBP|variants		457
S8B|With stroke|SBP|F		12.93
S8B|With stroke|SBP|OR	R12	0.899 (0.681–1.187)
S8B|With stroke|SBP|OR	R13	0.875 (0.693–1.103)
S8B|WMH and stroke only|WMH|variants		36
S8B|WMH and stroke only|WMH|F		24.76
S8B|WMH and stroke only|WMH|OR	R12	1.811 (1.322–2.481)
S8B|WMH and stroke only|WMH|OR	R13	1.900 (1.336–2.703)
S8B|WMH and stroke only|AIS|variants		36
S8B|WMH and stroke only|AIS|F		25.62
S8B|WMH and stroke only|AIS|OR	R12	1.301 (1.017–1.664)
S8B|WMH and stroke only|AIS|OR	R13	1.337 (1.080–1.655)
S9|DBP total	Dementia	1.022 (0.953–1.097)
S9|DBP total	AD	0.958 (0.878–1.045)
S9|DBP total	Stroke	1.485 (1.393–1.584)
S9|SBP total	Dementia	0.975 (0.934–1.017)
S9|SBP total	AD	0.937 (0.891–0.984)
S9|SBP total	Stroke	1.293 (1.245–1.342)
S9|WMH, marginal	Dementia	1.274 (1.067–1.522)
S9|WMH, marginal	AD	1.152 (0.928–1.430)
S9|WMH, marginal	Stroke	1.128 (0.971–1.310)
S9u|DBP|Full set|WMH OR	Dementia	1.238 (1.039–1.474)
S9u|DBP|Full set|WMH OR	AD	1.146 (0.902–1.455)
S9u|DBP|Full set|WMH OR	Stroke	1.318 (1.072–1.619)
S9u|SBP|Full set|WMH OR	Dementia	1.321 (1.129–1.545)
S9u|SBP|Full set|WMH OR	AD	1.253 (0.966–1.624)
S9u|SBP|Full set|WMH OR	Stroke	1.303 (1.070–1.587)
S9u|DBP+SBP|Full set|WMH OR	Dementia	1.290 (1.106–1.503)
S9u|DBP+SBP|Full set|WMH OR	AD	1.209 (0.957–1.529)
S9u|DBP+SBP|Full set|WMH OR	Stroke	1.333 (1.068–1.663)
S9u|DBP|Full set|indirect OR	Dementia	1.038 (1.006–1.072)
S9u|DBP|Full set|indirect OR	AD	1.024 (0.981–1.069)
S9u|DBP|Full set|indirect OR	Stroke	1.050 (1.012–1.089)
S9u|SBP|Full set|indirect OR	Dementia	1.026 (1.007–1.045)
S9u|SBP|Full set|indirect OR	AD	1.021 (0.994–1.048)
S9u|SBP|Full set|indirect OR	Stroke	1.024 (1.005–1.044)
S11|DBP total|OR	UKB	1.250 (1.016–1.538)
S11|DBP total|variants	UKB	406
S11|SBP total|OR	UKB	1.281 (1.138–1.442)
S11|SBP total|variants	UKB	402
S11|WMH, marginal|OR	UKB	1.760 (1.216–2.548)
S11|WMH, marginal|variants	UKB	15
S11u|DBP|Full set|WMH OR	UKB	1.700 (1.125–2.567)
S11u|DBP|Full set|count	UKB	369
S11u|SBP|Full set|WMH OR	UKB	1.753 (1.219–2.521)
S11u|SBP|Full set|count	UKB	371
S11u|DBP+SBP|Full set|WMH OR	UKB	1.825 (1.276–2.612)
S11u|DBP+SBP|Full set|count	UKB	428
S11u|DBP|Full set|indirect OR	UKB	1.098 (1.010–1.193)
S11u|SBP|Full set|indirect OR	UKB	1.053 (1.009–1.098)
S11u|joint|DBP|r=0.50|indirect OR	UKB	1.058 (0.935–1.198)
S11u|joint|SBP|r=0.50|indirect OR	UKB	1.036 (0.966–1.111)
S13|first step|MAP coefficient	WMH	0.124 (0.057–0.190)
S13|first step|MAP F	WMH	33.64
S13|first step|variants	WMH	509
S13|first step|PP coefficient	WMH	−0.044 (−0.121 to 0.032)
S13|first step|PP F	WMH	34.48
S13|first step|variants	WMH	509
S13|second step|WMH OR	R13	1.882 (1.388–2.552)
S13|second step|variants	R13	481
S13|second step|WMH F	R13	3.62
S13|second step|WMH OR	UKB	1.902 (1.349–2.682)
S13|second step|variants	UKB	455
S13|second step|WMH F	UKB	3.71
S13|second step|MAP F	R13	21.91
S13|second step|PP F	R13	30.65
S13|second step|MAP F	UKB	22.40
S13|second step|PP F	UKB	30.66
S13|indirect|MAP	R13	1.081 (1.021–1.145)
S13|indirect|MAP	UKB	1.083 (1.026–1.142)
S13|indirect|PP	R13	0.972 (0.923–1.024)
S13|indirect|PP	UKB	0.972 (0.926–1.020)
S13|ratio of indirect ORs	R13	1.112 (1.002–1.234)
S13|ratio of indirect ORs	UKB	1.114 (1.014–1.224)
S14B|Full/Top100|indirect|MAP	R13	1.065 (1.001–1.132)
S14B|Full/Top100|indirect|MAP	UKB	1.075 (1.017–1.136)
S14B|Top100/Full|indirect|MAP	R13	1.060 (0.995–1.128)
S14B|Top100/Full|indirect|MAP	UKB	1.061 (0.997–1.128)
S14B|Top100/Top100|indirect|MAP	R13	1.048 (0.991–1.107)
S14B|Top100/Top100|indirect|MAP	UKB	1.055 (0.999–1.114)
S14B|Full/Top100|second step|WMH F	R13	10.61
S14B|Full/Top100|second step|WMH F	UKB	11.08
S14B|Top100/Top100|first step|MAP coefficient	WMH	0.092 (−0.002 to 0.185)
S15B|DBP alone|LDSC	R13	1.096 (1.026–1.171)
S15B|SBP alone|LDSC	R13	1.055 (1.019–1.092)
S15B|DBP at fixed SBP|LDSC	R13	1.053 (0.947–1.171)
S15B|SBP at fixed DBP|LDSC	R13	1.033 (0.969–1.102)
S15B|DBP alone|LDSC	R12	1.094 (1.027–1.167)
S15B|SBP alone|LDSC	R12	1.051 (1.016–1.087)
S15B|DBP at fixed SBP|LDSC	R12	1.055 (0.947–1.175)
S15B|SBP at fixed DBP|LDSC	R12	1.034 (0.967–1.106)
S12B|DBP|GERA first-step coefficient	WMH	0.167 (−0.027 to 0.362)
S12B|SBP|GERA first-step coefficient	WMH	0.087 (−0.060 to 0.233)
S12B|DBP|GERA indirect OR	R12	1.090 (0.971–1.224)
S12B|DBP|GERA indirect OR	R13	1.093 (0.971–1.230)
S12B|SBP|GERA indirect OR	R12	1.048 (0.964–1.140)
S12B|SBP|GERA indirect OR	R13	1.053 (0.962–1.152)
"""


def etable(q):
    """The quantities above are keyed by working labels (S1A, S8B, ...). Report the published eTable numbers."""
    n = {**{i: i for i in range(1, 8)}, 15: 8, **{i: i + 1 for i in range(8, 15)}}
    return re.sub(r'^S(\d+)([A-C]?)u?\|', lambda m: 'eTable %d%s|' % (n[int(m.group(1))], m.group(2)), q)


def run_section(args):
    root, sec, ldref, here = args
    D = load(root); t = time.time()
    f = {'marginal': lambda: sec_marginal(D), 'mvmr_DBP': lambda: sec_mvmr(D, 'DBP'), 'mvmr_SBP': lambda: sec_mvmr(D, 'SBP'),
         'mvmr_both': lambda: sec_mvmr(D, 'DBP+SBP'), 'joint': lambda: sec_joint(D), 'ukb': lambda: sec_ukb(D),
         's9': lambda: sec_s9(D), 'mappp': lambda: sec_mappp(D), 'ldsc': lambda: sec_ldsc(D), 'gera': lambda: sec_gera(D),
         'stroke_AS': lambda: sec_stroke(D, ldref, 'AS'), 'stroke_AIS': lambda: sec_stroke(D, ldref, 'AIS')}[sec]
    rows = f()
    pd.DataFrame(rows, columns=['quantity', 'outcome', 'estimate', 'lower', 'upper', 'note']).to_csv(
        os.path.join(here, 'computed_%s.tsv' % sec), sep='\t', index=False)
    return '%s: %d rows, %.0f s' % (sec, len(rows), time.time() - t)


if __name__ == '__main__':
    import subprocess
    here = os.path.dirname(os.path.abspath(__file__))
    root = sys.argv[1]
    rest = sys.argv[2:]
    if rest and rest[0] == '--one':            # worker mode: one section, own process
        print(run_section((root, rest[1], rest[2] if len(rest) > 2 else None, here)), flush=True)
        sys.exit(0)
    ldref = next((a for a in rest if os.path.exists(a + '.bed')), None)
    named = [a for a in rest if a != ldref]
    secs = ['marginal', 'mvmr_DBP', 'mvmr_SBP', 'mvmr_both', 'joint', 'ukb', 's9', 'mappp', 'ldsc', 'gera']
    if ldref:
        secs += ['stroke_AS', 'stroke_AIS']
    else:
        print('no LD panel given: stroke models (eTable 9) are skipped')
    if named:
        secs = named[0].split(',')
    # own numbers are written to disk first (one process per section, run side by side) ...
    for s in secs:
        f = os.path.join(here, 'computed_%s.tsv' % s)
        if os.path.exists(f):
            os.remove(f)
    procs = {s: subprocess.Popen([sys.executable, os.path.abspath(__file__), root, '--one', s] + ([ldref] if ldref else []))
             for s in secs}
    for s, p in procs.items():
        if p.wait() != 0 or not os.path.exists(os.path.join(here, 'computed_%s.tsv' % s)):
            print('section %s failed in parallel run; repeating it alone' % s, flush=True)
            subprocess.check_call([sys.executable, os.path.abspath(__file__), root, '--one', s] + ([ldref] if ldref else []))
    # ... and only then compared with the printed values
    comp = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(here, 'computed_*.tsv')))])
    printed = pd.read_csv(io.StringIO(PRINTED), sep='\t', keep_default_na=False)
    res = compare(comp, printed)
    res.quantity = res.quantity.map(etable)
    res.to_csv(os.path.join(here, 'recheck_results.tsv'), sep='\t', index=False)
    print(res.match.value_counts().to_dict())
    bad = res[res.match != 'yes']
    if len(bad):
        print(bad.to_string())
