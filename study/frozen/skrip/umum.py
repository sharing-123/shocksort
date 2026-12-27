# Fungsi bersama Topik 4. Berkas ini dibekukan bersama PROTOKOL.md sebelum data terkunci dibuka.
import os
for k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'): os.environ.setdefault(k, '2')
import functools, gzip, io, json, pathlib, re
import numpy as np, pandas as pd
from scipy import stats, optimize

T = pathlib.Path(__file__).resolve().parents[1]
BUKA = T.parent / 'data/geo'          # data pilot, hanya dibaca
PLAT = T / 'data/platform'
HASIL = T / 'hasil'

# ---- signature terkunci, simbol HGNC kini (nama lama: ATOSA = KIAA1370/FAM214A, NMRK1 = C9orf95, FCMR = FAIM3)
META_UP = ['CEACAM1', 'ZDHHC19', 'NMRK1', 'GNA15', 'BATF', 'C3AR1']
META_DN = ['ATOSA', 'TGFBI', 'MTCH1', 'RPGRIP1', 'HLA-DPB1']
NEU = 'CSF3R FCGR3B CXCR2 CXCR1 VNN2 MNDA FPR1 TREM1 MME'.split()
LIM = 'CD3D CD3E CD2 LCK IL7R CD27 CCR7 TCF7 CD79A MS4A1'.split()
MIN_CAKUPAN = 0.8


@functools.lru_cache
def hgnc():
    H = pd.read_csv(PLAT / 'hgnc.txt', sep='\t', dtype=str, usecols=['symbol', 'status', 'alias_symbol', 'prev_symbol', 'ensembl_gene_id', 'locus_group']).fillna('')
    H = H[H.status == 'Approved']; app = set(H.symbol); lama = {}
    for kol in ('prev_symbol', 'alias_symbol'):
        d = {}
        for s, v in zip(H.symbol, H[kol]):
            for x in v.split('|'):
                if x and x not in app: d.setdefault(x, set()).add(s)
        for k, v in d.items():
            if len(v) == 1: lama.setdefault(k, next(iter(v)))
    return app, lama, dict(zip(H.ensembl_gene_id, H.symbol)), set(H.symbol[H.locus_group == 'protein-coding gene'])


def anotasi(gpl):
    """probe -> satu simbol; probe yang menunjuk lebih dari satu gen dibuang"""
    app, lama, _, _ = hgnc(); f = next(PLAT.glob(gpl + '.*.gz')); kepala = None; m = {}
    for l in gzip.open(f, 'rt', errors='replace'):
        if l[0] in '!#^' or not l.strip(): continue
        p = l.rstrip('\n').split('\t')
        if kepala is None:
            kepala = [x.strip().lower() for x in p]
            k = next(kepala.index(c) for c in ('gene symbol', 'gene_symbol', 'gene_assignment') if c in kepala); continue
        if len(p) <= k: continue
        if kepala[k] == 'gene_assignment': s = {q.split('//')[1].strip() for q in p[k].split('///')[:1] if q.count('//') >= 1}  # penugasan pertama Affymetrix
        else: s = {q.strip() for q in p[k].split('///')}
        s = {x if x in app else lama.get(x) for x in s} - {None}
        if len(s) == 1: m[p[0]] = s.pop()
    return m


def baca_matriks(f):
    """series matrix GEO -> (ekspresi probe x sampel, metadata sampel)"""
    H, rows, on = [], [], False
    for l in gzip.open(f, 'rt', errors='replace'):
        if l.startswith('!Sample_'): H.append([x.strip().strip('"') for x in l.rstrip('\n').split('\t')])
        elif l.startswith('!series_matrix_table_begin'): on = True
        elif l.startswith('!series_matrix_table_end'): on = 'selesai'
        elif on is True: rows.append(l)
    if on != 'selesai': raise ValueError(f'{f} terpotong')
    P = {}
    for h in H:
        if h[0] == '!Sample_geo_accession': gsm = h[1:]
        if h[0] == '!Sample_title': P['title'] = h[1:]
        if h[0] == '!Sample_source_name_ch1': P['source'] = h[1:]
    P = {k: dict(zip(gsm, v)) for k, v in P.items()}
    for h in H:
        if h[0] == '!Sample_characteristics_ch1':
            for g, x in zip(gsm, h[1:]):
                k, s, v = x.partition(':')
                if s: P.setdefault(k.strip(), {})[g] = v.strip()
    E = pd.read_csv(io.StringIO(''.join(rows)), sep='\t', index_col=0, na_values=['null', 'NULL', ''], low_memory=False).astype('float32'); E.index = E.index.astype(str)
    return E, pd.DataFrame(P).reindex(E.columns)


def ke_gen(E, m):
    """log2 bila perlu, lalu rerata probe per gen"""
    if np.nanpercentile(E.values, 99) > 50: E = np.log2(E.clip(lower=1))
    E = E[E.isna().mean(axis=1) <= .2]; V = E.values; E = pd.DataFrame(np.where(np.isnan(V), np.nanmedian(V, axis=1, keepdims=True), V), E.index, E.columns)
    s = pd.Series(E.index.map(m), E.index); E = E[s.notna().values]
    return E.groupby(s.dropna().values).mean()


def cpm_gen(C):
    """hitungan mentah (baris Ensembl) -> log2(CPM+1) per simbol, dijumlah per gen"""
    ens = hgnc()[2]; C = C.fillna(0); ix = C.index.astype(str).str.replace(r'\.\d+$', '', regex=True).map(ens)
    G = C[ix.notna()].groupby(ix.dropna().values).sum(); return np.log2(G / C.sum() * 1e6 + 1)


def positif(E):
    mn = float(E.values.min()); return E + abs(mn) + 1 if mn < 0 else E


def rg(X): return np.exp(np.log(np.clip(X, 1e-9, None)).mean(axis=0))


def skor(E, nama='meta'):
    """meta: selisih rerata geometrik nilai log2 (MetaIntegrator::calculateScore, tanpa bobot), makin tinggi makin septik"""
    ada = lambda L: [g for g in L if g in E.index]
    if nama.startswith('meta'):
        u, d = ada(META_UP), ada(META_DN)
        if nama == 'meta_linear': return pd.Series(E.loc[u].mean() - E.loc[d].mean())
        if nama == 'meta_pilot': return pd.Series(E.loc[u].mean() - 5 / 6 * E.loc[d].mean())
        P = positif(E); return pd.Series(rg(P.loc[u].values) - rg(P.loc[d].values), E.columns)
    if nama == 'rapid': return E.loc['PLAC8'] - E.loc['PLA2G7']
    if nama == 'lab': return E.loc['PLAC8'] - E.loc['PLA2G7'] + E.loc['LAMP1'] - E.loc['CEACAM4']
    if nama == 'faim3': return E.loc['PLAC8'] - E.loc['FCMR']
    raise KeyError(nama)


GEN = dict(meta=META_UP + META_DN, rapid=['PLAC8', 'PLA2G7'], lab=['PLAC8', 'PLA2G7', 'LAMP1', 'CEACAM4'], faim3=['PLAC8', 'FCMR'])


def cakupan(E, n): return [g for g in GEN[n] if g not in E.index]


def boleh(E, n):
    k = cakupan(E, n); return (1 - len(k) / len(GEN[n]) >= MIN_CAKUPAN) if n == 'meta' else not k


def auc(y, s):
    y = np.asarray(y, bool); r = stats.rankdata(s); a, b = y.sum(), (~y).sum(); return (r[y].sum() - a * (a + 1) / 2) / (a * b)


def delong(y, s):
    """AUC, varians DeLong, IK95 pada skala logit (Wilson bila AUC = 0 atau 1)"""
    y = np.asarray(y, bool); s = np.asarray(s, float); p, q = s[y], s[~y]; M = (p[:, None] > q) + .5 * (p[:, None] == q)
    A = M.mean(); v = M.mean(1).var(ddof=1) / len(p) + M.mean(0).var(ddof=1) / len(q)
    if A in (0., 1.) or v == 0: return dict(auc=A, var=v, lo=np.nan, hi=np.nan, n1=int(y.sum()), n0=int((~y).sum()))
    l, se = np.log(A / (1 - A)), np.sqrt(v) / (A * (1 - A)); f = lambda x: 1 / (1 + np.exp(-x))
    return dict(auc=float(A), var=float(v), lo=float(f(l - 1.96 * se)), hi=float(f(l + 1.96 * se)), n1=int(y.sum()), n0=int((~y).sum()))


def meta_acak(D):
    """REML pada logit(AUC); IK95 Hartung-Knapp dengan batas bawah varians klasik; juga IK Wald dan interval prediksi"""
    A = np.array([d['auc'] for d in D]); V = np.array([d['var'] for d in D]) / (A * (1 - A)) ** 2; y = np.log(A / (1 - A)); k = len(y)
    def nll(t): w = 1 / (V + t); m = (w * y).sum() / w.sum(); return .5 * (np.log(V + t).sum() + np.log(w.sum()) + (w * (y - m) ** 2).sum())
    r = optimize.minimize_scalar(nll, bounds=(0, 10), method='bounded'); t2 = 0. if nll(0) <= r.fun else float(r.x)
    w = 1 / (V + t2); m = (w * y).sum() / w.sum(); se = np.sqrt(1 / w.sum()); q = max(1, (w * (y - m) ** 2).sum() / (k - 1)) if k > 1 else 1
    f = lambda x: float(1 / (1 + np.exp(-x))); t = stats.t.ppf(.975, k - 1) if k > 1 else np.nan; w0 = 1 / V; Q = (w0 * (y - (w0 * y).sum() / w0.sum()) ** 2).sum()
    o = dict(k=k, auc=f(m), tau2=t2, I2=float(max(0, (Q - k + 1) / Q)) if Q > 0 else 0., lo=f(m - t * se * q ** .5), hi=f(m + t * se * q ** .5), wald_lo=f(m - 1.96 * se), wald_hi=f(m + 1.96 * se))
    if k > 2: tp = stats.t.ppf(.975, k - 2); s = np.sqrt(t2 + se ** 2); o.update(pred_lo=f(m - tp * s), pred_hi=f(m + tp * s))
    return o


def set_setara(E, n, rng, kecuali):
    """n set 11 gen, tiap gen diambil dari kotak desil rerata x desil SD yang sama dengan gen MetaScore"""
    PC = hgnc()[3]; E = E[E.index.isin(PC | set(GEN['meta']))]; mu, sd = E.mean(axis=1), E.std(axis=1); a = pd.qcut(mu, 10, labels=False, duplicates='drop'); b = pd.qcut(sd, 10, labels=False, duplicates='drop')
    kot = {}
    for g, k in zip(E.index, zip(a, b)):
        if g not in kecuali: kot.setdefault(k, []).append(g)
    gs = [g for g in GEN['meta'] if g in E.index]
    return gs, E.index, np.stack([np.array(kot[(a[g], b[g])])[rng.integers(0, len(kot[(a[g], b[g])]), n)] for g in gs], 1)


def sisa_sel(E, s):
    """skor setelah regresi linear pada skor penanda neutrofil dan limfosit"""
    z = lambda L: (lambda X: ((X.sub(X.mean(axis=1), axis=0)).div(X.std(axis=1), axis=0)).mean())(E.loc[[g for g in L if g in E.index]])
    X = np.c_[np.ones(E.shape[1]), z(NEU).values, z(LIM).values]; return s - X @ np.linalg.lstsq(X, np.asarray(s, float), rcond=None)[0], X[:, 1:]


def simpan(nama, o):
    class J(json.JSONEncoder):
        def default(self, x): return x.item() if hasattr(x, 'item') else x.tolist() if hasattr(x, 'tolist') else str(x)
    (HASIL / nama).write_text(json.dumps(o, indent=1, cls=J, ensure_ascii=False), 'utf8')
