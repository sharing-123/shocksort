# Tahap 3: dataset yang sudah dilihat saat pilot (eksploratif)
import sys; sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from umum import *
_, lama, _, PC = hgnc()

def muat():
    o = {}
    cs = pd.read_pickle(T / 'data/cs.pkl'); E = cpm_gen(cs); kls = {}
    for f in ('GPL10999', 'GPL16791'):
        for l in gzip.open(BUKA / f'GSE131411-{f}_series_matrix.txt.gz', 'rt'):
            if l.startswith('!Sample_title'):
                for t in l.rstrip().split('\t')[1:]:
                    m = re.match(r'"?([A-Z]\d+T\d)[_ -]*(\w+)', t)
                    if m: kls[m[1]] = m[2]
    for t in '123':
        k = [c for c in E if c.endswith('T' + t)]; y = np.array([kls[c].startswith('Sep') for c in k]); o['GSE131411_T' + t] = (E[k], y)
    X, P = baca_matriks(BUKA / 'GSE131761.gz'); G = ke_gen(X, anotasi('GPL13497')); k = P.diagnosis != 'control patient'; o['GSE131761'] = (G.loc[:, k.values], (P.diagnosis[k] == 'septic shock').values)
    X, P = baca_matriks(BUKA / 'GSE28750.gz'); G = ke_gen(X, anotasi('GPL570')); k = P['health status'] != 'HEALTHY'; o['GSE28750'] = (G.loc[:, k.values], (P['health status'][k] == 'SEPSIS').values)
    v = pd.read_csv(BUKA / 'v.csv.gz', low_memory=False, encoding='utf-8-sig').set_index('Gene Name').apply(pd.to_numeric, errors='coerce').fillna(0); v.index = [lama.get(g, g) for g in v.index.astype(str)]
    v = v.groupby(level=0).sum(); E = np.log2(v / v.sum() * 1e6 + 1); s = (T / 'data/meta/GSE302306.gsm.txt').read_text('utf8', errors='replace').split('^SAMPLE')[1:]; L = {}
    for x in s:
        t = re.search(r'!Sample_title = (.*)', x)[1]; i = re.search(r'patient ([\d.]+[ABC]?)', t)[1]; q = lambda k: (re.findall(rf'!Sample_characteristics_ch1 = {k}: (.*)', x) or ['NA'])[0].strip(); L[i] = (q('diagnosis'), q('time'))
    print('GSE302306 kolom tanpa label:', [c for c in E if c not in L])
    d = pd.Series({c: L.get(c, ('?', '?')) for c in E}); ss = d.map(lambda z: 'Septic' in z[0]); vp = d.map(lambda z: 'Vasopleg' in z[0]); sv = d.map(lambda z: 'Severe Vaso' in z[0]); j24 = d.map(lambda z: z[1].startswith('24'))
    for n, neg in (('vasoplegia24', vp & j24), ('vasoplegia_berat24', sv & j24), ('bedah_kontrol24', d.map(lambda z: z[0] == 'Surgical Control') & j24)):
        k = (ss | neg).values; o['GSE302306_' + n] = (E.loc[:, k], ss[k].values)
    return o

if __name__ == '__main__':
    R = {}; D = muat(); pd.to_pickle(D, T / 'data/terbuka.pkl')
    E, y = D['GSE131761']; pd.Series({g: np.sign(auc(y, v) - .5) for g, v in zip(E.index, E.values)}).to_pickle(T / 'data/arah.pkl')
    for n, (E, y) in D.items():
        r = dict(gen=len(E), hilang=cakupan(E, 'meta'))
        for s in ('meta', 'meta_linear', 'meta_pilot', 'rapid', 'lab', 'faim3'):
            b = s.split('_')[0]
            if boleh(E, b): r[s] = delong(y, skor(E, s))
        res, X = sisa_sel(E, skor(E)); r['meta_sisa_sel'] = delong(y, res); r['neutrofil'] = delong(y, X[:, 0]); r['limfosit_terbalik'] = delong(y, -X[:, 1]); R[n] = r
        print(n, len(E), 'hilang', r['hilang'], ' '.join(f"{k} {v['auc']:.2f}({v['lo']:.2f}-{v['hi']:.2f})" for k, v in r.items() if isinstance(v, dict)), f"n={int(y.sum())}/{int((~y).sum())}")
    simpan('terbuka.json', R)
