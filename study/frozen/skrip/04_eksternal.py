# Tahap 4: data terkunci, satu kali jalan. Urutan dan aturan mengikuti PROTOKOL.md
import sys; sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
from umum import *
from concurrent.futures import ProcessPoolExecutor
import importlib; periksa_beku=importlib.import_module('03_unduh_terkunci').periksa_beku
GPL=dict(GSE134347='GPL17586',GSE65682='GPL13667',GSE236713='GPL17077',GSE74224='GPL5175')
UTAMA=['GSE134347','GSE65682','GSE236713']; NACAK=5000
def kontras(g,P):
    o={}
    if g=='GSE134347': s=P['disease state']; o['utama']=(s=='sepsis',s=='noninfectious')
    if g=='GSE65682':
        a=P.endotype_cohort.isin(['discovery','validation']); n1=P['pneumonia diagnoses']=='no-cap'; n2=P.abdominal_sepsis_and_controls=='ctrl_GI'
        o['utama']=(a,(n1|n2)&~a); o['pneumonia']=(a&(P['pneumonia diagnoses']=='cap'),n1&~a); o['abdomen']=(a&(P.abdominal_sepsis_and_controls=='abdo_s'),n2&~a)
    if g=='GSE236713':
        h=P.source.str.extract(r'Day: (.*)$')[0].str.strip(); d=P['disease 2']; satu=~pd.Series(list(zip(P['patient id'],d,h)),P.index).duplicated()
        for t,n in (('1','utama'),('2','hari2'),('5','hari5')): o[n]=((h==t)&(P.disease=='Sepsis')&satu,(h==t)&(d=='OOHCA')&satu)
        o['paru_vs_henti_jantung']=((h=='1')&(d=='Pulmonary')&satu,(h=='1')&(d=='OOHCA')&satu); o['abdomen_vs_henti_jantung']=((h=='1')&(d=='Abdominal')&satu,(h=='1')&(d=='OOHCA')&satu)
    if g=='GSE74224': o['utama']=(P.group=='Sepsis',P.group=='post-surgical')
    return o
def satu(g):
    X,P=baca_matriks(T/f'data/{g}_series_matrix.txt.gz'); E=ke_gen(X,anotasi(GPL[g])); E.to_pickle(T/f'data/{g}.gen.pkl'); P.to_pickle(T/f'data/{g}.meta.pkl')
    R=dict(gen=len(E),min_ekspresi=float(E.values.min()),hilang={n:cakupan(E,n) for n in GEN},kontras={})
    A=pd.read_pickle(T/'data/arah.pkl')
    for n,(a,b) in kontras(g,P).items():
        k=(a|b).values; y=a[k].values; e=E.loc[:,k]; r={}
        for s in ('meta','meta_linear','meta_pilot','rapid','lab','faim3'):
            if boleh(e,s.split('_')[0]): r[s]=delong(y,skor(e,s))
        res,Z=sisa_sel(e,skor(e)); r['meta_sisa_sel']=delong(y,res); r['neutrofil']=delong(y,Z[:,0]); r['limfosit_terbalik']=delong(y,-Z[:,1])
        r['gen']={x:auc(y,e.loc[x]) for x in GEN['meta']+['PLAC8','PLA2G7'] if x in e.index}
        if n=='utama' and boleh(e,'meta'):
            rng=np.random.default_rng(20261227); gs,ix,S=set_setara(e,NACAK,rng,set(sum(GEN.values(),[]))); z=e.sub(e.mean(axis=1),axis=0).div(e.std(axis=1),axis=0); V=z.values; pos={q:i for i,q in enumerate(e.index)}; I=np.vectorize(pos.get)(S)
            t=np.array([1 if q in META_UP else -1 for q in gs]); obs=auc(y,(V[[pos[q] for q in gs]]*t[:,None]).sum(0))
            acak=np.array([auc(y,(V[i]*rng.permutation(t)[:,None]).sum(0)) for i in I]); ar=np.array([[A.get(q,0) for q in s] for s in S]); belajar=np.array([auc(y,(V[i]*w[:,None]).sum(0)) for i,w in zip(I,ar)])
            r['acak']=dict(auc_z=obs,tanda_acak=dict(p=(1+(acak>=obs).sum())/(NACAK+1),q=np.percentile(acak,[2.5,50,97.5])),tanda_belajar=dict(p=(1+(belajar>=obs).sum())/(NACAK+1),q=np.percentile(belajar,[2.5,50,97.5]),hist=np.histogram(belajar,40,(0,1))[0])); np.save(T/f'data/{g}.belajar.npy',belajar)
            sc=skor(e); pd.DataFrame(dict(y=y.astype(int),z=((sc-sc.mean())/sc.std()).round(4).values)).to_csv(HASIL/f'skor_{g}.csv',index=False)
        R['kontras'][n]=r
    return g,R
def gabung(R,D,s): return meta_acak([R[g]['kontras']['utama'][s] for g in D if s in R[g]['kontras']['utama']])
if __name__=='__main__':
    periksa_beku(); f=HASIL/'eksternal.json'
    if f.exists(): raise SystemExit('Sudah pernah dijalankan; tidak boleh diulang')
    with ProcessPoolExecutor(4) as x: R=dict(x.map(satu,list(GPL)))
    G={s:gabung(R,UTAMA,s) for s in ('meta','meta_linear','meta_pilot','rapid','lab','faim3','meta_sisa_sel','neutrofil','limfosit_terbalik')}
    G['meta_empat_kohort']=gabung(R,list(GPL),'meta'); G['tanpa_65682']=gabung(R,['GSE134347','GSE236713'],'meta'); G['tanpa_134347']=gabung(R,['GSE65682','GSE236713'],'meta'); G['tanpa_236713']=gabung(R,['GSE134347','GSE65682'],'meta')
    m=[R[g]['kontras']['utama']['meta'] for g in ('GSE134347','GSE65682') if 'meta' in R[g]['kontras']['utama']]
    if len(m)==2: G['mars_satu_klaster']=meta_acak([dict(auc=np.mean([q['auc'] for q in m]),var=max(q['var'] for q in m)),R['GSE236713']['kontras']['utama']['meta']])
    B=[np.load(T/f'data/{g}.belajar.npy') for g in UTAMA if (T/f'data/{g}.belajar.npy').exists()]; ob=np.mean([R[g]['kontras']['utama']['acak']['auc_z'] for g in UTAMA if 'acak' in R[g]['kontras']['utama']]); rb=np.mean(B,0)
    G['acak_gabungan']=dict(rerata_auc_meta=ob,median_acak=np.median(rb),p=(1+(rb>=ob).sum())/(len(rb)+1),persentil=100*(rb<ob).mean())
    simpan('eksternal.json',dict(dataset=R,gabungan=G))
    for g in R:
        print('\n',g,R[g]['gen'],R[g]['hilang'])
        for n,r in R[g]['kontras'].items(): print('  ',n,r['meta_sisa_sel']['n1'],r['meta_sisa_sel']['n0'],' '.join(f"{s} {v['auc']:.3f}({v['lo']:.2f}-{v['hi']:.2f})" for s,v in r.items() if 'lo' in v))
    for k,v in G.items(): print(k,{a:(round(b,3) if isinstance(b,float) else b) for a,b in v.items()})
