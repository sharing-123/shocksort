# Tahap 5b: Holm H2-H4, orang yang sama lintas platform, spesifisitas pada sensitivitas 90%, Tabel 1. Bagian pasangan dan spesifisitas dibuat SESUDAH hasil terlihat (AMANDEMEN 2).
import sys; sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
from umum import *
import importlib; X4=importlib.import_module('04_eksternal'); K=json.loads((HASIL/'ketahanan.json').read_text('utf8')); E=json.loads((HASIL/'eksternal.json').read_text('utf8')); G=E['gabungan']; R={}
a=E['dataset']['GSE236713']['kontras']['utama']['meta']; L=lambda p:np.log(p/(1-p)); z=L(a['auc'])/(np.sqrt(a['var'])/(a['auc']*(1-a['auc'])))
s=G['meta_sisa_sel']; se=(L(s['hi'])-L(s['lo']))/2/stats.t.ppf(.975,2); m=G['meta']; se1=(L(m['hi'])-L(m['lo']))/2/stats.t.ppf(.975,2)
p=dict(H2=2*stats.norm.sf(abs(z)),H3=float(G['acak_gabungan']['p']),H4=2*stats.t.sf(abs(L(s['auc'])/se),2)); u=sorted(p,key=p.get); h={}; run=0
for i,k in enumerate(u): run=max(run,min(1,p[k]*(3-i))); h[k]=run
R['p']=dict(H1=2*stats.t.sf(L(m['auc'])/se1,2),**p); R['holm']=h
D=pd.read_csv(HASIL/'pasangan_mars.csv'); P1=pd.read_pickle(T/'data/GSE134347.meta.pkl'); P2=pd.read_pickle(T/'data/GSE65682.meta.pkl'); f=lambda q:pd.to_numeric(q,errors='coerce').values
D['dekat']=(np.abs(f(P1.age)[D.a]-f(P2.age)[D.b])<=1)&D.seks; k=X4.kontras('GSE65682',P2)['utama']; inti=(k[0]|k[1]).values[D.b]; S=D[D.dekat&(D.r>=.8)]
R['orang_sama']=dict(ambang_r=.8,pasangan=len(S),sehat=int((S.kelompok=='healthy').sum()),pasien=int((S.kelompok!='healthy').sum()),pasien_dalam_kontras_utama=int(((S.kelompok!='healthy')&inti[S.index]).sum()),r_min=float(S.r.min()),r_maks=float(S.r.max()),r_maks_pasien_kontras=float(D[(D.kelompok!='healthy')&inti].r.max()),pasangan_sehat_semua=int((D.kelompok=='healthy').sum()),pasangan_pasien_dalam_kontras=int(((D.kelompok!='healthy')&inti).sum()))
sp={}
for g in ('GSE134347','GSE65682','GSE236713'):
    q=pd.read_csv(HASIL/f'skor_{g}.csv'); y=q.y==1; c=np.sort(q.z[y])[int(np.floor(.1*y.sum()))]; b=(q.z[~y]<c); n=len(b); x=b.sum(); ph=x/n; zz=1.96; ce=(ph+zz**2/2/n)/(1+zz**2/n); w=zz*np.sqrt(ph*(1-ph)/n+zz**2/4/n**2)/(1+zz**2/n); sp[g]=dict(sens=float((q.z[y]>=c).mean()),spes=float(ph),lo=float(ce-w),hi=float(ce+w),benar=int(x),n=n)
R['spesifisitas']=sp; t1={}
for g in X4.GPL:
    P=pd.read_pickle(T/f'data/{g}.meta.pkl'); a,b=X4.kontras(g,P)['utama']
    for n,q in (('sepsis',a),('pembanding',b)):
        o=dict(n=int(q.sum())); Q=P[q.values]
        if 'age' in P: v=f(Q.age); o['usia']=[float(x) for x in np.nanpercentile(v,[50,25,75])]; o['usia_n']=int(np.isfinite(v).sum())
        if 'gender' in P: s_=Q.gender.str.lower().str[0]; o['pria']=int((s_=='m').sum()); o['seks_n']=int(s_.isin(['m','f']).sum())
        if 'died/survived' in P: o['meninggal']=int((Q['died/survived']=='Died').sum())
        if g=='GSE65682': o['mati28']=int((Q.mortality_event_28days=='1').sum()); o['mati28_n']=int(Q.mortality_event_28days.isin(['0','1']).sum())
        t1[f'{g}_{n}']=o
R['tabel1']=t1; P=pd.read_pickle(T/'data/GSE65682.meta.pkl'); R['pembanding65682']=dict(nocap=int((P['pneumonia diagnoses']=='no-cap').sum()),ctrl_GI=int((P.abdominal_sepsis_and_controls=='ctrl_GI').sum()))
simpan('ringkasan.json',R); print(json.dumps(R,default=str,indent=None))
