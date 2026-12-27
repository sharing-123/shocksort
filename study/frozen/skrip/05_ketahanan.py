# Tahap 5: pasien bersama lintas platform (dijanjikan di protokol) dan manfaat bersih eksploratif
import sys; sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
from umum import *
import importlib; X4=importlib.import_module('04_eksternal')
def cocok(A,B,n=3000):
    g=A.index.intersection(B.index); a,b=A.loc[g],B.loc[g]; s=(a.std(axis=1).rank()+b.std(axis=1).rank()).nlargest(n).index
    z=lambda X:(lambda M:(M-M.mean(0))/M.std(0))((X.sub(X.mean(axis=1),axis=0).div(X.std(axis=1),axis=0)).values)
    C=z(a.loc[s]).T@z(b.loc[s])/len(s); i=C.argmax(1); j=C.argmax(0); k=np.where(j[i]==np.arange(len(i)))[0]
    t=np.sort(C,1); return C,[(p,i[p],C[p,i[p]],C[p,i[p]]-t[p,-2]) for p in k]
R={}
L=lambda g:(pd.read_pickle(T/f'data/{g}.gen.pkl'),pd.read_pickle(T/f'data/{g}.meta.pkl'))
(E1,P1),(E2,P2)=L('GSE134347'),L('GSE65682'); C,K=cocok(E1,E2)
D=pd.DataFrame(K,columns=['a','b','r','margin']); D['usia']=[P1.age.iloc[a]==P2.age.iloc[b] for a,b in zip(D.a,D.b)]; D['seks']=[P1.gender.iloc[a]==P2.gender.iloc[b] for a,b in zip(D.a,D.b)]
D['kelompok']=P1['disease state'].values[D.a]; pu=np.mean([np.mean(P2.age.values==x) for x in P1.age]); ps=np.mean([np.mean(P2.gender.values==x) for x in P1.gender])
D=D.sort_values('margin',ascending=False); atas=D[D.usia&D.seks]
R['mars']=dict(pasangan_timbal_balik=len(D),usia_dan_seks_sama=len(atas),harapan_kebetulan=len(D)*pu*ps,margin_atas_30=dict(usia=int(D.head(30).usia.sum()),seks=int(D.head(30).seks.sum())),r_maks=float(D.r.max()),r_median=float(np.median(C.max(1))))
D.to_csv(HASIL/'pasangan_mars.csv',index=False)
E3,P3=L('GSE74224'); E4,y4=pd.read_pickle(T/'data/terbuka.pkl')['GSE28750']; C,K=cocok(E4,E3); D2=pd.DataFrame(K,columns=['a','b','r','margin']); D2['kelas_sama']=[bool(y4[a])==(P3.group.iloc[b]=='Sepsis') for a,b in zip(D2.a,D2.b)]
R['australia']=dict(n_28750=len(y4),pasangan=len(D2),kelas_sama=int(D2.kelas_sama.sum()),r_median=float(D2.r.median()),margin_median=float(D2.margin.median()))
# tanpa pasien yang mungkin sama: buang pasangan timbal balik dengan usia dan seks sama dari GSE65682
if len(atas):
    a,b=X4.kontras('GSE65682',P2)['utama']; buang=P2.index[atas.b]; k=((a|b)&~P2.index.isin(buang)).values; s=skor(E2.loc[:,k]) if boleh(E2,'meta') else None
    if s is not None:
        x=json.loads((HASIL/'eksternal.json').read_text('utf8'))['dataset']; d=delong(a[k].values,s); R['tanpa_pasangan']=dict(dataset=d,dibuang=len(buang),gabungan=meta_acak([x['GSE134347']['kontras']['utama']['meta'],d,x['GSE236713']['kontras']['utama']['meta']]))
# manfaat bersih, prevalensi SOAP II
def nb(y,s,prev=62/79):
    o=[]
    for pt in np.arange(.5,.96,.05):
        w=pt/(1-pt); b=max((prev*(s[y]>=c).mean()-(1-prev)*(s[~y]>=c).mean()*w) for c in np.r_[np.inf,np.unique(s)]); o.append([round(float(pt),2),float(b),float(prev-(1-prev)*w)])
    return o
d=pd.read_pickle(T/'data/terbuka.pkl')['GSE131411_T1']; R['manfaat_bersih_GSE131411_T1']=nb(np.asarray(d[1],bool),skor(d[0]).values)
simpan('ketahanan.json',R); print(json.dumps(R,indent=0,default=str)[:3000])
