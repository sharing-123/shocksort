# Mengunduh data terkunci. Menolak berjalan sebelum BEKU.txt dan OSF_TERKIRIM.txt ada.
import sys,gzip,requests,concurrent.futures as c; sys.path.insert(0,str(__import__('pathlib').Path(__file__).parent))
from umum import *
import hashlib
def periksa_beku():
    b=T/'BEKU.txt'; o=T/'OSF_TERKIRIM.txt'
    if not b.exists() or not o.exists(): raise SystemExit('TERKUNCI: protokol belum beku atau OSF belum terkirim')
    for l in b.read_text('utf8').splitlines():
        m=re.match(r'([0-9a-f]{64})  (\S+)$',l)
        if m and hashlib.sha256((T/m[2]).read_bytes()).hexdigest()!=m[1]: raise SystemExit('HASH BERUBAH '+m[2])
def unduh(g):
    f=T/f'data/{g}_series_matrix.txt.gz'; u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/{g}_series_matrix.txt.gz'
    n=int(requests.head(u,timeout=60).headers['Content-Length'])
    if not(f.exists() and f.stat().st_size==n):
        P=[(a,min(a+2**20,n)-1) for a in range(0,n,2**20)]
        def bag(p):
            for i in range(8):
                try:
                    r=requests.get(u,headers={'Range':f'bytes={p[0]}-{p[1]}'},timeout=90)
                    if r.status_code==206 and len(r.content)==p[1]-p[0]+1: return r.content
                except requests.RequestException: pass
            raise RuntimeError(p)
        with c.ThreadPoolExecutor(2) as x: f.write_bytes(b''.join(x.map(bag,P)))
    with gzip.open(f) as z:
        while z.read(2**24): pass
    return g,n,hashlib.sha256(f.read_bytes()).hexdigest()
if __name__=='__main__':
    periksa_beku()
    with c.ThreadPoolExecutor(4) as x: R=list(x.map(unduh,['GSE134347','GSE65682','GSE236713','GSE74224']))
    simpan('unduhan.json',R); print(R)
