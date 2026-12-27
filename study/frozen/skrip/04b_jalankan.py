# Menjalankan 04_eksternal.py yang beku, tanpa mengubahnya. Hanya fungsi simpan yang diganti: x.item() gagal untuk larik numpy (AMANDEMEN 1).
import sys,json,runpy; from pathlib import Path; H=Path(__file__).parent; sys.path.insert(0,str(H)); import umum
def simpan(nama,o): (umum.HASIL/nama).write_text(json.dumps(o,indent=1,default=lambda x:x.tolist() if hasattr(x,'tolist') else str(x),ensure_ascii=False),'utf8')
umum.simpan=simpan
if __name__=='__main__': runpy.run_path(str(H/'04_eksternal.py'),run_name='__main__')
