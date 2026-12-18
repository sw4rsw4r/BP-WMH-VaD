from metadata import D
from urllib.request import urlopen
from concurrent.futures import ThreadPoolExecutor
import gzip, time
ld=D/'eur_w_ld_chr'
ld.mkdir(exist_ok=True)
def fetch(i):
    p=ld/f'{i}.l2.ldscore.gz'
    url="https://raw.githubusercontent.com/JonJala/mtag/master/ld_ref_panel/eur_w_ld_chr/"+p.name
    for attempt in range(4):
        try:
            raw=p.read_bytes() if p.exists() else urlopen(url,timeout=40).read()
            data=gzip.decompress(raw)
            if i==1:print(data[:125])
            assert data.count(b'\n')>7000 and b'CHR' in data[:50]
            if not p.exists():p.write_bytes(raw)
            return data.count(b'\n')-1
        except Exception as e:
            print(i,str(e))
            if attempt==3:raise
            time.sleep(2**attempt)
if __name__=='__main__':
    with ThreadPoolExecutor(5) as pool:print(sum(pool.map(fetch,range(1,23))))
