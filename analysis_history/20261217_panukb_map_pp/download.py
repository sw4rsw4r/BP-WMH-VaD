from metadata import D,prefix
import requests,json,hashlib,os,time,concurrent.futures as cf,threading
sources=json.loads((D/'source.json').read_text())
jobs=[]
tls=threading.local()
def check(path,md):
    with path.open('rb') as f:return hashlib.file_digest(f,'md5').hexdigest()==md
def get(job):
    url,target,start,end,total=job
    if not hasattr(tls,'s'):tls.s=requests.Session()
    for attempt in range(7):
        try:
            with tls.s.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=(12,45)) as f:
                if f.status_code!=206 or f.headers.get('Content-Range')!=f'bytes {start}-{end}/{total}':raise ValueError((f.status_code,f.headers.get('Content-Range')))
                data=f.content
                assert len(data)==end-start+1
                with open(target,'r+b') as dest:
                    dest.seek(start)
                    dest.write(data)
            return job
        except Exception as e:
            print('Retry:',start,attempt,str(e)[:160],flush=True)
            if attempt==6:raise
            time.sleep(min(2**attempt,20))
t0=time.time()
files={}
for r in sources:
    for k in ['_tabix','']:
        f=D/r['filename'+k]; total=int(r['size_in_bytes'+k]); md=r['md5_hex'+k]
        if f.exists() and check(f,md):
            print('Already verified:',f.name)
            continue
        p=f.with_suffix(f.suffix+'.part'); ledger=p.with_suffix('.done')
        if not p.exists() or p.stat().st_size!=total:
            with open(p,'wb') as fo:fo.truncate(total)
            ledger.write_text('')
        done=set(map(int,ledger.read_text().split())) if ledger.exists() else set()
        url=prefix+r['aws_path'+k].split('s3://pan-ukb-us-east-1/')[1]
        step=8*1024*1024
        files[p]=(f,md,ledger)
        for a in range(0,total,step):
            if a not in done:jobs.append((url,p,a,min(a+step,total)-1,total))
print('Ranges',len(jobs),flush=True)
remaining={p:sum(j[1]==p for j in jobs) for p in files}
def finalize(p):
    f,md,ledger=files[p]
    if check(p,md):
        p.replace(f)
        ledger.unlink(missing_ok=True)
        print('Verified',f.name,md,flush=True)
    else:
        ledger.write_text('')
        raise RuntimeError('MD5 error on '+str(p))
for p in remaining:
    if remaining[p]==0:finalize(p)
with cf.ThreadPoolExecutor(10) as pool:
    futures=[pool.submit(get,j) for j in jobs]
    received=0
    for i,q in enumerate(cf.as_completed(futures),1):
        url,p,a,b,n=q.result()
        received+=b-a+1
        with files[p][2].open('a') as l:l.write(str(a)+'\n')
        remaining[p]-=1
        if i%16==0 or i==1:print(i,'/',len(jobs),round(received/1e6),'MB',round(received/1e6/(time.time()-t0),2),'MB/s',flush=True)
        if remaining[p]==0:finalize(p)
print('Done in',round(time.time()-t0,1),'s')
