"""Run nine unconstrained, pairwise regressions or parse the deposited LDSC logs."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse
import csv
import math
import re
import subprocess

HERE = Path(__file__).resolve().parent
OUT = HERE / 'results'
PAIRS = [('DBP','SBP'),('DBP','WMH'),('SBP','WMH')] + [
    (t, ep) for ep in ['R13','R12'] for t in ['DBP','SBP','WMH']]


def parse(pair):
    x,y = pair
    log = (OUT/'logs'/f'{x}_{y}.log').read_text(encoding='ascii')
    assert 'Version 1.0.1' in log and 'ERROR' not in log and 'Analysis finished' in log
    n = int(re.search(r'(\d+) SNPs with valid alleles',log).group(1))
    a,b,ab = [tuple(map(float,p)) for p in re.findall(
        r'^Intercept: ([-+.\deE]+) \(([-+.\deE]+)\)',log,re.M)]
    rho = ab[0]/math.sqrt(a[0]*b[0])
    assert abs(rho)<1 and n>400000
    return dict(x=x,y=y,n_snp=n,int_x=a[0],se_x=a[1],int_y=b[0],se_y=b[1],
                cross_intercept=ab[0],cross_se=ab[1],rho=rho)


def run(pair):
    x,y = pair
    name = f'{x}_{y}'
    cmd = [str(args.python2.resolve()),'-B',str(args.ldsc.resolve()),
           '--rg',f'{x}.sumstats,{y}.sumstats','--ref-ld-chr','eur_w_ld_chr/',
           '--w-ld-chr','eur_w_ld_chr/','--two-step','30','--out',name]
    subprocess.run(cmd,cwd=args.work,check=True,stdout=subprocess.DEVNULL)
    log=(args.work/(name+'.log')).read_text(encoding='ascii')
    if 'ERROR' in log or 'Analysis finished' not in log:
        raise RuntimeError(log[-1200:])
    (OUT/'logs'/(name+'.log')).write_text('\n'.join(line.rstrip() for line in log.splitlines())+'\n',encoding='ascii')
    print(name,'complete',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--work',type=Path)
    parser.add_argument('--python2',type=Path)
    parser.add_argument('--ldsc',type=Path)
    parser.add_argument('--jobs',type=int,default=1)
    args=parser.parse_args()
    if args.work:
        assert args.python2 and args.ldsc
        (OUT/'logs').mkdir(exist_ok=True,parents=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(run,PAIRS))
    rows = [parse(pair) for pair in PAIRS]
    with (OUT/'intercepts.tsv').open('w',newline='',encoding='ascii') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
        out.writeheader()
        out.writerows(rows)
    for row in rows:
        print(row['x'],row['y'],round(row['rho'],5))
