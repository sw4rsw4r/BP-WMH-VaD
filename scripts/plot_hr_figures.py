"""Draw Figures 1-2 and the graphical abstract of the Hypertension Research submission from saved estimates.

Inputs: analysis_history/20261215_bp_wmh_mvmr/results/figure1.tsv and figure2.tsv.
Outputs: figures/ (vector PDF, Arial) plus PNG previews and the graphical abstract text.
Run from any folder: python scripts/plot_hr_figures.py
"""
from pathlib import Path
import csv, math
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import fitz
P=Path(__file__).resolve().parents[1]
D=P/'analysis_history/20261215_bp_wmh_mvmr/results'
O=P/'figures'
O.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,'pdf.compression':9})
def load(fn):
    with (D/f'{fn}.tsv').open(encoding='utf8',newline='') as r:return list(csv.DictReader(r,delimiter='\t'))
data=load('figure1'); sec=load('figure2')
def fig(h):
    global W,H,f,ax
    W,H=180*72/25.4,h*72/25.4
    f=plt.figure(figsize=(W/72,H/72),dpi=120,facecolor='white')
    ax=f.add_axes([0,0,1,1]);ax.axis('off');ax.set_xlim(0,W);ax.set_ylim(H,0)
def txt(x,y,s,size=10,b=False,c='#181818',ha='left',it=False):
    return ax.text(x,y,s,fontsize=size,weight='bold' if b else 'normal',color=c,ha=ha,va='center',style='italic' if it else 'normal')
def line(x,y,x1,y1,col='#303030',width=1,style='-'):
    ax.plot([x,x1],[y,y1],color=col,lw=width,ls=style,solid_capstyle='butt')
def draw_pt(x,y,lo,hi,mark,colour,fill):
    line(lo,y,hi,y,colour,1.25)
    for end in [lo,hi]:line(end,y-2.6,end,y+2.6,colour)
    ax.plot(x,y,marker=mark,ms=5.5,markerfacecolor=colour if fill else 'white',markeredgecolor=colour,markeredgewidth=1.2)
def save(n):
    path=O/f'{n}.pdf'
    f.savefig(path,metadata={'Title':n,'Author':'Seongwon Hwang','Creator':'Matplotlib'})
    plt.close(f)
    pdf=fitz.open(path)
    assert not pdf[0].get_images() and len(pdf[0].get_drawings())>4
    assert abs(pdf[0].rect.width-W)<.01
    for t in pdf[0].get_text('words'):
        assert t[0]>=0 and t[1]>=0 and t[2]<W and t[3]<H,t
    pdf[0].get_pixmap(dpi=150).save(str(O/f'{n}.png'))
    print(path,round(W,1),round(H,1))
def triple(r):return tuple(float(r[k]) for k in (['OR','lower','upper'] if 'OR'in r else ['estimate','lower','upper']))
def ci(z):
    b,l,h=z
    return (f'{b:.3f} ({l:.3f} to {h:.3f})' if l<0 else f'{b:.3f} ({l:.3f}–{h:.3f})').replace('-','−')
def axis(lo,hi,left,right,linear=False):
    fn=(lambda n:n) if linear else math.log
    return lambda val:left+(right-left)*(fn(val)-fn(lo))/(fn(hi)-fn(lo))
def panel(y,key,label,rows,lim,ticks,first,second,n,gap=16,linear=False):
    x=axis(*lim,199,363,linear)
    txt(6,y,key,13,True)
    txt(27,y,label,12.4,True)
    y+=21
    txt(7,y,first,9.6,True)
    namex=69 if linear else 143
    txt(namex,y,second,9.6,True)
    txt(502,y,'Coefficient (95% CI)' if linear else 'Odds ratio (95% CI)',9.6,True,ha='right')
    line(6,y+10,503,y+10)
    y+=20
    last=y+gap*(len(rows)-1)+5*(len(rows)//n-1)
    null=x(0 if linear else 1)
    line(null,y-9,null,last+10,'#787878',1,(0,(3,2)))
    for i,(lab,tag,r) in enumerate(rows):
        if not i%n:
            if i:y+=5
            txt(7,y+(n-1)*gap/2,lab,9.9,True)
        txt(namex,y,tag,9.6)
        z=triple(r)
        assert lim[0]<z[1]<z[0]<z[2]<lim[1]
        draw_pt(x(z[0]),y,x(z[1]),x(z[2]),['o','s','^'][i%n],['#141414','#141414','#484848'][i%n],i%n==1)
        txt(502,y,ci(z),9.8,ha='right')
        y+=gap
    assert abs(y-gap-last)<.0001
    line(199,last+10,363,last+10)
    for t in ticks:
        line(x(t),last+10,x(t),last+13)
        txt(x(t),last+20,str(t).replace('-','−'),9,ha='center')
    return last+48
fig(208)
y=13
for letter,src,title,lim,tick in [
    ('A','A','Blood pressure and white matter hyperintensities',(-.1,.36),[-.1,0,.1,.2,.3]),
    ('B','C','Total association with vascular dementia',(.8,1.66),[.8,1,1.2,1.4,1.6]),
    ('C','D','Indirect association through white matter hyperintensities',(.97,1.2),[1,1.05,1.1,1.15,1.2])]:
    rows=[(r['trait'],r['method_or_release'].replace('FinnGen ',''),r) for r in data if r['panel'].startswith(src)]
    y=panel(y,letter,title,rows,lim,tick,'Trait','Method' if src=='A' else 'Release',3 if src=='A' else 2,15,src=='A')
print('end',y-28,H)
save('Figure 1')
fig(176)
lab={'Adjusted for DBP':'DBP','Adjusted for SBP':'SBP','Adjusted for both':'DBP and SBP'}
def lab2(s):
    trait,q=s.split(', ')
    return trait+{'one BP term':', single pressure','both BP terms':', both pressures','difference':', difference'}[q]
y=panel(13,'A','White matter hyperintensities and vascular dementia',[(lab[r['label']],r['release'],r) for r in sec[:6]],(.9,2.65),[1,1.25,1.5,2,2.5],'Adjusted for','Release',2,17)
y=panel(y,'B','Indirect estimates per 10 mmHg higher blood pressure',[(lab2(r['label']),r['release'],r) for r in sec[6:]],(.9,1.30),[.9,1,1.1,1.2,1.3],'Contrast','Release',2,17)
print('end',y-28,H)
save('Figure 2')
fig(148)
ink='#132e48'; teal='#00685f'; soft='#425569'
txt(10,16,'Do white matter hyperintensities link higher',16,True,ink)
txt(10,36,'blood pressure to vascular dementia?',16,True,ink)
line(10,53,500,53,ink,1.5)
txt(10,71,'Two-step Mendelian randomization',12,True,ink)
txt(10,89,'Blood pressure (up to 757 601 participants) and brain imaging (37 355)',12,False,soft)
txt(10,107,'FinnGen R13 included 4 254 cases of vascular dementia and 471 080 controls.',12,False,soft)
txt(10,139,'Pathway through white matter hyperintensities',13,True,teal)
txt(10,158,'Indirect odds ratio per 10 mmHg higher blood pressure (95% confidence interval)',11.4)
x=axis(.9,1.20,203,359)
line(x(1),171,x(1),274,'#687f91',1,(0,(3,2)))
for i,(s,idx) in enumerate([('Diastolic',7),('Systolic',13),('Diastolic',9),('Systolic',15)]):
    y=185+23*i+8*(i//2)
    if i%2==0:
        txt(10,y+3,('One pressure','Both pressures')[i//2],11.6,True,ink)
        txt(10,y+18,('at a time','in both steps')[i//2],11.6,True,ink)
    txt(116,y,s,12)
    r=sec[idx]
    assert r['release']=='R13' and r['label'].startswith(s[0]+'BP')
    z=triple(r)
    draw_pt(x(z[0]),y,x(z[1]),x(z[2]),'s' if i<2 else 'o',teal if i<2 else ink,i<2)
    txt(500,y,ci(z),12,False,ink,'right')
line(203,274,359,274,soft)
for t in [.9,1,1.1,1.2]:
    line(x(t),274,x(t),277,soft)
    txt(x(t),287,f'{t:.1f}',10.5,False,soft,'center')
line(10,305,500,305,ink,1.25)
txt(10,324,'White matter hyperintensities may partly mediate the association.',12.5,True,teal)
txt(10,344,'UK Biobank, an independent outcome sample, gave a similar diastolic',12,False,ink)
txt(10,361,'estimate (1.098, 1.010–1.193). Weak instruments and imprecise joint',12,False,ink)
txt(10,378,'estimates limit attribution to diastolic or systolic pressure.',12,False,ink)
txt(10,405,'Hypertension Research',12,True,ink)
txt(500,405,'Seongwon Hwang',12,False,ink,'right')
save('Graphical Abstract Image')
text=('Genetically predicted diastolic blood pressure was associated with vascular dementia partly through white matter hyperintensities in FinnGen, and UK Biobank gave a similar estimate. Hyperintensities remained associated with vascular dementia after adjustment for both pressures and stroke liability. Weak instruments and imprecise joint estimates limit attribution to either pressure component.')
assert len(text.split())<=50
(O/'Graphical Abstract Text.txt').write_text(text+'\n',encoding='ascii')
print(len(text.split()),'words')
