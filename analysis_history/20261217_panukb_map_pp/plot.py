"""Forest plot for review, using paired chromosome jackknife results."""
from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter, NullLocator
from matplotlib.patches import Rectangle
d=Path(__file__).parent/'results'
summ=pd.read_table(d/'sensitivity.tsv')
stages=pd.read_table(d/'stage_split.tsv')
colors=['#135c87','#aa5015']
ink='#102e43';gray='#415a6b';muted='#567080'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.unicode_minus':False})
fig=plt.figure(figsize=(11.4,7.55),facecolor='white')
def text(x,y,s,sz=10.5,color=ink,bold=False,ha='left'):
    fig.text(x,y,s,ha=ha,va='center',color=color,fontsize=sz,weight='bold' if bold else 'normal')
text(.04,.952,'Blood pressure, white matter hyperintensities and vascular dementia',17.6,ink,True)
text(.04,.907,'Indirect odds ratios per 10 mmHg higher genetically predicted pressure, holding the other pressure constant',11,gray)
text(.04,.846,'Model',10,muted,True)
text(.298,.846,'Outcome cohort',10,muted,True)
text(.619,.846,'Indirect OR',10,muted,True,'center')
text(.966,.846,'OR (95% CI)',10,muted,True,'right')
def line(y):
    fig.add_artist(plt.Line2D([.04,.967],[y,y],color='#cddae0',linewidth=.9,transform=fig.transFigure))
line(.821)
a=fig.add_axes([.45,.238,.334,.58])
a.set_xscale('log');a.set_xlim(.905,1.166);a.set_ylim(0,5)
ticks=[.92,.96,1,1.04,1.08,1.12,1.16]
a.xaxis.set_major_locator(FixedLocator(ticks));a.xaxis.set_major_formatter(FixedFormatter([f'{q:.2f}' for q in ticks]))
a.xaxis.set_minor_locator(NullLocator());a.tick_params(axis='x',length=0,pad=7,labelsize=9.2,colors=gray)
a.set_yticks([])
for sp in a.spines.values():sp.set_visible(False)
for tick in ticks:a.axvline(tick,c='#617889' if tick==1 else '#dde5ea',lw=1.2 if tick==1 else .6,ls='--' if tick==1 else '-',zorder=1)
for n,(lbl,sub,kind,trait) in enumerate([('MAP adjusted for PP','Full instrument sets','main','MAP'),('PP adjusted for MAP','Full instrument sets','main','PP'),('MAP adjusted for PP','Shared variants in both cohorts','common_all','MAP'),('MAP adjusted for PP','Top 100 BP variants in step 2','split','MAP'),('MAP adjusted for PP','Top 100 BP variants in both steps','top100','MAP')]):
    mid=4.5-n
    Y=lambda y:.238+.58*y/5
    if n:line(Y(mid+.5))
    text(.04,Y(mid+.15),lbl,10.6,ink,True)
    text(.04,Y(mid-.17),sub,9.25,gray)
    for i,cohort in enumerate(['R13','UKB']):
        y=mid+(.17 if i==0 else -.17)
        if kind=='split':
            row=stages.query('cohort==@cohort and stage1=="main" and stage2=="top100"').iloc[0]
        else:
            row=summ.query('cohort==@cohort and label==@kind').iloc[0]
        pt,lo,hi=[row['indirect_'+trait+w] for w in ('','_lo','_hi')]
        text(.298,Y(y),['FinnGen R13','UK Biobank'][i],10,colors[i])
        text(.966,Y(y),f'{pt:.3f} ({lo:.3f}–{hi:.3f})',10.3,ink,n==0,'right')
        a.plot([lo,hi],[y,y],color=colors[i],lw=1.7,zorder=3)
        a.scatter(pt,y,marker=['o','D'][i],s=45,c=colors[i],edgecolor='white',lw=.6,zorder=4)
line(.237)
text(.04,.154,'MAP = mean arterial pressure. PP = pulse pressure. BP = blood pressure. Both stages include MAP and PP.',9.8,gray)
text(.04,.121,'The cohorts share the first stage. The UK Biobank outcome also overlaps the BP and brain imaging samples.',9.8,gray)
text(.04,.088,'Conditional F for the imaging trait was 3.62 in FinnGen and 3.71 in UK Biobank in the full models.',9.8,gray)
text(.04,.039,'Exploratory analysis    /    Pan-UK Biobank, European ancestry    /    Qhet with chromosome jackknife    /    Nominal 95% intervals',9.25,muted)
fig.savefig(d/'map_pp_forest.png',dpi=168)
fig.savefig(d/'preview.png',dpi=98)

