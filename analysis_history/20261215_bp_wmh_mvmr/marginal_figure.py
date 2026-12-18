"""Rebuild regional manuscript plot, preserving historic median/Egger estimates."""
from prepare import *
import re
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator, FixedLocator, FixedFormatter
from matplotlib.lines import Line2D

def run():
    path=HIST/'20261112_claude_if_checks/results'
    src=(ROOT/'scripts/plot_main_figures_stroke_bp_wmh_vad.R').read_text(encoding='utf8')
    def old(name):
        s=src.split(name+' <- data.frame(')[1].split('\n)')[0]
        return np.array([[float(n) for n in re.search(z+r' = c\(([^)]+)\)',s)[1].strip().split(',')] for z in ('estimate','lower','upper')]).T.reshape(3,3,3)
    a,b=old('eur_wmh'),old('vad_total')
    t=['DBP','SBP','PP']
    marg=pd.read_table(path/'r13_ivw.tsv')
    beta=pd.read_table(path/'bp_wmh_ivw.tsv').set_index('exposure').loc[t]
    total=marg[marg.outcome=='R12'].set_index('exposure').loc[t]
    assert np.allclose(a[:,0],beta[['beta','lo','hi']],atol=1e-6)
    assert np.allclose(b[:,0],total[['OR','OR_lo','OR_hi']],atol=1e-6)
    prod=[]; effects=[]
    for ep in ['R12','R13']:
        v=pd.read_table(path/f'{ep.lower()}_products.tsv').set_index('exposure').loc[t]
        prod.append(v[['indirect_OR','indirect_lo','indirect_hi']].to_numpy())
        effects.append(marg[marg.outcome==ep].set_index('exposure').loc[t][['OR','OR_lo','OR_hi']].to_numpy())
    plt.rcParams.update({'font.family':'Arial','font.size':10,'pdf.fonttype':42})
    fig=plt.figure(figsize=(8.35,6.65))
    ink='#142a40'; muted='#536778'; teal='#00716a'
    lines=[]
    def panel(x,y,label,dat,lim,ticks,legend,unit,linear=False):
        ax=fig.add_axes([x+.073,y,.373,.277])
        fig.text(x+.008,y+.295,label,fontsize=12.4,color=ink,weight='bold')
        if not linear:ax.set_xscale('log')
        ax.set_xlim(*lim);ax.set_ylim(-.52,2.52)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FixedFormatter([str(z) for z in ticks]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#9caebd')
        ax.tick_params(axis='x',color='#9caebd',labelcolor=muted,labelsize=9,length=3)
        ax.set_yticks([2,1,0],t,color=ink)
        ax.tick_params(axis='y',length=0)
        ax.set_xlabel(unit,color=muted)
        ax.axvline(0 if linear else 1,c='#586671',lw=.9,ls='--')
        for i in range(3):
            for j,name in enumerate(legend):
                pt,lo,hi=dat[i,j]
                color=[ink,teal,muted][j]
                offset=((len(legend)-1)/2-j)*.235
                assert lim[0]<lo<=pt<=hi<lim[1]
                ax.errorbar(pt,2-i+offset,xerr=[[pt-lo],[hi-pt]],fmt=['o','s','^'][j],
                            mfc=color if j==1 else 'white',mec=color,color=color,markersize=5,
                            elinewidth=1.2,capsize=2,markeredgewidth=1.2)
                lines.append([label,t[i],name,pt,lo,hi])
    def key(y,leg):
        handles=[Line2D([],[],lw=0,marker=['o','s','^'][i],color=[ink,teal,muted][i],mfc=teal if i==1 else 'white',ms=5.3,label=n) for i,n in enumerate(leg)]
        fig.legend(handles=handles,loc='center',bbox_to_anchor=(.5,y),frameon=False,ncol=len(leg),labelcolor=ink,columnspacing=2,handletextpad=.22)
    leg=['IVW','Weighted median','MR-Egger']
    e=['FinnGen R12','FinnGen R13']
    panel(.018,.626,'A   Blood pressure and WMH',a,(-.1,.36),[-.1,0,.1,.2,.3],leg,'WMH coefficient per 10 mm Hg',True)
    panel(.513,.626,'B   Vascular dementia in R12',b,(.69,1.99),[.75,1,1.25,1.5,1.9],leg,'Total odds ratio per 10 mm Hg')
    key(.516,leg)
    panel(.018,.129,'C   Total associations',np.stack(effects,axis=1),(.81,1.68),[.85,1,1.2,1.4,1.6],e,'Total odds ratio per 10 mm Hg')
    panel(.513,.129,'D   Pathway through WMH',np.stack(prod,axis=1),(.97,1.22),[1,1.05,1.1,1.15,1.2],e,'Indirect odds ratio per 10 mm Hg')
    key(.022,e)
    pd.DataFrame(lines,columns=['panel','trait','method_or_release','estimate','lower','upper']).to_csv(OUT/'figure1.tsv',sep='\t',index=False)
    fig.savefig(OUT/'Figure1.png',dpi=450)
    fig.savefig(OUT/'Figure1.pdf')
    plt.close(fig)

if __name__=='__main__':run()
