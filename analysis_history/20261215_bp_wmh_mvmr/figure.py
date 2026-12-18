"""Forest plot with separate axes for the mediator coefficient and pathway OR."""
from prepare import *
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator, FixedLocator, FixedFormatter
import matplotlib.font_manager as fm

def draw():
    main=pd.read_table(OUT/'adjusted.tsv').query("grid=='full'").set_index(['model','release'])
    both=pd.read_table(OUT/'both_bp.tsv').query("design=='bp_union' & rho_bp_bp==0.5 & rho_bp_wmh==0").set_index(['trait','release'])
    plt.rcParams.update({'font.family':'Arial','font.size':10,'pdf.fonttype':42})
    fig=plt.figure(figsize=(8.35,7.10))
    ink='#142a40'; muted='#4f6070'; teal='#00716a'
    fig.text(.015,.962,'A   White matter hyperintensities and vascular dementia',fontsize=13,weight='bold',color=ink)
    fig.text(.015,.574,'B   Indirect estimates per 10 mm Hg higher blood pressure',fontsize=13,weight='bold',color=ink)
    lines=[]
    def panel(y,h,rows,xlim,ticks,units):
        ax=fig.add_axes([.358,y,.338,h])
        ax.set_xscale('log'); ax.set_xlim(*xlim); ax.set_ylim(-.55,len(rows)-.45)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(FixedFormatter([str(v) for v in ticks]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_visible(False)
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#9caebd')
        ax.tick_params(axis='x',color='#9caebd',labelcolor=muted,labelsize=9,length=3)
        ax.axvline(1,c='#586671',lw=.9,ls='--')
        for xx,txt in [(.015,units),(.29,'Release'),(.724,'Odds ratio (95% CI)')]:
            fig.text(xx,y+h+.007,txt,fontsize=10.1,color=muted,weight='bold')
        for i,(label,t,key) in enumerate(rows):
            z=len(rows)-1-i
            ypos=y+(z+.55)*h/(len(rows)+.1)
            fig.text(.015,ypos,label,va='center',weight='bold',color=ink,fontsize=10)
            for ep,offset,col,marker in [('R12',.17,ink,'o'),('R13',-.17,teal,'s')]:
                rec=main.loc[t,ep] if key!='product_OR' else both.loc[t,ep]
                b,lo,hi=[rec[key+suf] for suf in ('','_lo','_hi')]
                assert xlim[0]<lo<=b<=hi<xlim[1]
                ax.errorbar(b,z+offset,xerr=[[b-lo],[hi-b]],fmt=marker,mfc=('white' if marker=='o' else col),
                            mec=col,color=col,markersize=5.4,elinewidth=1.25,capsize=2.5,markeredgewidth=1.3)
                yy=ypos+offset*h/(len(rows)+.1)
                fig.text(.294,yy,ep,color=col,va='center',fontsize=9.2)
                fig.text(.724,yy,f'{b:.3f}  ({lo:.3f}–{hi:.3f})',color=col,va='center',fontsize=10)
                lines.append([label,ep,key,b,lo,hi])
    panel(.68,.223,[('Adjusted for DBP','DBP','WMH_OR'),('Adjusted for SBP','SBP','WMH_OR'),('Adjusted for both','DBP+SBP','WMH_OR')],
          (.9,2.7),[1,1.25,1.5,2,2.5],'WMH model')
    panel(.066,.45,[(f'{t}, {n}',t,k) for t in BP for n,k in [('one BP term','indirect_OR'),('both BP terms','product_OR'),('difference','difference_OR')]],
          (.90,1.30),[.9,1,1.1,1.2,1.3],'BP model or contrast')
    pd.DataFrame(lines,columns=['label','release','measure','OR','lower','upper']).to_csv(OUT/'figure2.tsv',sep='\t',index=False)
    fig.savefig(OUT/'Figure2.png',dpi=450)
    fig.savefig(OUT/'Figure2.pdf')
    fig.savefig(OUT/'figure_check.png',dpi=110)
    plt.close(fig)

if __name__=='__main__':draw()
