from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib import transforms
mpl.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#A1B2BA','axes.titleweight':'bold','axes.labelcolor':'#365060','xtick.color':'#365060','ytick.color':'#365060','xtick.major.size':0,'ytick.major.size':0,'pdf.fonttype':42,'svg.fonttype':'none','text.color':'#112F40','lines.solid_capstyle':'round'})
ink='#102F40';gray='#445F6A';pale='#E1E9E9';teal='#00776C';gold='#B55619';slate='#526889';blu='#2071A0';mint='#E4F4F0'
cols=[slate,gold,teal]
arms=['Obs','Lev','Lev+5FU']
labels=['Observation','Levamisole','Lev + 5-FU']
def rd(k):return pd.read_csv('results/'+k+'.csv')
km=rd('km');risk=rd('at_risk').set_index(['group','rx']);y5=rd('year5').set_index(['group','rx'])
cox=rd('cox').query("scenario=='primary'").set_index(['model','term'])
def curve(ax,group='All',s=13,at=True,end=6,step=1,pooled=False):
    ts=np.arange(0,end+1,step)
    ax.set_xlim(0,end);ax.set_ylim(0,1.015);ax.set_xticks(ts)
    ax.set_yticks([0,.25,.5,.75,1],['0','25','50','75','100'])
    ax.tick_params(labelsize=s,pad=s*.38)
    ax.grid(axis='y',color=pale,lw=s*.065)
    ax.axvline(5,color='#94ADB1',ls=(0,(3,3)),lw=s*.085)
    for i,(g,r,c,lb,ls) in enumerate(zip(['node0','node1'] if pooled else [group]*3,['Pooled']*2 if pooled else arms,[blu,gold] if pooled else cols,['Low','High'] if pooled else ['Obs','Lev','Lev + 5-FU'],['-','--'] if pooled else [(0,(4,2)),(0,(1.3,1.1)),'-'])):
        m=km[(km.group==g)&(km.rx==r)]
        ax.step(np.r_[0,m.time/365.25],np.r_[1,m.S],where='post',color=c,lw=s*.152,ls=ls)
        ax.plot(5,y5.loc[(g,r),'S'],'o',mfc=c,mec='white',mew=.06*s,ms=.47*s)
        if at:
            tr=transforms.blended_transform_factory(ax.transData,ax.transAxes)
            y=-.335-i*.115
            ax.text(-.035,y,lb,transform=ax.transAxes,ha='right',va='center',fontsize=s*.88,color=c,weight='bold')
            for t in ts:ax.text(t,y,str(risk.loc[(g,r),str(t)]),ha='center',va='center',transform=tr,fontsize=s*.94,color=ink)
    ax.set_xlabel('Years of follow-up',fontsize=s,labelpad=.33*s)
    ax.set_ylabel('Overall survival (%)',fontsize=s,labelpad=.38*s)
def forest(ax,s=13):
    z=cox.loc[[('main','Lev'),('main','Lev+5FU'),('interaction','Lev'),('interaction','Lev+5FU'),('interaction','Lev_high'),('interaction','Lev+5FU_high')]]
    yy=[7,6,4,3,1,0]
    ax.set_xscale('log');ax.set_xlim(.4,1.62);ax.set_ylim(-.6,8.6)
    ax.set_yticks([]);ax.set_xticks([.5,.75,1,1.5],['0.50','0.75','1.00','1.50'])
    ax.tick_params(labelsize=s*.92,pad=.35*s)
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.axvline(1,color='#68808B',lw=s*.08,ls=(0,(4,3)))
    tr=transforms.blended_transform_factory(ax.transAxes,ax.transData)
    def txt(x,y,l,**kw):ax.text(x,y,l,transform=tr,va='center',fontsize=s,**kw)
    for y,l in zip([8,5,2],['All patients','Low burden','High burden']):txt(-.76,y,l,weight='bold')
    txt(1.03,8,'HR (95% CI)',weight='bold')
    for i,(y,row) in enumerate(zip(yy,z.itertuples())):
        c=cols[i%2+1]
        ax.plot([row.lower,row.upper],[y,y],lw=s*.15,c=c)
        ax.plot(row.HR,y,'o' if i%2 else 's',mfc=c,mec='white',mew=s*.06,ms=s*.65)
        txt(-.76,y,['Lev','Lev + 5-FU'][i%2],color=c)
        txt(1.03,y,f'{row.HR:.2f} ({row.lower:.2f}–{row.upper:.2f})',color=ink)
    ax.set_xlabel('Hazard ratio',fontsize=s,labelpad=s*.4)
def five(ax,s=13):
    ax.set_xlim(0,83);ax.set_ylim(-.75,3.1)
    ax.set_yticks([]);ax.set_xticks([0,20,40,60,80])
    ax.grid(axis='x',lw=s*.06,color=pale)
    ax.tick_params(labelsize=s*.95,pad=s*.35)
    ax.set_xlabel('Five-year overall survival (%)',fontsize=s,labelpad=s*.42)
    tr=transforms.blended_transform_factory(ax.transAxes,ax.transData)
    for i,(r,c,l) in enumerate(zip(arms,cols,['Obs','Lev','Lev + 5-FU'])):
        a=y5.loc[('All',r)]
        ax.plot([a.lower*100,a.upper*100],[2-i]*2,lw=s*.16,color=c)
        ax.plot(a.S*100,2-i,'o',ms=s*.72,mfc=c,mec='white',mew=.07*s)
        ax.text(-.05,2-i,l,transform=tr,ha='right',va='center',fontsize=s,weight='bold',color=c)
        ax.text(1.03,2-i,f'{a.S*100:.1f} ({a.lower*100:.1f}–{a.upper*100:.1f})',transform=tr,va='center',fontsize=s)
    ax.text(1.03,3,'OS % (95% CI)',transform=tr,va='center',fontsize=s,weight='bold')
def legend(fig,x,y,step,sz):
    for i,(l,c,ls) in enumerate(zip(labels,cols,[(0,(4,2)),(0,(1.3,1.1)),'-'])):
        pos=x+i*step
        fig.add_artist(Line2D([pos,pos+.026],[y,y],color=c,ls=ls,transform=fig.transFigure,lw=sz*.16))
        fig.text(pos+.034,y,l,color=c,fontsize=sz,weight='bold',va='center')
def savefig(f,n):
    f.savefig('figures/'+n+'.pdf',bbox_inches='tight',pad_inches=.25)
    f.savefig('figures/'+n+'.png',dpi=200,bbox_inches='tight',pad_inches=.25)
    plt.close(f)
if __name__=='__main__':
    for group,t in zip(['All','node0','node1'],['All patients','Low nodal burden','High nodal burden']):
        f=plt.figure(figsize=(9,7))
        curve(f.add_axes([.2,.37,.75,.47]),group)
        f.text(.09,.97,t,weight='bold',fontsize=18)
        legend(f,.1,.907,.29,13)
        f.text(.055,.26,'At risk',fontsize=12,color=gray)
        savefig(f,'KM_'+group)
    f=plt.figure(figsize=(9,7))
    curve(f.add_axes([.2,.37,.75,.47]),pooled=True)
    f.text(.09,.97,'Survival by nodal burden',weight='bold',fontsize=18)
    f.text(.14,.90,'Low  (n = 674)',color=blu,fontsize=14,weight='bold')
    f.text(.52,.90,'High  (n = 255)',color=gold,fontsize=14,weight='bold')
    f.text(.055,.26,'At risk',fontsize=12,color=gray)
    savefig(f,'KM_burden')
    f=plt.figure(figsize=(10,6.5))
    forest(f.add_axes([.31,.14,.365,.74]))
    f.text(.03,.94,'Adjusted mortality hazard ratios vs observation',weight='bold',fontsize=18)
    f.text(.03,.008,'Cox models adjusted for age and sex. Subgroups use the interaction model.',fontsize=12,color=gray)
    savefig(f,'forest')
    f=plt.figure(figsize=(10,4))
    five(f.add_axes([.2,.22,.52,.65]))
    savefig(f,'year5')
    sensitivity = rd('sensitivity').iloc[:4]
    f = plt.figure(figsize=(10,4.5))
    ax = f.add_axes([.32,.21,.43,.60])
    ax.set_xlim(-23,33)
    ax.set_ylim(-.65,3.65)
    ax.axvline(0,color=gray,ls='--',lw=1)
    ax.grid(axis='x',color=pale)
    ax.set_xlabel('Difference in 5-year gains (percentage points)',fontsize=12,labelpad=10)
    ax.set_yticks([])
    ax.tick_params(labelsize=11,pad=5)
    tr = transforms.blended_transform_factory(ax.transAxes,ax.transData)
    for i,row in enumerate(sensitivity.itertuples()):
        y = 3-i
        color = slate if i<2 else teal
        lab = ['Original node4','Complete, original node4','Count > 4','Count ≥ 4'][i]
        ax.text(-.04,y,f'{lab}  (n={row.n})',ha='right',va='center',transform=tr,fontsize=12)
        ax.plot([row.lower,row.upper],[y,y],lw=2.5,c=color)
        ax.plot(row.delta_pp,y,'o',ms=9,mfc=color,mec='white')
        ax.text(1.025,y,f'{row.delta_pp:+.1f}  ({row.lower:.1f}, {row.upper:.1f})',
                transform=tr,va='center',color=color,weight='bold',fontsize=12)
    f.text(.02,.93,'Does the estimated benefit depend on the cutoff?',fontsize=18,weight='bold')
    f.text(.02,.856,'High minus low nodal burden  /  Lev + 5-FU vs observation  /  95% confidence intervals',color=gray,fontsize=12)
    f.text(.02,.016,'n counts all three arms. Only combination therapy and observation contribute to the contrast.',fontsize=11,color=gray)
    savefig(f,'threshold')
