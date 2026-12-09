from pathlib import Path
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import softmax
from check_continuous import sample
p=Path(__file__).resolve().parent
out=p.parent
ink='#17374c';teal='#00776d';ochre='#b65516';mid='#526779'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,
'text.color':ink,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.spines.right':False,
'axes.spines.top':False,'axes.spines.left':False,'axes.spines.bottom':False,
'xtick.color':mid,'ytick.color':mid,'axes.titlesize':10,'axes.titleweight':'bold',
'axes.labelsize':9,'legend.fontsize':8,'legend.frameon':False,'axes.titlepad':10})
def pair():
    fig,(a,b)=plt.subplots(1,2,figsize=(7.08,2.49))
    fig.subplots_adjust(left=.076,right=.979,bottom=.204,top=.81,wspace=.284)
    for ax in [a,b]:
        ax.set_axisbelow(True);ax.grid(axis='y',color='#d4dfe3',lw=.6)
        ax.tick_params(axis='both',length=0,pad=4,labelsize=8)
    return fig,a,b
def save(fig,name):
    fig.savefig(out/(name+'.pdf'),metadata={'Title':{'Figure_1':'Conditional moments in a balanced Gaussian mixture','Figure_2':'Best-pair and optimal common-weight risk ratios'}[name],'Creator':'Matplotlib','CreationDate':None})
    plt.close(fig)
def model():
    fig,a,b=pair()
    t=np.linspace(-4,22,1601);mu=6*np.arange(4)
    u=np.array([.5,.5,1/6,1/6]);v=np.array([1/6,.5,1/6,.5])
    masses=1/(u*v);assert masses.sum()==64
    logp=np.log(masses/64)[None,:]-.5*(t[:,None]-mu)**2
    density=np.exp(logp).sum(axis=1)/np.sqrt(2*np.pi)
    var=softmax(logp,axis=1)@(u*v)
    a.fill_between(t,0,density,color='#d4ece8');a.plot(t,density,color=teal,lw=1.65)
    for x in (a,b):
        x.set_xlim(-4,22);x.set_xticks(mu);x.set_xlabel('Observation $t$')
    for i,lab in enumerate(['(1, 3)','(1, 4)','(2, 3)','(2, 4)']):
        a.text(mu[i],masses[i]/64/np.sqrt(2*np.pi)+.012,lab,ha='center',size=8)
    a.set_ylim(0,.27);a.set_yticks([0,.1,.2]);a.set_title('(a)  Observation density',loc='left')
    b.plot(t,var,color=teal,lw=1.8);b.axhline(.5,color=ink,ls=(0,(4,2)),lw=1.25)
    b.set_ylim(0,.63);b.set_yticks([0,.25,.5])
    b.text(-3.5,.535,'Conditional mean',ha='left',size=8.5)
    b.text(7.9,.29,'Conditional variance',size=8.25,color=teal)
    b.set_title('(b)  Conditional moments',loc='left')
    save(fig,'Figure_1')
def optim():
    data=json.loads((p/'direct.json').read_text())['results']
    fig,a,b=pair()
    a.set_title('(a)  Fixed-contrast objective',loc='left')
    U=np.unique(np.r_[np.linspace(0,1,501),np.logspace(-12,-2,100),1-np.logspace(-12,-2,100)])
    for d,col,style in [(.5,ink,'-'),(2,teal,'--'),(4,ochre,'-.')]:
        fun,_=sample(d,64)
        a.plot(U,[fun(x) for x in U],lw=1.65,color=col,ls=style,label=r'$\delta=%g$'%d)
    a.set(ylim=(0,1.035),xlim=(0,1),xticks=np.linspace(0,1,6),
          yticks=[0,.25,.50,.75,1],xlabel='Contrast parameter $z$')
    a.legend(loc='upper left',bbox_to_anchor=(-.02,1.08),labelspacing=.23,handlelength=1.8)
    b.set_title('(b)  Fraction of risk captured',loc='left')
    x=np.array([row['delta'] for row in data])
    y=np.array([.5*(float(row['certified_lower'])+float(row['certified_upper'])) for row in data])
    pairval=np.array([.5*(float(row['pair_lower'])+float(row['pair_upper'])) for row in data])
    b.plot(x,y,color=teal,lw=1.6,marker='o',ms=4.6,label='Global optimum')
    b.plot(x,pairval,color=ochre,lw=1.25,ls='--',marker='s',mfc='white',ms=3.5,label='Best pair')
    b.set(xlim=(0,10.15),ylim=(.695,1.01),xticks=[0,2,4,6,8,10],yticks=[.7,.8,.9,1],
          xlabel=r'Center separation $\delta$')
    b.axhline(5/7,color=ink,ls=(0,(2.5,2)),lw=.85)
    b.text(.15,.724,'Limit 5/7',size=8)
    b.legend(loc='upper right',handlelength=2.1)
    save(fig,'Figure_2')
if __name__=='__main__':model();optim()
