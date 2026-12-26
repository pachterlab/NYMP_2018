"""Plot the six reconstructed logistic regression curves and the cutoff comparison."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import pandas as pd,numpy as np
from matplotlib.ticker import PercentFormatter
base=Path('checks/s7')
series=pd.read_csv(base/'curves.csv.gz')
metrics=pd.read_csv(base/'metrics.csv')
metrics=metrics[metrics.scenario=='primary'].set_index(['case','model'])
cases=['experimental','independent','correlated']
names=['Experimental effect sizes','Independent effects','Correlated effects']
ink='#152D43';grey='#445F74';grid='#DBE6EB';teal='#006F6B';blue='#2657A4';orange='#B14410';pale='#F1F7F8'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.0,'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,'pdf.fonttype':42})
def txt(x,y,s,size=9,b=False,c=ink,align='left',**kwargs):
 f.text(x,y,s,ha=align,va='center',size=size,color=c,weight='bold' if b else 'normal',**kwargs)
def rule(y):
 f.add_artist(Line2D([.052,.948],[y,y],color=grid,lw=.8,transform=f.transFigure))
def page(label,title):
 global f
 f=plt.figure(figsize=(9.5,11))
 txt(.052,.959,'NTRANOS, YI, MELSTED AND PACHTER     /     NATURE METHODS     /     2019',8.6,True,teal)
 txt(.948,.959,label,8.4,True,grey,'right')
 txt(.05,.921,title,19,True)
 rule(.068)
 txt(.052,.046,'Reanalysis of three 210-cell simulations from Figshare 7108364',8.5,False,grey,url='https://figshare.com/articles/dataset/Single_Cell_RNA-Seq_Simulations_for_Ntranos_Yi_et_al_2019/7108364')
 txt(.948,.046,'doi.org/10.1038/s41592-018-0303-9',8.5,False,teal,'right',url='https://doi.org/10.1038/s41592-018-0303-9')
def curve(case,key):
 return series[(series.case==case)&(series.model==key)]
def end(case,key):
 r=metrics.loc[(case,key)]
 return r.last_fdp,r.last_sensitivity,1-r.totalDE/38010
def charts():
 page('REANALYSIS     /     S3 AND S7','Where the sensitivity curves end')
 txt(.052,.881,'Each solid curve ends when every gene with a p-value has been counted. The dashed segment adds all genes',9.5,c=grey)
 txt(.052,.862,'without p-values in a single step. The resulting 100% sensitivity has no corresponding p-value threshold.',9.5,c=grey)
 for j,(case,title) in enumerate(zip(cases,names)):
  txt(.211+.304*j,.817,title,10.4,True,ink,'center')
 for rid,(key,lab,c) in enumerate([('tx','S3   Transcript counts',teal),('old','S7   Transcript compatibility counts (TCCs)',blue)]):
  y=.617-rid*.235
  txt(.052,y+.171,lab,10.4,True,c)
  for j,case in enumerate(cases):
   ax=f.add_axes([.097+.304*j,y,.239,.147])
   a=curve(case,key);x1,y1,x2=end(case,key)
   ax.set(xlim=(-.014,1.015),ylim=(-.02,1.07),xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1])
   ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0))
   ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
   if j:ax.set_yticklabels([])
   else:ax.set_ylabel('Sensitivity',size=8.7)
   ax.grid(color=grid,lw=.65);ax.set_axisbelow(True)
   ax.tick_params(length=0,labelsize=8,pad=3)
   ax.spines[:].set_visible(False)
   ax.plot(a.fdp,a.sensitivity,color=c,lw=1.5)
   ax.plot([x1,x2],[y1,1],color=orange,lw=1.35,linestyle=(0,(3,2)))
   ax.scatter([x1],[y1],color=c,edgecolor='white',zorder=5,s=38,lw=.6)
   ax.scatter([x2],[1],color='white',edgecolor=orange,zorder=5,s=21,lw=1.2)
   ax.annotate(f'{y1:.1%}',(x1,y1),xytext=(4,-14),textcoords='offset points',color=c,fontsize=9.5,weight='bold')
 txt(.507,.342,'Observed false discovery proportion (labeled FDR in the paper)',9.2,False,grey,'center')
 rule(.318)
 txt(.052,.291,'Effect of retaining classes observed in exactly 21 of 210 cells',12.3,True)
 txt(.052,.263,'The released S7 code requires 22 cells. Excluding classes with more than 90% zeros requires 21. The table gives',9.35,c=grey)
 txt(.052,.245,'the highest sensitivity at an observed false discovery proportion of at most 5% in each simulation.',9.35,c=grey)
 for x,t in zip([.061,.454,.606,.771,.887],['Simulation','22 cells','21 cells','Change','Extra true hits']):
  txt(x,.213,t,8.8,True,grey,'left' if x<.1 else 'center')
 for j,(case,title) in enumerate(zip(cases,names)):
  y=.184-j*.030
  if j%2==0:f.add_artist(Rectangle((.052,y-.015),.896,.030,transform=f.transFigure,color=pale,zorder=-1))
  a=metrics.loc[(case,'old')];b=metrics.loc[(case,'new')]
  txt(.061,y,title,9.25,True)
  for x,s,c in [(.454,f'{a.s5:.2%}',blue),(.606,f'{b.s5:.2%}',teal),(.771,f'{100*(b.s5-a.s5):+.2f} pp',ink),(.887,f'{int(b.tp5-a.tp5):+}',ink)]:
   txt(x,y,s,9.5,True,c,'center')
 txt(.052,.089,'Changes are in percentage points (pp). Removing the dashed segments leaves every finite threshold unchanged.',8.6,c=grey)
charts()
f.savefig('../S3_S7_reanalysis.pdf');plt.close()
