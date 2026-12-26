"""Summarize the ranked curves, treating identical scores as one threshold.
The empirical false discovery proportion is the x coordinate called FDR in the paper.
"""
from pathlib import Path
import pandas as pd, numpy as np
root=Path('checks/s7')
datasets=['experimental','independent','correlated']
labels={'old':'22 cells','new':'21 cells','tx':'Transcript','gene':'Gene'}
def scores(case):
    b=pd.read_csv(root/(case+'_fits.csv.gz'))
    t=pd.read_csv(root/(case+'_s3.csv.gz'))
    assert b[['gene','truth']].equals(t[['gene','truth']]) and len(b)==38010
    return b.merge(t,on=['gene','truth'],validate='one_to_one')
def curve(d,key,conv=False,alternate=False):
    truth=d.truth.copy()
    if alternate:
        alt=pd.read_csv(root/'correlated_truth.csv')
        truth=d.gene.isin(alt.gene)
    p=d['p'+key].copy()
    if conv:
        stat=('converged_'+key) if key in ('new','old') else 'ok'+key
        p[d[stat]!=1]=np.nan
    a=pd.DataFrame({'p':p,'tp':truth.astype(int)}).dropna().groupby('p').tp.agg(['sum','size']).cumsum()
    x=a['size'].to_numpy();y=a['sum'].to_numpy()
    return pd.DataFrame({'p':a.index,'n':x,'tp':y,'fdp':(x-y)/x,'sensitivity':y/truth.sum()})
def best(c,alpha):
    z=c.loc[c.fdp<=alpha]
    return (int(z.tp.iloc[-1]),z.sensitivity.iloc[-1]) if len(z) else (0,0.)
def main():
    data=[];changes=[];traces=[]
    for case in datasets:
        d=scores(case)
        for key in labels:
            for scenario in ['primary','converged']+(['table_gene_ids'] if case=='correlated' else []):
                c=curve(d,key,scenario=='converged',scenario=='table_gene_ids')
                a=c.iloc[-1]
                r={'case':case,'model':key,'scenario':scenario,'measured':int(a.n),'totalDE':int(round(a.tp/a.sensitivity)),'testedDE':int(a.tp),'last_fdp':a.fdp,'last_sensitivity':a.sensitivity}
                for p in (5,10,20,25):
                    r['tp'+str(p)],r['s'+str(p)]=best(c,p/100)
                data.append(r)
                if scenario=='primary':
                    c['case']=case;c['model']=key;traces.append(c)
        r=dict(case=case,inputs_changed=int((d.nnew!=d.nold).sum()),eligible_changed=int(((d.nnew!=d.nold)&(d.nold<=52)).sum()),became_testable=int((d.pold.isna() & d.pnew.notna()).sum()),over_cap=int((d.pold.notna() & d.pnew.isna()).sum()))
        for kind,pre,post in [('p','pold','pnew'),('bh','old_bh','new_bh')]:
            i=d[pre]<.05;j=d[post]<.05
            r[kind+'_original']=int(i.sum());r[kind+'_revised']=int(j.sum())
            r[kind+'_lost']=int((i&~j).sum());r[kind+'_gained']=int((j&~i).sum())
        changes.append(r)
    tab=pd.DataFrame(data)
    tab.to_csv(root/'metrics.csv',index=False)
    pd.DataFrame(changes).to_csv(root/'decisions.csv',index=False)
    pd.concat(traces).to_csv(root/'curves.csv.gz',index=False)
    for name in ['primary','converged','table_gene_ids']:
        print(tab.loc[(tab.scenario==name)&tab.model.isin(['old','new']),['case','model','testedDE','totalDE','last_sensitivity','last_fdp','tp5','s5','tp10','s10']].round(5).to_string(index=False))
    print(pd.DataFrame(changes).to_string(index=False))
if __name__=='__main__':main()
