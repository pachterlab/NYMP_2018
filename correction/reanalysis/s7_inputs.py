"""Read three Figshare archives and the Ensembl 79 FASTA in the paper repository."""
import csv, gzip, hashlib, json, sys, tarfile, shutil
from pathlib import Path
import numpy as np, pandas as pd
from scipy.sparse import csr_matrix
repo=Path('../..')
root=Path('build/s7')
root.mkdir(parents=True,exist_ok=True)
Path('checks/s7').mkdir(parents=True,exist_ok=True)
archives={'independent': '37bc9777e16b7be4f0e5694229da6bdc',
          'correlated':'fa1aad7a299f60dd31e04cbd07fda14e',
          'experimental':'479fa11c447dbde1ca04a9c3c7ae90f9'}
with gzip.open(repo/'notebooks/Homo_sapiens.GRCh38.rel79.cdna.all.utr_mod.fa.gz','rt') as fa:
    records=[(v.split()[0][1:],v.split(' gene:')[1].split()[0])
            for v in fa if v.startswith('>') and '_utr_mod' not in v.split()[0]]
a=pd.DataFrame(records,columns=['tx','gene'])
assert len(a)==173259 and a.tx.is_unique and a.gene.nunique()==38010
a.to_csv(root/'map.tsv',index=False,sep='\t')
geneindex,genes=pd.factorize(a.gene,sort=True)
def extract(f,d):
    for item in f:
        if not item.isfile():continue
        name=Path(item.name).name
        if name=='pseudo_batch.tar.gz':
            with tarfile.open(mode='r|gz',fileobj=f.extractfile(item)) as sub:extract(sub,d)
        if name in ('perturb.tsv','tx_tximport.rds','tximport.rds','matrix.ec','matrix.tsv','batchfile.txt','run_info.json'):
            with (d/name).open('wb') as w:shutil.copyfileobj(f.extractfile(item),w)
            assert (d/name).stat().st_size==item.size
for case in sys.argv[1:] or archives.keys():
    d=root/case
    d.mkdir(exist_ok=True)
    path=Path('build')/(case+'.tar.gz')
    with path.open('rb') as inp:
        md=hashlib.md5()
        for part in iter(lambda:inp.read(2**22),b''):md.update(part)
    assert md.hexdigest()==archives[case]
    with tarfile.open(path,mode='r|gz') as tar:extract(tar,d)
    meta=json.load(open(d/'run_info.json'))
    assert meta['n_targets']==len(a)
    truth=pd.read_csv(d/'perturb.tsv',sep=' ' if case=='experimental' else '\t')
    matched=a.set_index('tx').loc[truth.perturbed_transcripts,'gene']
    if case=='correlated':
        truth[['perturbed_genes']].drop_duplicates().rename(columns={'perturbed_genes':'gene'}).to_csv('checks/s7/correlated_truth.csv',index=False)
        diff=matched.to_numpy()!=truth.perturbed_genes.to_numpy()
        trouble=truth[diff].copy()
        trouble['release79']=matched.to_numpy()[diff]
        trouble.to_csv('checks/s7/mapping_changes.csv',index=False)
        print('Differing gene assignments',sum(diff),flush=True)
    pd.DataFrame({'gene':genes,'truth':genes.isin(matched)}).to_csv(d/'truth.tsv',sep='\t',index=False)
    m=pd.read_csv(d/'matrix.tsv',sep='\t',names=['ec','cell','count'],dtype=np.int32)
    ec=pd.read_table(d/'matrix.ec',header=None,names=['index','tx'],dtype={'tx':str})
    assert np.array_equal(ec['index'],np.arange(len(ec))) and np.array_equal(ec.tx.iloc[:len(a)].astype(int),np.arange(len(a)))
    assert m['count'].min()>0 and m.cell.min()==0 and m.cell.max()==209
    mat=csr_matrix((m['count'],(m.ec,m.cell)),shape=(len(ec),210))
    assert mat.nnz==len(m)
    print(case,'kallisto',meta['kallisto_version'],'total',mat.sum(),meta['n_pseudoaligned'],flush=True)
    freq=np.diff(mat.indptr)
    assert mat.sum()==meta['n_pseudoaligned']
    j=np.flatnonzero(freq>=21)
    def resolve(t):
        i=geneindex[list(map(int,t.split(',')))]
        return i[0] if i.min()==i.max() else -1
    g=np.fromiter((resolve(t) for t in ec.tx.iloc[j]),dtype=np.int64)
    sel=g>=0
    ok=j[sel]
    print('ECs',len(ec),'at 21',sum(freq==21),'mapped',sum(freq[ok]==21),'nonzero in all cells',sum(freq==210),flush=True)
    pd.DataFrame({'ec':ok,'gene':genes[g[sel]],'n':freq[ok]}).to_csv(d/'classes.tsv',sep='\t',index=False)
    mat[ok].toarray().astype('<i4').tofile(d/'eligible.bin')
    mat[freq==210].toarray().astype('<i4').tofile(d/'positive.bin')
    np.savetxt(d/'tcc_sums.txt',np.asarray(mat.sum(axis=0)).ravel(),fmt='%d')
    pd.DataFrame([dict(case=case,classes=len(ec),old=sum(freq>21),at21=sum(freq==21),mapped21=sum(freq[ok]==21),at21counts=mat[freq==21].sum(),reads=mat.sum(),targets=len(truth),genes=matched.nunique())]).to_csv('checks/s7/'+case+'_input.csv',index=False)
    print(case,'input ready',flush=True)
