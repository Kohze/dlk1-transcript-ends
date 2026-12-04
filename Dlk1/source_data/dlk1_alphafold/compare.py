"""Compare isoform models on the same receptor-bound EGF5 coordinates and record junction geometry."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import json
root=Path(__file__).resolve().parent
src=root/'reference_structures'
src.mkdir(exist_ok=True)
def fetch(name,url):
    f=src/name
    if not f.exists():
        r=requests.get(url,timeout=45);r.raise_for_status();f.write_bytes(r.content)
    return f
def atoms(path,chain):
    a={}
    for l in path.read_text().splitlines():
        if l.startswith('ATOM  ') and l[21]==chain and l[16] in ' A':
            a[int(l[22:26]),l[12:16].strip()]=(np.array([float(l[i:i+8]) for i in [30,38,46]]),float(l[60:66]))
    return a
x=atoms(fetch('9D20.pdb','https://files.rcsb.org/download/9D20.pdb'),'B')
forms={'reference':0,'del219':73,'del225':75,'del303':101}
rows=[]
def score(f,label,provider,pae_file,offset=0):
    a={(i+offset,k):v for (i,k),v in atoms(f,'A').items()};skip=forms[label]
    ix=lambda i:i if i<=228 else (i-skip if i>228+skip else None)
    def coords(a,indices):return np.array([a[i,'CA'][0] for i in indices])
    ids=[i for i in range(171,207) if (i,'CA') in x]
    y=coords(a,ids);z=coords(x,ids)
    U,S,V=np.linalg.svd((y-y.mean(0)).T@(z-z.mean(0)))
    U[:,-1]*=np.linalg.det(U@V);rot=U@V
    def rmsd(ids):
        err=(coords(a,[ix(i) for i in ids])-y.mean(0))@rot+z.mean(0)-coords(x,ids)
        return np.sqrt((err**2).sum(1).mean())
    def conf(start,end):return np.mean([a[i,'CA'][1] for i in range(start,end+1)])
    def sulfur(i,j):return np.linalg.norm(a[ix(i),'SG'][0]-a[ix(j),'SG'][0])
    fragment=[i for i in range(208,229) if (i,'CA') in x]
    yf=coords(a,fragment);zf=coords(x,fragment)
    uu,_,vv=np.linalg.svd((yf-yf.mean(0)).T@(zf-zf.mean(0)))
    uu[:,-1]*=np.linalg.det(uu@vv)
    internal=np.sqrt(np.mean(np.sum(((yf-yf.mean(0))@(uu@vv)-(zf-zf.mean(0)))**2,axis=1)))
    partners=[(np.linalg.norm(a[217,'SG'][0]-v[0]),i) for (i,k),v in a.items() if k=='SG' and i!=217]
    nearest,index=min(partners)
    obj=json.loads(pae_file.read_text())
    pae=np.array(obj[0]['predicted_aligned_error'] if isinstance(obj,list) else obj['pae'])
    if offset:
        pae=np.pad(pae,((offset,0),(offset,0)),constant_values=0)
    pair_error=(pae[216,index-1]+pae[index-1,216])/2
    interface_error=(pae[170:206,207:228].mean()+pae[207:228,170:206].mean())/2
    partner={'reference':233,'del219':306,'del225':306,'del303':330}[label]
    pos=ix(partner)
    rows.append(dict(specified_pair_distance_A=sulfur(217,partner),
                     specified_pair_pae=(pae[216,pos-1]+pae[pos-1,216])/2,C217_neighbor_mean_PAE_A=pair_error,EGF5_EGF6_mean_PAE_A=interface_error,
                     C217_pLDDT=a[217,'CA'][1],neighbor_pLDDT=a[index,'CA'][1],EGF6_fragment_self_fit_A=internal,nearest_C217_sulfur_A=nearest,nearest_reference_Cys=index if index<=228 else index+skip,form=label,source=provider,model=f.name,EGF5_RMSD_A=rmsd(ids),
        retained_EGF6_208_228_RMSD_A=rmsd([i for i in range(208,229) if (i,'CA') in x]),
        EGF5_mean_pLDDT=conf(171,206),junction_mean_pLDDT=conf(223,234),
        C217_to_C330_SG_A=sulfur(217,330),native_C212_C223_SG_A=sulfur(212,223)))
meta_path=fetch('AFDB_P80370.json','https://alphafold.ebi.ac.uk/api/prediction/P80370')
meta=json.loads(meta_path.read_text())
for item in meta:
    label={383:'reference',310:'del219'}.get(item['sequenceEnd'])
    if label:
        ref=next(x['sequence'] for x in meta if x['sequenceEnd']==383)
        assert item['sequence']==ref[:228]+ref[228+forms[label]:]
        score(fetch(item['pdbUrl'].split('/')[-1],item['pdbUrl']),label,'AFDB_v6',fetch(item['paeDocUrl'].split('/')[-1],item['paeDocUrl']))
for f in sorted((root/'predictions').glob('*unrelaxed_rank*.pdb')):
    score(f,f.name.split('_')[0],'local_AF2_ptm',f.with_name(f.name.replace('unrelaxed','scores').replace('.pdb','.json')))
for f in sorted((root/'mature_predictions').glob('*unrelaxed_rank*.pdb')):
    score(f,f.name.split('_')[0],'local_AF2_mature',f.with_name(f.name.replace('unrelaxed','scores').replace('.pdb','.json')),23)
out=pd.DataFrame(rows);out.to_csv(root/'structure_comparison.tsv',sep='\t',index=False)
print(out.groupby(['source','form']).median(numeric_only=True).round(2).to_string())
