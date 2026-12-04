"""Compare deposited DLK1-receptor distances and disulfides with projected splice deletions."""
from pathlib import Path
import requests
import pandas as pd
import numpy as np
from scipy.spatial.distance import cdist

root=Path(__file__).resolve().parent
r=requests.get("https://files.rcsb.org/download/9D20.pdb",timeout=30)
r.raise_for_status()
lines=r.text.splitlines()
rows=[]
for ligand,receptor in [("B","A"),("D","E")]:
    def atoms(chain):
        return [(int(s[22:26]),[float(s[i:i+8]) for i in [30,38,46]]) for s in lines
                if s.startswith("ATOM  ") and s[21]==chain and s[16] in " A" and s[76:78].strip() not in ("D","H")]
    rec=np.array([v for _,v in atoms(receptor)])
    lig=atoms(ligand)
    for res in sorted(set(i for i,_ in lig)):
        dist=cdist([v for i,v in lig if i==res],rec).min()
        rows.append(dict(ligand_chain=ligand,receptor_chain=receptor,residue=res,min_distance_A=dist,deleted=res>=229 and res<=329))
out=pd.DataFrame(rows)
out.to_csv(root/"fetal_dlk1_receptor_contacts.tsv",sep="\t",index=False)
for ch,t in out.groupby("ligand_chain"):
 print(ch,t[t.min_distance_A<=4.0].residue.tolist(),t[t.deleted].nsmallest(2,"min_distance_A").to_string(index=False))
bonds=[(s[15],int(s[17:21]),int(s[31:35])) for s in lines if s.startswith("SSBOND") and s[15] in ["B","D"]]
pd.DataFrame(bonds,columns=["chain","cys1","cys2"]).to_csv(root/"fetal_dlk1_receptor_disulfides.tsv",sep="\t",index=False)
