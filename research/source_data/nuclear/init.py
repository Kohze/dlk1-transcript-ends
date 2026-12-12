from pathlib import Path
import pandas as pd,numpy as np,sys,json,hashlib,re
o=s=base=Path(__file__).resolve().parent
ac=o/'cache'
def save(t,name):t.to_csv(o/(name+'.tsv'),sep='\t',index=False)
