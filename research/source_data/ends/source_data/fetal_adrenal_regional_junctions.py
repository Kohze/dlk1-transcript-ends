"""Archive aggregate splice-junction evidence across the Dlk1 terminal region."""
from pathlib import Path
import io
import requests
import pandas as pd

root=Path(__file__).resolve().parent
url='https://snaptron.cs.jhu.edu/srav1m/snaptron'
if __name__=='__main__':
    args=dict(regions='chr12:109459800-109463400',fields='snaptron_id,chromosome,start,end,strand,samples_count,coverage_sum')
    reply=requests.get(url,params=args,timeout=(15,90))
    reply.raise_for_status()
    frame=pd.read_table(io.BytesIO(reply.content))
    assert ((frame.start==109459893)&(frame.end==109460117)).any()
    frame.to_csv(root/'fetal_adrenal_regional_junctions.tsv',sep='\t',index=False)
    print(frame.shape)
    print(frame[(frame.start.between(109460350,109460450)) & (frame.end.between(109461900,109462450))])
