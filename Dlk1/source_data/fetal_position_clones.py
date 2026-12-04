import json,gzip,xml.etree.ElementTree as ET,re
import pandas as pd
from fetal_end_models import HERE

def measured():
    records={x.findtext('GBSeq_primary-accession'):x for x in ET.parse(gzip.open(HERE/'fetal_position_A_records.xml.gz')).findall('GBSeq')}
    rows=[];models=[]
    for track in ['mrna','est']:
        for v in json.loads((HERE/f'fetal_clone_all_{track}.json').read_text()):
            if v['qName'] not in records or v['strand']!='+':continue
            rec=records[v['qName']]
            seq=rec.findtext('GBSeq_sequence').upper()
            assert len(seq)==v['qSize']
            tail=seq[v['qEnd']:]
            ex=tuple((a,a+b) for a,b in zip(map(int,v['tStarts'].strip(',').split(',')),map(int,v['blockSizes'].strip(',').split(','))))
            if not any(a<=109459875 and b>=109460130 for a,b in ex):continue
            lead=len(tail)-len(tail.lstrip('A'))
            rows.append(dict(accession=rec.findtext('GBSeq_accession-version'),end=v['tEnd'],aligned_blocks=len(ex),unaligned_tail=tail,initial_As=lead,description=rec.findtext('GBSeq_definition')))
            if lead>=8 and abs(v['tEnd']-109460622)<=10 and len(ex)>=4: 
                merged=[]
                for a,b in ex:
                    if merged and a-merged[-1][1]<=2:merged[-1]=(merged[-1][0],b)
                    else:merged.append((a,b))
                models.append(('A',tuple(merged)))
    pd.DataFrame(rows).to_csv(HERE/'fetal_position_A_alignments.tsv',sep='\t',index=False)
    return models
if __name__=='__main__': print(measured())
