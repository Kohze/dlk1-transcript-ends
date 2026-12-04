"""Phase sequence support in the alternative first exon to the fetal C2 junction and proximal end."""
from collections import Counter
import pandas as pd
from fetal_clone_audit import ref,rc,tag,edges,seq
from fetal_postnatal_linkage import HERE
def run():
    reads=pd.read_table(HERE/'fetal_postnatal_encode_reads.tsv.gz')
    z=reads.merge(pd.read_table(HERE/'fetal_postnatal_encode_linkage.tsv.gz'),on=['file','read'],validate='one_to_one')
    uniq=Counter(seq[i:i+18] for i in range(len(seq)-17))
    genes=[(a,ref(a,a+18)) for a in range(109453295,109453726-17) if uniq[ref(a,a+18)]==1]
    js=[(109453726,109454984),(109455048,109455492),(109455623,109458073),(109458215,109459606)]
    rows=[]
    for r in z[z.route=='C2'].itertuples():
        s=r.sequence.encode();sp=tag(edges['C2'],12)
        if sp not in s:s=rc(s)
        assert sp in s
        iq=s.index(sp);coords=[s.find(tag(j,10),0,iq) for j in js];p=coords[0]
        if p<0:continue
        # The word must remain collinear with the independently mapped first splice donor.
        hits=[(a,i) for a,w in genes if (i:=s.find(w,0,p+10))>=0 and abs((p+10-i)-(109453726-a))<=6]
        if not hits:continue
        a,i=min(hits)
        rows.append(dict(file=r.file,read=r.read,first_exact0=a,query_offset=i,first_junction=True,all_four_ordered=all(t>=0 for t in coords) and coords==sorted(coords),end=r.end0,tail=r.tail_As,route24=r.route24,outer_agrees=r.outer_agrees))
    x=pd.DataFrame(rows);x.to_csv(HERE/'fetal_postnatal_C2_first_exon.tsv',sep='\t',index=False)
    print(x[['file','first_exact0','query_offset','all_four_ordered','end','tail','outer_agrees']].to_string(index=False))
if __name__=='__main__':run()
