"""Compare complete splice chains at the same aligned 5-prime and tailed 3-prime liver ends."""
import re
from pathlib import Path
import pandas as pd
from fetal_clone_audit import edges, ref

root = Path(__file__).resolve().parent
initial = 109453490  # first base of the annotated M21 C transcript (zero-based)
terminal = 109460622
shared = [(109453726,109454984),(109455048,109455492),(109455623,109458073),(109458215,109459606)]
reads = pd.read_table(root/"fetal_liver_cls_reads.tsv.gz")
confirmed = pd.read_table(root/"fetal_liver_cls_confirmed.tsv")
data = confirmed.query('capture=="pre" and exact_mode and adjacent_A8').merge(
    reads[["read","capture","platform","sequence"]],on=["read","capture","platform"],validate="one_to_one")
rows=[]
for row in data.itertuples():
    introns=[]
    coordinate=row.start
    for length,op in re.findall(r"(\d+)([MIDNSHP=X])",row.cigar):
        length=int(length)
        if op=="N":
            introns.append((coordinate,coordinate+length))
        if op in "MDN=X":
            coordinate+=length
    assert coordinate==terminal
    chain=shared+[edges[row.route]]
    sequence=row.sequence.encode()
    tags=[ref(a-12,a)+ref(b,b+12) for a,b in chain]
    offsets=[sequence.find(t) for t in tags]
    starts=[initial]+[b for a,b in chain]
    ends=[a for a,b in chain]+[terminal]
    transcript=b"".join(ref(a,b) for a,b in zip(starts,ends))
    agree=(introns==chain and row.start==initial)
    first_match=sequence.find(ref(initial,initial+24))
    last_match=sequence.find(ref(terminal-24,terminal),max(offsets[-1],0))
    verified=(agree and all(i>=0 for i in offsets) and offsets==sorted(offsets)
              and 0<=first_match<offsets[0] and last_match>offsets[-1])
    rows.append(dict(read=row.read,platform=row.platform,route=row.route,start=row.start,end=row.end,
        reference_length=len(transcript),same_boundaries_and_chain=agree,all_seven_tags=verified,
        exact_transcript_and_tail=(agree and transcript+b"A"*8 in sequence)))
result=pd.DataFrame(rows)
assert (result.exact_transcript_and_tail<=result.all_seven_tags).all()
result.to_csv(root/"fetal_liver_cls_full_chain_reads.tsv",sep="\t",index=False)
summary=result.groupby(["platform","route","reference_length"]).agg(
    at_shared_tailed_end=("read","size"),same_boundaries_and_chain=("same_boundaries_and_chain","sum"),
    all_seven_tags=("all_seven_tags","sum"),exact_transcript_and_tail=("exact_transcript_and_tail","sum"))
summary.to_csv(root/"fetal_liver_cls_full_chain_counts.tsv",sep="\t")
print(summary.to_string())
