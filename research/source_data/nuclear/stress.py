from marker import *
meta=[]
for q in z.itertuples():
 m=json.loads((ac/(q.experiment+'.json')).read_bytes())
 a1,=[k for k in m['replicates'] if str([k['biological_replicate_number']])==q.rep]
 lib=a1['library'];bt=lib['biosample']
 meta.append(dict(acc=q.acc,experiment=q.experiment,library=lib['accession'],biosample=bt['accession'],specimen=bt['summary'],description=m['description']))
t=pd.DataFrame(meta); save(t,'samples')
lib=index1();keys=sorted(lib);matcher=BytesAhoCorasick(keys)
med=set(groups['medulla'].split())
sel=pd.read_table(o/'joint.tsv').query('short and tail_ok and medulla_only')
result=[]
for u in sel.itertuples():
 b=t.loc[t.acc.eq(u.file),'biosample'].item()
 zz=t[t.biosample.eq(b)].sort_values("acc",key=lambda m:m.ne(u.file));assert len(zz)==2
 hits=[]
 for acc in zz.acc:
  path=ac/(acc+'.context.gz')
  if not path.exists():
   x=[]
   with igzip.open(ac/(acc+'.fastq.gz'),'rb')as f1:
    for name in f1:
     dna=next(f1).strip();next(f1);next(f1)
     bc=name.strip().split()[0].split(b':')[-1].decode()
     if bc[:-11]==u.cell:x.append([name.strip().decode()[1:],bc[-10:],dna.decode()])
   pd.DataFrame(x,columns=['read','umi','seq']).to_csv(path,sep='\t',index=False,compression='gzip')
  x=pd.read_table(path,keep_default_na=False)
  tags=Counter()
  for a1 in x.itertuples():
   if a1.read==u.read:continue
   counts=Counter(lib[keys[k]]for k,i,j in matcher.find_matches_as_indexes(a1.seq.encode()))
   for g,n in counts.items():
    if n>=2:tags[g,a1.umi]=max(n,tags[g,a1.umi])
  gs=Counter(k for k,_ in tags if k in med); ng=sum(k not in med for k,_ in tags)
  hits.append(set(tags))
  result.append(dict(biosample=b,acc=acc,primary=(acc==u.file),cell=u.cell,barcode_records=len(x),medulla_tags=sum(gs.values()),genes=len(gs),genes_2umi=sum(a>=2 for a in gs.values()),genes_3words=len({g for (g,i),n in tags.items() if n>=3 and g in med}),other_tags=ng,shared_gene_umi=len(hits[0]&hits[1])if len(hits)==2 else None,gene_counts=json.dumps(dict(gs),sort_keys=True),other=json.dumps(dict(Counter(k for k,_ in tags if k not in med)))))
save(pd.DataFrame(result),'context_test')
print(pd.DataFrame(result).drop(columns=['cell']).to_string(index=False))

