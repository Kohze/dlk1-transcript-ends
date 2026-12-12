from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
benchmark=pd.read_table(p.parent/"fetal_liver_cls_benchmark_end_model_test.tsv").query("model=='M39'").set_index("bam")
rows=[]
for name in ["M21","M21_plus6","M39","M39_plus6"]:
    routes=pd.read_table(p/(name+"_models.tsv")).set_index("transcript").route
    for bam,x in benchmark.iterrows():
        tab=pd.read_table(p/f"{bam}_{name}.isoforms.results").set_index("transcript_id")
        assert set(tab.index)==set(routes.index)
        sums=tab.groupby(routes).TPM.sum()
        est=100*sums.C2/(sums.C+sums.C2)
        rows.append(dict(bam=bam,tissue=x.tissue,age=x.age,model=name,junction_pct=x.observed,rsem_pct=est,abs_difference=abs(est-x.observed),expected_reads=tab.expected_count.sum()))
d=pd.DataFrame(rows);d.to_csv(p/"benchmark.tsv",sep="\t",index=False);print(d.groupby('model').agg({'abs_difference':'mean','rsem_pct':['min','max'],'expected_reads':'sum'}));print(d.pivot(index='bam',columns='model',values='rsem_pct'))
