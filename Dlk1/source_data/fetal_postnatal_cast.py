"""Audit CAST/EiJ variants for the complete Dlk1 terminal exon on mm10."""
import subprocess
import pandas as pd
from fetal_postnatal_linkage import HERE,ref
def run():
    rows=[]
    for name in ['snps_all.dbSNP142','indels.dbSNP142.normed']:
        url=f'https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/mgp.v5.merged.{name}.vcf.gz'
        cmd=['wsl','-d','Ubuntu','--','bcftools','view','-H','-s','CAST_EiJ','-r','12:109459580-109463760',url]
        out=subprocess.run(cmd,cwd=HERE.parent/'dlk1_adrenal_pacbio',check=True,capture_output=True,text=True,timeout=180).stdout
        for line in out.splitlines():
            ch,pos,identifier,r,a,qual,filt,info,fmt,sample=line.split('\t')
            gt=sample.split(':')[0].replace('|','/').split('/')
            if len(set(gt))!=1 or gt[0] in ['0','.']:continue
            base=a.split(',')[int(gt[0])-1];pos=int(pos)-1
            assert ref(pos,pos+len(r)).decode()==r
            rows.append(dict(pos0=pos,B6=r,CAST=base,filter=filt,id=identifier,catalog=url))
    v=pd.DataFrame(rows).sort_values('pos0')
    v.to_csv(HERE/'fetal_postnatal_cast_variants.tsv',sep='\t',index=False)
    print(v[['pos0','B6','CAST','filter']].to_string(index=False))
if __name__=='__main__':run()
