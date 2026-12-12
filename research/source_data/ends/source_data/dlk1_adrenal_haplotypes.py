"""Summarize phased Dlk1 exon-5 paths, the reference coding frame, and age/sex coverage."""
import subprocess
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from p39_responder_branches import reference_sequence
from trajectory import OUT, save


def codons():
    model="ENSMUST00000056110.14"
    lines = subprocess.check_output(["rg","-F",model,OUT/"heart_reference/genes.gtf"],encoding="utf-8").splitlines()
    cds = sorted((int(x[3])-1,int(x[4])) for x in (l.split("\t") for l in lines) if x[2]=="CDS")
    seq = "".join(reference_sequence("chr12",a,b) for a,b in cds)
    assert seq.startswith("ATG")
    rows = []
    for pos,alt,expected,aa in [(109459744,"T","TGC","Cys"),(109460326,"C","ACT","Thr")]:
        assert any(a<=pos<b for a,b in cds)
        i=sum(max(0,min(b,pos)-a) for a,b in cds)
        triplet=seq[3*(i//3):3*(i//3+1)]
        assert i%3==2 and triplet==expected
        rows.append(dict(model=model,mm10_position1=pos+1,protein_position1=i//3+1,reference_codon=triplet,
                         cast_codon=triplet[:2]+alt,amino_acid_both=aa))
    assert reference_sequence("chr12",109459736,109459750)=="AACCCATGCGAGAA"
    save(pd.DataFrame(rows),"dlk1_adrenal_coding_variants.tsv")


def refseq():
    import json
    path=OUT/"dlk1_adrenal_pacbio/dlk1_mm10_refseq.json"
    if not path.exists():
        req=requests.get("https://api.genome.ucsc.edu/getData/track",
                         params=dict(genome="mm10",track="ncbiRefSeq",chrom="chr12",start=109459600,end=109460466),
                         timeout=40)
        req.raise_for_status()
        assert "ncbiRefSeq" in req.json()
        path.write_bytes(req.content)
    rows=[]
    for tx in json.loads(path.read_bytes())["ncbiRefSeq"]:
        if tx["name2"]!="Dlk1" or tx["strand"]!="+":continue
        exons=list(zip(map(int,tx["exonStarts"].strip(",").split(",")),map(int,tx["exonEnds"].strip(",").split(","))))
        edges={(x[1],y[0]) for x,y in zip(exons,exons[1:])}
        contains=lambda a,b:any(start<=a and end>=b for start,end in exons)
        route=next((label for label,end in [("C",109460111),("C2",109460117)] if (109459892,end) in edges),"other")
        rows.append(dict(transcript=tx["name"],route=route,tx_start0=tx["txStart"],tx_end0=tx["txEnd"],
                         before_C2_start=contains(109453625,109453649),after_C_end=contains(109460441,109460465)))
    save(pd.DataFrame(rows),"dlk1_adrenal_refseq_ends.tsv")


def main():
    codons()
    refseq()
    reads = pd.read_table(OUT/"dlk1_adrenal_pacbio_phase_molecules.tsv.gz")
    meta = pd.read_table(OUT/"dlk1_adrenal_pacbio_manifest.tsv")
    assert reads.read.str.endswith("/ccs").all() and reads.read.str.rsplit("/",n=1).str[0].is_unique
    meta["age"]=np.where(meta.summary.str.contains("4 days"),"P4","2 months")
    assert meta.summary.str.contains("4 days|2 months").all()
    meta["sex"]=meta.summary.str.extract(r" (female|male) ")[0]
    assert meta.groupby(["age","sex"]).size().eq(2).all()
    reads=reads[reads.upstream_spliced].copy()
    pair=reads.cpg_allele+reads.distal_allele
    reads["haplotype"]=np.select([pair.eq("TC"),pair.eq("CT"),pair.isin(["TT","CC"])],
                                 ["CAST","B6","discordant"],default="incomplete")
    rows=[]
    for lib,g in reads.groupby("accession"):
        for hap in ["all","CAST","B6","discordant","incomplete"]:
            h=g if hap=="all" else g[g.haplotype==hap]
            counts=h.route.value_counts()
            row={k:int(counts.get(k,0)) for k in ["A","B","B150","C","C2","D","D2","unclassified"]}
            row.update(accession=lib,haplotype=hap,bracketed=len(h),
                       C_extended=int((h.route.eq("C") & h.extended_3prime).sum()),
                       C2_extended=int((h.route.eq("C2") & h.extended_3prime).sum()))
            rows.append(row)
    table=pd.DataFrame(rows).merge(meta[["accession","biosample","age","sex"]],validate="many_to_one")
    table["A_pct_all"]=100*table.A/table.bracketed.where(table.bracketed>0)
    table["C2_pct_of_pair"]=100*table.C2/(table.C2+table.C).where(table.C2+table.C>0)
    save(table,"dlk1_adrenal_haplotypes.tsv")
    models=pd.read_table(OUT/"dlk1_annotation.tsv").set_index("name")
    assert models.loc["Dlk1-208","exons1"].startswith("109453655-")
    assert models.loc["Dlk1-203","exons1"].endswith("-109460381")
    upstream=reference_sequence("chr12",109453625,109453649)
    downstream=reference_sequence("chr12",109460441,109460465)
    local=OUT/"dlk1_adrenal_pacbio"
    detailed=pd.concat([pd.read_table(local/(acc+"_phase_molecules.tsv.gz")) for acc in meta.accession])
    detailed=detailed[detailed.upstream_spliced & detailed.route.isin(["C","C2"])].copy()
    detailed["before_C2_start"]=detailed.read_sequence.str.contains(upstream,regex=False)
    detailed["after_C_end"]=detailed.read_sequence.str.contains(downstream,regex=False)
    assert detailed.after_C_end.equals(detailed.extended_3prime)
    detailed["both"]=detailed.before_C2_start & detailed.after_C_end
    end_counts=detailed.groupby(["accession","route"]).agg(
        total=("read","size"),before_C2_start=("before_C2_start","sum"),after_C_end=("after_C_end","sum"),
        both=("both","sum")).reset_index()
    save(end_counts,"dlk1_adrenal_splice_and_ends.tsv")
    phased=table[table.haplotype=="CAST"].sort_values(["age","sex","accession"],key=lambda s:s.map({"P4":0,"2 months":1}) if s.name=="age" else s)
    x=np.arange(len(phased))
    fig,(ax,tail)=plt.subplots(1,2,figsize=(10.1,4.7),gridspec_kw={"width_ratios":[2.25,1]})
    for route,color,mark in [("A","#31547b","o"),("C2","#008071","s"),("C","#bd6120","^")]:
        ax.scatter(x,phased[route],label=route,color=color,marker=mark,s=52)
    ax.set_yscale("log");ax.set_ylabel("PacBio molecules (log scale)")
    ax.set_xticks(x,[f"{sex[0].upper()}\n{lib[-3:]}" for sex,lib in zip(phased.sex,phased.accession)])
    ax.set_xlabel("Sex and ENCODE file suffix, by age")
    ax.axvline(3.5,color="0.8",lw=1)
    for xpos,label in [(.24,"P4"),(.76,"2 months")]:
        ax.text(xpos,.99,label,transform=ax.transAxes,ha="center",va="top")
    ax.set_ylim(2,max(phased.A)*2.2);ax.legend(title="Exon-5 form",ncol=3,loc="lower center",fontsize=8)
    ax.set_title("Splicing on the CAST allele\nCpG absent at mm10 chr12:109459745",fontsize=11)
    combined=table[table.haplotype=="all"]
    for i,(route,color) in enumerate([("C","#bd6120"),("C2","#008071")]):
        num=combined[route+"_extended"].sum();den=combined[route].sum()
        tail.bar(i,num/den*100,color=color,width=.58)
        tail.text(i,num/den*100+2,f"{num}/{den}",ha="center",fontsize=10)
    tail.set_xticks([0,1],["C","C2"]);tail.set_ylim(0,107)
    tail.set_ylabel("Molecules with downstream sequence (%)")
    tail.set_title("Reads extending beyond the\nGENCODE M21 C model’s 3′ end",fontsize=11)
    for axis in [ax,tail]:
        axis.spines[["top","right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT/"dlk1_adrenal_haplotype_splicing.png",dpi=180,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
