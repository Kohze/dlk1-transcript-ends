"""Read the entire alternatively spliced Dlk1 segment on individual ENCODE4 PacBio molecules."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys

import pandas as pd
import requests
from dnmt3a_isoform_methylomes import download
from p39_responder_branches import reference_sequence
from trajectory import OUT, save

CACHE = OUT / "dlk1_adrenal_pacbio"
EXPERIMENTS = ["ENCSR512EWP","ENCSR271ULH","ENCSR649MEZ","ENCSR852HRM"]
EDGES = {"B":(109459892,109460045),"B150":(109459892,109460042),
         "C":(109459892,109460111),"C2":(109459892,109460117),
         "D":(109459832,109460111),"D2":(109459832,109460117)}


def ref(a,b):
    return reference_sequence("chr12",a,b).encode()


def rev(word):
    return word.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]


def manifest():
    rows = []
    for acc in EXPERIMENTS:
        res = requests.get(f"https://www.encodeproject.org/experiments/{acc}/",params={"format":"json"},timeout=40)
        res.raise_for_status()
        j = res.json()
        specimens = {r["biological_replicate_number"]:r["library"]["biosample"] for r in j["replicates"]}
        for f in j["files"]:
            if f["output_type"] != "reads" or f["status"] != "released" or f["file_format"] != "fastq":
                continue
            n, = f["biological_replicates"]
            s = specimens[n]
            rows.append(dict(experiment=acc,accession=f["accession"],biosample=s["accession"],summary=s["summary"],
                             md5=f["md5sum"],size=f["file_size"],n_reads=f["read_count"],url=f["cloud_metadata"]["url"]))
    m = pd.DataFrame(rows)
    assert m.biosample.is_unique and len(m)==8 and m.accession.is_unique
    save(m,"dlk1_adrenal_pacbio_manifest.tsv")
    return m


def allele(sequence, word, alternate):
    midpoint = len(word)//2
    alt = word[:midpoint]+alternate+word[midpoint+1:]
    matches = [a for a,w in [(word[midpoint:midpoint+1],word),(alternate,alt)] if w in sequence]
    return matches[0].decode() if len(matches)==1 else "unknown"


def main(phase=False):
    CACHE.mkdir(exist_ok=True)
    m = manifest()
    # Identical outside anchors for every exon-5 route. Span lengths distinguish retention from deletions.
    a, b = 109459796, 109460161
    left, right = ref(a,a+20), ref(b,b+20)
    junctions = {r:ref(u-12,u)+ref(v,v+12) for r,(u,v) in EDGES.items()}
    junctions["A"] = ref(109459930,109459954)
    common = ref(109458203,109458215)+ref(109459606,109459618)
    tail = ref(109460441,109460465)
    cpg_snp, distal_snp = ref(109459734,109459755), ref(109460316,109460337)
    assert cpg_snp[10:12]==b"CG" and distal_snp[10:11]==b"T"
    prefix="dlk1_adrenal_pacbio_phase" if phase else "dlk1_adrenal_pacbio"
    tag="_phase" if phase else ""
    pattern = CACHE / "common_anchors.txt"
    pattern.write_bytes(b"\n".join([left,rev(left)])+b"\n")
    env = os.environ.copy()
    if os.name == "nt":
        env["PATH"] = str(Path(os.environ["ProgramFiles"])/"Git"/"usr"/"bin")+os.pathsep+env["PATH"]
    def extract(s):
        dest = CACHE / (s.accession+tag+"_molecules.tsv.gz")
        if dest.exists():
            return pd.read_table(dest)
        file = CACHE / (s.accession+tag+".fastq.gz")
        download(s.url,file)
        assert file.stat().st_size == s.size
        with file.open("rb") as f:
            assert hashlib.file_digest(f,"md5").hexdigest() == s.md5
        res = subprocess.run(["rg","-z","--text","--no-filename","--no-line-number","--no-heading",
                             "--no-context-separator","-B","1","-F","-f",str(pattern),str(file)],
                             env=env,capture_output=True)
        if res.returncode not in (0,1) or res.stderr:
            raise RuntimeError(res.stderr.decode(errors="replace"))
        lines = res.stdout.splitlines()
        rows = []
        for head,seq in zip(lines,lines[1:]):
            if not head.startswith(b"@") or not re.fullmatch(b"[ACGTN]+",seq):
                continue
            if left not in seq:
                seq = rev(seq)
            if seq.count(left)!=1 or seq.count(right)!=1:
                continue
            lo,hi = seq.index(left),seq.index(right)
            if lo>=hi:
                continue
            span = seq[lo:hi]
            tags = [r for r,w in junctions.items() if w in span]
            route = tags[0] if len(tags)==1 else "unclassified"
            loss = 0 if route=="A" else EDGES[route][1]-EDGES[route][0] if route in EDGES else None
            if loss is not None and abs(len(span)-(b-a-loss))>3:
                route="unclassified"
            rows.append(dict(accession=s.accession,read=head[1:].split()[0].decode(),route=route,
                             observed_span=len(span),upstream_spliced=common in seq[:lo],extended_3prime=tail in seq[hi:]))
            if phase:
                rows[-1].update(cpg_allele=allele(seq[:lo],cpg_snp,b"T"),
                                distal_allele=allele(seq[hi:],distal_snp,b"C"),
                                read_sequence=seq.decode())
        columns=["accession","read","route","observed_span","upstream_spliced","extended_3prime"]
        if phase:
            columns+=["cpg_allele","distal_allele","read_sequence"]
        frame = pd.DataFrame(rows,columns=columns)
        assert frame.read.is_unique
        tmp=dest.with_suffix(".part")
        frame.to_csv(tmp,sep="\t",compression="gzip",index=False)
        tmp.replace(dest)
        file.unlink()
        print(s.accession,len(frame),frame.route.value_counts().to_dict(),flush=True)
        return frame
    with ThreadPoolExecutor(4) as pool:
        reads = pd.concat(pool.map(extract,m.itertuples()),ignore_index=True)
    assert not reads.duplicated(["accession","read"]).any()
    save(reads.drop(columns=["read_sequence"],errors="ignore"), prefix+"_molecules.tsv.gz")
    groups = ["accession","route","upstream_spliced","extended_3prime"]
    if phase:
        groups+=["cpg_allele","distal_allele"]
        initial=pd.read_table(OUT/"dlk1_adrenal_pacbio_molecules.tsv.gz")
        shared=list(initial.columns)
        keys=["accession","read"]
        pd.testing.assert_frame_equal(initial[shared].sort_values(keys).reset_index(drop=True),
                                      reads[shared].sort_values(keys).reset_index(drop=True))
    counts = reads.groupby(groups).size().rename("molecules").reset_index()
    save(m[["accession","biosample","summary"]].merge(counts,how="left"),prefix+"_counts.tsv")


if __name__ == "__main__":
    main(phase="--phase" in sys.argv)
