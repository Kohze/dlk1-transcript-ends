"""Extract individual embryonic liver CLS alignments from UCSC hg38 indexed BAMs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

import bamnostic
import fsspec
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
BASE = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/clsLongReadRna"
EDGES = {(100734428, 100734647): "C", (100734428, 100734653): "C2", (100734428, 100734731): "303"}


def extract(job):
    capture, platform = job
    library = "HpreCap" if capture == "pre" else "Hv3"
    name = f"{platform}-CapTrap_{library}_0+_EmbLiver01Rep1.bam"
    url = f"{BASE}/{capture}-capture/{name}"
    records = []
    with TemporaryDirectory() as work:
        index = Path(work) / "reads.bai"
        response = requests.get(url + ".bai", timeout=90)
        response.raise_for_status()
        index.write_bytes(response.content)
        with requests.get(url, headers={"Range":"bytes=0-0"}, stream=True, timeout=40) as probe:
            probe.raise_for_status()
            size = int(probe.headers["Content-Range"].split("/")[-1])
        fs = fsspec.filesystem("http", client_kwargs={"auto_decompress":False})
        with fs.open(url, "rb", size=size, block_size=262144) as stream:
            # bamnostic reopens its first BGZF block by filename when reading the header.
            header = Path(work) / "header.bgzf"
            header.write_bytes(stream.read(65536))
            stream.seek(0)
            stream.name = str(header)
            with bamnostic.AlignmentFile(stream, index_filename=str(index)) as bam:
                for read in bam.fetch("chr14", 100720000, 100737000):
                    if read.flag & (4 | 256 | 2048) or read.mapq < 20:
                        continue
                    position = read.pos
                    routes = []
                    for op, size in read.cigartuples or []:
                        if op == 3 and (position, position + size) in EDGES:
                            routes.append(EDGES[position, position + size])
                        if op in (0, 2, 3, 7, 8):
                            position += size
                    if read.pos >= 100734653 or position <= 100734428:
                        continue
                    clip = read.cigartuples[-1]
                    tail = read.seq[-clip[1]:] if clip[0] == 4 else ""
                    records.append(dict(capture=capture, platform=platform, read=read.read_name,
                                        start=read.pos, end=position, flag=read.flag, mapq=read.mapq,
                                        route=",".join(routes) or "other", cigar=read.cigarstring,
                                        softclip=tail[:40], sequence=read.seq, source=url))
                bam._index._io.close()
    print(capture, platform, len(records), flush=True)
    return records


if __name__ == "__main__":
    jobs = [(c,p) for c in ("pre","post") for p in ("ont-Crg","pacBioSII-Cshl")]
    with ThreadPoolExecutor(4) as pool:
        rows = [r for result in pool.map(extract,jobs) for r in result]
    table = pd.DataFrame(rows)
    table.to_csv(ROOT / "fetal_dlk1_human_liver_cls_reads.tsv.gz", sep="\t", index=False)
    print(table.groupby(["capture","platform","route"]).size())


