"""Reproduce the distal-primer comparison. Pass --fetch to check the public tracks and CLIP tables."""
import argparse
import csv
import gzip
import io
from pathlib import Path
from statistics import median

import requests

ROOT = Path(__file__).resolve().parent
LEFT = 109452800
WINDOWS = {"shared_coding": (109459650, 109459800), "shared_UTR": (109460380, 109460530),
           "amplicon": (109462459, 109462687)}


def verify_tracks(rows):
    import fsspec
    import numpy as np
    import pybigtools

    base = "https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/base_sums/93/ERP108893"
    for row in rows:
        run = row["run"]
        url = f"{base}/{run[-2:]}/sra.base_sums.ERP108893_{run}.ALL.bw"
        with fsspec.open(url, "rb", block_size=32768, cache_type="blockcache").open() as remote:
            with pybigtools.open(remote) as track:
                for key, (start, end) in WINDOWS.items():
                    value = np.mean(track.values("chr12", start, end, fillna=0))
                    assert abs(value - float(row[key])) < 0.000006, (run, key, value)


def verify_clip():
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153876/matrix/"
    res = requests.get(base + "GSE153876_series_matrix.txt.gz", timeout=60)
    res.raise_for_status()
    lines = gzip.decompress(res.content).decode().splitlines()
    def fields(prefix):
        return [v.strip('"') for v in next(s for s in lines if s.startswith(prefix)).split("\t")[1:]]
    samples = fields("!Sample_geo_accession")
    urls = fields("!Sample_supplementary_file_1")
    assert len(samples) == len(urls) == 6
    positives = set()
    for sample, url in zip(samples, urls):
        data = requests.get(url.replace("ftp://", "https://"), timeout=90)
        data.raise_for_status()
        with gzip.open(io.BytesIO(data.content), "rt") as source:
            for line in source:
                if not line.startswith("chr12\t"):
                    continue
                p = line.rstrip().split("\t")
                if p[4] != "+" or "Dlk1" not in p[11].strip('"').split(","):
                    continue
                if ("|mmu-miR-329-3p|" in p[3] and
                        p[1:3] == ["109455527", "109455534"] and p[5] == "7mer-A1"
                        and "GTGTGTA" in p[7].split("#")[-1]):
                    positives.add(sample)
    assert positives == {"GSM4656405", "GSM4656406", "GSM4656407", "GSM4656410"}, positives
    print("Coding-site Argonaute annotations:", sorted(positives))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    dna = "".join((ROOT / "fetal_clone_reference.fa").read_text().splitlines()[1:]).upper()
    assert dna[109455528 - LEFT:109455535 - LEFT] == "GTGTGTA"
    forward = "CGTGAGACCTTGACCGAGTC"
    reverse = "CTGGATGGATGGTGGATGA".translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert dna.count(forward) == dna.count(reverse) == 1
    assert (LEFT + dna.index(forward), LEFT + dna.index(reverse) + len(reverse)) == WINDOWS["amplicon"]
    with (ROOT / "distal_primer_coverage.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == len({row["run"] for row in rows}) == 38
    medians = []
    for stage in ("E12.5", "E16.5"):
        ratios = [float(r["amplicon"]) / float(r["shared_UTR"]) for r in rows if r["age"] == stage]
        assert len(ratios) == 4
        medians.append(median(ratios))
    assert [round(medians[0], 5), round(medians[1], 6)] == [0.00598, 0.000739]
    print("Stage medians:", medians, "fold difference:", medians[0] / medians[1])
    if args.fetch:
        verify_tracks(rows)
        verify_clip()


if __name__ == "__main__":
    main()
