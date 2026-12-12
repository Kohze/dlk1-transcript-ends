"""Reproduce the local sequence coordinates and pre-capture read counts in Figure 4e."""
import csv
import gzip
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def check_species(table, fasta, origin, last_coding, junction, proximal, core, distal):
    dna = "".join((ROOT / fasta).read_text().splitlines()[1:]).upper()
    assert dna[core-origin:core-origin+6] == "GTGTGT"
    counts = Counter()
    seen = set()
    with gzip.open(ROOT / table, "rt") as source:
        for record in csv.DictReader(source, delimiter="\t"):
            if record["capture"] != "pre" or int(record["mapq"]) < 20 or int(record["flag"]) & 2308:
                continue
            if not record["softclip"].startswith("AAAAAAAA"):
                continue
            position = int(record["start"])
            spans_stop = False
            gaps = []
            for length, op in re.findall(r"(\d+)([MIDNSHP=X])", record["cigar"]):
                length = int(length)
                if op in "M=X" and position <= last_coding < position + length:
                    spans_stop = True
                if op == "N":
                    gaps.append((position, position + length))
                if op in "MDN=X":
                    position += length
            assert position == int(record["end"])
            if not spans_stop or junction not in gaps or any(end > last_coding + 1 for _, end in gaps):
                continue
            downstream = dna[position-origin:position-origin+20]
            assert len(downstream) == 20
            if "AAAAAA" in downstream or downstream.count("A") >= 12:
                continue
            if record["read"] in seen:
                continue
            seen.add(record["read"])
            counts[record["platform"]] += 1
            assert position <= core, (record["read"], position)
    # last_coding and core are zero-based, cleavage representatives are one-based.
    utr_start = last_coding + 1
    positions = (proximal - utr_start, core + 1 - utr_start, distal - utr_start)
    return dict(counts), positions


if __name__ == "__main__":
    mouse = check_species("fetal_liver_cls_reads.tsv.gz", "fetal_clone_reference.fa",
                          109452800, 109460359, (109458215, 109459606),
                          109460621, 109460906, 109463334)
    human = check_species("fetal_dlk1_human_liver_cls_reads.tsv.gz", "reporter_hg38_reference.fa",
                          100734895, 100734895, (100732183, 100734148),
                          100735122, 100738004, 100738223)
    assert mouse == ({"ont-Crg": 409, "pacBioSII-Cshl": 403}, (261, 547, 2974))
    assert human == ({"ont-Crg": 28, "pacBioSII-Cshl": 47}, (226, 3109, 3327))
    print("Mouse:", mouse, "Human:", human)
