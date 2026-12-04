"""Evaluate the complete embryonic liver CLS locus catalogue as a fixed addition to M39."""
import pandas as pd
from fetal_end_models import HERE, main

def catalogue(filename, id_column):
    frame=pd.read_table(HERE/filename)
    assert frame[id_column].is_unique
    return [(row.route,tuple(tuple(map(int,x.split("-"))) for x in row.exons.split(","))) for row in frame.itertuples()]

if __name__=="__main__":
    base=catalogue("fetal_postnatal_M39_models.tsv","transcript")
    liver=catalogue("fetal_liver_cls_local_models.tsv","model")
    target=[entry for entry in liver if entry[0] in ("C","C2")]
    others=[entry for entry in liver if entry not in target]
    assert len(target)==6 and len(liver)==19
    variants={"M39":base}
    for label,extra in [("CLS C and C2",target),("CLS competing forms",others),("CLS all",liver)]:
        variants[label]=list(dict.fromkeys(base+extra))
    main(variants,"fetal_liver_cls_benchmark")
