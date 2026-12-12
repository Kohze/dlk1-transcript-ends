"""Complete the M21 comparison in lead Figure 1c on the original five folds."""
from fetal_end_models import HERE, main, models
from fetal_liver_cls_benchmark import catalogue
import numpy as np
import pandas as pd

if __name__=="__main__":
    native=models()["M21"]
    six=[entry for entry in catalogue("fetal_liver_cls_local_models.tsv","model") if entry[0] in ("C","C2")]
    augmented=list(dict.fromkeys(native+six))
    assert (len(native),len(six),len(augmented))==(10,6,16)
    main({"M21 six CLS":augmented},"fetal_m21_six_cls")
    old=pd.read_table(HERE/"fetal_liver_cls_benchmark_end_model_folds.tsv").query("model=='CLS C and C2'")
    new=pd.read_table(HERE/"fetal_m21_six_cls_end_model_folds.tsv")
    pairs=old.merge(new,on=["bam","fold"],validate="one_to_one")
    assert len(pairs)==40 and all((pairs[k+"_x"]==pairs[k+"_y"]).all() for k in ["test_C","test_C2"])
    d=pd.read_table(HERE/"fetal_m21_six_cls_end_model_test.tsv")
    base=pd.read_table(HERE/"fetal_postnatal_M39_end_model_test.tsv").query("model=='M21_native'")
    m=base.merge(d,on="bam",validate="one_to_one")
    print("Paired M21 errors:",m.absolute_error_x.mean(),m.absolute_error_y.mean(),"improved",sum(m.absolute_error_y<m.absolute_error_x))
