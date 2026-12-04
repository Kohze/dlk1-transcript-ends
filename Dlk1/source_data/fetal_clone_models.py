"""Compare measured proximal cleavage positions under the fixed fetal fragment model."""
from fetal_end_models import models, main
native=models()['M21']
variants={}
for position in [109460622,109460650,109460711]:
    for routes in [('C',),('C2',),('C','C2')]:
        transcripts=list(native)
        for route,ex in native:
            if route in routes:
                extra=(route,(*ex[:-1],(ex[-1][0],position)))
                if extra not in transcripts:transcripts.append(extra)
        variants[f'{position}_'+'+'.join(routes)]=transcripts
if __name__=='__main__':main(variants,'fetal_clone')
