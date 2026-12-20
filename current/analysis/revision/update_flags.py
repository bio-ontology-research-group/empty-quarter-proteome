from pathlib import Path
import pandas as pd
from benchmarks.flags import flags
o=Path(__file__).parent
a=pd.read_table(o/'habitat_tests_by_family.tsv.gz',index_col=0,float_precision='round_trip')
rp=pd.read_table(o.parent/'sorting_draft/results/rp_real.tsv.gz',index_col=0,float_precision='round_trip').reindex(a.index)
a=flags(a,rp)
a.to_csv(o/'habitat_tests_by_family.tsv.gz',sep='\t',float_format='%.17g',compression={'method':'gzip','mtime':0})
