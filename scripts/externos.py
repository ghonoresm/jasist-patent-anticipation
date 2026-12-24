"""Optional external comparisons for jasist.py. Input files may be ZIP, TXT, TSV or CSV.
No external microdata are redistributed. See LEEME.md for the estimands and sample restrictions.
"""
from contextlib import contextmanager
from pathlib import Path
import io,re,zipfile,hashlib
import numpy as np
import pandas as pd

@contextmanager
def source(path,key):
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            files=[s for s in z.namelist() if s.lower().endswith(('.txt','.tsv','.csv')) and not s.startswith('__MACOSX')]
            matches=[s for s in files if key in s.lower()]
            files=matches or files
            if len(files)!=1:raise ValueError('Extrae solo el archivo de puntajes y pásalo directamente.')
            with z.open(files[0]) as f:yield f
    else:
        with path.open('rb') as f:yield f

def chunks(path,name):
    arts=name=='arts';key='patent_text_measures' if arts else 'patentsimilarityimportance'
    with source(path,key) as f:head=f.readline().decode('utf-8-sig').strip()
    sep=max(['\t',',',';','|'],key=head.count)
    if sep not in head:sep=r'\s+'
    cols=[re.sub('[^a-z0-9]+','_',x.lower()).strip('_') for x in re.split(sep if sep!='|' else r'\|',head)]
    header=0
    if arts:
        if len(cols)==11 and cols[0].isdigit():
            header=None;keys=[0,9,10]
        elif 'backward_cosine' in cols and 'forward_cosine' in cols:keys=[0,cols.index('backward_cosine'),cols.index('forward_cosine')]
        else:raise ValueError('Revisa el encabezado de Arts. Se esperan 11 columnas o backward_cosine y forward_cosine.')
        labels=['patent_id','back','forward']
    else:
        keys=[cols.index(x) for x in ['patent_num','filed_year','lqsim05']]
        labels=['patent_id','filed_year','importance']
    with source(path,key) as f:
        for d in pd.read_csv(f,sep=sep,usecols=keys,header=header,chunksize=250000,encoding='utf-8-sig',dtype=str):
            d=d.iloc[:,[sorted(keys).index(k) for k in keys]].copy()
            d.columns=labels
            d['patent_id']=d.patent_id.str.strip().str.replace(r'(?i)^US\s*','',regex=True).str.replace(r'\.0+$','',regex=True).str.replace(r'^0+(?=[0-9]+$)','',regex=True)
            for c in labels[1:]:d[c]=pd.to_numeric(d[c],errors='coerce')
            yield d

def external(q,path,name,out,compare):
    print('Leyendo',name,flush=True)
    sha=hashlib.sha256();md=hashlib.md5()
    with path.open('rb') as f:
        for buf in iter(lambda:f.read(2**20),b''):sha.update(buf);md.update(buf)
    if name=='arts' and zipfile.is_zipfile(path) and md.hexdigest()!='675a63980d9deb10eb2062da80a045ce':
        raise ValueError('El ZIP no coincide con el de Arts en Zenodo 3515985. Revisa la versión o proporciona el TXT verificado.')
    ids=pd.Index(q.patent_id.unique());parts=[];rows=0
    for chunk in chunks(path,name):
        rows+=len(chunk);parts.append(chunk.loc[chunk.patent_id.isin(ids)])
    e=pd.concat(parts,ignore_index=True)
    if e.empty or e.patent_id.duplicated().any():raise ValueError('Cruce vacío o ID externo duplicado. Revisar fuente.')
    x=q.merge(e,on='patent_id',how='left',validate='m:1',indicator=True)
    x['matched']=x['_merge'].eq('both')
    if name=='arts':
        x['valid']=x.back.between(0,1)&x.forward.between(0,1)
        x['arts_back']=1-x.back
        x['arts_delta']=x.forward-x.back
        x['arts_log_ratio']=np.log(x.forward.where(x.forward>0)/x.back.where(x.back>0))
        pairs=[('bf','arts_back'),('df','arts_delta'),('df','arts_log_ratio'),('internal_log_ratio','arts_log_ratio')]
    else:
        x['same_year']=x.filed_year.eq(x.year)
        x['valid']=x.same_year&np.isfinite(x.importance)
        pairs=[('df','importance'),('internal_log_ratio','importance')]
    x['internal_log_ratio']=np.log((1-x.wf).where(x.wf<1)/(1-x.bf).where(x.bf<1))
    stats={'n_base':('patent_id','size'),'n_match':('matched','sum'),'n_valid':('valid','sum')}
    if name=='kelly':stats['n_same_filing_year']=('same_year','sum')
    coverage=x.groupby(['domain','year']).agg(**stats).reset_index()
    coverage['pct_valid']=100*coverage.n_valid/coverage.n_base
    coverage.to_csv(out/(name+'_cobertura.csv'),index=False)
    if not x.valid.any():raise ValueError('Ningún puntaje válido.')
    records=[]
    for key,g in x[x.valid].groupby('domain'):
        for end in [2008,2012,2013]:
            for a,b in pairs:
                z=g[(g.year<=end)&np.isfinite(g[a])&np.isfinite(g[b])]
                if z.empty:continue
                records.append(dict(source=name,domain=key,reference=a,external=b,from_year=1985,to_year=end,
                      cohorts=z.year.nunique(),last_observed=z.year.max(),**compare(z,a,b)))
    pd.DataFrame(records).to_csv(out/(name+'_contrastes.csv'),index=False)
    (out/(name+'_fuente.csv')).write_text('source,n_source,unique_matches,sha256\n'+f'{name},{rows},{len(e)},{sha.hexdigest()}\n',encoding='utf8')
