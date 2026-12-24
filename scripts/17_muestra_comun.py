"""Optional paired comparison of three sources on the same domain-year support."""
from pathlib import Path
import csv,zipfile,argparse,sys,hashlib,datetime,shutil,os,subprocess
import pandas as pd
import numpy as np
P=Path(__file__).resolve().parent
FILES=['comparacion_relojes','cohortes_estadisticos','bai_perron_resumen','ket_bai_perron_resumen','ket_series_por_categoria']
N={'green':431704,'biotech':177374,'ket':648224}
D=['patent_id','domain']
C=['Advanced Manufacturing Technologies','Advanced materials','Industrial biotechnology','Micro- and nanoelectronics','Nanotechnology','Photonics']
def save(df,p):df.to_csv(p,index=False,encoding='utf-8-sig',float_format='%.10g')
def ids(s):return s.astype('string').str.strip().str.replace(r'\.0+$','',regex=True).str.replace(r'^0+(?=[0-9]+$)','',regex=True)
def canon(df):
    df['patent_id']=ids(df.patent_id)
    df['domain']=df.domain.str.lower().str.strip()
    df=df[df.patent_id.str.fullmatch('[0-9]+',na=False)].copy()
    if df.duplicated(D).any() or not df.domain.isin(N).all():raise ValueError('Clave duplicada o dominio desconocido')
    return df
def validate(c):
    ref=pd.read_csv(P/'respaldo/comparacion_relojes.csv').set_index('domain').sort_index()
    x=c.set_index('domain').sort_index()
    if not x.index.equals(ref.index) or not np.allclose(x[ref.columns],ref,rtol=0,atol=1e-6):
        raise ValueError('Los resultados no corresponden a la Tabla 3 de este manuscrito.')
def findrun(root,sel):
    if sel:
        a=sel.resolve()
        if a.name=='analisis_v6':a=a.parent
        return a
    bases=[root,root/'resultados_novedad_fecha_exacta']
    choices=[]
    for base in bases:
        for x in [base,*base.glob('v4_ambas_todos_k50*')]:
            f=x/'analisis_v6/comparacion_relojes.csv'
            if not f.exists() or ('dup0.9' in x.name and 'dup0.95' not in x.name):continue
            try:validate(pd.read_csv(f))
            except (KeyError,ValueError):continue
            choices.append(x)
    choices=list(dict.fromkeys(choices))
    if len(choices)!=1:raise ValueError('Usa --corrida con la carpeta que contiene analisis_v6. Coincidencias: '+str(choices))
    return choices[0]
def readpairs(r):
    f=r/'patentes_cuatro_metricas.csv'
    names={'filing_date':'date'}
    for clock,suffix in [('filing','f'),('granted','g')]:
        for old,new in [('backward_novelty_5y','b'),('forward_novelty_5y','w'),('delta_backward_minus_forward','d')]:
            names[old+'_'+clock]=new+suffix
    if f.exists():
        cols=pd.read_csv(f,nrows=0).columns
        q=pd.read_csv(f,dtype={'patent_id':str},usecols=D+[x for x in names if x in cols]).rename(columns=names)
        q=canon(q)
    else:
        frames=[]
        for clock,suffix in [('filing','f'),('granted','g')]:
            path=r/clock/('patentes_pareadas_'+clock+'_todos_k50.csv')
            rename={x[:-len(clock)-1]:v for x,v in names.items() if x.endswith('_'+clock)}
            if suffix=='f':rename['filing_date']='date'
            frames.append(canon(pd.read_csv(path,dtype={'patent_id':str},usecols=D+list(rename)).rename(columns=rename)))
        q=frames[0].merge(frames[1],on=D,validate='1:1')
    q['year']=pd.to_datetime(q.pop('date'),errors='raise').dt.year
    q=q[q.year.between(1985,2013)].copy()
    for s in ('f','g'):
        calc=q['b'+s]-q['w'+s]
        if 'd'+s not in q:q['d'+s]=calc
        if not np.allclose(q['d'+s],calc,atol=2e-7,rtol=0):raise ValueError('Delta no coincide con Nback - Nforward')
    if q.groupby('domain').size().to_dict()!=N:raise ValueError('Muestra distinta de la Tabla 3: '+str(q.groupby("domain").size()))
    return q
def compare(x,a,b):
    u=x[a];v=x[b]; year=x.year
    if not np.isfinite(x[[a,b]].to_numpy()).all():raise ValueError('Puntajes no finitos')
    uc=u-u.groupby(year).transform('mean');vc=v-v.groupby(year).transform('mean')
    def top(z):return z>=z.groupby(year).transform('quantile',q=.9)
    i=top(uc);j=top(vc);both=(i&j).sum()
    return dict(n=len(x),rho=u.corr(v,method='spearman'),rho_centered=uc.corr(vc,method='spearman'),
                n_top_reference=int(i.sum()),n_top_other=int(j.sum()),n_overlap=both,
                retained_pct=100*both/i.sum(),jaccard=both/(i|j).sum(),min_cohort_n=year.value_counts().min())
def stats(g,name,kind):
    v=compare(g,'df','dg')
    s=dict(domain=name,n_common=len(g),first_filing_cohort=1985,last_filing_cohort=2013,
      mean_backward_filing_minus_granted=(g.bf-g.bg).mean(),mean_forward_filing_minus_granted=(g.wf-g.wg).mean(),
      spearman_backward=g.bf.corr(g.bg,method='spearman'),spearman_delta=v['rho'],spearman_delta_centered=v['rho_centered'],
      pct_sign_flip=100*((g.df*g.dg)<0).mean(),pct_top10_retained=v['retained_pct'],jaccard_top10=v['jaccard'],
      spearman_forward=g.wf.corr(g.wg,method='spearman'),scope=kind,n_top_filing=v['n_top_reference'],
      n_top_granted=v['n_top_other'],n_overlap=v['n_overlap'],first_observed=int(g.year.min()),last_observed=int(g.year.max()),
      cohorts=g.year.nunique(),min_cohort_n=v['min_cohort_n'])
    # Var(gap Delta) = Var(gap backward) + Var(gap forward) - 2 Cov. Descriptive diagnostic.
    a=g.bf-g.bg;b=g.wf-g.wg
    s.update(var_gap_back=a.var(),var_gap_forward=b.var(),minus_2cov=-2*a.cov(b),var_gap_delta=(a-b).var())
    return s
from externos import chunks
import hashlib
def load_scores(path,key,ids,check_reference=True):
    dig=hashlib.sha256()
    with path.open('rb') as f:
        for piece in iter(lambda:f.read(1024*1024),b''):dig.update(piece)
    if check_reference and dig.hexdigest()!=pd.read_csv(P/'data'/(key+'_fuente.csv')).sha256.iloc[0]:
        raise ValueError('La fuente de '+key+' no coincide con el SHA-256 de REVISION_JASIST(1).zip. Indica el mismo archivo que usaste en esa corrida.')
    rows=[z[z.patent_id.isin(ids)] for z in chunks(path,key)]
    u=pd.concat(rows,ignore_index=True)
    if len(u)==0 or u.patent_id.duplicated().any():raise ValueError('Cruce vacío o repetido en '+key)
    return u
def process(q,arts,kelly,out,check_reference=True):
    x=q[['domain','patent_id','year','df','bf','wf']].merge(arts,on='patent_id',how='left',validate='m:1').merge(kelly,on='patent_id',how='left',validate='m:1')
    x['valid_A']=x.back.between(0,1)&x.forward.between(0,1)
    x['valid_K']=x.year.eq(x.filed_year)&np.isfinite(x.importance)
    x['common']=x.valid_A&x.valid_K
    x['arts_delta']=x.forward-x.back
    m=x.groupby(['domain','year']).agg(n=('patent_id','size'),arts=('valid_A','sum'),kelly=('valid_K','sum'),common=('common','sum')).reset_index()
    if check_reference:
        for key in ('arts','kelly'):
            ref=pd.read_csv(P/'data'/(key+'_cobertura.csv')).sort_values(['domain','year']).reset_index(drop=True)
            pd.testing.assert_frame_equal(ref[['domain','year']],m[['domain','year']],check_dtype=False)
            np.testing.assert_array_equal(m[key].values,ref.n_valid.values)
    if (m.common<=0).any():raise ValueError('Hay cohortes sin cruce')
    m['pct_common']=100*m.common/m.n
    records=[]
    for d,g in x[x.common].groupby('domain'):
        for stop in [2008,2012,2013]:
            h=g[g.year.le(stop)].copy()
            if h.empty:continue
            for pair in [('df','arts_delta'),('df','importance'),('arts_delta','importance')]:
                records.append(dict(domain=d,from_year=1985,to_year=stop,reference=pair[0],other=pair[1],**compare(h,*pair)))
    out.mkdir(parents=True,exist_ok=False)
    save(m,out/'cobertura_comun.csv')
    save(pd.DataFrame(records),out/'contrastes_comunes.csv')
    with zipfile.ZipFile(out/'JASIST_COMUN.zip','x',zipfile.ZIP_DEFLATED) as z:
        for f in out.glob('*.csv'):z.write(f,f.name)
    print('Resultados:',out/'JASIST_COMUN.zip')
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raiz',type=Path,default=Path.cwd())
    for k in ['arts','kelly','corrida']:p.add_argument('--'+k,type=Path)
    p.add_argument('--abrir',action='store_true');o=p.parse_args()
    root=o.raiz.resolve()
    paths=[]
    for arg,key,pattern in [(o.arts,'arts','patent_text_measures*.zip'),(o.kelly,'kelly','PatentSimilarityImportanceBreakthrough_forPost2022*.zip')]:
        candidates=[arg] if arg else list(root.glob(pattern))
        if len(candidates)!=1 or not candidates[0].is_file():p.error('Indica --'+key+' seguido del archivo de puntajes de la corrida anterior')
        paths.append(candidates[0])
    r=findrun(root,o.corrida)
    if os.name=='nt' and not str(r).startswith(chr(92)*2):r=Path(chr(92)*2+'?'+chr(92)+str(r))
    q=readpairs(r);validate(pd.DataFrame([stats(g,k,'domain') for k,g in q.groupby('domain')]))
    ids=pd.Index(q.patent_id.unique())
    print('Leyendo Arts...',flush=True);arts=load_scores(paths[0],'arts',ids)
    print('Leyendo KPST...',flush=True);kelly=load_scores(paths[1],'kelly',ids)
    out=root/'JASIST_comun'/datetime.datetime.now().strftime('revision_%Y%m%d_%H%M%S_%f')
    process(q,arts,kelly,out)
    if o.abrir and os.name=='nt':os.startfile(str(out))
if __name__=='__main__':main()
