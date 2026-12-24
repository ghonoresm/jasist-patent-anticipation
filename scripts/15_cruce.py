"""Contrastes externos de JASIST con Arts y/o KPST. Consulte LEEME.md."""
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
def main():
    from externos import external
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--raiz',type=Path,default=Path.cwd())
    for arg in ['corrida','arts','kelly']:p.add_argument('--'+arg,type=Path)
    p.add_argument('--abrir',action='store_true')
    args=p.parse_args();root=args.raiz.resolve()
    sources=[]
    for name,filename in [('arts','patent_text_measures.zip'),('kelly','PatentSimilarityImportanceBreakthrough_forPost2022.csv.zip')]:
        requested=getattr(args,name)
        if requested is not None:
            if not requested.is_file():p.error('No se encontró '+str(requested))
            sources.append((name,requested.resolve()))
        else:
            paths=[f for f in root.glob(Path(filename).stem+'*.zip') if f.is_file()]
            if len(paths)>1:p.error('Hay varias versiones. Indica --'+name+' y la ruta exacta.')
            if paths:sources.append((name,paths[0]))
    if not sources:p.error('Faltan los puntajes externos en Patents. Consulta LEEME.md.')
    selected=findrun(root,args.corrida)
    print('Muestra local:',selected,flush=True)
    if os.name=='nt' and not str(selected).startswith(chr(92)*2):
        selected=Path(chr(92)*2+'?'+chr(92)+str(selected))
    validate(pd.read_csv(selected/'analisis_v6/comparacion_relojes.csv'))
    q=readpairs(selected)
    if not np.isfinite(q[['bf','bg','wf','wg','df','dg']].to_numpy()).all():raise ValueError('Faltan puntajes locales.')
    domain_stats=pd.DataFrame([stats(g,k,'domain') for k,g in q.groupby('domain')])
    validate(domain_stats)
    ref=pd.read_csv(P/'respaldo/relojes_pareados.csv').query("scope=='domain'").set_index('domain').sort_index()
    cols=['spearman_forward','n_top_filing','n_top_granted','n_overlap']
    np.testing.assert_allclose(domain_stats.set_index('domain').sort_index()[cols],ref[cols],atol=1e-6,rtol=0)
    out=root/'JASIST_externos'/datetime.datetime.now().strftime('cruce_%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True)
    save(domain_stats,out/'base_relojes.csv')
    messages=[];failed=False
    for name,path in sources:
        try:
            external(q,path,name,out,compare)
            messages.append(name+' OK')
        except Exception as err:
            messages.append(name+' ERROR '+str(err));failed=True
    for name in ('arts','kelly'):
        if name not in dict(sources):messages.append(name+' sin archivo')
    (out/'estado.txt').write_text('\n'.join(messages),encoding='utf8')
    z=out/'JASIST_EXTERNOS.zip'
    with zipfile.ZipFile(z,'x',compression=zipfile.ZIP_DEFLATED) as archive:
        for f in out.glob('*'):
            if f.suffix in ['.csv','.txt']:archive.write(f,f.name)
    print('\n'.join(messages));print('Resultados:',z)
    if args.abrir and os.name=='nt':os.startfile(str(out))
    if failed:raise SystemExit('Revisa estado.txt. El ZIP puede estar incompleto.')
if __name__=='__main__':main()
