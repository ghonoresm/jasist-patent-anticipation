"""JASIST. Auditoría de relojes, figura completa, KET y contrastes opcionales.
python jasist.py --raiz . [--corrida RUTA] [--ket CSV] [--arts ZIP] [--kelly ZIP]
"""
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
def categories(q,path,out):
    m=pd.read_csv(path,dtype='string',usecols=['patent_id','ket'])
    m['patent_id']=ids(m.patent_id);m['ket']=m.ket.str.strip()
    m=m.dropna().drop_duplicates()
    if set(m.ket)!=set(C):raise ValueError('Revisar etiquetas de patentes_ket.csv: '+str(m.ket.unique()))
    x=q[q.domain.eq('ket')].merge(m,on='patent_id',how='left',validate='1:m')
    if x.ket.isna().any():raise ValueError('Hay pares KET sin asignación. Comprueba la versión del mapa.')
    counts=x.groupby(['ket','year']).size().rename('n_common').reset_index()
    save(counts,out/'ket_por_anio.csv')
    print('KET: pares únicos, pertenencias',x.patent_id.nunique(),len(x))
    save(pd.DataFrame([stats(g,cat,'category_all_years') for cat,g in x.groupby('ket') if len(g)>1]),out/'ket_sin_filtro_30.csv')
    return [stats(g[g.year.isin(ns[ns>=30].index)],cat,'category_year_min30') for cat,g in x.groupby('ket')
            for ns in [g.groupby('year').size()] if ns.max()>=30]
def main():
    for stream in (sys.stdout,sys.stderr):
        if hasattr(stream,'reconfigure'):stream.reconfigure(errors='backslashreplace')
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['raiz','corrida','salida','ket','arts','kelly']:p.add_argument('--'+k,type=Path)
    p.add_argument('--abrir',action='store_true')
    a=p.parse_args();root=(a.raiz or Path.cwd()).resolve()
    r=findrun(root,a.corrida)
    if os.name=='nt' and not str(r).startswith(chr(92)*2):
        r=Path(chr(92)*2+'?'+chr(92)+str(r))
    base=r/'analisis_v6'
    print('Corrida:',r,flush=True)
    validate(pd.read_csv(base/'comparacion_relojes.csv'))
    out=(a.salida or root/'JASIST_revision')/datetime.datetime.now().strftime('revision_%Y%m%d_%H%M%S_%f')
    out.mkdir(parents=True);print('Destino:',out.resolve(),flush=True)
    notes=[];issues=[]
    for n in FILES:
        f=base/(n+'.csv')
        if f.exists():shutil.copyfile(f,out/f.name)
        else:notes.append('Falta '+f.name)
    def run(name,*args):subprocess.run([sys.executable,str(P/name),*map(str,args)],check=True)
    def attempt(label,fn):
        try:return fn()
        except Exception as e:
            issues.append(label+' - '+str(e));print(issues[-1],flush=True)
    full=all((out/(n+'.csv')).exists() for n in FILES)
    if full:attempt('14b',lambda:run('14b_sintesis.py','--in',out,'--out',out))
    if not (out/'JASIST_Summary.png').exists():run('14b_sintesis.py','--out',out)
    mapping=a.ket or next((f for f in [root/'patentes_ket.csv',r/'patentes_ket.csv',root/'auditoria_ket/patentes_ket.csv'] if f.is_file()),None)
    def micro():
        print('Comprobando Tabla 3 a nivel de patente...',flush=True)
        q=readpairs(r)
        rows=[stats(g,k,'domain') for k,g in q.groupby('domain')]
        validate(pd.DataFrame(rows));print('Tabla 3 reproducida.',flush=True)
        if mapping:rows+=attempt('KET',lambda:categories(q,mapping,out)) or []
        else:notes.append('Falta el mapa para categorías. Usa --ket con patentes_ket.csv.')
        save(pd.DataFrame(rows),out/'relojes_pareados.csv')
        return q
    q=attempt('Microdatos',micro)
    if full:attempt('14c',lambda:run('14c_relojes.py','--in',out,'--out',out/'JASIST_Clocks.png'))
    if q is not None:
        from externos import external
        for name,path in [('arts',a.arts),('kelly',a.kelly)]:
            if path:attempt(name,lambda:external(q,path,name,out,compare))
            else:notes.append('Opcional sin ejecutar: '+name)
    if not full:notes.append('14c pendiente por falta de CSV del paso 03.')
    (out/'estado.txt').write_text('\n'.join(notes+issues) or 'OK',encoding='utf8')
    z=out/'REVISION_JASIST.zip'
    with zipfile.ZipFile(z,'x',compression=zipfile.ZIP_DEFLATED) as aout:
        for f in out.glob('*'):
            if f.suffix in ('.csv','.png','.pdf','.svg'):aout.write(f,f.name)
    print('\n'.join(notes+issues));print('Para revisar:',z.resolve())
    if a.abrir and os.name=='nt':
        try:os.startfile(str(out.resolve()).removeprefix(chr(92)*2+'?'+chr(92)))
        except OSError:print('Abre la carpeta de salida directamente.')
    if issues:raise SystemExit('Revisa estado.txt. El ZIP incluye solo los resultados generados.')
if __name__=='__main__':main()
