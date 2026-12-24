"""Run with python 19_auditoria.py --zips <directory with the four original ZIPs>.
Inputs under data/ are the aggregate tables of sensibilidad.py. Do not include patent-level files in the deliverable.
"""
from pathlib import Path
import numpy as np,pandas as pd,zipfile,hashlib,argparse
P=Path(__file__).resolve().parent
out=P/'resultados'; out.mkdir(exist_ok=True)
D=['green','biotech','ket']
specs=[(7,50,1001),(3,50,999),(5,10,1000),(5,100,1000)]
labels=[f'w{w}_k{k}_m{m}' for w,k,m in specs]
def eq(a,b,tol=0):np.testing.assert_allclose(a,b,atol=tol,rtol=0,equal_nan=False)
def check(ok,msg):
 if not ok:raise ValueError(msg)
c=pd.read_csv(P/'data'/'cobertura.csv').set_index('spec')
t=pd.read_csv(P/'data'/'comparacion.csv')
def verify_tables():
 check(len(c)==6 and set(c.index)==set(labels+['reference','intersection']),'cobertura')
 keys={(d,s,l) for d in D for s in labels+['reference'] for l in ['clock_back','clock_delta','vs_base_back','vs_base_delta'] if s!='reference' or l.startswith('clock_')}
 check(len(t)==54 and set(zip(t.domain,t.spec,t.contrast))==keys,'contrast keys')
 eq(c.loc['reference',D],[431704,177374,648224])
 eq(t.n,t.domain.map(c.loc['intersection']))
 eq(t['first'],1985);eq(t['last'],2011)
 eq(t.retained_pct,100*t.n_overlap/t.n_top_reference,1e-7)
 eq(t.jaccard,t.n_overlap/(t.n_top_reference+t.n_top_other-t.n_overlap),1e-9)
 check(t.n_overlap.between(0,t[['n_top_reference','n_top_other']].min(axis=1)).all(),'Overlap impossible')
 check(t[['rho','rho_centered']].abs().le(1).all().all(),'Spearman out of bounds')
 for (d,s),group in t.groupby(['domain','spec']):
    if s=='reference':continue
    b=t[(t.domain==d)&(t.spec=='reference')].set_index('contrast')
    g=group.set_index('contrast')
    for k in ('back','delta'):
        eq(b.loc['clock_'+k,'n_top_reference'],g.loc['vs_base_'+k,'n_top_reference'])
        eq(g.loc['clock_'+k,'n_top_reference'],g.loc['vs_base_'+k,'n_top_other'])
def compare(x,a,b):
 u=x[a];v=x[b];year=x.year
 uc=u-u.groupby(year).transform('mean');vc=v-v.groupby(year).transform('mean')
 def top(z):return z>=z.groupby(year).transform('quantile',q=.9)
 i=top(uc);j=top(vc);both=(i&j).sum()
 return dict(n=len(x),rho=u.corr(v,method='spearman'),rho_centered=uc.corr(vc,method='spearman'),
             n_top_reference=int(i.sum()),n_top_other=int(j.sum()),n_overlap=both,
             retained_pct=100*both/i.sum(),jaccard=both/(i|j).sum(),min_cohort_n=year.value_counts().min(),
             pct_sign_flip=100*((u*v)<0).mean())
def audit(directory):
 keys=['patent_id','domain'];zrows=[];tests=[];counts=[];frame=None
 for w,k,m in specs:
    s=f'w{w}_k{k}_m{m}';folder=s+'_todos_ambas';src=directory/(folder+'.zip')
    print('Reading',src.name,flush=True)
    with zipfile.ZipFile(src) as z:
        check(z.testzip() is None,'CRC '+s)
        def path(base):return folder+'/'+base
        check(z.read(path('COMPLETO.txt')).strip()==b'OK',s)
        expected=f'v4_ambas_todos_k{k}_m{m}_r5_s20261130_utility_dup0.95__granted-inicio_fin__filing-1976-01-01_2018-12-31'
        check(z.read(path('spec.txt')).decode('utf-8-sig').splitlines()==[expected,'window='+str(w)],s)
        with z.open(path('patentes_cuatro_metricas.csv')) as f:
            x=pd.read_csv(f,dtype={'patent_id':'int64','domain':'category'},encoding='utf-8-sig')
    check(set(x.domain)==set(D) and not x.duplicated(keys).any() and not x.isna().any().any(),s+' missing values or keys')
    for col,n in [('seed',20261130),('k',k),('replicates',5),('candidate_count_per_direction_draw',m)]:eq(x[col],n)
    for p,r in [('filing','f'),('granted','g')]:
        x=x.rename(columns={f'backward_novelty_{w}y_{p}':'b'+r,f'forward_novelty_{w}y_{p}':'a'+r,'delta_backward_minus_forward_'+p:'d'+r})
        eq(x['b'+r]-x['a'+r],x['d'+r],2e-8)
    eq(x.df-x.dg,x.gap_filing_minus_granted,2e-8)
    x['year']=x.filing_date.str[:4].astype(int)
    full=len(x)
    x=x[x.year.between(1985,2013)].copy()
    eq(x.groupby('domain',observed=True).size().reindex(D).values,c.loc[s,D].values)
    counts.append(x.groupby(['domain','year'],observed=True).size().rename(s))
    zrows.append(dict(spec=s,n_original=full,n_restricted=len(x),n_keys=x.patent_id.nunique(),n_archive_members=len(z.namelist()),crc='OK'))
    cols=['bf','bg','af','ag','df','dg']
    u=x.set_index(keys)[['filing_date','granted_date','year']+cols]
    del x
    if frame is None:
        frame=u.copy()
        index=u.index
    else:
        u=u.reindex(index)
        check(not u.isna().any().any(),s+' missing common keys')
        for fld in ['filing_date','granted_date','year']:eqdates=frame[fld].equals(u[fld]);check(eqdates,s+' '+fld)
    for d,g in u.groupby(level='domain',observed=True):
        for typ,v in [('back','b'),('delta','d'),('forward','a')]:
            stats=compare(g,v+'f',v+'g')
            if typ!='forward':
                b=t[(t.spec==s)&(t.domain==d)&(t.contrast=='clock_'+typ)].iloc[0]
                for fld,num in stats.items():
                    if fld!='pct_sign_flip':eq(num,b[fld],1e-7 if fld=='retained_pct' else 1e-9)
            tests.append(dict(spec=s,domain=d,contrast='clock_'+typ,first=g.year.min(),last=g.year.max(),**stats))
    del u
    print('Verified',s,len(index),flush=True)
 pd.DataFrame(tests).to_csv(out/'recalculo_relojes.csv',index=False)
 pd.concat(counts,axis=1).to_csv(out/'soporte_cohortes.csv')
 pd.DataFrame(zrows).to_csv(out/'control_zip.csv',index=False)
 print('24 clock comparisons verified, 12 forward comparisons computed. Common unique patents:',index.get_level_values(0).nunique())
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--zips',type=Path)
 o=p.parse_args();verify_tables()
 if o.zips:audit(o.zips)
