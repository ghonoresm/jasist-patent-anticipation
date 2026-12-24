"""Verify the paired summary statistics and reproduce regime levels and the midpoint decomposition.
Run with Python 3.10+ using numpy and pandas. No estimation of break dates or patent-level scores.
"""
import pandas as pd
import numpy as np
from pathlib import Path
home=Path(__file__).resolve().parent
def verify(d=home/'respaldo',out=home/'controles'):
    out.mkdir(exist_ok=True,parents=True)
    def rd(file):return pd.read_csv(d/(file+'.csv'),encoding='utf-8-sig')
    def eq(x,y,tol=1e-8):np.testing.assert_allclose(x,y,atol=tol,rtol=0,equal_nan=False)
    def check(ok,msg):
        if not ok:raise ValueError(msg)
    a=rd('relojes_pareados').set_index('domain',verify_integrity=True)
    orig=rd('comparacion_relojes').set_index('domain',verify_integrity=True)
    check(len(a)==9 and len(orig)==3,'Expected nine groups and three domains')
    eq(a.loc[orig.index,orig.columns].values,orig.values)
    eq(orig.n_common.sum(),1257302)
    ret=100*a.n_overlap/a.n_top_filing
    jac=a.n_overlap/(a.n_top_filing+a.n_top_granted-a.n_overlap)
    eq(ret,a.pct_top10_retained);eq(jac,a.jaccard_top10)
    diff=a.var_gap_back+a.var_gap_forward+a.minus_2cov-a.var_gap_delta
    eq(diff,0,1e-12)
    b=a[['n_common','n_top_filing','n_top_granted','n_overlap','pct_top10_retained','jaccard_top10']].copy()
    b['recomputed_retention']=ret;b['recomputed_jaccard']=jac
    b['exits']=a.n_top_filing-a.n_overlap;b['entries']=a.n_top_granted-a.n_overlap
    for x in ['var_gap_back','var_gap_forward','minus_2cov','var_gap_delta']:b[x+'_x1e6']=a[x]*1e6
    b['variance_residual']=diff
    b.to_csv(out/'retention_and_variance.csv')
    yr=rd('ket_por_anio')
    check(not yr.duplicated(['ket','year']).any(),'Duplicate category-year')
    for df,gr in [(yr,rd('ket_sin_filtro_30').set_index('domain')),(yr[yr.n_common>=30],a)]:
        ag=df.groupby('ket').agg(n_common=('n_common','sum'),first_observed=('year','min'),last_observed=('year','max'),cohorts=('year','size'),min_cohort_n=('n_common','min'))
        eq(ag.values,gr.loc[ag.index,ag.columns].values)
    co=rd('cohortes_estadisticos')
    kc=rd('ket_series_por_categoria').rename(columns={'ket_category':'domain'})
    f=co[co.date_basis.eq('filing')]
    eq(f.n.sum(),1262231)
    counts=kc.groupby(['date_basis','cohort']).n_fractional.sum()
    eq(counts.values,co[co.domain.eq('ket')].set_index(['date_basis','cohort']).n.loc[counts.index].values,1e-6)
    bp=rd('bai_perron_resumen')
    kb=rd('ket_bai_perron_resumen').rename(columns={'ket_category':'domain'})
    br=pd.concat([bp[bp['sample']=='main'],kb],ignore_index=True)
    br=br[(br.stat=='median')&np.isclose(br.trimming,.15)].copy()
    check(len(br)==18 and not br.duplicated(['domain','date_basis']).any(),'Break rows')
    br['result']=br.breaks_reported.fillna('None')
    br.loc[(br.boot_p_UDmax<.05)&br.breaks_reported.isna(),'result']='Undated'
    br[['domain','date_basis','first_cohort','last_cohort','boot_p_UDmax','result']].to_csv(out/'breaks.csv',index=False)
    series=pd.concat([co,kc],ignore_index=True)
    reg=rd('regimes')
    cats=['green','biotech','ket','Advanced Manufacturing Technologies','Advanced materials','Industrial biotechnology','Micro- and nanoelectronics','Nanotechnology','Photonics']
    rows=[]
    for key,(_,r) in zip(cats,reg.iterrows()):
        s=br[(br.domain==key)&(br.date_basis=='filing')].iloc[0]
        check(s.first_cohort==r.start and s.result==r.breaks,'Break mismatch '+key)
        cuts=[r.start]+([] if r.breaks=='Undated' else list(map(int,r.breaks.split('|'))))+[2014]
        ref=list(map(float,r.levels_x1000.split('|')))
        check(len(ref)==len(cuts)-1,'Level count')
        for j,(lo,hi) in enumerate(zip(cuts,cuts[1:])):
            z=series[(series.domain==key)&(series.date_basis=='filing')&series.cohort.between(lo,hi-1)]
            eq(z.cohort.nunique(),hi-lo)
            value=z['median'].mean()*1000
            eq(value,ref[j],.05001)
            rows.append([key,lo,hi-1,value,ref[j]])
    pd.DataFrame(rows,columns=['domain','first','last','mean_of_medians_x1000','reported_x1000']).to_csv(out/'regime_levels.csv',index=False)
    periods=[(1985,1994),(1995,1998),(1999,2008),(2009,2013)]
    means=[];weights=[]
    for lo,hi in periods:
        z=kc[(kc.date_basis=='filing')&kc.cohort.between(lo,hi)].copy()
        z['weighted']=z.wmean_winsorized_fractional*z.n_fractional
        sums=z.groupby('domain')[['n_fractional','weighted']].sum()
        weights.append(sums.n_fractional/sums.n_fractional.sum())
        means.append(sums.weighted/sums.n_fractional)
    report=rd('composition')
    res=report[['period']].copy()
    for j in range(3):
        w,u=weights[j:j+2];m,n=means[j:j+2]
        within=((w+u)*(n-m)/2).sum();mix=((m+n)*(u-w)/2).sum();total=(u*n).sum()-(w*m).sum()
        eq(within+mix,total,1e-12)
        for name,x in [('within',within),('mix',mix),('total',total)]:
            res.loc[j,name]=x*1000
    print(res.to_string(index=False))
    eq(res.iloc[:,1:].values,report.iloc[:,1:].values,.05001)
    res.to_csv(out/'shift_share_x1000.csv',index=False)
    print('OK:',len(a),'groups,',len(rows),'period means,',len(br),'break summaries,',len(res),'period comparisons')
if __name__=='__main__':verify()
