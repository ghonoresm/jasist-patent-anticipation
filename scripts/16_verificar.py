"""Audit the 54 comparisons and draw the optional supplement figure from aggregated CSV files.
Run python 16_verificar.py. Outputs in resultados/. No patent-level ranks are recomputed here.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
P=Path(__file__).resolve().parent
out=P/'resultados'
out.mkdir(exist_ok=True)
def load(n):return pd.read_csv(P/'data'/(n+'.csv'))
def eq(a,b,tol=0):np.testing.assert_allclose(a,b,atol=tol,rtol=0,equal_nan=False)
def check(x,msg):
    if not x:raise ValueError(msg)
groups=['green','biotech','ket']
display=['Green','Biotechnology','KET']
sources={'arts':2012,'kelly':2013}
base=load('comparacion_relojes').set_index('domain')
allrows=[];coverage=[];annual=[]
for src,cut in sources.items():
    a=load(src+'_cobertura').sort_values(['domain','year'])
    t=load(src+'_contrastes')
    f=load(src+'_fuente').iloc[0]
    check(f.source==src and len(f.sha256)==64 and f.n_source>=f.unique_matches,'Source manifest')
    ref={'arts':[('bf','arts_back'),('df','arts_delta'),('df','arts_log_ratio'),('internal_log_ratio','arts_log_ratio')],'kelly':[('df','importance'),('internal_log_ratio','importance')]}[src]
    exp={(d,y,l,r) for d in groups for y in [2008,2012,2013] for l,r in ref}
    check(len(t)==len(exp) and set(zip(t.domain,t.to_year,t.reference,t.external))==exp,'Missing or duplicate contrast')
    check(t.source.eq(src).all() and t.from_year.eq(1985).all(),'Source or start')
    check(len(a)==87 and not a.duplicated(['domain','year']).any(),'Coverage keys')
    check(((a.n_valid<=a.n_match)&(a.n_match<=a.n_base)&(a.n_valid>0)).all(),'Match counts')
    eq(a.pct_valid,100*a.n_valid/a.n_base,1e-9)
    if src=='arts':first=a[['domain','year','n_base']].reset_index(drop=True)
    else:
        pd.testing.assert_frame_equal(a[['domain','year','n_base']].reset_index(drop=True),first)
        check(((a.n_same_filing_year<=a.n_match)&(a.n_same_filing_year>=a.n_valid)).all(),'Filing year')
    for d in groups:
        u=a[a.domain==d]
        eq(u.year.values,np.arange(1985,2014))
        eq(u.n_base.sum(),base.loc[d,'n_common'])
    for y in [2008,2012,2013]:
        for d in groups+['all']:
            u=a[a.year<=y]
            if d!='all':u=u[u.domain==d]
            b,m,v=u[['n_base','n_match','n_valid']].sum()
            year_mismatch=m-u.n_same_filing_year.sum() if src=='kelly' else np.nan
            coverage.append(dict(source=src,domain=d,end=y,n_base=b,n_match=m,n_valid=v,missing_id=b-m,year_mismatch=year_mismatch,
                missing_score=m-v-(year_mismatch if src=='kelly' else 0),pct=100*v/b))
    for yr,u in a.groupby('year'):
        annual.append(dict(source=src,year=yr,valid=u.n_valid.sum(),n_base=u.n_base.sum(),pct=100*u.n_valid.sum()/u.n_base.sum()))
    for row in t.itertuples(index=False):
        u=a[(a.domain==row.domain)&(a.year<=row.to_year)]
        eq([row.n,row.min_cohort_n,row.last_observed,row.cohorts],[u.n_valid.sum(),u.n_valid.min(),u.year.max(),len(u)])
        check(max(abs(row.rho),abs(row.rho_centered))<=1 and np.isfinite([row.rho,row.rho_centered]).all(),'Correlation')
        l,r,k=row.n_top_reference,row.n_top_other,row.n_overlap
        check(0<=k<=min(l,r) and l+r-k<=row.n,'Inconsistent deciles')
        eq(row.retained_pct,100*k/l,1e-9);eq(row.jaccard,k/(l+r-k),1e-9)
        allrows.append(dict(**row._asdict(),recalc_retention=100*k/l,recalc_jaccard=k/(l+r-k),
                           coverage_pct=100*row.n/u.n_base.sum(),main_cut=row.to_year==cut))
A=pd.DataFrame(allrows);C=pd.DataFrame(coverage);Y=pd.DataFrame(annual)
A.to_csv(out/'contrastes_verificados.csv',index=False);C.to_csv(out/'cobertura_acumulada.csv',index=False);Y.to_csv(out/'cobertura_anual.csv',index=False)
M=A[A.reference.eq('df')&A.external.isin(['arts_delta','importance'])]
M[M.main_cut].to_csv(out/'B4.csv',index=False)
M.to_csv(out/'B5.csv',index=False)
print(C[(C.domain=='all')].to_string(index=False))
print(Y.loc[Y.year==2013]); print('Checked',len(A),'contrasts.',len(Y),'annual totals.')
def graph():
    mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','font.size':8})
    ink='#16354A';mut='#415c6c';blue='#205c97';green='#007365';edge='#d1dee6'
    w,h=516,424
    fig=plt.figure(figsize=(w/72,h/72),dpi=144)
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,w),ylim=(h,0));ax.axis('off')
    def txt(x,y,msg,size=8,c=ink,b=False,ha='left'):
        ax.text(x,y,msg,ha=ha,va='center',fontsize=size,color=c,weight='bold' if b else 'normal')
    def line(x,y,X,Y,c=edge,lw=.55):ax.plot([x,X],[y,Y],color=c,lw=lw,solid_capstyle='butt')
    def head(y,lab,subject):
        ax.add_patch(Rectangle((4,y),16,16,color=ink))
        txt(12,y+8,lab,9,'white',True,'center');txt(26,y+8,subject,10.1,ink,True)
    head(4,'A','Agreement between filing-based anticipation and external measures')
    txt(4,32,'Spearman correlations use matched pairs. Top-decile membership is defined within domain and filing year.',7.1,mut)
    for x,s in [(5,'Domain'),(132,'Valid pairs'),(185,'Raw ρ'),(249,'Centered ρ'),(372,'Top-decile overlap'),(481,'Jaccard')]:
        txt(x,51,s,7.65,mut,True,'left' if x==5 else 'center')
    for i,(src,col,label) in enumerate([('arts',blue,'Difference derived from Arts et al.   /   1985–2012'),('kelly',green,'KPST five-year importance   /   1985–2013')]):
        y=60+84*i
        ax.add_patch(Rectangle((4,y),507,16,facecolor='#eff4f8'))
        txt(8,y+8,label,8,col,True)
        for j,d in enumerate(groups):
            r=M[M.domain.eq(d)&M.source.eq(src)&M.main_cut].iloc[0]
            z=y+27+20*j
            txt(6,z,display[j],8.1)
            for x,v in [(132,f'{r.n:,}'),(185,f'{r.rho:.3f}'),(249,f'{r.rho_centered:.3f}'),(481,f'{r.jaccard:.3f}')]:txt(x,z,v,8,ink,False,'center')
            line(302,z,405,z,edge,6);line(302,z,302+r.retained_pct*2.06,z,col,6)
            txt(442,z,f'{r.retained_pct:.1f}%',8,col,True,'right')
            line(4,z+9,511,z+9)
    txt(4,237,'Bars span 0–50% and show the share of the ΔN top decile also in the external top decile. Ties are included.',7.25,mut)
    head(250,'B','Coverage of the matched filing–grant sample by filing year')
    for x,src,col,s in [(40,'arts',blue,'Arts et al.'),(279,'kelly',green,'KPST')]:
        txt(x,280,s,8.4,col,True)
        u=Y[Y.source==src];X=x+((u.year-1985)/28)*186
        for v in [60,80,100]:
            z=299+(100-v)*1.58
            line(x,z,x+186,z);txt(x-6,z,str(v)+'%',7,mut,False,'right')
        ax.plot(X,299+(100-u.pct)*1.58,lw=1.65,color=col)
        last=u.pct.iloc[-1];z=299+(100-last)*1.58
        ax.plot(x+186,z,'o',ms=3.1,color=col)
        txt(x+190,z,f'{last:.1f}%',7.35,col,True)
        for v in [1985,1995,2005,2013]:txt(x+186*(v-1985)/28,373,str(v),7,mut,False,'center')
    line(4,386,511,386)
    txt(4,397,'Each series uses all eligible pairs in that filing year as its denominator. KPST requires agreement on filing year.',7.1,mut)
    txt(4,409,'Panel B includes 2013 for both sources. Panel A uses source-specific samples and end years.',7.1,mut)
    for ext in ['png','pdf','svg']:fig.savefig(out/('JASIST_External.'+ext),dpi=600)
    plt.close(fig)
if __name__=='__main__':graph()
