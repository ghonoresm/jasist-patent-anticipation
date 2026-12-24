"""JASIST. Main-text figure. Uses the three supplied CSV files/tables. No microdata required.
Optional --in points to analisis_v6 to add the observed KET category medians.
The lines are estimates of regime levels (Tables 4, B2), not interpolated annual data.
"""
from pathlib import Path
import argparse, numpy as np, pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib import font_manager
HOME=Path(__file__).resolve().parent
D=HOME/'respaldo'
NAMES=['green','biotech','ket']
CATS=['Advanced Manufacturing Technologies','Advanced materials','Industrial biotechnology','Micro- and nanoelectronics','Nanotechnology','Photonics']
INK='#152f43'; MUTE='#455f73'; RULE='#cad5de'; BLUE='#195886'; SEA='#007366'; GOLD='#b34b17'
def draw(out,folder=None):
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    reg=pd.read_csv(D/'regimes.csv',dtype={'breaks':str})
    comp=pd.read_csv(D/'composition.csv')
    assert np.allclose(comp['within']+comp.mix,comp.total)
    cr=pd.read_csv(D/'comparacion_relojes.csv').set_index('domain').loc[NAMES]
    co=pd.read_csv(D/'corridas_cohortes.csv')
    co=co[co.run.eq('dup0.95')].copy()
    assert cr.n_common.sum()==1257302 and co.n.sum()==1262231 and len(co)==87
    kc=None
    if folder:
        kc=pd.read_csv(Path(folder)/'ket_series_por_categoria.csv')
        kc=kc[kc.date_basis.eq('filing') & kc.cohort.between(1985,2013)]
    mpl.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True})
    w,h=518,571
    fig=plt.figure(figsize=(w/72,h/72),facecolor='white',dpi=150)
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,w),ylim=(h,0));ax.axis('off')
    def t(x,y,v,sz=8,col=INK,wt='normal',ha='left',**kw):
        return ax.text(x,y,v,fontsize=sz,color=col,weight=wt,ha=ha,va='center',**kw)
    def line(x,y,x2,y2,c=RULE,lw=.5,**kw):
        ax.plot([x,x2],[y,y2],color=c,lw=lw,solid_capstyle='butt',**kw)
    def band(y,letter,title):
        ax.add_patch(Rectangle((3,y),17,16,facecolor=INK))
        t(11.5,y+8,letter,9,'white','bold','center')
        t(26,y+8,title,10,INK,'bold')
    def sign(v):return ('%+.1f'%v).replace('-','−') if v else '0.0'
    band(3,'A','How much does the choice of date change the ranking?')
    t(3,29,'Same patents under both clocks  /  1,257,302 patent–domain pairs by filing cohort, 1985–2013',7.6,MUTE)
    for x,s,align in [(4,'Domain','left'),(124,'Pairs','right'),(165,'ρ, Nback','center'),(212,'ρ, ΔN','center'),(265,'Sign flip','center'),(319,'Jaccard','center'),(430,'Top decile retained','center')]:
        t(x,46,s,7.55,MUTE,'bold',align)
    line(3,54,515,54)
    for i,(_,r) in enumerate(cr.iterrows()):
        y=65+21*i
        t(4,y,reg.name[i],8.2,INK,'bold')
        t(124,y,f'{int(r.n_common):,}',8,ha='right')
        for x,v in [(165,f'{r.spearman_backward:.3f}'),(212,f'{r.spearman_delta:.3f}'),(265,f'{r.pct_sign_flip:.1f}%'),(319,f'{r.jaccard_top10:.3f}')]:
            t(x,y,v,8,ha='center')
        line(359,y,472,y,'#dce6ec',6)
        line(359,y,359+1.13*r.pct_top10_retained,y,BLUE,6)
        line(415.5,y-4,415.5,y+4,'white',.8)
        t(513,y,f'{r.pct_top10_retained:.1f}%',8.3,BLUE,'bold','right')
        line(3,y+10,515,y+10)
    t(3,128,'ρ = Spearman correlation. Nback = backward novelty. Retention is relative to the filing top decile. Bars span 0–100%.',7,MUTE)
    band(141,'B','When does anticipation shift across technologies?')
    t(3,167,'Filing cohorts  /  Mean of medians, ×10⁻³',7.6,MUTE)
    line(210,167,224,167,'#8598a6',.9);t(228,167,'Annual median'+('' if folder else ' (domains)'),7,MUTE)
    line(362,167,369,167,BLUE,1.6);line(369,167,376,167,SEA,1.6);t(380,167,'Regime level',7,MUTE)
    ax.plot(449,167,'o',color=GOLD,ms=3.5);t(455,167,'Break year',7,MUTE)
    for x,s in [(4,'Domain / KET category'),(135,'Break years'),(249,'Successive levels')]:
        t(x,185,s,7.65,MUTE,'bold')
    x0=386; x1=511
    def xyr(v):return x0+(np.array(v)-1985)*(x1-x0)/28
    for yr in [1985,1999,2013]:
        t(xyr(yr),185,str(yr),7.2,MUTE,'bold','center' if yr==1999 else 'right' if yr==2013 else 'left')
    line(3,193,515,193)
    for i,r in reg.iterrows():
        y=205+23*i
        if i==3:line(3,y-11.5,515,y-11.5,INK,.8)
        starts=[int(r.start)]+([] if r.breaks=='Undated' else list(map(int,r.breaks.split('|'))))
        levels=np.array(list(map(float,r.levels_x1000.split('|'))))
        assert len(levels)==len(starts)
        t(4,y,r['name']+(' *' if i==7 else ''),7.9 if i<3 else 7.55,INK,'bold' if i<3 else 'normal')
        t(135,y,r.breaks.replace('|',', '),7.55)
        t(249,y,'  /  '.join(map(sign,levels)),7.55)
        z=y+1.7
        line(x0,z,x1,z,'#b9c6d0',.45)
        vals=co[co.domain.eq(NAMES[i])] if i<3 else (kc[kc.ket_category.eq(CATS[i-3])] if folder else None)
        if vals is not None:
            v=vals.set_index('cohort')['median'].reindex(range(starts[0],2014))*1000
            if not np.isfinite(v).all():raise ValueError('Incomplete series: '+r['name'])
            for lo,hi,lev in zip(starts,starts[1:]+[2014],levels):
                if abs(v.loc[lo:hi-1].mean()-lev)>.051:raise ValueError('Regime mismatch: '+r['name']+' '+str(lo))
            if v.max()>16 or v.min()< -12:raise ValueError("Check the common chart scale")
            ax.plot(xyr(v.index),z-v.values*.73,color='#8598a6',lw=.85)
        ink=BLUE if i<3 else SEA
        if r.breaks=='Undated':
            line(x0,z-levels[0]*.73,x1,z-levels[0]*.73,ink,1.25,ls='--')
        else:
            ax.step(xyr(starts+[2013]),z-.73*np.r_[levels,levels[-1]],where='post',lw=1.45,color=ink)
        ax.plot(xyr(starts[1:]),z-levels[1:]*.73,'o',ms=3,color=GOLD)
        if i!=2:line(3,y+11.5,515,y+11.5)
    t(3,412,'Horizontal guides mark zero. All rows use the same vertical scale. The six KET categories can overlap.',7,MUTE)
    t(3,422,'* Nanotechnology starts in 2003. For Photonics, stability was rejected but no break was dated (dashed line).',7,MUTE)
    band(436,'C','How much of the KET change reflects shifts in category shares?')
    t(3,462,'Change in winsorized mean ΔN, ×10⁻³  /  Periods follow the observed median regimes.',7.6,MUTE)
    t(4,479,'Periods compared',7.6,MUTE,'bold')
    for x,c,s in [(235,BLUE,'Within categories'),(367,GOLD,'Composition'),(481,INK,'Total change')]:
        t(x,479,s,7.55,c,'bold','center')
    line(3,487,515,487)
    for i,r in comp.iterrows():
        y=498+i*20
        t(4,y,r.period,7.85)
        for x,v,col in [(225,r['within'],BLUE),(352,r.mix,GOLD)]:
            line(x,y-5,x,y+5,MUTE,.6)
            line(x,y,x+v*25,y,col,5)
            t(x+68,y,sign(v),8,col,'normal','right')
        t(480,y,sign(r.total),8.1,INK,'bold','center')
        line(3,y+10,515,y+10)
    t(3,560,'Positive changes point right. Each patent contributes a total weight of one across its KET categories.',7.2,MUTE)
    for ext in ('pdf','svg','png'):fig.savefig(out/('JASIST_Summary.'+ext),dpi=600,facecolor='white')
    plt.close(fig)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--in',dest='folder',type=Path)
    a.add_argument('--out',type=Path,default=HOME/'figures')
    o=a.parse_args();draw(o.out,o.folder)
    print(o.out.resolve())
