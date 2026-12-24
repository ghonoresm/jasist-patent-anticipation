"""Rebuild pooled counts, proposed Tables B6 and B7, and the two-panel graph."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
P=Path(__file__).resolve().parent
out=P/'resultados';out.mkdir(exist_ok=True)
specs={'w3_k50_m999':(3,50),'reference':(5,50),'w7_k50_m1001':(7,50),'w5_k10_m1000':(5,10),'w5_k100_m1000':(5,100)}
domains={'green':'Green','biotech':'Biotechnology','ket':'KET'}
def tables():
 t=pd.read_csv(P/'data/comparacion.csv')
 a=pd.read_csv(out/'recalculo_relojes.csv')
 b=pd.read_csv(P/'data/cobertura_comun.csv')[['domain','year','n']]
 q=pd.read_csv(out/'soporte_cohortes.csv')
 j=b.merge(q,how='outer',on=['domain','year'],validate='1:1')
 assert len(j)==87 and (j.n==j.w5_k10_m1000).all() and (j.n==j.w5_k100_m1000).all()
 j['common']=j.w7_k50_m1001.fillna(0).astype(int)
 j['lost_from_base']=j.n-j.common
 assert j.lost_from_base.min()>=0 and j.common.sum()==1050958
 j.to_csv(out/'cobertura_por_cohorte.csv',index=False)
 v=t.groupby(['spec','contrast'])[['n','n_top_reference','n_top_other','n_overlap']].sum()
 v['pct']=100*v.n_overlap/v.n_top_reference
 v.to_csv(out/'totales.csv')
 u=t.set_index(['domain','spec','contrast'])
 a=a.set_index(['domain','spec','contrast'])
 b6=[];b7=[]
 for d,name in domains.items():
  for sp,(w,k) in specs.items():
   back=u.loc[d,sp,'clock_back'];delta=u.loc[d,sp,'clock_delta']
   base=u.loc[d,sp,'vs_base_delta'].retained_pct if sp!='reference' else None
   row=dict(domain=name,n=int(back.n),window=w,k=k)
   b6.append(dict(**row,rho_back=back.rho,rho_delta=delta.rho,back_pct=back.retained_pct,delta_pct=delta.retained_pct,base_pct=base))
   if sp!='reference':
    fw=a.loc[d,sp,'clock_forward']
    b7.append(dict(**row,rho_back=back.rho,rho_forward=fw.rho,rho_delta=delta.rho,forward_pct=fw.retained_pct,sign_flip_pct=a.loc[d,sp,'clock_delta'].pct_sign_flip))
 pd.DataFrame(b6).to_csv(out/'B6.csv',index=False)
 pd.DataFrame(b7).to_csv(out/'B7.csv',index=False)
 return v
def plot(v):
 navy='#132F45';blue='#16679B';orange='#AA461A';grey='#476174'
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.3,'text.color':navy,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'JASIST'})
 fig,axs=plt.subplots(1,2,figsize=(7.2,3.38))
 fig.subplots_adjust(left=.167,right=.985,bottom=.175,top=.77,wspace=.145)
 for ax,pre,title,sub in zip(axs,['clock','vs_base'],['A   Change the clock','B   Change the specification'],['Filing to grant, same settings','Baseline to variant, filing dates only']):
  ax.set_xlim(29,105);ax.set_ylim(-.55,4.55)
  ax.text(0,1.203,title,transform=ax.transAxes,fontsize=9.25,fontweight='bold')
  ax.text(0,1.088,sub,transform=ax.transAxes,fontsize=7.65,color=grey)
  ax.set_xticks([30,50,70,90]);ax.xaxis.set_major_formatter(PercentFormatter(100,0));ax.tick_params(axis='x',length=0,pad=5,labelsize=7.7,colors=grey)
  ax.set_yticks([]);ax.spines[:].set_visible(False)
  ax.axhspan(2.54,3.46,color='#EEF4F7',zorder=-5)
  ax.xaxis.grid(True,color='#D0DBE1',lw=.52,zorder=-3)
  for y,s in zip(range(4,-1,-1),specs):
   if ax is axs[0]:
    w,k=specs[s]
    ax.text(-.06,y,f'{w} yr, k = {k}',transform=ax.get_yaxis_transform(),ha='right',va='center',fontsize=7.9,fontweight='bold' if y==3 else 'normal')
   if s=='reference' and pre=='vs_base':
    ax.text(67,y,'Reference',color=grey,fontsize=8,ha='center',va='center');continue
   x1=v.loc[s,pre+'_delta'].pct;x2=v.loc[s,pre+'_back'].pct
   ax.plot([x1,x2],[y,y],lw=1.2,color='#93A6B1',zorder=2)
   for x,m,color,dx,align in [(x1,'o',orange,-4,'right'),(x2,'s',blue,4,'left')]:
    ax.plot(x,y,marker=m,ms=5.8,mec='white',mew=.6,color=color,zorder=3)
    ax.annotate(f'{x:.1f}',(x,y),xytext=(dx,0),textcoords='offset points',ha=align,va='center',color=color,fontsize=7.5,fontweight='bold')
 fig.legend(handles=[Line2D([],[],ls='',marker=m,color=c,label=l,ms=6) for m,c,l in [('o',orange,'Anticipation (ΔN)'),('s',blue,'Backward novelty')]],loc='lower center',bbox_to_anchor=(.69,-.005),ncol=2,frameon=False,handletextpad=.2,columnspacing=2)
 fig.text(.018,.048,'Top-decile retention (%)',fontsize=8.1,fontweight='bold',va='center')
 for fmt in ('png','pdf','svg'):
  fig.savefig(out/('JASIST_Sensitivity.'+fmt),dpi=600,facecolor='white')
 plt.close(fig)
if __name__=='__main__':plot(tables())
