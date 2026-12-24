"""Use --paso03 to point to the original 03_comparar_cuatro_metricas_v6.py.
This is a separate rerun from rounded annual series, not the original bootstrap stream.
"""
import importlib.util, argparse
from pathlib import Path
import pandas as pd
import numpy as np
def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--paso03',type=Path,required=True)
 args=p.parse_args()
 spec=importlib.util.spec_from_file_location('original03',args.paso03)
 mod=importlib.util.module_from_spec(spec)
 spec.loader.exec_module(mod)
 root=Path(__file__).resolve().parent
 rng=np.random.default_rng(20261201)
 def load(name):return pd.read_csv(root/'respaldo'/(name+'.csv')).rename(columns={'ket_category':'domain'})
 b=load('bai_perron_resumen')
 b=pd.concat([b[b['sample']=='main'],load('ket_bai_perron_resumen')],ignore_index=True)
 x=pd.concat([load('cohortes_estadisticos'),load('ket_series_por_categoria')],ignore_index=True)
 checks=[]
 for _,r in b[(b.stat=='median')&np.isclose(b.trimming,.15)].iterrows():
    z=x[(x.domain==r.domain)&(x.date_basis==r.date_basis)&x.cohort.between(r.first_cohort,r.last_cohort)].sort_values('cohort')
    if len(z)!=r['T']:raise ValueError('N de cohortes inconsistente')
    result=mod.analizar_quiebres(z['median'].values,z.cohort.values,{},.15,5,999,rng)[0][0]
    old=r.breaks_reported if pd.notna(r.breaks_reported) else ''
    new=result['breaks_reported']
    same=old==new and (r.boot_p_UDmax<.05)==(result['boot_p_UDmax']<.05)
    checks.append([r.domain,r.date_basis,int(r['T']),r.UDmax,result['UDmax'],r.boot_p_UDmax,result['boot_p_UDmax'],old,new,same])
 df=pd.DataFrame(checks,columns='group clock T UDmax_source UDmax_rerun p_source p_rerun dates_source dates_rerun same_dates_and_decision'.split())
 (root/'controles').mkdir(exist_ok=True)
 df.to_csv(root/'controles'/'bootstrap_check.csv',index=False)
 print(df[['group','clock','p_source','p_rerun','same_dates_and_decision']].to_string(index=False))
 if len(df)!=18 or not df.same_dates_and_decision.all():raise ValueError('Revisar resultados')
if __name__=='__main__':main()
