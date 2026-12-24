"""Optional. Run the extra v4 specifications in new subdirectories and compare every ranking on one intersection."""
import argparse,sys,subprocess
from pathlib import Path
import pandas as pd
from jasist import findrun,readpairs,compare,D,P,N,save,stats,canon,validate
SPECS=[(5,10,200),(5,100,200),(3,50,333),(7,50,143)]
def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--raiz',type=Path,default=Path.cwd());a.add_argument('--corrida',type=Path)
    a.add_argument('--ejecutar',action='store_true');a.add_argument('--cuota-anual',action='store_true')
    o=a.parse_args();root=o.raiz.resolve()
    ref=findrun(root,o.corrida)
    q=readpairs(ref)
    validate(pd.DataFrame([stats(g,k,'domain') for k,g in q.groupby('domain')]))
    q=q[D+['year','bf','bg','df','dg']].copy()
    jobs=[]
    for w,k,m in SPECS:
        if o.cuota_anual:m=200
        nm=f'w{w}_k{k}_m{m*w}';s=root/'JASIST_sens'/(nm+'_todos_ambas')
        cmd=[sys.executable,str(P/'02s_ventanas.py'),'--carpeta',str(root),'--ventana',str(w),'--k',str(k),'--candidatos-por-anio',str(m)]
        jobs.append((s,nm,w,cmd))
        if not (s/'COMPLETO.txt').exists():
            print('Pendiente:',subprocess.list2cmdline(cmd),flush=True)
            if o.ejecutar:subprocess.run(cmd,check=True)
    if not all((s/'COMPLETO.txt').exists() for s,_,_,_ in jobs):
        print('Plan sin ejecutar. Añade --ejecutar para procesar las variantes pendientes.');return
    sizes=[dict(spec='reference',**q.groupby('domain').size().to_dict())]
    for s,nm,w,_ in jobs:
        if '_s20261130_utility_dup0.95__granted-inicio_fin__filing-1976-01-01_2018-12-31' not in (s/'spec.txt').read_text():
            raise ValueError('Comprobar semilla, umbral, tipos o stock de '+nm)
        fields={f'backward_novelty_{w}y_filing':'bf',f'backward_novelty_{w}y_granted':'bg','delta_backward_minus_forward_filing':'df','delta_backward_minus_forward_granted':'dg'}
        d=canon(pd.read_csv(s/'patentes_cuatro_metricas.csv',usecols=D+['filing_date']+list(fields),dtype={'patent_id':str}))
        d['year']=pd.to_datetime(d.pop('filing_date')).dt.year
        d=d[d.year.between(1985,2013)]
        sizes.append(dict(spec=nm,**d.groupby('domain').size().to_dict()))
        q=q.merge(d.rename(columns={k:v+nm for k,v in fields.items()}),on=D+['year'],validate='1:1')
    if set(q.domain)!=set(N):raise ValueError('Intersección incompleta de dominios')
    sizes.append(dict(spec='intersection',**q.groupby('domain').size().to_dict()))
    rows=[]
    for domain,x in q.groupby('domain'):
        for nm in ['']+[t[1] for t in jobs]:
            for t,u,v in [('clock_delta','df'+nm,'dg'+nm),('clock_back','bf'+nm,'bg'+nm),('vs_base_delta','df','df'+nm),('vs_base_back','bf','bf'+nm)]:
                if not nm and t.startswith('vs_base'):continue
                rows.append(dict(domain=domain,spec=nm or 'reference',contrast=t,first=x.year.min(),last=x.year.max(),**compare(x,u,v)))
    dest=root/'JASIST_sens'/('anual' if o.cuota_anual else 'total')
    dest.mkdir(exist_ok=True)
    save(pd.DataFrame(sizes),dest/'cobertura.csv');save(pd.DataFrame(rows),dest/'comparacion.csv')
    print('Resumen:',dest)
if __name__=='__main__':main()
