import re, numpy as np, pandas as pd
from pathlib import Path
p=Path(__file__).resolve().parent
pat=r'([A-Z0-9-]+(?: [A-Z0-9]+)?)\s*=\s*([-+\d.]+)'
keys=('BOND','ANGLE','DIHED','VDWAALS','EEL','EGB','EPB','1-4 VDW','1-4 EEL','ESURF','ECAVITY','EDISPER')
def parse(p):
 text=Path(p).read_text(); out=[]
 for b in text.split('NSTEP       ENERGY')[1:]:
  d={k:float(v) for k,v in re.findall(pat,b) if k in keys}
  if 'VDWAALS' in d:out.append(d)
 return out
rows=[]
for method in ['GB','PB']:
 if method=='GB':
  a,b,c=[parse(p/f'gb_{f}.out') for f in ['COM','REC','LIG']]
 else:
  a,b,c=[[parse(p/f'pb_{f}_{i}.out')[-1] for i in range(1,12)] for f in ['COM','REC','LIG']]
 assert len(a)==len(b)==len(c)==11
 for i in range(11):
  d={k:a[i][k]-b[i][k]-c[i][k] for k in a[i]}
  bonded=sum(d[k] for k in ['BOND','ANGLE','DIHED','1-4 VDW','1-4 EEL'])
  nonpolar=d['ESURF'] if method=='GB' else d['ECAVITY']+d['EDISPER']
  polar=d['EGB'] if method=='GB' else d['EPB']
  rows.append(dict(method=method,time_ns=i*10,vdw=d['VDWAALS'],electrostatic=d['EEL'],polar_solvation=polar,nonpolar_solvation=nonpolar,bonded_and_14=bonded,total=d['VDWAALS']+d['EEL']+polar+nonpolar+bonded))
df=pd.DataFrame(rows); df.to_csv(p/'binding_energies.csv',index=False,float_format='%.6f')
summary=df.groupby('method').agg({k:['mean','std'] for k in ['vdw','electrostatic','polar_solvation','nonpolar_solvation','bonded_and_14','total']}); summary.to_csv(p/'binding_summary.csv',float_format='%.6f'); print(summary.to_string());print(df[['method','time_ns','total']].to_string(index=False))
def dec(f,n):
 x=np.array([list(map(float,l.split()[1:])) for l in (p/f'full_dec_{f}.out').read_text().splitlines() if l.startswith('TDC ')])
 assert x.shape==(11*n,6)
 x=x.reshape(11,n,6)
 assert np.array_equal(x[0,:,0],np.arange(1,n+1))
 return x[:,:,1:]
com,rec,lig=dec('COM',330),dec('REC',329),dec('LIG',1)
d=com-np.concatenate([rec,lig],axis=1)
# residue identities from original, validated GRO (one-based sequence index)
gro=(p/'trajectory.gro').read_text().splitlines()[2:5183]
res=list(dict.fromkeys((int(l[:5]),l[5:10].strip()) for l in gro)); assert len(res)==330
cols=['internal','vdw','electrostatic','polar_solvation','nonpolar_solvation']
resrows=[]
for i in range(11):
 for j,(r,name) in enumerate(res):
  v=d[i,j];resrows.append(dict(time_ns=i*10,residue_index=j+1,resid=r,resname=name,**dict(zip(cols,v)),total=v.sum()))
r=pd.DataFrame(resrows);r.to_csv(p/'residue_decomposition_frames.csv',index=False,float_format='%.6f')
means=r.groupby(['residue_index','resid','resname']).agg(**{k:(k,'mean') for k in cols+['total']},total_sd=('total','std')).reset_index();means.to_csv(p/'residue_decomposition_summary.csv',index=False,float_format='%.6f')
closure=d.sum((1,2))-df.query('method=="GB"').total.to_numpy(); print('closure errors',closure,'max abs',abs(closure).max());print(means.sort_values('total').head(12).to_string(index=False))
pd.DataFrame({'time_ns':np.arange(11)*10,'sum_residue_total':d.sum((1,2)),'global_GB':df.query('method=="GB"').total.to_numpy(),'closure_error':closure}).to_csv(p/'decomposition_closure.csv',index=False,float_format='%.6f')
assert abs(closure).max()<0.1
