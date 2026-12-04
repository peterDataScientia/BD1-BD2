from pathlib import Path
import json, time, os
import numpy as np, pandas as pd
import MDAnalysis as mda, prolif as plf
from MDAnalysis.lib.distances import distance_array,minimize_vectors
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
ROOT=Path('/content/drive/MyDrive/MDA') if Path('/content/drive/MyDrive/MDA').exists() else Path('/mnt/data/MDA_100ns')
OUT=ROOT/'analysis_reproduced'/'prolif'; OUT.mkdir(parents=True,exist_ok=True)
# Explicit formats allow downloaded .bin extensions.
gro=ROOT/'protein_lig.gro'; xtc=ROOT/'protein_lig_100ns.xtc'
if not gro.exists(): gro=ROOT/'protein_lig.gro.bin'
if not xtc.exists(): xtc=ROOT/'protein_lig_100ns.xtc.bin'
u=mda.Universe(str(gro),str(xtc),topology_format='GRO',format='XTC',to_guess=['elements','bonds'])
l=u.select_atoms('resname LIG'); p=u.select_atoms('protein'); ph=p.select_atoms('not element H'); lh=l.select_atoms('not element H'); ca=p.select_atoms('name CA')
assert (len(u.trajectory),len(p),len(l),len(ca))==(10001,5137,44,329)
assert np.array_equal(p.residues.resindices, np.arange(329)) and len(l.residues)==1
lm=plf.Molecule.from_mda(l); pm=plf.Molecule.from_mda(p)
lig_res=next(iter(lm.residues.values())); ligmap=np.array([a.GetIntProp('mapindex') for a in lig_res.GetAtoms()]);
resmaps={k:(r,np.array([a.GetIntProp('mapindex') for a in r.GetAtoms()])) for k,r in pm.residues.items()}
assert sorted(np.concatenate([idx for r,idx in resmaps.values()]).tolist())==list(range(len(p)))
assert sorted(ligmap.tolist())==list(range(len(l)))
assert np.allclose(lig_res.xyz,l.positions[ligmap],atol=1e-5)
for r,idx in resmaps.values(): assert np.allclose(r.xyz,p.positions[idx],atol=1e-5)
interactions=['Hydrophobic','HBAcceptor','HBDonor','PiStacking','CationPi','PiCation','Anionic','Cationic','VdWContact']
fp=plf.Fingerprint(interactions=interactions)
names=list(fp.interactions); keys=list(pm.residues); key_idx={k:i for i,k in enumerate(keys)}
frames=np.arange(0,len(u.trajectory),10); bits=np.zeros((len(frames),len(keys),len(names)),dtype=bool); times=[]; checks=0; t0=time.time()
# Update the cached RDKit conformers, retaining a fixed molecular graph across frames.
start=int(os.environ.get("START", "0")); stop=int(os.environ.get("STOP", "1001"))
for j,ts in enumerate(u.trajectory[start*10:stop*10:10],start):
    times.append(ts.time/1000)
    x=l.positions.astype(float); anchor=x[0]; x=anchor+minimize_vectors(x-anchor,ts.dimensions)
    cen=x.mean(0); cp=ca.positions.astype(float); delta=minimize_vectors(cp-cen,ts.dimensions)-(cp-cen); y=p.positions.astype(float)+delta[p.resindices]
    # Atom indices within these selections are contiguous and ordered in this input.
    d=distance_array(x[lh.indices-l.indices[0]],y[ph.indices-p.indices[0]])
    near=set(np.unique(ph.resindices[np.any(d<=6,axis=0)]).tolist()); selected=[k for k in keys if k.number-1 in near]
    lig_res.GetConformer().SetPositions(x[ligmap])
    for k in selected:
        r,idx=resmaps[k];r.GetConformer().SetPositions(y[idx])
    ans=fp.generate(lm,pm,residues=selected,metadata=False)
    for (_,k),v in ans.items(): bits[j,key_idx[k]]=v
    # Independently recompute selected frames via ordinary conversion, verifying cache path.
    if j in (0,500,1000):
        l.positions=x; p.positions=y
        a=plf.Molecule.from_mda(l); b=plf.Molecule.from_mda(p)
        direct=fp.generate(a,b,residues=selected,metadata=False)
        check=np.zeros_like(bits[j]);
        for (_,k),v in direct.items(): check[key_idx[k]]=v
        assert np.array_equal(check,bits[j]),f'Cached/direct mismatch frame {ts.frame}'
        checks+=1
    if j%100==0: print(j,ts.time/1000,'ns',round(time.time()-t0,1),'s',flush=True)
np.savez_compressed(OUT/f"batch_{start:04d}.npz", bits=bits[start:stop],times=times,checks=checks)
if stop != 1001: raise SystemExit(0)
if start:
    batches=[np.load(path) for path in sorted(OUT.glob("batch_*.npz"))]
    bits=np.concatenate([b["bits"] for b in batches]); times=np.concatenate([b["times"] for b in batches]); checks=sum(int(b["checks"]) for b in batches)
assert np.allclose(times,np.linspace(0,100,1001))
labels=[f'{k.name}{k.number}' for k in keys]
rows=[]
for i,label in enumerate(labels):
    for k,n in enumerate(names):
        count=int(bits[:,i,k].sum())
        if count: rows.append((label,n,count,100*count/len(frames)))
occ=pd.DataFrame(rows,columns=['residue','interaction','frames','occupancy_percent']).sort_values('occupancy_percent',ascending=False); occ.to_csv(OUT/'interaction_occupancy.csv',index=False)
summary=pd.DataFrame({'interaction':names,'frames_with_interaction':bits.any(axis=1).sum(axis=0),'occupancy_percent':bits.any(axis=1).mean(axis=0)*100,'mean_residues_per_frame':bits.sum(axis=1).mean(axis=0) }); summary.to_csv(OUT/'interaction_summary.csv',index=False)
resocc=pd.DataFrame({'residue':labels,'occupancy_percent':bits.any(axis=2).mean(axis=0)*100}).sort_values('occupancy_percent',ascending=False);resocc.to_csv(OUT/'residue_occupancy.csv',index=False)
counts=pd.DataFrame(bits.sum(axis=1),columns=names);counts.insert(0,'time_ns',times);counts.to_csv(OUT/'interaction_timeseries.csv',index=False)
np.savez_compressed(OUT/'fingerprints.npz',bits=bits,times=times,residues=labels,interactions=names)
smiles=Chem.MolToSmiles(Chem.RemoveHs(lm)); meta={'prolif':plf.__version__,'MDAnalysis':mda.__version__,'rdkit':__import__('rdkit').__version__,'n_frames':len(frames),'stride':10,'time_interval_ns':.1,'ligand_formula':rdMolDescriptors.CalcMolFormula(lm),'inferred_smiles':smiles,'ligand_aromatic_rings':rdMolDescriptors.CalcNumAromaticRings(lm),'direct_conversion_checks':checks,'limitations':'GRO geometry-guessed bonds, inferred bond orders and formal charges; original ligand topology unavailable. No water in trajectory. 6 Å heavy-atom vicinity filter. ProLIF defaults. Binary residue-interaction presence, not atom-pair counts.'}
(OUT/'qc.json').write_text(json.dumps(meta,indent=2));print(summary.to_string(index=False));print(occ.head(15).to_string(index=False)); print(json.dumps(meta,indent=2))
