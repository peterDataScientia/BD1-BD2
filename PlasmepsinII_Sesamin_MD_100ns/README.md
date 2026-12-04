# Plasmepsin II–Sesamin MD, 0–100 ns

Reference analysis archive for a separate Plasmepsin II–Sesamin system (PDB 1LF2), **not BRD4 BD1/BD2**. Original trajectory: 10,001 frames, 5,181 atoms, OPLS-AA.

- `notebooks/`: executed notebook versions v1–v5 and standalone contact notebook; preserved outputs. v5 is the latest cumulative notebook, through clustering/convergence.
- `csv/`: structural, contacts, PCA/FEL/DCCM, clustering, ProLIF, and energy results, plus clearly separated pilot and earlier-core results.
- `scripts/`: available original ProLIF and energetics scripts. These last analyses were run as scripts, not as an executed v6 notebook.

Energetics: 11 snapshots (0–100 ns, 10 ns interval), zero ionic strength, no entropy correction; GBSA per-residue decomposition. These are initial endpoint estimates, not converged experimental binding free energies. ProLIF uses 1,001 sampled frames and inferred ligand connectivity. Raw trajectories and topology archives are not included.
