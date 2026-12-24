# Figure data

| File | |
|---|---|
| `segments.csv` | Trajectory segments and the backbone RMSD across each join, Å |
| `rmsd.csv` | Backbone RMSD and radius of gyration over time, Å |
| `rmsf.csv` | Per-nucleotide RMSF, Å |
| `pairs.csv` | Base-pair occupancy |
| `hbonds.csv` | Hydrogen-bond occupancy for nucleotides 56 to 66 |
| `site.csv` | Pairing partner of nucleotide 61 over time, 0 when unpaired |
| `stacking.csv` | Stacking occupancy |
| `sasa.csv` | Base solvent-accessible surface area, Å² |
| `contacts.csv` | Contact occupancy and its difference, P105L minus wild type |
| `torsions.csv` | Fraction of frames C3'-endo and anti |
| `ions.csv` | Mean number of Na+ near each nucleotide |
| `pca.csv` | Principal-component projections and substate of every frame |
| `substates.csv` | Substate populations and representative frames |
| `*_substate*.pdb` | Representative structure of each substate |

`wt` and `p105l` columns are averages over the whole trajectory; `_1` to `_4`
are its four consecutive quarters. Occupancies are fractions of frames, and
pairs, hydrogen bonds, stacks and contacts below 0.05 in both systems are left
out.
