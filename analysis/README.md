# Analysis

| File | |
|---|---|
| `prep.py` | Joins trajectory segments and removes water |
| `rmsd.py` | Backbone RMSD and radius of gyration |
| `rmsf.py` | Per-nucleotide RMSF |
| `pairing.py` | Base pairs and hydrogen bonds |
| `stacking.py` | Base stacking |
| `sasa.py` | Base solvent-accessible surface area |
| `contacts.py` | Nucleotide contacts |
| `torsions.py` | Sugar pucker and glycosidic angle |
| `ions.py` | Na+ around each nucleotide |
| `pca.py` | Principal components and substates |
| `systems.csv` | Topology and trajectories of each system |
| `style.mplstyle` | Plot style |
| `requirements.txt` | Python dependencies |

Each script writes its values to `figure-data/` and its plot to `figures/`.

## Usage

```bash
pip install -r requirements.txt
python3 prep.py RAW DRY
python3 rmsd.py DRY
```

`RAW` holds the files listed in `systems.csv`. `DRY` receives the water-free
trajectories that every other script reads.

## Definitions

| | |
|---|---|
| Frames | 20 ps apart; SASA, contacts and ions use every tenth |
| RMSD | Backbone atoms, fitted to the first frame |
| RMSF | Heavy atoms, about the mean structure |
| Hydrogen bond | H to acceptor under 2.5 Å, donor-H-acceptor over 120° |
| Base pair | Two or more hydrogen bonds between two bases |
| Stacking | Ring centres within 5 Å, rise over 2 Å, normals within 40° |
| Contact | Closest heavy atoms within 4 Å, nucleotides three or more apart |
| C3'-endo | δ under 115° |
| Anti | \|χ\| over 90° |
| Na+ | Within 5 Å of any heavy atom of the nucleotide |
| Substates | k-means, k = 3, on the first two backbone principal components |
