# prnp-md

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25615951.svg)](https://doi.org/10.5281/zenodo.25615951)

Structures, simulation inputs, analysis code, and figure data for *Toward
Precision RNA Therapeutics for Gerstmann-Sträussler-Scheinker Disease:
Structural Modeling and Molecular Dynamics of Prion Protein mRNA*.

## Layout

| Path | |
|---|---|
| `structures/` | RNA starting models |
| `simulation/prep/` | tleap setup |
| `simulation/namd/` | NAMD configurations |
| `analysis/` | Trajectory analysis scripts |
| `figure-data/` | Values behind the figures |
| `figures/` | Plots |

## Usage

```bash
simulation/prep/prep_system.sh Pro105LeuUnmutShort
(cd simulation/namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd)

pip install -r analysis/requirements.txt
python3 analysis/prep.py RAW DRY
for s in rmsd rmsf pairing stacking sasa contacts torsions ions pca; do
    python3 analysis/$s.py DRY
done
```

`RAW` holds the topologies and trajectories listed in `analysis/systems.csv`.
`prep.py` joins them and writes water-free trajectories to `DRY`.

## DOIs

| | |
|---|---|
| Repository archive | [10.5281/zenodo.25615951](https://doi.org/10.5281/zenodo.25615951) |
| Trajectories | [10.5281/zenodo.25614438](https://doi.org/10.5281/zenodo.25614438) |

The trajectory deposit also holds topologies and coordinates for the other
constructs. `unmutshortsim0-prod1contcontcont.dcd` is a separate 20 ns restart
from 110 ns and is not part of the analysis.

## License

MIT, see [LICENSE](LICENSE).

## Citing

See [CITATION.cff](CITATION.cff).
