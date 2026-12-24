# Simulation inputs

AmberTools for system setup, NAMD for dynamics.

`prep/` rebuilds the deposited topologies and coordinates exactly. The NAMD
files follow what the trajectories record: a 2 fs timestep, a frame every
20 ps, and a periodic cell fixed in x and y. The production runs were carried
out separately on cluster hardware; the remaining settings are conventional
values.

## Layout

| Path | |
|---|---|
| `prep/tleap.in` | Counterions, solvation, parameterization |
| `prep/cell.py` | Periodic cell for NAMD |
| `prep/prep_system.sh` | Runs both for one structure |
| `namd/common.namd` | Shared settings |
| `namd/min.namd` | Minimization |
| `namd/equil.namd` | Equilibration |
| `namd/prod.namd` | Production |

## Systems

| Structure | | Atoms |
|---|---|---|
| `Pro105LeuUnmutShort` | Wild type | 97,725 |
| `Pro105ThrMut` | P105L | 80,789 |

## Protocol

| | |
|---|---|
| Force field | `leaprc.RNA.OL3` |
| Counterions | 74 Na+, to neutrality |
| Water | TIP3P, 15 Å padding |
| Temperature | 310 K, Langevin |
| Pressure | 1 atm, Langevin piston, cell fixed in x and y |
| Electrostatics | PME, 9 Å cutoff |
| Timestep | 2 fs, rigid bonds |
| Minimization | 10,000 steps |
| Equilibration | 100 ps |
| Production | 180 ns wild type, 200 ns P105L, frames every 20 ps |

## Running

```bash
cd prep && ./prep_system.sh Pro105LeuUnmutShort
cd ../namd && namd3 min.namd && namd3 equil.namd && namd3 prod.namd
```

`system` at the top of each NAMD file selects the structure. Production was
run in consecutive segments: to continue one, set `input` in `prod.namd` to
the previous `output`.
