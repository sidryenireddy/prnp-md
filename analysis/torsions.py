import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

SYSTEMS = {"wt": "WT", "p105l": "P105L"}
DELTA = ["C5'", "C4'", "C3'", "O3'"]
CHI = {"A": ["O4'", "C1'", "N9", "C4"], "G": ["O4'", "C1'", "N9", "C4"],
       "C": ["O4'", "C1'", "N1", "C2"], "U": ["O4'", "C1'", "N1", "C2"]}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")


def blocks(x, name):
    cols = {name: x.mean(0)}
    for k, part in enumerate(np.array_split(x, 4), 1):
        cols[f"{name}_{k}"] = part.mean(0)
    return pd.DataFrame(cols)


tables = {"c3_endo": [], "anti": []}
for name in SYSTEMS:
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    res = [r for r in t.top.residues if r.name != "NA"]
    delta = [[r.atom(a).index for a in DELTA] for r in res]
    chi = [[r.atom(a).index for a in CHI[r.name[0]]] for r in res]
    tables["c3_endo"].append(blocks(np.degrees(md.compute_dihedrals(t, delta, periodic=False)) < 115, name))
    tables["anti"].append(blocks(np.abs(np.degrees(md.compute_dihedrals(t, chi, periodic=False))) > 90, name))

nt = np.arange(1, len(res) + 1)
table = pd.concat([
    pd.concat([pd.DataFrame({"measure": measure, "nt": nt}), *parts], axis=1)
    for measure, parts in tables.items()
])
table.round(3).to_csv(root / "figure-data" / "torsions.csv", index=False)

fig, axes = plt.subplots(2, 1, sharex=True, figsize=(6.5, 4))
for ax, measure, label in zip(axes, tables, ("C3′-endo fraction", "Anti fraction")):
    ax.axvspan(55.5, 66.5, color="#efefef")
    rows = table[table.measure == measure]
    for name in SYSTEMS:
        ax.plot(rows.nt, rows[name], marker="o", ms=2.5, lw=0.8, label=SYSTEMS[name])
    ax.set_ylabel(label)
    ax.set_ylim(-0.05, 1.05)
axes[1].set_xlabel("Nucleotide")
axes[1].set_xlim(1, 75)
axes[1].legend(ncol=2, loc="lower left")
fig.savefig(root / "figures" / "torsions.png")
