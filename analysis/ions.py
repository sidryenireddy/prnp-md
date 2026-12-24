import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

STRIDE = 10
SYSTEMS = {"wt": "WT", "p105l": "P105L"}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")


def blocks(x, name):
    cols = {name: x.mean(0)}
    for k, part in enumerate(np.array_split(x, 4), 1):
        cols[f"{name}_{k}"] = part.mean(0)
    return pd.DataFrame(cols)


tables = []
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.axvspan(55.5, 66.5, color="#efefef")
for (name, label), color in zip(SYSTEMS.items(), ("C0", "C1")):
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb", stride=STRIDE)
    rna = [r.index for r in t.top.residues if r.name != "NA"]
    ions = [r.index for r in t.top.residues if r.name == "NA"]
    pairs = [(i, j) for i in rna for j in ions]
    d = md.compute_contacts(t, pairs, scheme="closest-heavy")[0]
    table = blocks((d.reshape(t.n_frames, len(rna), len(ions)) < 0.5).sum(2), name)
    nt = np.arange(1, len(rna) + 1)
    ax.plot(nt, table[name], color=color, label=label)
    for k in range(1, 5):
        ax.plot(nt, table[f"{name}_{k}"], color=color, lw=0.5, alpha=0.5)
    tables.append(table)

ax.set_title("Thin lines: trajectory quarters")
ax.set_xlabel("Nucleotide")
ax.set_ylabel("Na⁺ within 5 Å")
ax.set_xlim(1, 75)
ax.legend(ncol=2)

pd.concat([pd.DataFrame({"nt": nt}), *tables], axis=1).round(3).to_csv(root / "figure-data" / "ions.csv", index=False)
fig.savefig(root / "figures" / "ions.png")
