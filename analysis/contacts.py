import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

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
for name in SYSTEMS:
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb", stride=STRIDE)
    t = t.atom_slice(t.top.select("not resname NA"))
    n = t.n_residues
    pairs = np.array([(i, j) for i in range(n) for j in range(i + 3, n)])
    close = np.concatenate([
        md.compute_contacts(t[part], pairs, scheme="closest-heavy", periodic=False)[0] < 0.4
        for part in np.array_split(np.arange(t.n_frames), 20)
    ])
    tables.append(blocks(close, name))

table = pd.concat([pd.DataFrame(pairs + 1, columns=["i", "j"]), *tables], axis=1)
table["difference"] = table.p105l - table.wt

m = np.zeros((n, n))
m[pairs[:, 0], pairs[:, 1]] = m[pairs[:, 1], pairs[:, 0]] = table.difference
fig, ax = plt.subplots(figsize=(4.8, 4))
cmap = LinearSegmentedColormap.from_list("difference", ["#257de0", "#efefef", "#f47230"])
im = ax.imshow(m, cmap=cmap, vmin=-1, vmax=1, extent=(0.5, n + 0.5, n + 0.5, 0.5))
fig.colorbar(im, ax=ax, label="Contact frequency, P105L − WT", fraction=0.046, pad=0.04)
ax.grid(False)
ax.set_xlabel("Nucleotide")
ax.set_ylabel("Nucleotide")

table = table[(table.wt >= 0.05) | (table.p105l >= 0.05)]
table.round(3).to_csv(root / "figure-data" / "contacts.csv", index=False)
fig.savefig(root / "figures" / "contacts.png")
