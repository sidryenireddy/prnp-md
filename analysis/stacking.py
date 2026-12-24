import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

SYSTEMS = {"wt": "WT", "p105l": "P105L"}
RING = {"N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9"}
PLANE = ["N1", "N3", "C5"]

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")


def blocks(x, name):
    cols = {name: x.mean(0)}
    for k, part in enumerate(np.array_split(x, 4), 1):
        cols[f"{name}_{k}"] = part.mean(0)
    return pd.DataFrame(cols)


def stacked(t):
    res = list(t.top.residues)
    centre = np.stack([t.xyz[:, [a.index for a in r.atoms if a.name in RING]].mean(1) for r in res], axis=1)
    a, b, c = (t.xyz[:, [r.atom(name).index for r in res]] for name in PLANE)
    normal = np.cross(b - a, c - a)
    normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    out = []
    for part in np.array_split(np.arange(t.n_frames), 20):
        d = centre[part][:, None] - centre[part][:, :, None]
        rise = np.abs((d * normal[part][:, :, None]).sum(-1))
        parallel = np.abs((normal[part][:, :, None] * normal[part][:, None]).sum(-1)) > np.cos(np.radians(40))
        over = (np.linalg.norm(d, axis=-1) < 0.5) & (rise > 0.2) & parallel
        out.append(over & over.transpose(0, 2, 1))
    return np.concatenate(out)


tables, steps = [], {}
for name in SYSTEMS:
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    t = t.atom_slice(t.top.select("not resname NA"))
    on = stacked(t)
    n = t.n_residues
    upper = np.triu_indices(n, 1)
    tables.append(blocks(on[:, upper[0], upper[1]], name))
    steps[name] = on[:, np.arange(n - 1), np.arange(1, n)].mean(0)

table = pd.concat([pd.DataFrame({"i": upper[0] + 1, "j": upper[1] + 1}), *tables], axis=1)
table = table[(table.wt >= 0.05) | (table.p105l >= 0.05)]
table.round(3).to_csv(root / "figure-data" / "stacking.csv", index=False)

x = np.arange(1, n) + 0.5
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.axvspan(55.5, 66.5, color="#efefef")
ax.vlines(x, steps["wt"], steps["p105l"], color="#c2c2c2", lw=0.8)
for name, label in SYSTEMS.items():
    ax.plot(x, steps[name], "o", ms=3, label=label)
ax.set_xlabel("Nucleotide step")
ax.set_ylabel("Stacking occupancy")
ax.set_xlim(1, 75)
ax.legend(ncol=2, loc="lower left", bbox_to_anchor=(0, 1))
fig.savefig(root / "figures" / "stacking.png")
