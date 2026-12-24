import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

SYSTEMS = {"wt": "WT", "p105l": "P105L"}
BACKBONE = {"P", "O5'", "C5'", "C4'", "C3'", "O3'"}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")


def rmsf(t, bb, groups):
    t.superpose(t, 0, atom_indices=bb)
    mean = t[0]
    mean.xyz = t.xyz.mean(0, keepdims=True)
    t.superpose(mean, 0, atom_indices=bb)
    msf = ((t.xyz - t.xyz.mean(0)) ** 2).sum(-1).mean(0)
    return 10 * np.sqrt([msf[g].mean() for g in groups])


out = {}
fig, ax = plt.subplots(figsize=(6.5, 3))
ax.axvspan(55.5, 66.5, color="#efefef")
for (name, label), color in zip(SYSTEMS.items(), ("C0", "C1")):
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    t = t.atom_slice(t.top.select("not resname NA"))
    bb = [a.index for a in t.top.atoms if a.name in BACKBONE]
    groups = [[a.index for a in r.atoms if a.element.symbol != "H"] for r in t.top.residues]
    nt = np.arange(1, t.n_residues + 1)

    out["nt"] = nt
    out[name] = rmsf(t, bb, groups)
    ax.plot(nt, out[name], color=color, label=label)
    for k, part in enumerate(np.array_split(np.arange(t.n_frames), 4), 1):
        out[f"{name}_{k}"] = rmsf(t[part], bb, groups)
        ax.plot(nt, out[f"{name}_{k}"], color=color, lw=0.5, alpha=0.5)

ax.set_title("Thin lines: trajectory quarters")
ax.set_xlabel("Nucleotide")
ax.set_ylabel("RMSF (Å)")
ax.set_xlim(1, 75)
ax.legend(ncol=2)

pd.DataFrame(out).round(3).to_csv(root / "figure-data" / "rmsf.csv", index=False)
fig.savefig(root / "figures" / "rmsf.png")
