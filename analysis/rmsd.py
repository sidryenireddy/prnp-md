import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

NS = 0.02
SYSTEMS = {"wt": "WT", "p105l": "P105L"}
BACKBONE = {"P", "O5'", "C5'", "C4'", "C3'", "O3'"}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")

rows = []
fig, (upper, lower) = plt.subplots(2, 1, sharex=True, figsize=(6.5, 4.5))
for name, label in SYSTEMS.items():
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    t = t.atom_slice(t.top.select("not resname NA"))
    bb = [a.index for a in t.top.atoms if a.name in BACKBONE]
    mass = np.array([a.element.mass for a in t.top.atoms])
    df = pd.DataFrame({
        "system": name,
        "time_ns": np.arange(t.n_frames) * NS,
        "rmsd_A": 10 * md.rmsd(t, t, 0, atom_indices=bb),
        "rg_A": 10 * md.compute_rg(t, mass),
    })
    upper.plot(df.time_ns, df.rmsd_A, lw=0.6, label=label)
    lower.plot(df.time_ns, df.rg_A, lw=0.6, label=label)
    rows.append(df)

upper.set_ylabel("Backbone RMSD (Å)")
lower.set_ylabel("Radius of gyration (Å)")
lower.set_xlabel("Time (ns)")
upper.legend(ncol=2)

pd.concat(rows).round(3).to_csv(root / "figure-data" / "rmsd.csv", index=False)
fig.savefig(root / "figures" / "rmsd.png")
