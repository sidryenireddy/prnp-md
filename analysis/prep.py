import sys
from pathlib import Path

import mdtraj as md
import numpy as np
import pandas as pd

NS = 0.02
BACKBONE = {"P", "O5'", "C5'", "C4'", "C3'", "O3'"}

raw, dry = Path(sys.argv[1]), Path(sys.argv[2])
root = Path(__file__).resolve().parents[1]
dry.mkdir(exist_ok=True)

rows = []
for system, files in pd.read_csv(root / "analysis" / "systems.csv").groupby("system", sort=False):
    top = md.load_prmtop(raw / files.topology.iloc[0])
    for r in top.residues:
        r.resSeq = r.index + 1
    keep = top.select("not water")
    parts = [md.load(raw / f, top=top, atom_indices=keep) for f in files.trajectory]
    traj = md.join(parts)

    bb = [a.index for a in traj.top.atoms if a.name in BACKBONE]
    step = 10 * np.array([md.rmsd(traj.slice(i, copy=False), traj, i - 1, atom_indices=bb)[0]
                          for i in range(1, traj.n_frames)])

    start = 0
    for f, part in zip(files.trajectory, parts):
        rows.append({
            "system": system,
            "trajectory": f,
            "frames": part.n_frames,
            "start_ns": start * NS,
            "join_rmsd_A": step[start - 1] if start else np.nan,
            "step_rmsd_A": np.median(step[start:start + part.n_frames - 1]),
        })
        start += part.n_frames

    traj.save_dcd(dry / f"{system}.dcd")
    traj[0].save_pdb(dry / f"{system}.pdb")

pd.DataFrame(rows).round(3).to_csv(root / "figure-data" / "segments.csv", index=False)
