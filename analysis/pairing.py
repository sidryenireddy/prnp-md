import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd

NS = 0.02
SITE = 61
WINDOW = range(56, 67)
SYSTEMS = {"wt": "WT", "p105l": "P105L"}
DONORS = {
    "A": [("N6", "H61"), ("N6", "H62")],
    "G": [("N1", "H1"), ("N2", "H21"), ("N2", "H22")],
    "C": [("N4", "H41"), ("N4", "H42")],
    "U": [("N3", "H3")],
}
ACCEPTORS = {
    "A": ["N1", "N3", "N7"],
    "G": ["N3", "N7", "O6"],
    "C": ["N3", "O2"],
    "U": ["O2", "O4"],
}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
plt.style.use(root / "analysis" / "style.mplstyle")


def blocks(x, name):
    cols = {name: x.mean(0)}
    for k, part in enumerate(np.array_split(x, 4), 1):
        cols[f"{name}_{k}"] = part.mean(0)
    return pd.DataFrame(cols)


def hbonds(t):
    res = list(t.top.residues)
    atom = [{a.name: a.index for a in r.atoms} for r in res]
    rows = [
        (i, j, f"{r.name[0]}{i + 1} {d}-{h}", f"{q.name[0]}{j + 1} {a}", atom[i][d], atom[i][h], atom[j][a])
        for i, r in enumerate(res)
        for d, h in DONORS[r.name[0]]
        for j, q in enumerate(res)
        if abs(i - j) > 1
        for a in ACCEPTORS[q.name[0]]
    ]
    key = pd.DataFrame([r[:4] for r in rows], columns=["i", "j", "donor", "acceptor"])
    dha = np.array([r[4:] for r in rows])
    on = np.concatenate([
        (md.compute_distances(t[part], dha[:, 1:], periodic=False) < 0.25)
        & (md.compute_angles(t[part], dha, periodic=False) > np.radians(120))
        for part in np.array_split(np.arange(t.n_frames), 20)
    ])
    return key, on


pairs, bonds, site, occupancy, seq = [], [], [], {}, {}
for name in SYSTEMS:
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    t = t.atom_slice(t.top.select("not resname NA"))
    n = t.n_residues
    upper = np.triu_indices(n, 2)
    key, on = hbonds(t)

    count = np.zeros((t.n_frames, n, n), np.uint8)
    frame, k = np.nonzero(on)
    np.add.at(count, (frame, key.i.values[k], key.j.values[k]), 1)
    count = count + count.transpose(0, 2, 1)
    paired = count >= 2

    at_site = count[:, SITE - 1]
    site.append(pd.DataFrame({
        "system": name,
        "time_ns": np.arange(t.n_frames) * NS,
        "partner": np.where(at_site.max(1) >= 2, at_site.argmax(1) + 1, 0),
    }))
    pairs.append(blocks(paired[:, upper[0], upper[1]], name))
    bonds.append(pd.concat([key, blocks(on, name)], axis=1))
    occupancy[name] = paired.mean(0)
    seq[name] = [r.name[0] for r in t.top.residues]

data = root / "figure-data"
pairs = pd.concat([pd.DataFrame({"i": upper[0] + 1, "j": upper[1] + 1}), *pairs], axis=1)
pairs = pairs[(pairs.wt >= 0.05) | (pairs.p105l >= 0.05)]
pairs.round(3).to_csv(data / "pairs.csv", index=False)

bonds = bonds[0].merge(bonds[1], how="outer", on=["i", "j", "donor", "acceptor"]).fillna(0)
near = (bonds.i + 1).isin(WINDOW) | (bonds.j + 1).isin(WINDOW)
bonds = bonds[near & ((bonds.wt >= 0.05) | (bonds.p105l >= 0.05))]
bonds.drop(columns=["i", "j"]).round(3).to_csv(data / "hbonds.csv", index=False)

site = pd.concat(site)
site.to_csv(data / "site.csv", index=False)

share = pd.crosstab(site.partner, site.system, normalize="columns")
shown = list(share.index[share.max(axis=1) >= 0.01])
fig, axes = plt.subplots(2, 1, sharex=True, sharey=True, figsize=(6.5, 4))
for ax, (name, label), color in zip(axes, SYSTEMS.items(), ("C0", "C1")):
    s = site[(site.system == name) & site.partner.isin(shown)]
    ax.scatter(s.time_ns, s.partner.map(shown.index), marker="|", s=40, lw=0.5, color=color)
    ax.set_yticks(range(len(shown)), ["unpaired" if p == 0 else f"{seq[name][p - 1]}{p}" for p in shown])
    ax.set_title(f"{label}, partner of {seq[name][SITE - 1]}{SITE}")
axes[1].set_xlabel("Time (ns)")
fig.tight_layout()
fig.savefig(root / "figures" / "site.png")

fig, ax = plt.subplots(figsize=(4.8, 4))
m = np.triu(occupancy["wt"]) + np.tril(occupancy["p105l"])
im = ax.imshow(m, cmap="Greys", vmin=0, vmax=1, extent=(0.5, n + 0.5, n + 0.5, 0.5))
fig.colorbar(im, ax=ax, label="Pair occupancy", fraction=0.046, pad=0.04)
ax.plot([0.5, n + 0.5], [0.5, n + 0.5], color="#c2c2c2", lw=0.6)
ax.text(0.55, 0.85, "WT", transform=ax.transAxes, ha="center")
ax.text(0.3, 0.15, "P105L", transform=ax.transAxes, ha="center")
ax.grid(False)
ax.set_xlabel("Nucleotide")
ax.set_ylabel("Nucleotide")
fig.savefig(root / "figures" / "pairs.png")
