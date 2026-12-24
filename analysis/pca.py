import sys
from pathlib import Path

import matplotlib.pyplot as plt
import mdtraj as md
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

NS = 0.02
K = 3
SYSTEMS = {"wt": "WT", "p105l": "P105L"}
BACKBONE = {"P", "O5'", "C5'", "C4'", "C3'", "O3'"}

dry = Path(sys.argv[1])
root = Path(__file__).resolve().parents[1]
data = root / "figure-data"
plt.style.use(root / "analysis" / "style.mplstyle")

full, backbone = {}, {}
for name in SYSTEMS:
    t = md.load(dry / f"{name}.dcd", top=dry / f"{name}.pdb")
    full[name] = t.atom_slice(t.top.select("not resname NA"))
    backbone[name] = full[name].atom_slice([a.index for a in full[name].top.atoms if a.name in BACKBONE])

for t in backbone.values():
    t.superpose(backbone["wt"], 0)
joint = PCA(2).fit(np.concatenate([10 * t.xyz.reshape(t.n_frames, -1) for t in backbone.values()]))

fig, axes = plt.subplots(1, 3, figsize=(10, 3.2))
projections, substates = [], []
for ax, (name, label), cmap in zip(axes[1:], SYSTEMS.items(), ("Blues", "Oranges")):
    t = backbone[name]
    shared = joint.transform(10 * t.xyz.reshape(t.n_frames, -1))
    axes[0].scatter(*shared.T, s=1, lw=0, label=label, rasterized=True)

    t.superpose(t, 0)
    own = PCA(2).fit(10 * t.xyz.reshape(t.n_frames, -1))
    y = own.transform(10 * t.xyz.reshape(t.n_frames, -1))
    km = KMeans(K, n_init=10, random_state=0).fit(y)
    order = np.argsort(-np.bincount(km.labels_))
    state = np.argsort(order)[km.labels_] + 1
    time = np.arange(t.n_frames) * NS

    points = ax.scatter(*y.T, c=time, cmap=cmap, vmin=-60, s=1, lw=0, rasterized=True)
    fig.colorbar(points, ax=ax, label="Time (ns)").ax.set_ylim(0, time[-1])
    for k, c in enumerate(order, 1):
        frame = np.linalg.norm(y - km.cluster_centers_[c], axis=1).argmin()
        ax.annotate(str(k), y[frame], ha="center", va="center", weight="bold",
                    bbox={"boxstyle": "circle", "fc": "white", "ec": "#666666", "lw": 0.6})
        full[name][frame].save_pdb(data / f"{name}_substate{k}.pdb")
        substates.append({"system": name, "substate": k, "fraction": (state == k).mean(),
                          "frame": frame, "time_ns": frame * NS})
    ax.set_title(label)
    ax.set_xlabel(f"PC1 ({own.explained_variance_ratio_[0]:.0%})")
    ax.set_ylabel(f"PC2 ({own.explained_variance_ratio_[1]:.0%})")
    projections.append(pd.DataFrame({"system": name, "time_ns": time,
                                     "shared_pc1": shared[:, 0], "shared_pc2": shared[:, 1],
                                     "pc1": y[:, 0], "pc2": y[:, 1], "substate": state}))

axes[0].set_title("Shared space")
axes[0].set_xlabel(f"PC1 ({joint.explained_variance_ratio_[0]:.0%})")
axes[0].set_ylabel(f"PC2 ({joint.explained_variance_ratio_[1]:.0%})")
axes[0].legend(markerscale=8)
fig.tight_layout()

pd.concat(projections).round(3).to_csv(data / "pca.csv", index=False)
pd.DataFrame(substates).round(3).to_csv(data / "substates.csv", index=False)
fig.savefig(root / "figures" / "pca.png")
