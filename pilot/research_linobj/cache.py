"""Build/cache the per-topology tensors for all subsets of >=4 taxa."""
import os
import pickle
import numpy as np
from trees import build_tensor, shape_key

HERE = os.path.dirname(os.path.abspath(__file__))


def load(n):
    path = os.path.join(HERE, f"cache_n{n}.pkl")
    if os.path.exists(path):
        with open(path, "rb") as f:
            return pickle.load(f)
    subsets = [L for L in range(1 << n) if bin(L).count("1") >= 4]
    infos, T, inL = build_tensor(n, subsets)
    shapes = [shape_key(ti.edges) for ti in infos]
    d = dict(n=n, subsets=np.array(subsets), sub_index={L: k for k, L in enumerate(subsets)},
             T=T, inL=inL, splits=[ti.splits for ti in infos], shapes=shapes,
             t_full=np.stack([ti.t_full for ti in infos]), edges=[ti.edges for ti in infos])
    assert len(set(d["splits"])) == len(infos), "duplicate topologies"
    with open(path, "wb") as f:
        pickle.dump(d, f, protocol=4)
    return d
