"""Score 2-D atlas layouts against the 128-D production embedding.

recall15: share of a domain's 15 nearest 128-D neighbours (cosine) that are
also among its 15 nearest in 2-D (every 7th domain). purity15: share of the
2-D 15-NN in the same superfamily. unseen_purity15: the same, over domains not
in train_ids.txt. sf_T/A/C: for each superfamily's mean 2-D position, whether
the nearest other superfamily shares its topology/architecture/class.
"""

import os
import sys
from pathlib import Path

import faiss
import numpy as np

ATLAS_ROOT = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get("CONTRASTED_ROOT", ATLAS_ROOT.parent / "contrasted"))
K = 15


def knn(points, k, metric_ip):
    points = np.ascontiguousarray(points, dtype=np.float32)
    index = faiss.IndexFlatIP(points.shape[1]) if metric_ip else faiss.IndexFlatL2(points.shape[1])
    index.add(points)
    return index.search(points, k + 1)[1][:, 1:]


def prefix(codes, depth):
    return np.array([".".join(code.split(".")[:depth]) for code in codes])


def nearest_group_agreement(points, superfamily):
    groups, inverse = np.unique(superfamily, return_inverse=True)
    centres = np.zeros((len(groups), points.shape[1]), dtype=np.float64)
    np.add.at(centres, inverse, points)
    centres /= np.bincount(inverse)[:, None]
    if points.shape[1] > 2:
        centres /= np.linalg.norm(centres, axis=1, keepdims=True)
    nearest = knn(centres, 1, points.shape[1] > 2)[:, 0]
    return [float((prefix(groups, d) == prefix(groups, d)[nearest]).mean()) for d in (3, 2, 1)]


def main(paths):
    ids = (ROOT / "outputs/contrasted_browser/ids.txt").read_text().split()
    vectors = np.load(ROOT / "outputs/contrasted_browser/emb_prod.npy").astype(np.float32)
    vectors /= np.linalg.norm(vectors, axis=1, keepdims=True)
    labels = dict(line.split()[:2] for line in
                  (ROOT / "data/cath-domain-sf-list-c123-v4_4.txt").read_text().splitlines() if line.strip())
    superfamily = np.array([labels[domain] for domain in ids])
    train = set((ROOT / "data/cath_s20_split/train_ids.txt").read_text().split())
    unseen = np.array([domain not in train for domain in ids])
    high = knn(vectors, K, True)
    ceiling = nearest_group_agreement(vectors, superfamily)
    print(f"{len(ids):,} domains, {unseen.sum():,} not in training")
    print(f"128-D ceiling: sf_T {ceiling[0]:.3f}  sf_A {ceiling[1]:.3f}  sf_C {ceiling[2]:.3f}  "
          f"unseen_purity15 {(superfamily[high[unseen]] == superfamily[unseen, None]).mean():.3f}")
    header = ["layout", "recall15", "purity15", "unseen_purity15", "sf_T", "sf_A", "sf_C"]
    print("  ".join(f"{h:>15}" for h in header))
    for path in paths:
        with np.load(path, allow_pickle=False) as cache:
            if cache["ids"].tolist() != ids:
                raise ValueError(f"{path}: domain IDs differ from the production embedding")
            xy = cache["xy"].astype(np.float32)
        low = knn(xy, K, False)
        sample = np.arange(0, len(ids), 7)
        recall = np.mean([len(set(high[i]) & set(low[i])) / K for i in sample])
        same = superfamily[low] == superfamily[:, None]
        row = [recall, same.mean(), same[unseen].mean(), *nearest_group_agreement(xy, superfamily)]
        print("  ".join([f"{Path(path).name:>15}"] + [f"{v:>15.3f}" for v in row]))


if __name__ == "__main__":
    main([Path(p) for p in sys.argv[1:]])

