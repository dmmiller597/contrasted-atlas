"""Fit the v2 atlas coordinates from the production ContrasTED vectors.

Two-stage representative-balanced cosine t-SNE:

1. Subsample up to 50 representatives per superfamily (50,763 of 120,707 domains)
   so mega-superfamilies (e.g. Ig-like, 10,133 domains) and near-identical S100
   stacks do not dominate the global layout. Fit cosine t-SNE on a mixed affinity
   (75% perplexity-30 local graph + 25% size-balanced 1/sqrt(|SF|) cross-SF graph
   over each representative's 10 nearest other-superfamily neighbours).
2. Place the remaining 69,944 domains with openTSNE ``transform`` (perplexity 15),
   then run 250 iterations of pure local perplexity-30 refinement over all 120,707
   domains. This keeps the global fold/architecture/class hierarchy while pulling
   unseen domains cleanly back into their own superfamily islands.
"""

import argparse
import os
import tempfile
from pathlib import Path

import numpy as np

ATLAS_ROOT = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get("CONTRASTED_ROOT", ATLAS_ROOT.parent / "contrasted"))
PROJECTION = ROOT / "outputs/contrasted_browser"
OUTPUT_DIR = PROJECTION
CACHE = OUTPUT_DIR / "atlas.npz"
LABELS = ROOT / "data/cath-domain-sf-list-c123-v4_4.txt"
PERPLEXITY = 30
TRANSFORM_PERPLEXITY = 15
MAX_PER_SF = 50
CROSS_NEIGHBORS = 10
CROSS_WEIGHT = 0.25
SF_SIZE_POWER = 0.5
SEARCH_DEPTH = 200
REFINE_ITERS = 250
SEED = 42
METHOD = (f"two-stage cosine t-SNE: <= {MAX_PER_SF} representatives/SF with "
          f"{CROSS_WEIGHT:.0%} size-balanced cross-SF affinity, openTSNE transform, "
          f"then {REFINE_ITERS}-iter pure local perplexity-{PERPLEXITY} refinement")


def load_projection():
    ids = (PROJECTION / "ids.txt").read_text().split()
    vectors = np.load(PROJECTION / "emb_prod.npy", mmap_mode="r")
    if vectors.shape != (len(ids), 128) or len(set(ids)) != len(ids):
        raise ValueError("Expected unique domain IDs and one 128-D vector per domain")
    return ids, vectors


def cosine_index(vectors):
    import faiss

    bank = np.array(vectors, dtype=np.float32, order="C", copy=True)
    if not np.isfinite(bank).all() or not (np.linalg.norm(bank, axis=1) > 0).all():
        raise ValueError("The embedding bank contains invalid vectors")
    faiss.normalize_L2(bank)
    index = faiss.IndexFlatIP(bank.shape[1])
    index.add(bank)
    return index, bank


def cross_superfamily_affinity(index, bank, superfamily, sf_size_power=SF_SIZE_POWER):
    """Symmetric, size-balanced affinity to each domain's nearest other-SF domains."""
    import scipy.sparse as sp

    n = len(bank)
    _, inv, counts = np.unique(superfamily, return_inverse=True, return_counts=True)
    sf_sizes = counts[inv]
    rows, cols, weights = [], [], []
    depth = min(SEARCH_DEPTH, n)
    for start in range(0, n, 4096):
        end = min(n, start + 4096)
        scores, found = index.search(bank[start:end], depth)
        for offset, (row_scores, row) in enumerate(zip(scores, found)):
            i = start + offset
            keep = (row >= 0) & (superfamily[row] != superfamily[i])
            row, row_scores = row[keep][:CROSS_NEIGHBORS], row_scores[keep][:CROSS_NEIGHBORS]
            if row.size:
                scale = float(sf_sizes[i]) ** (-sf_size_power)
                rows.append(np.full(row.size, i, dtype=np.int32))
                cols.append(row.astype(np.int32))
                weights.append(np.exp(10.0 * (row_scores - row_scores[0])) * scale)
        print(f"  cross-superfamily neighbours {end:,}/{n:,}", flush=True)
    graph = sp.csr_matrix(
        (np.concatenate(weights), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    graph = graph + graph.T
    return graph / graph.sum()


def build(output):
    import faiss
    from openTSNE import TSNEEmbedding, affinity, initialization

    faiss.omp_set_num_threads(os.cpu_count() or 4)
    ids, vectors = load_projection()
    labels = dict(line.split()[:2] for line in LABELS.read_text().splitlines() if line.strip())
    missing = [domain for domain in ids if domain not in labels]
    if missing:
        raise ValueError(f"Domains without a superfamily label: {missing[:5]}")
    superfamily = np.array([labels[domain] for domain in ids])
    _, bank = cosine_index(vectors)

    # Stage 1: fit global + meso-scale structure on <= MAX_PER_SF representatives per superfamily.
    rng = np.random.default_rng(SEED)
    _, inv = np.unique(superfamily, return_inverse=True)
    rep_parts = []
    for g in range(inv.max() + 1):
        members = np.where(inv == g)[0]
        if len(members) <= MAX_PER_SF:
            rep_parts.append(members)
        else:
            rep_parts.append(rng.choice(members, size=MAX_PER_SF, replace=False))
    rep_idx = np.sort(np.concatenate(rep_parts))
    print(f"Stage 1: fitting on {len(rep_idx):,} representatives (<= {MAX_PER_SF}/SF)", flush=True)

    rep_bank = bank[rep_idx]
    rep_sf = superfamily[rep_idx]
    rep_index, _ = cosine_index(rep_bank)
    rep_local = affinity.PerplexityBasedNN(
        rep_bank, perplexity=PERPLEXITY, metric="cosine", n_jobs=-1, random_state=SEED)
    rep_local_P = rep_local.P / rep_local.P.sum()
    rep_cross = cross_superfamily_affinity(rep_index, rep_bank, rep_sf)
    rep_mixed = (1.0 - CROSS_WEIGHT) * rep_local_P + CROSS_WEIGHT * rep_cross

    rep_emb = TSNEEmbedding(
        initialization.pca(rep_bank, random_state=SEED),
        affinity.PrecomputedAffinities(rep_mixed),
        n_jobs=-1,
        random_state=SEED,
    )
    rep_emb = rep_emb.optimize(250, exaggeration=12, momentum=0.5)
    rep_emb = rep_emb.optimize(600, exaggeration=1, momentum=0.8)

    # Stage 2: place remaining domains with transform, then refine all domains locally.
    print(f"Stage 2: placing remaining {len(ids) - len(rep_idx):,} domains and refining locally", flush=True)
    rep_for_tf = TSNEEmbedding(np.asarray(rep_emb), rep_local, n_jobs=-1, random_state=SEED)
    all_init = np.empty((len(ids), 2), dtype=np.float64)
    all_init[rep_idx] = np.asarray(rep_emb)
    mask = np.ones(len(ids), dtype=bool)
    mask[rep_idx] = False
    rest_idx = np.where(mask)[0]
    all_init[rest_idx] = np.asarray(rep_for_tf.transform(bank[rest_idx], perplexity=TRANSFORM_PERPLEXITY))

    local_P = affinity.PerplexityBasedNN(
        bank, perplexity=PERPLEXITY, metric="cosine", n_jobs=-1, random_state=SEED).P
    local_P = local_P / local_P.sum()
    emb2 = TSNEEmbedding(
        all_init,
        affinity.PrecomputedAffinities(local_P),
        n_jobs=-1,
        random_state=SEED,
    )
    xy = np.asarray(emb2.optimize(REFINE_ITERS, exaggeration=1.0, momentum=0.8))
    if xy.shape != (len(ids), 2) or not np.isfinite(xy).all():
        raise ValueError("t-SNE produced invalid coordinates")

    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix=".npz", delete=False) as file:
        temporary = Path(file.name)
        try:
            np.savez_compressed(file, ids=np.asarray(ids), xy=xy.astype(np.float32),
                                method=np.asarray(METHOD))
            file.close()
            os.replace(temporary, output)
        finally:
            temporary.unlink(missing_ok=True)
    print(f"Saved {output}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=CACHE)
    build(parser.parse_args().output)
