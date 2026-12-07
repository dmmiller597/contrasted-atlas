"""Export a self-contained static build of the ContrasTED v3 atlas.

Precomputes exact 128-D top-50 neighbours, top-8 cross-superfamily bridges,
nearest 8 other-superfamily centroids, typicality, and domain sequences into
256 sharded JSON files for zero-backend hosting on GitHub Pages or Zenodo.
"""

import argparse
import gzip
import json
import os
import shutil
import time
from pathlib import Path

import faiss
import numpy as np

if __package__:
    from .build_map import ATLAS_ROOT, CACHE, OUTPUT_DIR
    from .serve import CROSS_NEIGHBORS, CROSS_SEARCH_DEPTH, NEIGHBORS, PDB_DIRS, STATIC, Atlas
else:
    from build_map import ATLAS_ROOT, CACHE, OUTPUT_DIR
    from serve import CROSS_NEIGHBORS, CROSS_SEARCH_DEPTH, NEIGHBORS, PDB_DIRS, STATIC, Atlas

DEFAULT_OUT = ATLAS_ROOT
NUM_SHARDS = 256


def export_static(atlas_path: Path, out_dir: Path):
    t0 = time.perf_counter()
    faiss.omp_set_num_threads(os.cpu_count() or 8)
    print(f"Loading v3 atlas from {atlas_path}...", flush=True)
    atlas = Atlas(atlas_path, PDB_DIRS)

    out_dir.mkdir(parents=True, exist_ok=True)
    data_dir = out_dir / "data"
    shard_dir = data_dir / "neighbors"
    shard_dir.mkdir(parents=True, exist_ok=True)

    if out_dir.resolve() != STATIC.resolve():
        for item in STATIC.iterdir():
            if item.is_file() and item.suffix in {".html", ".css", ".js", ".png", ".txt"}:
                dest = out_dir / item.name
                shutil.copy2(item, dest)
    (out_dir / ".nojekyll").write_text("")

    (data_dir / "meta.json").write_bytes(atlas.meta_payload)
    (data_dir / "atlas.bin").write_bytes(atlas.bin_payload)

    n = len(atlas.ids)
    print(f"Precomputing exact 128-D neighbours & cross-SF bridges for {n:,} domains...", flush=True)
    sf_counts = np.bincount(atlas.code_row, minlength=len(atlas.sf_codes))
    typ_ranks = np.zeros(n, dtype=np.float32)
    order = np.argsort(atlas.code_row, kind="stable")
    _, starts = np.unique(atlas.code_row[order], return_index=True)
    bounds = np.append(starts, n)
    for start, end in zip(bounds[:-1], bounds[1:]):
        members = order[start:end]
        vals = atlas.typicality[members]
        sorted_vals = np.sort(vals)
        typ_ranks[members] = np.searchsorted(sorted_vals, vals, side="right") / len(members)

    centroid_T = np.ascontiguousarray(atlas.centroids.T)
    shards = [{} for _ in range(NUM_SHARDS)]
    ids = atlas.ids
    sf_codes = atlas.sf_codes
    code_row = atlas.code_row
    sequences = atlas.sequences
    typicality = atlas.typicality

    bank_T = np.ascontiguousarray(atlas.bank.T)
    fallback_count = 0
    for start in range(0, n, 2048):
        end = min(n, start + 2048)
        scores_b, rows_b = atlas.index.search(atlas.bank[start:end], CROSS_SEARCH_DEPTH)
        sims = atlas.bank[start:end] @ centroid_T
        sims[np.arange(end - start), code_row[start:end]] = -np.inf
        part = np.argpartition(-sims, 8, axis=1)[:, :8]
        part_sims = np.take_along_axis(sims, part, axis=1)
        ord8 = np.argsort(-part_sims, axis=1)
        top_sf_idx = np.take_along_axis(part, ord8, axis=1)
        top_sf_sim = np.take_along_axis(part_sims, ord8, axis=1)

        # Collect any domains in large superfamilies whose top-300 had < CROSS_NEIGHBORS cross-SF hits
        need_full = []
        batch_neigh = []
        batch_cross = []
        for local_i in range(end - start):
            i = start + local_i
            own = int(code_row[i])
            neigh = []
            cross = []
            for score, row in zip(scores_b[local_i], rows_b[local_i]):
                if row < 0 or row == i:
                    continue
                val = round(float(np.clip(score, -1.0, 1.0)), 4)
                if len(neigh) < NEIGHBORS:
                    neigh.append([ids[row], val])
                if int(code_row[row]) != own and len(cross) < CROSS_NEIGHBORS:
                    cross.append([ids[row], val])
                if len(neigh) == NEIGHBORS and len(cross) == CROSS_NEIGHBORS:
                    break
            batch_neigh.append(neigh)
            batch_cross.append(cross)
            if len(cross) < CROSS_NEIGHBORS:
                need_full.append(local_i)

        if need_full:
            fallback_count += len(need_full)
            for sub_start in range(0, len(need_full), 256):
                sub = need_full[sub_start:sub_start + 256]
                global_idxs = [start + li for li in sub]
                full_sims = atlas.bank[global_idxs] @ bank_T
                for k_idx, li in enumerate(sub):
                    own = int(code_row[start + li])
                    row_sims = full_sims[k_idx]
                    row_sims[code_row == own] = -np.inf
                    p8 = np.argpartition(-row_sims, CROSS_NEIGHBORS)[:CROSS_NEIGHBORS]
                    top8 = p8[np.argsort(-row_sims[p8])]
                    batch_cross[li] = [
                        [ids[int(r)], round(float(np.clip(row_sims[r], -1.0, 1.0)), 4)]
                        for r in top8
                        if np.isfinite(row_sims[r])
                    ]

        for local_i in range(end - start):
            i = start + local_i
            own = int(code_row[i])
            sfs = [
                [sf_codes[int(j)], round(float(sim), 4)]
                for j, sim in zip(top_sf_idx[local_i], top_sf_sim[local_i])
            ]
            shards[i & 0xFF][ids[i]] = {
                "sequence": sequences[i],
                "neighbors": batch_neigh[local_i],
                "crossNeighbors": batch_cross[local_i],
                "superfamilies": sfs,
                "typicality": round(float(typicality[i]), 4),
                "typicalityRank": round(float(typ_ranks[i]), 3),
                "members": int(sf_counts[own]),
            }
    print(f"  Exact full-bank cross-SF fallback used for {fallback_count:,} large-SF domains", flush=True)

    total_shard_bytes = 0
    for s_idx, shard in enumerate(shards):
        raw = json.dumps(shard, separators=(",", ":"), allow_nan=False).encode()
        gz = gzip.compress(raw, compresslevel=6)
        (shard_dir / f"{s_idx:02x}.json.gz").write_bytes(gz)
        total_shard_bytes += len(gz)

    print(
        f"Static build complete in {time.perf_counter() - t0:.1f}s -> {out_dir}\n"
        f"  Gzipped shards total: {total_shard_bytes / 1e6:.1f} MB ({total_shard_bytes / NUM_SHARDS / 1e3:.1f} KB/shard)",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, default=CACHE)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    export_static(args.atlas, args.out)


if __name__ == "__main__":
    main()
