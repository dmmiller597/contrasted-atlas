<p align="center">
  <img src="./contrasted-logo.png" alt="ContrasTED" width="320">
</p>

# ContrasTED · CATH v4.4 Domain Atlas

**[Open the live interactive atlas →](https://dmmiller597.github.io/contrasted-atlas/)**

An interactive 2-D web atlas of **120,707 CATH v4.4 S100 protein domains** (classes 1–3) embedded in 128-D ContrasTED space. This repository contains both the full browser source code (frontend + Python layout/server/export scripts) and the static GitHub Pages deployment.

## Features

- **Interactive 120k-domain WebGL2 map** with hierarchical CATH class, topology, and superfamily labels and KDE fold territories (`T`).
- **Periodic Table of CATH Folds (`F`)**: Inspired by Garratt & Orengo's *The Protein Chart*—architecture columns with `%` share, top topologies with `mean (SD)` residue lengths, and gold `★` Superfold highlights.
- **Group / Fold Reference Cards**: Medoid representative 3-D structure in Orengo secondary-structure colouring (`SS` | `N→C`), secondary-structure topology string, annotated 20-bin length histogram (mean, median, IQR), and clickable sub-group breakdown.
- **Domain Inspector**: 3Dmol cartoon viewer (`N→C` or `SS`), on-demand RCSB PDB functional annotations (protein name, organism & gene, `E · A · B` superkingdom badge, EC number, UniProt, Pfam, and 8-category GO Molecular Function octagon), selectable FASTA sequence + **Copy FASTA**, and CATH lineage with member counts.
- **Exact 128-D similarity exploration**: 10 nearest domains (with small-superfamily indicator), exact full-bank **Cross-SF Hits**, **Nearest Superfamilies**, **Show Similar** (top-50 spotlight), and side-by-side 3-D comparison (`⇄`).
- **Batch ID/PDB Query (`Q`) & Lasso TSV export (`S`)**.

## Repository layout

- `index.html`, `app.js`, `map.js`, `structure.js`, `style.css` — Frontend web application (served directly by GitHub Pages and local `scripts/serve.py`).
- `data/meta.json`, `data/atlas.bin`, `data/neighbors/*.json.gz` — Precomputed static atlas and 256 gzipped 128-D neighbour/sequence shards (~69 MB total).
- `scripts/serve.py` — Local HTTP server with live exact 128-D search, arbitrary-pair comparison, and local PDB/annotation caching.
- `scripts/build_map.py` — Two-stage representative-balanced cosine t-SNE layout builder.
- `scripts/evaluate_layout.py` — Quantitative layout benchmark (`recall15`, `purity15`, `unseen_purity15`, `sf_T/A/C`).
- `scripts/export_static.py` — Rebuilds `data/` from `atlas.npz` and the 128-D embeddings.

## Local development & updating the live site

The scripts expect the sibling `../contrasted` repository (or set `CONTRASTED_ROOT=/path/to/contrasted`) containing `outputs/contrasted_browser/emb_prod.npy`, `ids.txt`, `atlas.npz`, and `data/cath-*`.

- **Run locally with live API:**
  ```sh
  ../contrasted/.venv/bin/python scripts/serve.py
  ```
- **Frontend-only edits:** edit `index.html`, `app.js`, `map.js`, `structure.js`, or `style.css` directly, commit, and `git push`—GitHub Pages updates automatically.
- **Rebuild static data shards after a new layout:**
  ```sh
  ../contrasted/.venv/bin/python scripts/export_static.py
  git add -A && git commit -m "Update atlas data" && git push
  ```

## Data & licences

- Domain structures are fetched on demand from the [CATH v4.4 API](https://www.cathdb.info/).
- Functional annotations are fetched on demand from the [RCSB PDB Data API](https://data.rcsb.org/).
- 3-D molecular rendering uses vendored [3Dmol.js](https://3dmol.csb.pitt.edu) 3.0.0 (BSD-3-Clause; see `3Dmol-LICENSE.txt`).
