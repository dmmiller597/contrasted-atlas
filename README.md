<p align="center">
  <img src="./contrasted-logo.png" alt="ContrasTED" width="320">
</p>

# ContrasTED · CATH v4.4 Domain Atlas

**[Open the interactive atlas →](https://dmmiller597.github.io/contrasted-atlas/)**

An interactive 2-D web atlas of **120,707 CATH v4.4 S100 protein domains** (classes 1–3) embedded in 128-D ContrasTED space, hosted statically with zero backend.

## Features

- **Interactive 120k-domain WebGL2 map** with hierarchical CATH class, topology, and superfamily labels and KDE fold territories (`T`).
- **Periodic Table of CATH Folds (`F`)**: Architecture columns with `%` share, top topologies with `mean (SD)` residue lengths, and gold `★` Superfold highlights.
- **Group / Fold Reference Cards**: Medoid representative 3-D structure in Orengo secondary-structure colouring (`SS` | `N→C`), secondary-structure topology string, annotated length histogram (mean, median, IQR), and clickable sub-group breakdown.
- **Domain Inspector**: 3Dmol cartoon viewer (`N→C` or `SS`), on-demand RCSB PDB functional annotations (protein name, organism & gene, `E · A · B` superkingdom badge, EC number, UniProt, Pfam, and 8-category GO Molecular Function octagon), selectable FASTA sequence + **Copy FASTA**, and CATH lineage with member counts.
- **Exact 128-D similarity exploration**: 10 nearest domains, exact full-bank **Cross-SF Hits**, **Nearest Superfamilies**, **Show Similar** (top-50 spotlight), and side-by-side 3-D comparison (`⇄`).
- **Batch ID/PDB Query (`Q`) & Lasso TSV export (`S`)**.

## Updating the deployment

From the main `contrasted` research repository:

```sh
.venv/bin/python browser/export_static.py --out /Users/davidmiller/Desktop/contrasted-atlas
cd /Users/davidmiller/Desktop/contrasted-atlas
git add -A && git commit -m "Update atlas" && git push
```

GitHub Actions (`.github/workflows/pages.yml`) automatically deploys every push to `main`.

## Data & licences

- Domain structures are fetched on demand from the [CATH v4.4 API](https://www.cathdb.info/).
- Functional annotations are fetched on demand from the [RCSB PDB Data API](https://data.rcsb.org/).
- 3-D molecular rendering uses vendored [3Dmol.js](https://3dmol.csb.pitt.edu) 3.0.0 (BSD-3-Clause; see `3Dmol-LICENSE.txt`).
