"""Serve the ContrasTED CATH domain atlas from the local research checkout."""

import argparse
import gzip
import json
import mimetypes
import re
import ssl
import struct
import urllib.request
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Lock
from urllib.parse import unquote, urlsplit

import numpy as np

if __package__:
    from .build_map import ATLAS_ROOT, CACHE, OUTPUT_DIR, PROJECTION, ROOT, cosine_index, load_projection
else:
    from build_map import ATLAS_ROOT, CACHE, OUTPUT_DIR, PROJECTION, ROOT, cosine_index, load_projection

STATIC = ATLAS_ROOT
DATA = ROOT / "data"
ROSTER = DATA / "cath-domain-seqs-S100-v4_4.fasta"
LABELS = DATA / "cath-domain-sf-list-c123-v4_4.txt"
NAMES = ROOT / "reproduce/data/cath-names-v4_4_0.txt"
SPLIT = DATA / "cath_s20_split"
PDB_DIR = DATA / "structure-data/cath_v4_4_0.dompdb_s100/pdb"
PDB_DIRS = (PDB_DIR, DATA / "structure-data/pdb_combined_s100_s40nr",
            DATA / "structure-data/pdb_combined_s20nr")
STRUCTURE_CACHE = OUTPUT_DIR / "structures"
ANNOT_CACHE = OUTPUT_DIR / "annotations"
CATH_PDB = "https://www.cathdb.info/version/v4_4_0/api/rest/id/{}.pdb"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/{}"
RCSB_INSTANCE = "https://data.rcsb.org/rest/v1/core/polymer_entity_instance/{}/{}"
RCSB_ENTITY = "https://data.rcsb.org/rest/v1/core/polymer_entity/{}/{}"
DOMAIN_ID = re.compile(r"[0-9][a-zA-Z0-9]{3}[a-zA-Z0-9][0-9]{2}")
DEFAULT_PORT = 18765
NEIGHBORS = 50
CROSS_NEIGHBORS = 8
CROSS_SEARCH_DEPTH = 300
LABEL_LEVELS = {"C": 1, "T": 3, "H": 4}
LABEL_MIN_MEMBERS = {"C": 500, "T": 25, "H": 12}
LABEL_GRID = 160
MAX_PEAKS = {"C": 1, "T": 3, "H": 3}
PEAK_SUPPRESS_CELLS = {"C": 40, "T": 16, "H": 12}


class AtlasHTTPServer(ThreadingHTTPServer):
    """HTTP server with a larger listen backlog so parallel browser requests do not reset."""
    request_queue_size = 128
    daemon_threads = True
    allow_reuse_address = True


def fasta_sequences(path):
    """Read domain sequences from the CATH S100 FASTA file."""
    seqs = {}
    domain = None
    chunks = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if domain is not None:
                seqs[domain] = "".join(chunks)
            domain = line[1:].split()[0].partition("/")[0].split("|")[-1]
            chunks = []
        elif line.strip() and domain is not None:
            chunks.append(line.strip())
    if domain is not None:
        seqs[domain] = "".join(chunks)
    return seqs


def cath_names(path):
    names = {}
    if path.is_file():
        for line in path.read_text().splitlines():
            fields = line.split(maxsplit=2)
            if len(fields) == 3 and re.fullmatch(r"[1-9]\d*(?:\.\d+){0,3}", fields[0]):
                names[fields[0]] = fields[2].lstrip(":").strip()
    return names


def read_ids(path):
    return set(path.read_text().split()) if path.is_file() else set()


def smooth(grid, passes=2):
    for _ in range(passes):
        padded = np.pad(grid, 1)
        grid = sum(padded[dy:dy + grid.shape[0], dx:dx + grid.shape[1]]
                   for dy in range(3) for dx in range(3)) / 9
    return grid


def group_anchors(xy, codes):
    """Place hierarchical labels for CATH classes, topologies, and superfamilies."""
    cells = np.clip((xy * LABEL_GRID).astype(int), 0, LABEL_GRID - 1)
    yy, xx = np.ogrid[:LABEL_GRID, :LABEL_GRID]
    anchors = []
    for level, depth in LABEL_LEVELS.items():
        prefixes = np.array([".".join(code.split(".")[:depth]) for code in codes])
        order = np.argsort(prefixes, kind="stable")
        groups, starts = np.unique(prefixes[order], return_index=True)
        bounds = np.append(starts, len(order))
        max_peaks = MAX_PEAKS[level]
        suppress_r = PEAK_SUPPRESS_CELLS[level]
        search_r = (6.0 if level == "C" else 3.0 if level == "T" else 2.5) / LABEL_GRID

        for group, start, end in zip(groups, bounds[:-1], bounds[1:]):
            members = order[start:end]
            if len(members) < LABEL_MIN_MEMBERS[level]:
                continue
            grid = np.zeros((LABEL_GRID, LABEL_GRID), dtype=np.float64)
            np.add.at(grid, (cells[members, 1], cells[members, 0]), 1.0)
            blurred = smooth(grid, passes=5 if level == "C" else 2)
            primary_core = None
            for peak_idx in range(max_peaks):
                peak_y, peak_x = np.unravel_index(np.argmax(blurred), blurred.shape)
                if blurred[peak_y, peak_x] <= 0:
                    break
                peak = (np.array([peak_x, peak_y]) + 0.5) / LABEL_GRID
                near = members[np.linalg.norm(xy[members] - peak, axis=1) < search_r]
                if len(near) == 0:
                    break
                if peak_idx == 0:
                    primary_core = len(near)
                else:
                    min_sec = max(LABEL_MIN_MEMBERS[level], int(0.18 * primary_core))
                    if len(near) < min_sec:
                        break
                x, y = xy[near].mean(axis=0)
                anchors.append([group, level, round(float(x), 5), round(float(y), 5),
                                int(len(near)), int(len(members))])
                mask = (xx - peak_x) ** 2 + (yy - peak_y) ** 2 <= suppress_r ** 2
                blurred[mask] = 0.0
    return anchors


def pack_atlas_binary(xy, rows_code, lengths, splits):
    """Pack per-domain numeric fields into a compact little-endian binary buffer (9 bytes/domain)."""
    n = len(xy)
    qx = np.clip(np.round(xy[:, 0] * 65535.0), 0, 65535).astype("<u2")
    qy = np.clip(np.round(xy[:, 1] * 65535.0), 0, 65535).astype("<u2")
    qc = np.asarray(rows_code, dtype="<u2")
    ql = np.clip(np.asarray(lengths, dtype=np.int64), 0, 65535).astype("<u2")
    qs = np.asarray(splits, dtype="<u1")
    header = struct.pack("<4sI", b"CTV2", n)
    return header + qx.tobytes() + qy.tobytes() + qc.tobytes() + ql.tobytes() + qs.tobytes()


def _ssl_context():
    try:
        import certifi
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()


SSL_CTX = _ssl_context()


def fetch_json(url, timeout=12):
    req = urllib.request.Request(url, headers={"User-Agent": "contrasted-atlas-v3"})
    with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def fetch_annotations(domain):
    """Fetch and cache confident biological/functional annotations from RCSB PDB."""
    cached = ANNOT_CACHE / (domain.encode().hex() + ".json")
    if cached.is_file():
        return json.loads(cached.read_text())

    pdb = domain[:4].upper()
    chain = domain[4]
    entry = fetch_json(RCSB_ENTRY.format(pdb))
    entity_id = "1"
    try:
        inst = fetch_json(RCSB_INSTANCE.format(pdb, chain))
        entity_id = str(inst.get("rcsb_polymer_entity_instance_container_identifiers", {}).get("entity_id") or "1")
    except Exception:
        pass
    entity = {}
    try:
        entity = fetch_json(RCSB_ENTITY.format(pdb, entity_id))
    except Exception:
        pass

    poly = entity.get("rcsb_polymer_entity") or {}
    orgs = entity.get("rcsb_entity_source_organism") or []
    organism = next((o.get("ncbi_scientific_name") for o in orgs if o.get("ncbi_scientific_name")), None)
    genes = [g.get("value") for o in orgs for g in (o.get("rcsb_gene_name") or []) if g.get("value")]
    lineage_names = [
        (node.get("name") or "").lower()
        for o in orgs
        for node in (o.get("rcsb_gene_name") or [])
    ]
    # Infer superkingdom (E=Eukaryota, A=Archaea, B=Bacteria) from RCSB taxonomy lineage or scientific name.
    superkingdom = None
    for o in orgs:
        for node in (o.get("taxonomy_lineage") or []):
            nm = (node.get("name") or "").lower()
            if "eukaryota" in nm:
                superkingdom = "E"
                break
            if "archaea" in nm:
                superkingdom = "A"
                break
            if "bacteria" in nm:
                superkingdom = "B"
                break
        if superkingdom:
            break
    if not superkingdom and organism:
        ol = organism.lower()
        if any(k in ol for k in ("homo ", "mus ", "rattus", "saccharomyces", "drosophila", "arabidopsis", "caenorhabditis", "danio", "bos ", "sus ", "gallus", "xenopus", "oryza", "schizosaccharomyces", "plasmodium", "trypanosoma", "candida", "aspergillus", "human", "mouse", "yeast")):
            superkingdom = "E"
        elif any(k in ol for k in ("methano", "sulfolobus", "pyrococcus", "thermococcus", "halobacter", "archaeoglobus", "thermoplasma", "aeropyrum")):
            superkingdom = "A"
        elif any(k in ol for k in ("escherichia", "bacillus", "pseudomonas", "mycobacterium", "staphylococcus", "streptococcus", "salmonella", "thermotoga", "thermus", "clostridium", "vibrio", "helicobacter", "klebsiella", "campylobacter", "lactobacillus", "streptomyces", "synechocystis", "aquifex", "deinococcus", "borrelia", "chlamydia", "neisseria", "haemophilus", "legionella", "listeria", "yersinia", "bacteroides", "rhodobacter", "agrobacterium")):
            superkingdom = "B"
    uniprots = (entity.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []
    raw_annots = entity.get("rcsb_polymer_entity_annotation") or []

    def dedup(kind, limit):
        seen, out = set(), []
        for a in raw_annots:
            if a.get("type") == kind and a.get("annotation_id") and a["annotation_id"] not in seen:
                seen.add(a["annotation_id"])
                out.append({"id": a["annotation_id"], "name": a.get("name") or a["annotation_id"]})
                if len(out) >= limit:
                    break
        return out

    exptl = (entry.get("exptl") or [{}])[0].get("method")
    res_list = (entry.get("rcsb_entry_info") or {}).get("resolution_combined") or []
    resolution = round(float(res_list[0]), 2) if res_list and res_list[0] is not None else None

    result = {
        "protein": poly.get("pdbx_description") or (entry.get("struct") or {}).get("title"),
        "organism": organism,
        "superkingdom": superkingdom,
        "gene": genes[0] if genes else None,
        "ec": poly.get("pdbx_ec"),
        "uniprot": uniprots[0] if uniprots else None,
        "method": exptl,
        "resolution": resolution,
        "pfam": dedup("Pfam", 4),
        "go": dedup("GO", 8),
    }
    ANNOT_CACHE.mkdir(parents=True, exist_ok=True)
    tmp = cached.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, separators=(",", ":")))
    tmp.replace(cached)
    return result


def fetch_structure(domain, local):
    """Return PDB text from a local CATH directory or the CATH API (cached)."""
    if domain in local:
        return local[domain].read_text()
    cached = STRUCTURE_CACHE / (domain.encode().hex() + ".pdb")
    if cached.is_file():
        return cached.read_text()
    request = urllib.request.Request(CATH_PDB.format(domain), headers={"User-Agent": "contrasted-atlas-v3"})
    with urllib.request.urlopen(request, timeout=20, context=SSL_CTX) as response:
        text = response.read().decode("utf-8", "replace")
    if "ATOM  " not in text:
        raise ValueError("CATH returned no coordinates")
    STRUCTURE_CACHE.mkdir(parents=True, exist_ok=True)
    temporary = cached.with_suffix(".tmp")
    temporary.write_text(text)
    temporary.replace(cached)
    return text


class Atlas:
    def __init__(self, path, pdb_dirs):
        ids, vectors = load_projection()
        self.index, self.bank = cosine_index(vectors)
        self.ids = ids
        self.rows = {domain: i for i, domain in enumerate(ids)}
        self.structures = {}
        for pdb_dir in pdb_dirs:
            if not pdb_dir.is_dir():
                continue
            for path_entry in pdb_dir.iterdir():
                if path_entry.suffix == ".pdb" and path_entry.stem in self.rows:
                    self.structures.setdefault(path_entry.stem, path_entry)
        self.fetch_lock = Lock()

        with np.load(path, allow_pickle=False) as cache:
            if cache["ids"].tolist() != ids:
                raise ValueError("Cached domain IDs differ from the production embedding")
            xy = cache["xy"].astype(np.float64)
            method = str(cache["method"]) if "method" in cache.files else "UMAP"
        if xy.shape != (len(ids), 2) or not np.isfinite(xy).all():
            raise ValueError("Invalid cached map coordinates")

        lower, upper = np.percentile(xy, 0.05, axis=0), np.percentile(xy, 99.95, axis=0)
        span = (upper - lower).max()
        if span <= 0:
            raise ValueError("Map coordinates are degenerate")
        xy = np.clip(0.5 + (xy - (lower + upper) / 2) / (span * 1.06), 0.002, 0.998)
        xy[:, 1] = 1 - xy[:, 1]
        self.xy = xy

        roster_seqs = fasta_sequences(ROSTER)
        labels = dict(line.split()[:2] for line in LABELS.read_text().splitlines()
                      if line.strip() and not line.startswith("#"))
        classes = {domain: len(seq) for domain, seq in roster_seqs.items() if domain in labels}
        missing = set(ids).difference(classes)
        if missing:
            raise ValueError(f"Projected domains missing FASTA records or labels: {sorted(missing)[:5]}")
        self.sequences = [roster_seqs[domain] for domain in ids]
        self.names = cath_names(NAMES)
        self.codes = [labels[domain] for domain in ids]
        codes = sorted(set(self.codes), key=lambda code: tuple(map(int, code.split("."))))
        code_index = {code: i for i, code in enumerate(codes)}
        rows_code = np.array([code_index[code] for code in self.codes])
        self.lengths = [classes[domain] for domain in ids]

        self.sf_codes = codes
        centroids = np.zeros((len(codes), self.bank.shape[1]), dtype=np.float32)
        np.add.at(centroids, rows_code, self.bank)
        centroids /= np.linalg.norm(centroids, axis=1, keepdims=True)
        self.centroids = centroids
        self.code_row = rows_code
        self.typicality = np.einsum("ij,ij->i", self.bank, centroids[rows_code])

        self.split = [0] * len(ids)

        # Compute 128-D medoid representative (highest cosine to group centroid) for every A, T, and H group.
        medoids = {}
        for depth in (2, 3, 4):
            prefixes = np.array([".".join(code.split(".")[:depth]) for code in self.codes])
            order = np.argsort(prefixes, kind="stable")
            groups, starts = np.unique(prefixes[order], return_index=True)
            bounds = np.append(starts, len(order))
            for group, start, end in zip(groups, bounds[:-1], bounds[1:]):
                members = order[start:end]
                if len(members) == 1:
                    medoids[str(group)] = ids[int(members[0])]
                else:
                    centroid = self.bank[members].mean(axis=0)
                    norm = np.linalg.norm(centroid)
                    if norm > 0:
                        centroid /= norm
                    best = members[int(np.argmax(self.bank[members] @ centroid))]
                    medoids[str(group)] = ids[int(best)]

        anchors = group_anchors(xy, self.codes)
        meta = {
            "release": "CATH v4.4",
            "method": method,
            "count": len(ids),
            "rosterCount": len(roster_seqs),
            "classRosterCount": len(classes),
            "rosterCovered": sum(domain in roster_seqs for domain in ids),
            "classRosterCovered": sum(domain in classes for domain in ids),
            "dims": vectors.shape[1],
            "codes": codes,
            "names": self.names,
            "medoids": medoids,
            "labels": anchors,
            "ids": "\n".join(ids),
        }
        self.meta_payload = self.json(meta)
        self.meta_compressed = gzip.compress(self.meta_payload, compresslevel=6)

        self.bin_payload = pack_atlas_binary(xy, rows_code, self.lengths, self.split)
        self.bin_compressed = gzip.compress(self.bin_payload, compresslevel=6)

    @staticmethod
    def json(obj):
        return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode()

    def domain_info(self, domain):
        i = self.rows[domain]
        query = self.bank[i:i + 1]
        own = int(self.code_row[i])
        scores, rows = self.index.search(query, NEIGHBORS + 1)
        neighbors = [
            [self.ids[row], round(float(np.clip(score, -1.0, 1.0)), 4)]
            for score, row in zip(scores[0], rows[0])
            if row >= 0 and row != i
        ][:NEIGHBORS]

        # Exact top-8 nearest other-superfamily domains across all 120,707 domains.
        all_sims = self.bank @ query[0]
        all_sims[self.code_row == own] = -np.inf
        part = np.argpartition(-all_sims, CROSS_NEIGHBORS)[:CROSS_NEIGHBORS]
        top_cross = part[np.argsort(-all_sims[part])]
        cross_neighbors = [
            [self.ids[int(row)], round(float(np.clip(all_sims[row], -1.0, 1.0)), 4)]
            for row in top_cross
            if np.isfinite(all_sims[row])
        ]

        similarity = self.centroids @ query[0]
        similarity[own] = -np.inf
        nearest = np.argsort(-similarity)[:8]
        members = self.code_row == own
        rank = float((self.typicality[members] <= self.typicality[i]).mean())
        return {
            "sequence": self.sequences[i],
            "neighbors": neighbors,
            "crossNeighbors": cross_neighbors,
            "superfamilies": [[self.sf_codes[j], round(float(similarity[j]), 4)] for j in nearest],
            "typicality": round(float(self.typicality[i]), 4),
            "typicalityRank": round(rank, 3),
            "members": int(members.sum()),
        }

    def domain(self, domain):
        return self.json(self.domain_info(domain))

    def compare(self, domain_a, domain_b):
        ia, ib = self.rows[domain_a], self.rows[domain_b]
        cosine = float(np.clip(np.dot(self.bank[ia], self.bank[ib]), -1.0, 1.0))
        return self.json({
            "a": domain_a,
            "b": domain_b,
            "cosine": round(cosine, 4),
        })

    def structure(self, domain):
        with self.fetch_lock:
            return fetch_structure(domain, self.structures).encode()

    def annotations(self, domain):
        with self.fetch_lock:
            return self.json(fetch_annotations(domain))


class Handler(BaseHTTPRequestHandler):
    atlas: Atlas

    def log_message(self, format, *args):
        pass

    def send_asset(self, body, content_type, encoding=None, cache="no-cache"):
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", cache)
        self.send_header("X-Content-Type-Options", "nosniff")
        if encoding:
            self.send_header("Content-Encoding", encoding)
            self.send_header("Vary", "Accept-Encoding")
        self.end_headers()
        if self.command == "GET":
            try:
                self.wfile.write(body)
            except (BrokenPipeError, ConnectionResetError):
                pass

    def do_HEAD(self):
        self.do_GET()

    def do_GET(self):
        path = unquote(urlsplit(self.path).path)
        accepts_gzip = "gzip" in self.headers.get("Accept-Encoding", "")
        if path == "/api/meta":
            body = self.atlas.meta_compressed if accepts_gzip else self.atlas.meta_payload
            self.send_asset(body, "application/json", "gzip" if accepts_gzip else None)
        elif path == "/api/atlas.bin":
            body = self.atlas.bin_compressed if accepts_gzip else self.atlas.bin_payload
            self.send_asset(body, "application/octet-stream", "gzip" if accepts_gzip else None)
        elif path.startswith("/api/compare/"):
            rest = path.removeprefix("/api/compare/").split("/")
            if len(rest) != 2 or any(not DOMAIN_ID.fullmatch(d) or d not in self.atlas.rows for d in rest):
                self.send_error(404, "Domain unavailable")
                return
            self.send_asset(self.atlas.compare(rest[0], rest[1]), "application/json")
        elif path.startswith(("/api/domain/", "/api/structure/", "/api/annotations/")):
            kind, _, domain = path.removeprefix("/api/").partition("/")
            if not DOMAIN_ID.fullmatch(domain) or domain not in self.atlas.rows:
                self.send_error(404, "Domain unavailable")
                return
            if kind == "domain":
                self.send_asset(self.atlas.domain(domain), "application/json")
                return
            if kind == "annotations":
                try:
                    body = self.atlas.annotations(domain)
                except Exception:
                    self.send_error(502, "Annotations unavailable")
                    return
                self.send_asset(body, "application/json", cache="max-age=86400")
                return
            try:
                body = self.atlas.structure(domain)
            except Exception:
                self.send_error(502, "Structure unavailable")
                return
            self.send_asset(body, "chemical/x-pdb", cache="max-age=86400")
        else:
            filename = "index.html" if path == "/" else path.removeprefix("/")
            asset = (STATIC / filename).resolve()
            if asset.parent != STATIC.resolve() or not asset.is_file():
                self.send_error(404)
                return
            explicit = {
                ".html": "text/html; charset=utf-8",
                ".js": "text/javascript; charset=utf-8",
                ".css": "text/css; charset=utf-8",
                ".png": "image/png",
                ".txt": "text/plain; charset=utf-8",
            }
            content_type = explicit.get(asset.suffix.lower()) or mimetypes.guess_type(asset)[0] or "application/octet-stream"
            body = asset.read_bytes()
            if asset.name == "index.html":
                # Strip static-mode hint when served by local serve.py so /api/* endpoints are used.
                body = body.replace(b'  <meta name="atlas-mode" content="static">\n', b"")
            self.send_asset(body, content_type)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=DEFAULT_PORT)
    parser.add_argument("--atlas", type=Path, default=CACHE)
    parser.add_argument("--pdb-dir", action="append", type=Path, help="Use this PDB directory. Repeat for fallbacks.")
    args = parser.parse_args()
    if not args.atlas.is_file():
        parser.error("Map cache missing. Run browser/build_map.py first.")
    Handler.atlas = Atlas(args.atlas, args.pdb_dir or PDB_DIRS)
    with AtlasHTTPServer(("127.0.0.1", args.port), Handler) as server:
        print(f"ContrasTED browser at http://127.0.0.1:{server.server_port}", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
