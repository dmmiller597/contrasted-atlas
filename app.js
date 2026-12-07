import {DomainMap} from "./map.js";
import {StructureView} from "./structure.js";

const byId = id => document.getElementById(id);
const num = new Intl.NumberFormat("en-GB");
const fmt = value => num.format(value);
const LEVELS = ["C", "A", "T", "H"];
const LEVEL_NAMES = {C: "Class", A: "Architecture", T: "Topology", H: "Homologous superfamily"};
const CLASS_NAMES = {1: "Mainly α", 2: "Mainly β", 3: "α/β"};
// Colour-blind-safe class palette (never uses red for CATH classes).
const CLASS_RGB = {1: [240, 180, 76], 2: [76, 195, 200], 3: [166, 143, 240]};
const MODE_NAMES = {class: "CATH class", architecture: "architecture", superfamily: "superfamily",
  length: "domain length", density: "map density"};
const TOP_NN = 10;
const SF_PALETTE = ["#f2b84b", "#4cc3c8", "#a68ff0", "#7fd67a", "#e89f6b", "#5aa0f2", "#e6d65a", "#d989c6",
  "#58d6a8", "#c9a36b", "#9fb4ff", "#e8b4d2", "#b5e36b", "#7ad0f0"].map(hex => [1, 3, 5].map(i => parseInt(hex.slice(i, i + 2), 16)));
const LENGTH_RAMP = [[0, 59, 63, 143], [.25, 42, 120, 168], [.5, 64, 184, 140], [.75, 205, 222, 92], [1, 255, 240, 170]];
const DENSITY_RAMP = [[0, 25, 80, 64], [.3, 42, 143, 111], [.6, 110, 196, 132], [.85, 200, 228, 150], [1, 252, 244, 190]];

const CLEAN_NAMES = {
  "1": "Mainly α",
  "2": "Mainly β",
  "3": "α/β",
  "1.10.510": "Kinase / Phosphotransferase",
  "1.20.1070": "Rhodopsin 7-helix TM",
  "2.60.40": "Immunoglobulin-like",
  "2.60.120": "Jelly Rolls",
  "3.20.20": "TIM Barrel",
  "3.40.50": "Rossmann fold",
  "3.30.70": "Alpha-Beta Plaits",
  "2.30.30": "SH3-type barrels",
};

const CATH_API_PDB = id => "https://www.cathdb.info/version/v4_4_0/api/rest/id/" + encodeURIComponent(id) + ".pdb";

const state = {
  classes: new Set([1, 2, 3]),
  group: null,
  mode: "class",
  domain: null,
  results: [],
  active: -1,
  neighbors: [],
  allNeighbors: [],
  crossNeighbors: [],
  sequence: "",
  showSimilar: false,
  batchSet: null,
  simTab: "nearest",
  lassoDomains: [],
  compareTarget: null,
  staticMode: false,
  dark: true,
};
const shardCache = new Map();

const search = byId("search");
const results = byId("results");
const structure = new StructureView(byId("structure"), byId("structure-message"),
  {spin: byId("spin-structure"), reset: byId("reset-structure"), ssToggle: byId("ss-toggle")}, true);
const grpStructure = new StructureView(byId("grp-structure"), byId("grp-structure-message"),
  {spin: byId("grp-spin-structure"), reset: byId("grp-reset-structure"), ssToggle: byId("grp-ss-toggle")}, true);
grpStructure.setColorMode("ss");
const cmpStructureA = new StructureView(byId("cmp-structure-a"), byId("cmp-msg-a"),
  {spin: byId("cmp-spin-a"), reset: byId("cmp-reset-a"), ssToggle: byId("cmp-ss-a")}, true);
const cmpStructureB = new StructureView(byId("cmp-structure-b"), byId("cmp-msg-b"),
  {spin: byId("cmp-spin-b"), reset: byId("cmp-reset-b"), ssToggle: byId("cmp-ss-b")}, true);

let atlas;
let map;
let request;
let groupRequest;
let compareRequest;
let lastHoverGroup = null;
const annotCache = new Map();

// Orengo & Ouzounis 8-category GO Molecular Function octagon scheme (The Protein Chart)
const GO_OCTAGON = [
  {id: 1, name: "Binding", color: "#d64545", rx: /\b(binding|ion binding|metal|heme|iron|zinc|calcium|magnesium|atp|gtp|nad|fad|cofactor|cluster|ligand|dimerization|interaction)\b/i},
  {id: 2, name: "Nucleic acid / transl.", color: "#2d8a5b", rx: /\b(dna|rna|nucleic|nucleotide|ribosom|translation|transcription|polymerase|helicase|nuclease|chromatin)\b/i},
  {id: 3, name: "Catalytic", color: "#3d52b3", rx: /\b(catalytic|activity|ase\b|synthase|synthetase|transferase|hydrolase|oxidoreductase|lyase|isomerase|ligase|kinase|phosphatase|protease|peptidase|reductase|dehydrogenase|biosynthetic|metabolic)\b/i},
  {id: 4, name: "Transporter", color: "#8f8d2b", rx: /\b(transport|channel|porin|carrier|permease|pump|symporter|antiporter|transmembrane|import|export|efflux)\b/i},
  {id: 5, name: "Enzyme regulator", color: "#26828e", rx: /\b(regulator|inhibitor|activator|modulator|chaperone|folding)\b/i},
  {id: 6, name: "Structural", color: "#a83878", rx: /\b(structural|cytoskelet|matrix|extracellular|collagen|capsid|filament|scaffold|envelope)\b/i},
  {id: 7, name: "Signal transducer", color: "#e07a38", rx: /\b(signal|receptor|sensor|transducer|hormone|chemokine|cytokine|g-protein|gpcr|immune|antigen|antibody)\b/i},
  {id: 8, name: "Motor", color: "#4e7fd4", rx: /\b(motor|myosin|kinesin|dynein|flagell|motility|contractile)\b/i},
];

function renderDomainId(node, id) {
  node.replaceChildren();
  if (id && id.length === 7) {
    const pdb = el("span", id.slice(0, 4), "id-pdb");
    pdb.title = "PDB entry " + id.slice(0, 4).toUpperCase();
    const chain = el("span", id.slice(4, 5), "id-chain");
    chain.title = "Chain " + id.slice(4, 5);
    const dom = el("span", id.slice(5), "id-dom");
    dom.title = "CATH domain number " + id.slice(5);
    node.append(pdb, chain, dom);
  } else {
    node.textContent = id || "";
  }
}

function el(tag, text = "", className = "") {
  const node = document.createElement(tag);
  if (text) node.textContent = text;
  if (className) node.className = className;
  return node;
}

async function getJSON(url, signal) {
  const response = await fetch(url, {signal});
  if (!response.ok) throw new Error("Request failed (" + response.status + ")");
  return response.json();
}

const prefix = (code, depth) => code.split(".").slice(0, depth).join(".");
const matchesGroup = (code, group) => !group || code === group || code.startsWith(group + ".");
const nameOf = code => atlas.names[code] || "";
const rgbHex = ([r, g, b]) => "#" + [r, g, b].map(v => Math.round(v).toString(16).padStart(2, "0")).join("");

function labelName(code, text) {
  if (CLEAN_NAMES[code]) return CLEAN_NAMES[code];
  if (!text) return code;
  let name = text
    .split(/[;,]/)[0]
    .replace(/\s*\([^)]{14,}\)/g, "")
    .replace(/\b(chain|subunit|domain)\s+\w{1,2}\.?$/i, "")
    .replace(/\bN-terminal domain of\b/i, "N-term")
    .replace(/\bC-terminal domain\b/i, "C-term")
    .replace(/[\s.:-]+$/, "")
    .trim();
  if (name.length < 3) name = text;
  return shorten(name, 28);
}

function shorten(text, max = 34) {
  if (text.length <= max) return text;
  const cut = text.slice(0, max - 1);
  return cut.slice(0, Math.max(cut.lastIndexOf(" "), max - 10)).replace(/[,;:\s]+$/, "") + "…";
}

function ramp(stops, t) {
  t = Math.max(0, Math.min(1, t));
  for (let i = 1; i < stops.length; i++) {
    if (t <= stops[i][0]) {
      const [a, ...p] = stops[i - 1];
      const [b, ...q] = stops[i];
      const f = (t - a) / (b - a);
      return p.map((v, c) => v + f * (q[c] - v));
    }
  }
  return stops.at(-1).slice(1);
}

function hsl(h, s, l) {
  s /= 100; l /= 100;
  const k = n => (n + h / 30) % 12;
  const a = s * Math.min(l, 1 - l);
  return [0, 8, 4].map(n => 255 * (l - a * Math.max(-1, Math.min(k(n) - 3, Math.min(9 - k(n), 1)))));
}

function relation(a, b) {
  if (a === b) return "H";
  for (const [depth, level] of [[3, "T"], [2, "A"], [1, "C"]]) {
    if (prefix(a, depth) === prefix(b, depth)) return level;
  }
  return "none";
}
const RELATION_TITLE = {H: "Same superfamily", T: "Same topology (fold)", A: "Same architecture", C: "Same class only", none: "Different class"};

// ---------- Colour modes ----------

function architecturePalette() {
  const ranges = {
    1: {hues: [32, 48, 22, 58], lums: [64, 76, 54, 82], sat: 78},
    2: {hues: [176, 202, 158, 218, 188, 144, 208, 168, 228, 194, 152], lums: [64, 72, 54, 68, 78, 62, 56, 74, 64, 52, 70], sat: 66},
    3: {hues: [256, 294, 234, 316, 274, 246], lums: [70, 64, 62, 72, 58, 76], sat: 68},
  };
  const palette = new Map();
  for (const classId of [1, 2, 3]) {
    const archs = atlas.groupList.filter(g => g.level === "A" && g.code.startsWith(classId + "."))
      .sort((a, b) => b.count - a.count);
    const major = archs.filter(g => g.count >= 300);
    const cfg = ranges[classId];
    major.forEach((g, rank) => {
      const h = cfg.hues[rank % cfg.hues.length];
      const l = cfg.lums[rank % cfg.lums.length];
      palette.set(g.code, hsl(h, cfg.sat, l));
    });
    const fallbackH = cfg.hues[0];
    for (const g of archs.filter(a => a.count < 300)) palette.set(g.code, hsl(fallbackH, 14, 50));
  }
  return palette;
}

function densityValues() {
  const size = 384;
  const counts = new Uint32Array(size * size);
  const cell = d => Math.min(size - 1, Math.floor(d.y * size)) * size + Math.min(size - 1, Math.floor(d.x * size));
  for (const d of atlas.domains) counts[cell(d)]++;
  const values = atlas.domains.map(d => {
    const c = cell(d);
    let total = 0;
    for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) total += counts[c + dy * size + dx] || 0;
    return total;
  });
  const sorted = [...values].sort((a, b) => a - b);
  const ceiling = Math.log1p(sorted[Math.floor(.995 * sorted.length)]);
  return values.map(v => Math.log1p(v) / ceiling);
}

function colors() {
  const rgb = new Uint8Array(atlas.domains.length * 3);
  let pick;
  if (state.mode === "class") pick = d => CLASS_RGB[d.classId];
  else if (state.mode === "architecture") {
    atlas.archPalette ??= architecturePalette();
    pick = d => atlas.archPalette.get(prefix(d.code, 2));
  } else if (state.mode === "superfamily") pick = d => SF_PALETTE[d.sfIndex % SF_PALETTE.length];
  else if (state.mode === "length") pick = d => ramp(LENGTH_RAMP, (Math.log(d.length) - Math.log(40)) / (Math.log(500) - Math.log(40)));
  else {
    atlas.density ??= densityValues();
    pick = d => ramp(DENSITY_RAMP, atlas.density[d.index]);
  }
  atlas.domains.forEach((d, i) => rgb.set(pick(d), 3 * i));
  return rgb;
}

function restyle() {
  const n = atlas.domains.length;
  const emphasis = new Uint8Array(n);
  const pickable = new Uint8Array(n);
  let shown = 0;

  let spotlightSet = null;
  if (state.showSimilar && state.domain && state.allNeighbors.length) {
    spotlightSet = new Set([state.domain.index, ...state.allNeighbors.map(item => item.domain.index)]);
  } else if (state.batchSet && state.batchSet.size) {
    spotlightSet = state.batchSet;
  }

  atlas.domains.forEach((d, i) => {
    let match;
    if (spotlightSet) {
      match = spotlightSet.has(i);
    } else {
      match = state.classes.has(d.classId) && matchesGroup(d.code, state.group);
    }
    pickable[i] = spotlightSet ? 1 : (match ? 1 : 0);
    emphasis[i] = match ? 1 : 0;
    shown += match;
  });
  map.setStyle(colors(), emphasis, pickable);
  map.setLabelFilter(label => {
    const c = Number(label.code[0]);
    if (!state.classes.has(c)) return false;
    if (!state.group) return true;
    if (label.level === "C") return false;
    return matchesGroup(label.code, state.group) || (matchesGroup(state.group, label.code) && label.level === "T");
  });

  if (state.showSimilar && state.domain) {
    byId("visible-count").textContent = "Spotlight: " + fmt(shown - 1) + " nearest 128-D neighbours to " + state.domain.id;
  } else if (state.batchSet && state.batchSet.size) {
    byId("visible-count").textContent = "Batch query: " + fmt(shown) + " of " + fmt(n) + " domains";
  } else if (state.group || state.classes.size < 3) {
    byId("visible-count").textContent = fmt(shown) + " of " + fmt(n) + " domains";
  } else {
    byId("visible-count").textContent = fmt(n) + " domains · " + fmt(atlas.codes.length) + " superfamilies";
  }
  renderLegend();
}

function renderLegend() {
  const legend = byId("legend");
  legend.replaceChildren();
  legend.classList.remove("compact");
  const title = el("div", MODE_NAMES[state.mode], "legend-title");
  legend.append(title);
  const item = (rgb, label, count, onClick, pressed) => {
    const node = el(onClick ? "button" : "div", "", "legend-item");
    if (onClick) {
      node.type = "button";
      node.setAttribute("aria-pressed", String(pressed));
      node.addEventListener("click", onClick);
    }
    const swatch = el("i", "", "swatch");
    swatch.style.background = rgbHex(rgb);
    node.append(swatch, el("span", label, "legend-label"));
    if (count !== undefined) node.append(el("span", fmt(count), "legend-count"));
    legend.append(node);
  };
  const toggleClass = classId => () => {
    if (state.showSimilar) setShowSimilar(false, false);
    if (state.batchSet) {
      state.batchSet = null;
      clearLasso();
      updateFilterBanner();
    }
    if (state.classes.has(classId) && state.classes.size > 1) state.classes.delete(classId);
    else state.classes.add(classId);
    restyle();
  };
  if (state.mode === "class") {
    for (const c of [1, 2, 3]) item(CLASS_RGB[c], CLASS_NAMES[c], atlas.classCounts[c], toggleClass(c), state.classes.has(c));
    legend.append(el("div", "Click a class to hide or show it.", "legend-note"));
  } else if (state.mode === "architecture") {
    legend.classList.add("compact");
    for (const c of [1, 2, 3]) {
      if (!state.classes.has(c)) continue;
      const archs = atlas.groupList.filter(g => g.level === "A" && g.count >= 300 && g.code.startsWith(c + "."))
        .sort((a, b) => b.count - a.count);
      legend.append(el("div", CLASS_NAMES[c], "legend-group"));
      for (const g of archs) item(atlas.archPalette.get(g.code), shorten(nameOf(g.code) || g.code, 26), g.count, () => setGroup(g.code), true);
    }
    legend.append(el("div", "Grey: architectures under 300 domains. Click one to filter.", "legend-note"));
  } else if (state.mode === "superfamily") {
    legend.append(el("div", "Colours only separate neighbouring superfamilies; they repeat across the map.", "legend-note"));
  } else {
    const bar = el("div", "", "legend-ramp");
    const stops = state.mode === "length" ? LENGTH_RAMP : DENSITY_RAMP;
    bar.style.background = "linear-gradient(90deg," + stops.map(([t, ...c]) => rgbHex(c) + " " + t * 100 + "%").join(",") + ")";
    const ticks = el("div", "", "legend-ticks");
    for (const t of state.mode === "length" ? ["40", "100", "200", "500 aa"] : ["sparse", "", "dense"]) ticks.append(el("span", t));
    legend.append(bar, ticks);
    if (state.mode === "density") legend.append(el("div", "Point density in the 2-D layout, not in 128-D.", "legend-note"));
  }
}

// ---------- Filters, Territories & Show Similar Spotlight ----------

function groupIndices(code) {
  const out = [];
  for (const d of atlas.domains) {
    if (matchesGroup(d.code, code)) out.push(d.index);
  }
  return out;
}

function setShowSimilar(on, fit = true) {
  state.showSimilar = Boolean(on && state.domain && state.allNeighbors.length);
  byId("toggle-similar").setAttribute("aria-pressed", String(state.showSimilar));
  byId("toggle-similar").textContent = state.showSimilar ? "Showing Similar (50)" : "Show Similar";
  updateFilterBanner();
  restyle();
  if (state.showSimilar && fit) {
    const idxs = [state.domain.index, ...state.allNeighbors.map(item => item.domain.index)];
    map.fit(idxs);
  }
  writeURL();
}

function updateFilterBanner() {
  const chip = byId("active-filter");
  if (state.showSimilar && state.domain) {
    chip.hidden = false;
    byId("filter-code").textContent = "SIMILAR";
    byId("filter-name").textContent = "Top 50 128-D neighbours of " + state.domain.id;
    byId("filter-count").textContent = "exact cosine";
  } else if (state.batchSet && state.batchSet.size) {
    chip.hidden = false;
    byId("filter-code").textContent = "BATCH";
    byId("filter-name").textContent = "Pasted domain / PDB query";
    byId("filter-count").textContent = fmt(state.batchSet.size) + " domains";
  } else if (state.group) {
    chip.hidden = false;
    const level = LEVELS[state.group.split(".").length - 1];
    byId("filter-code").textContent = state.group;
    byId("filter-name").textContent = shorten(CLEAN_NAMES[state.group] || nameOf(state.group) || LEVEL_NAMES[level], 48);
    byId("filter-count").textContent = fmt(atlas.groupCounts.get(state.group) || 0) + " domains";
  } else {
    chip.hidden = true;
  }
}

function setGroup(code, fit = true) {
  state.group = code;
  if (code) {
    state.showSimilar = false;
    state.batchSet = null;
    byId("toggle-similar").setAttribute("aria-pressed", "false");
    byId("toggle-similar").textContent = "Show Similar";
    state.classes.add(Number(code[0]));
  }
  updateFilterBanner();
  restyle();
  if (code) {
    const idxs = groupIndices(code);
    map.setTerritory(idxs, rgbHex(CLASS_RGB[Number(code[0])]));
    if (fit) map.fit(idxs);
    showGroupCard(code, idxs);
  } else {
    map.setTerritory(null);
    if (fit) map.fit(null);
    byId("group-inspection").hidden = true;
    if (!state.domain) byId("inspection-empty").hidden = false;
  }
  writeURL();
}

// ---------- Group / Fold Reference Card (Orengo Protein Chart inspired) ----------

function groupLengthStats(idxs) {
  const lens = idxs.map(i => atlas.domains[i].length).sort((a, b) => a - b);
  let sum = 0, sumSq = 0;
  for (const L of lens) { sum += L; sumSq += L * L; }
  const n = lens.length || 1;
  const mean = sum / n;
  const sd = Math.sqrt(Math.max(0, sumSq / n - mean * mean));
  const at = q => lens[Math.min(n - 1, Math.floor(q * (n - 1)))];
  return {
    mean: Math.round(mean),
    sd: Math.round(sd),
    min: lens[0],
    max: lens[n - 1],
    q25: at(0.25),
    median: at(0.5),
    q75: at(0.75),
    p99: at(0.99),
  };
}

function renderLengthSparkline(container, idxs, stats) {
  container.replaceChildren();
  const bins = 20;
  const counts = new Uint32Array(bins);
  const lo = stats.min;
  const hi = Math.max(lo + 10, stats.p99 > lo + 10 ? stats.p99 : stats.max);
  for (const i of idxs) {
    const L = atlas.domains[i].length;
    const b = Math.min(bins - 1, Math.max(0, Math.floor((L - lo) / (hi - lo + 1e-6) * bins)));
    counts[b]++;
  }
  const peak = Math.max(1, ...counts);
  const ns = "http://www.w3.org/2000/svg";
  const W = 320, H = 76, topPad = 14, botPad = 18, plotH = H - topPad - botPad;
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("class", "len-hist-svg");
  svg.setAttribute("aria-label", `Length histogram: mean ${stats.mean} aa, median ${stats.median} aa, range ${stats.min}–${stats.max} aa`);

  // Baseline axis
  const axis = document.createElementNS(ns, "line");
  axis.setAttribute("x1", "0");
  axis.setAttribute("x2", String(W));
  axis.setAttribute("y1", String(topPad + plotH));
  axis.setAttribute("y2", String(topPad + plotH));
  axis.setAttribute("class", "len-hist-axis");
  svg.append(axis);

  const barW = W / bins;
  for (let b = 0; b < bins; b++) {
    const h = counts[b] ? Math.max(2, (counts[b] / peak) * plotH) : 0;
    if (h > 0) {
      const rect = document.createElementNS(ns, "rect");
      rect.setAttribute("x", (b * barW + 1).toFixed(1));
      rect.setAttribute("y", (topPad + plotH - h).toFixed(1));
      rect.setAttribute("width", Math.max(2, barW - 2).toFixed(1));
      rect.setAttribute("height", h.toFixed(1));
      rect.setAttribute("rx", "1.5");
      rect.setAttribute("class", "len-hist-bar");
      const bStart = Math.round(lo + (hi - lo) * b / bins);
      const bEnd = b === bins - 1 && stats.max > hi ? stats.max : Math.round(lo + (hi - lo) * (b + 1) / bins);
      const pct = (100 * counts[b] / idxs.length).toFixed(1);
      const title = document.createElementNS(ns, "title");
      title.textContent = `${bStart}–${bEnd} aa: ${fmt(counts[b])} domains (${pct}%)`;
      rect.append(title);
      svg.append(rect);
    }
  }

  // Mean dashed vertical marker
  const meanX = Math.max(6, Math.min(W - 6, ((stats.mean - lo) / (hi - lo + 1e-6)) * W));
  const mLine = document.createElementNS(ns, "line");
  mLine.setAttribute("x1", meanX.toFixed(1));
  mLine.setAttribute("x2", meanX.toFixed(1));
  mLine.setAttribute("y1", String(topPad - 2));
  mLine.setAttribute("y2", String(topPad + plotH));
  mLine.setAttribute("class", "len-hist-mean");
  svg.append(mLine);

  const mTxt = document.createElementNS(ns, "text");
  mTxt.setAttribute("x", meanX.toFixed(1));
  mTxt.setAttribute("y", "10");
  mTxt.setAttribute("text-anchor", meanX < 48 ? "start" : meanX > W - 48 ? "end" : "middle");
  mTxt.setAttribute("class", "len-hist-mean-text");
  mTxt.textContent = `mean ${stats.mean} aa`;
  svg.append(mTxt);

  // X-axis tick labels (min, mid, max)
  const addTick = (x, text, anchor) => {
    const t = document.createElementNS(ns, "text");
    t.setAttribute("x", String(x));
    t.setAttribute("y", String(H - 3));
    t.setAttribute("text-anchor", anchor);
    t.setAttribute("class", "len-hist-text");
    t.textContent = text;
    svg.append(t);
  };
  addTick(0, `${lo} aa`, "start");
  addTick(W / 2, `${Math.round((lo + hi) / 2)} aa`, "middle");
  addTick(W, stats.max > hi ? `${hi}+ aa` : `${hi} aa`, "end");

  container.append(svg);
  const summary = el("div", "", "len-hist-summary");
  summary.append(
    el("span", `Median ${stats.median} aa`),
    el("span", `IQR ${stats.q25}–${stats.q75} aa`),
  );
  container.append(summary);
}

function showGroupCard(code, idxs) {
  if (!code || !idxs.length) return;
  // Clear active domain selection so the Group Reference Card is front and center
  if (state.domain) {
    request?.abort();
    state.domain = null;
    map.select(null, false);
    map.setLinks([]);
  }
  if (byId("inspector-panel").hidden) {
    byId("inspector-panel").hidden = false;
    byId("toggle-right").setAttribute("aria-pressed", "true");
  }
  byId("inspection-empty").hidden = true;
  byId("inspection").hidden = true;
  byId("group-inspection").hidden = false;

  const depth = code.split(".").length;
  const level = LEVELS[depth - 1];
  byId("grp-level").textContent = LEVEL_NAMES[level].split(" ").at(-1);
  byId("grp-code").textContent = code;
  byId("grp-name").textContent = CLEAN_NAMES[code] || nameOf(code) || LEVEL_NAMES[level];
  byId("grp-superfold").hidden = !(level === "T" && atlas.superfolds.has(code));

  const pct = (100 * idxs.length / atlas.domains.length).toFixed(2) + "%";
  const stats = groupLengthStats(idxs);
  byId("grp-count").textContent = fmt(idxs.length);
  byId("grp-share").textContent = pct;
  byId("grp-length").textContent = `${stats.mean} (${stats.sd})`;
  byId("grp-len-range").textContent = `${stats.min}–${stats.max} aa`;
  renderLengthSparkline(byId("grp-len-spark"), idxs, stats);

  // Load 128-D medoid representative structure in Orengo SS mode
  const medoidId = atlas.medoids?.[code] || atlas.domains[idxs[0]].id;
  const medoidDom = atlas.ids.get(medoidId);
  byId("grp-rep-line").textContent = "Medoid representative: " + medoidId + (medoidDom ? " (" + medoidDom.length + " aa)" : "");
  byId("grp-ss-readout").textContent = "Loading representative secondary structure…";
  const inspectBtn = byId("grp-inspect-medoid");
  inspectBtn.onclick = () => medoidDom && selectDomain(medoidDom, true);

  groupRequest?.abort();
  groupRequest = new AbortController();
  const {signal} = groupRequest;
  grpStructure.show(structureURL(medoidId), signal)
    .then(info => {
      if (signal.aborted || !info) return;
      byId("grp-ss-readout").textContent = info.ss ? `${info.ss.label} · ${info.ss.topology}` : (info.range || "");
    })
    .catch(() => {
      if (!signal.aborted) {
        grpStructure.setStatus("Representative structure unavailable");
        byId("grp-ss-readout").textContent = "Medoid: " + medoidId;
      }
    });

  // Render child sub-groups (or representative domains for H-level)
  const childList = byId("grp-children");
  childList.replaceChildren();
  const childTitle = byId("grp-children-title");
  const childMeta = byId("grp-children-meta");
  if (depth < 4) {
    const childLevel = LEVELS[depth];
    const children = atlas.groupList
      .filter(g => g.level === childLevel && g.code.startsWith(code + "."))
      .sort((a, b) => b.count - a.count);
    childTitle.textContent = childLevel === "A" ? "Architectures" : childLevel === "T" ? "Topologies (Folds)" : "Homologous Superfamilies";
    childMeta.textContent = fmt(children.length) + " total";
    for (const g of children.slice(0, 14)) {
      const row = el("button", "", "row grp-child");
      row.type = "button";
      const share = (100 * g.count / idxs.length).toFixed(1) + "%";
      const bar = el("i", "", "cos-bar");
      bar.style.width = Math.max(2, Math.min(100, 100 * g.count / idxs.length)) + "%";
      const dot = el("i", "", "dot");
      dot.style.background = rgbHex(CLASS_RGB[Number(g.code[0])]);
      const star = g.level === "T" && atlas.superfolds.has(g.code) ? "★ " : "";
      row.append(bar, dot, el("strong", g.code), el("span", star + (CLEAN_NAMES[g.code] || nameOf(g.code) || "—"), "row-name"),
        el("span", fmt(g.count), "sf-size"), el("span", share, "score"));
      row.addEventListener("click", () => setGroup(g.code));
      childList.append(row);
    }
  } else {
    childTitle.textContent = "Representative Domains";
    childMeta.textContent = fmt(idxs.length) + " in SF";
    for (const i of idxs.slice(0, 10)) {
      const d = atlas.domains[i];
      const row = el("button", "", "row");
      row.type = "button";
      const dot = el("i", "", "dot");
      dot.style.background = rgbHex(CLASS_RGB[d.classId]);
      row.append(dot, el("strong", d.id), el("span", d.id === medoidId ? "Medoid representative" : d.code, "row-name"),
        el("span", d.length + " aa", "score"));
      row.addEventListener("click", () => selectDomain(d, true));
      childList.append(row);
    }
  }
}

// ---------- Periodic Table of Folds (Fold Chart Modal) ----------

function renderFoldChart(classFilter = "all") {
  const board = byId("chart-board");
  board.replaceChildren();
  const classes = classFilter === "all" ? [1, 2, 3] : [Number(classFilter)];
  for (const c of classes) {
    const archs = atlas.groupList
      .filter(g => g.level === "A" && g.code.startsWith(c + ".") && g.count >= 250)
      .sort((a, b) => b.count - a.count);
    for (const arch of archs) {
      const col = el("div", "", "chart-col");
      const head = el("button", "", "chart-col-head c" + c);
      head.type = "button";
      const archPct = (100 * arch.count / atlas.domains.length).toFixed(2) + "%";
      const top = el("div", "", "col-top");
      top.append(el("span", arch.code), el("span", archPct));
      head.append(top, el("strong", nameOf(arch.code) || arch.code));
      head.title = `${arch.code} ${nameOf(arch.code)} (${fmt(arch.count)} domains, ${archPct})`;
      head.addEventListener("click", () => {
        byId("chart-dialog").close();
        setGroup(arch.code);
      });
      col.append(head);

      const topos = atlas.groupList
        .filter(g => g.level === "T" && g.code.startsWith(arch.code + "."))
        .sort((a, b) => b.count - a.count)
        .slice(0, 7);
      for (const topo of topos) {
        const isSF = atlas.superfolds.has(topo.code);
        const tile = el("button", "", "chart-tile" + (isSF ? " superfold" : ""));
        tile.type = "button";
        const tStats = atlas.topoStats.get(topo.code);
        const tTop = el("div", "", "tile-top");
        tTop.append(el("strong", (isSF ? "★ " : "") + topo.code), el("span", tStats ? `${tStats.mean} (${tStats.sd})` : ""));
        const tStatsRow = el("div", "", "tile-stats");
        tStatsRow.append(el("span", fmt(topo.count) + " domains"), el("span", (100 * topo.count / atlas.domains.length).toFixed(2) + "%"));
        tile.append(tTop, el("span", shorten(CLEAN_NAMES[topo.code] || nameOf(topo.code) || topo.code, 26), "tile-name"), tStatsRow);
        tile.addEventListener("click", () => {
          byId("chart-dialog").close();
          setGroup(topo.code);
        });
        col.append(tile);
      }
      board.append(col);
    }
  }
}

function writeURL() {
  const url = new URL(location.href);
  const pairs = [
    ["domain", state.domain?.id],
    ["group", state.group],
    ["color", state.mode !== "class" && state.mode],
    ["similar", state.showSimilar ? "1" : null],
    ["compare", state.compareTarget && state.domain ? state.domain.id + "," + state.compareTarget.id : null],
  ];
  for (const [key, value] of pairs) {
    if (value) url.searchParams.set(key, value);
    else url.searchParams.delete(key);
  }
  history.replaceState(null, "", url);
}

// ---------- Batch Query Drawer ----------

function applyBatchQuery() {
  const raw = byId("batch-input").value;
  const tokens = raw.split(/[\s,;]+/).map(t => t.trim()).filter(Boolean);
  const status = byId("batch-status");
  if (!tokens.length) {
    clearBatchQuery();
    return;
  }
  const matched = new Set();
  const unmatched = [];
  for (const tok of tokens) {
    const exact = atlas.ids.get(tok) || atlas.lowerIds.get(tok.toLowerCase());
    if (exact) {
      matched.add(exact.index);
    } else if (/^[0-9][a-zA-Z0-9]{3}$/.test(tok)) {
      const pdb = tok.toLowerCase();
      let found = 0;
      for (const d of atlas.domains) {
        if (d.lower.startsWith(pdb)) { matched.add(d.index); found++; }
      }
      if (!found) unmatched.push(tok);
    } else {
      unmatched.push(tok);
    }
  }
  if (!matched.size) {
    status.hidden = false;
    status.textContent = "No matching CATH domains found for those IDs.";
    return;
  }
  state.showSimilar = false;
  state.group = null;
  map.setTerritory(null);
  state.batchSet = matched;
  updateFilterBanner();
  restyle();
  const idxs = [...matched];
  map.fit(idxs);
  status.hidden = false;
  status.textContent = "Matched " + fmt(matched.size) + " domain" + (matched.size === 1 ? "" : "s") +
    (unmatched.length ? " (" + unmatched.length + " not found: " + unmatched.slice(0, 3).join(", ") + ")" : ".");
  handleLasso(idxs.map(i => atlas.domains[i]));
}

function clearBatchQuery() {
  state.batchSet = null;
  byId("batch-input").value = "";
  byId("batch-status").hidden = true;
  clearLasso();
  updateFilterBanner();
  restyle();
  map.fit(null);
}

// ---------- Hover ----------

function showHover(domain, point, label) {
  const tooltip = byId("tooltip");
  tooltip.hidden = !domain && !label;
  map.canvas.title = "";

  const hoverCode = label && label.level !== "C" && label.code !== state.group ? label.code : null;
  if (hoverCode !== lastHoverGroup) {
    lastHoverGroup = hoverCode;
    if (hoverCode) map.setHoverTerritory(groupIndices(hoverCode), rgbHex(CLASS_RGB[Number(hoverCode[0])]));
    else map.setHoverTerritory(null);
  }

  if (tooltip.hidden) return;
  tooltip.replaceChildren();
  if (domain) {
    const sfSize = atlas.groupCounts.get(domain.code) || 1;
    tooltip.append(el("strong", domain.id), el("span", domain.code, "tip-code"),
      el("span", shorten(nameOf(domain.code) || "Unnamed superfamily", 56) + " · " + fmt(sfSize) + " in SF · " + domain.length + " aa", "tip-name"));
  } else {
    const level = label.level === "C" ? "Class" : label.level === "T" ? "Topology" : "Superfamily";
    tooltip.append(el("strong", label.code), el("span", level, "tip-code"),
      el("span", (CLEAN_NAMES[label.code] || nameOf(label.code) || "") + " · " + fmt(label.n) + " domains · click to filter", "tip-name"));
  }
  const box = byId("map-view").getBoundingClientRect();
  tooltip.style.left = Math.max(4, Math.min(box.width - tooltip.offsetWidth - 6, point.x + 14)) + "px";
  tooltip.style.top = Math.max(4, Math.min(box.height - tooltip.offsetHeight - 6, point.y + 14)) + "px";
}

// ---------- Data access (server or static build) ----------

async function fetchShardJSON(shardId, signal) {
  // Prefer compact .json.gz shards (4.5x smaller for GitHub Pages) using native DecompressionStream.
  if (typeof DecompressionStream === "function") {
    const gzRes = await fetch("./data/neighbors/" + shardId + ".json.gz", {signal});
    if (gzRes.ok && gzRes.body) {
      const ds = new DecompressionStream("gzip");
      const text = await new Response(gzRes.body.pipeThrough(ds)).text();
      return JSON.parse(text);
    }
  }
  return getJSON("./data/neighbors/" + shardId + ".json", signal);
}

async function fetchDomainDetail(domain, signal) {
  if (!state.staticMode) {
    return getJSON("/api/domain/" + encodeURIComponent(domain.id), signal);
  }
  const shardId = (domain.index & 255).toString(16).padStart(2, "0");
  if (!shardCache.has(shardId)) {
    const shard = await fetchShardJSON(shardId, signal);
    shardCache.set(shardId, shard);
  }
  const entry = shardCache.get(shardId)[domain.id];
  if (!entry) throw new Error("Domain missing from shard");
  return entry;
}

function structureURL(id) {
  return state.staticMode ? CATH_API_PDB(id) : "/api/structure/" + encodeURIComponent(id);
}

// ---------- Lasso selection & TSV export ----------

function handleLasso(picked) {
  state.lassoDomains = picked;
  const bar = byId("lasso-bar");
  if (!picked.length) {
    bar.hidden = true;
    map.clearLasso();
    return;
  }
  bar.hidden = false;
  byId("lasso-count").textContent = fmt(picked.length) + " domain" + (picked.length === 1 ? "" : "s") + " selected";
  const sfCounts = new Map();
  for (const d of picked) sfCounts.set(d.code, (sfCounts.get(d.code) || 0) + 1);
  const top = [...sfCounts.entries()].sort((a, b) => b[1] - a[1]).slice(0, 5);
  const summary = byId("lasso-summary");
  summary.replaceChildren();
  for (const [code, count] of top) {
    const row = el("div", "", "lasso-row");
    const pct = Math.round(100 * count / picked.length);
    row.append(el("code", code), el("span", CLEAN_NAMES[code] || nameOf(code) || "Unnamed"), el("small", fmt(count) + " (" + pct + "%)"));
    summary.append(row);
  }
  if (sfCounts.size > 5) {
    summary.append(el("div", "+ " + fmt(sfCounts.size - 5) + " more superfamilies", "section-note"));
  }
}

function exportLassoTSV() {
  if (!state.lassoDomains.length) return;
  const lines = ["domain_id\tcath_code\tsuperfamily_name\tsf_size\tlength_aa\tx\ty"];
  for (const d of state.lassoDomains) {
    const name = (nameOf(d.code) || "").replace(/\t/g, " ");
    const sfSize = atlas.groupCounts.get(d.code) || 1;
    lines.push([d.id, d.code, name, sfSize, d.length, d.x.toFixed(5), d.y.toFixed(5)].join("\t"));
  }
  const blob = new Blob([lines.join("\n") + "\n"], {type: "text/tab-separated-values;charset=utf-8"});
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = "contrasted-selection-" + state.lassoDomains.length + "-domains.tsv";
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function clearLasso() {
  state.lassoDomains = [];
  byId("lasso-bar").hidden = true;
  map.clearLasso();
}

// ---------- Side-by-side Domain Comparison ----------

async function openCompare(domainA, domainB, knownCosine = null) {
  if (!domainA || !domainB) return;
  compareRequest?.abort();
  compareRequest = new AbortController();
  const {signal} = compareRequest;
  state.compareTarget = domainB;
  writeURL();

  const dialog = byId("compare-dialog");
  byId("cmp-a-id").textContent = domainA.id;
  byId("cmp-a-len").textContent = fmt(domainA.length) + " aa";
  byId("cmp-a-name").textContent = nameOf(domainA.code) || "Unnamed superfamily";
  byId("cmp-a-code").textContent = domainA.code;
  byId("cmp-a-range").textContent = "";

  byId("cmp-b-id").textContent = domainB.id;
  byId("cmp-b-len").textContent = fmt(domainB.length) + " aa";
  byId("cmp-b-name").textContent = nameOf(domainB.code) || "Unnamed superfamily";
  byId("cmp-b-code").textContent = domainB.code;
  byId("cmp-b-range").textContent = "";

  byId("cmp-th-a").textContent = domainA.id;
  byId("cmp-th-b").textContent = domainB.id;

  const rel = relation(domainA.code, domainB.code);
  const sharedTag = byId("compare-shared-tag");
  sharedTag.className = "tag tag-" + rel;
  sharedTag.textContent = rel === "none" ? "Different class" : RELATION_TITLE[rel];

  const tbody = byId("cmp-lineage-body");
  tbody.replaceChildren();
  LEVELS.forEach((lvl, depth) => {
    const ca = prefix(domainA.code, depth + 1);
    const cb = prefix(domainB.code, depth + 1);
    const same = ca === cb;
    const tr = el("tr", "", same ? "same" : "");
    const tdA = el("td");
    tdA.append(el("code", ca), document.createTextNode(shorten(CLEAN_NAMES[ca] || nameOf(ca) || "—", 32)));
    const tdB = el("td");
    tdB.append(el("code", cb), document.createTextNode(shorten(CLEAN_NAMES[cb] || nameOf(cb) || "—", 32)));
    tr.append(el("td", lvl), tdA, tdB, el("td", same ? "✓" : "—"));
    tbody.append(tr);
  });

  byId("compare-cosine").textContent = knownCosine != null ? knownCosine.toFixed(4) : "…";
  map.setComparePair(domainA, domainB, knownCosine);
  if (!dialog.open) dialog.showModal();

  if (knownCosine == null && !state.staticMode) {
    getJSON("/api/compare/" + encodeURIComponent(domainA.id) + "/" + encodeURIComponent(domainB.id), signal)
      .then(res => {
        if (signal.aborted) return;
        byId("compare-cosine").textContent = res.cosine.toFixed(4);
        map.setComparePair(domainA, domainB, res.cosine);
      })
      .catch(() => { if (!signal.aborted) byId("compare-cosine").textContent = "n/a"; });
  } else if (knownCosine == null && state.staticMode) {
    byId("compare-cosine").textContent = "static";
  }

  cmpStructureA.show(structureURL(domainA.id), signal)
    .then(info => { if (!signal.aborted && info?.range) byId("cmp-a-range").textContent = info.range; })
    .catch(() => { if (!signal.aborted) cmpStructureA.setStatus("Structure unavailable"); });
  cmpStructureB.show(structureURL(domainB.id), signal)
    .then(info => { if (!signal.aborted && info?.range) byId("cmp-b-range").textContent = info.range; })
    .catch(() => { if (!signal.aborted) cmpStructureB.setStatus("Structure unavailable"); });
}

byId("compare-dialog").addEventListener("close", () => {
  compareRequest?.abort();
  state.compareTarget = null;
  map?.setComparePair(null, null, null);
  writeURL();
});

// ---------- Biological & Functional Annotations ----------

async function fetchAnnotations(domain, signal) {
  if (annotCache.has(domain.id)) return annotCache.get(domain.id);
  let data = null;
  if (!state.staticMode) {
    data = await getJSON("/api/annotations/" + encodeURIComponent(domain.id), signal);
  } else {
    const pdb = domain.id.slice(0, 4).toUpperCase();
    const chain = domain.id[4];
    const entry = await getJSON("https://data.rcsb.org/rest/v1/core/entry/" + pdb, signal);
    let entityId = "1";
    try {
      const inst = await getJSON("https://data.rcsb.org/rest/v1/core/polymer_entity_instance/" + pdb + "/" + chain, signal);
      entityId = String(inst?.rcsb_polymer_entity_instance_container_identifiers?.entity_id || "1");
    } catch {}
    let entity = {};
    try {
      entity = await getJSON("https://data.rcsb.org/rest/v1/core/polymer_entity/" + pdb + "/" + entityId, signal);
    } catch {}
    const poly = entity.rcsb_polymer_entity || {};
    const orgs = entity.rcsb_entity_source_organism || [];
    const rawAnnots = entity.rcsb_polymer_entity_annotation || [];
    const dedup = (kind, limit) => {
      const seen = new Set(), out = [];
      for (const a of rawAnnots) {
        if (a.type === kind && a.annotation_id && !seen.has(a.annotation_id)) {
          seen.add(a.annotation_id);
          out.push({id: a.annotation_id, name: a.name || a.annotation_id});
          if (out.length >= limit) break;
        }
      }
      return out;
    };
    const res = entry?.rcsb_entry_info?.resolution_combined?.[0];
    data = {
      protein: poly.pdbx_description || entry?.struct?.title || null,
      organism: orgs.find(o => o.ncbi_scientific_name)?.ncbi_scientific_name || null,
      gene: orgs.flatMap(o => o.rcsb_gene_name || []).find(g => g.value)?.value || null,
      ec: poly.pdbx_ec || null,
      uniprot: entity?.rcsb_polymer_entity_container_identifiers?.uniprot_ids?.[0] || null,
      method: entry?.exptl?.[0]?.method || null,
      resolution: res != null ? Number(res.toFixed(2)) : null,
      pfam: dedup("Pfam", 4),
      go: dedup("GO", 6),
    };
  }
  annotCache.set(domain.id, data);
  return data;
}

function buildOctagonSVG(activeMap) {
  const ns = "http://www.w3.org/2000/svg";
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("viewBox", "0 0 100 100");
  svg.setAttribute("class", "go-oct-svg");
  svg.setAttribute("aria-label", "8-category GO molecular function octagon");
  const cx = 50, cy = 50, rOut = 44, rIn = 30;
  // 8 sides starting from left (1=Binding) going clockwise, matching Orengo's Protein Chart legend
  const startDeg = 157.5;
  GO_OCTAGON.forEach((cat, idx) => {
    const a0 = (startDeg + idx * 45) * Math.PI / 180;
    const a1 = (startDeg + (idx + 1) * 45) * Math.PI / 180;
    const pts = [
      [cx + rOut * Math.cos(a0), cy + rOut * Math.sin(a0)],
      [cx + rOut * Math.cos(a1), cy + rOut * Math.sin(a1)],
      [cx + rIn * Math.cos(a1), cy + rIn * Math.sin(a1)],
      [cx + rIn * Math.cos(a0), cy + rIn * Math.sin(a0)],
    ].map(([x, y]) => x.toFixed(1) + "," + y.toFixed(1)).join(" ");
    const poly = document.createElementNS(ns, "polygon");
    const hits = activeMap.get(cat.id) || [];
    poly.setAttribute("points", pts);
    poly.setAttribute("fill", hits.length ? cat.color : "var(--elevated)");
    poly.setAttribute("stroke", "var(--line-strong)");
    poly.setAttribute("stroke-width", "1");
    const title = document.createElementNS(ns, "title");
    title.textContent = `${cat.id}. ${cat.name}` + (hits.length ? ": " + hits.join("; ") : " (none annotated)");
    poly.append(title);
    svg.append(poly);
  });
  const txt = document.createElementNS(ns, "text");
  txt.setAttribute("x", "50");
  txt.setAttribute("y", "53");
  txt.setAttribute("text-anchor", "middle");
  txt.setAttribute("font-size", "11");
  txt.setAttribute("font-weight", "700");
  txt.setAttribute("fill", "var(--muted)");
  txt.textContent = "GO";
  svg.append(txt);
  return svg;
}

function renderAnnotations(data) {
  const section = byId("annot-section");
  const card = byId("annot-card");
  card.replaceChildren();
  if (!data || (!data.protein && !data.ec && !data.uniprot && !(data.pfam?.length) && !(data.go?.length))) {
    section.hidden = true;
    return;
  }
  section.hidden = false;

  const topRow = el("div", "", "annot-top-row");
  const titleWrap = el("div");
  if (data.protein) titleWrap.append(el("div", data.protein, "annot-title"));
  if (data.organism || data.gene) {
    const sub = el("div", "", "annot-sub");
    if (data.organism) sub.append(el("em", data.organism));
    if (data.organism && data.gene) sub.append(document.createTextNode(" · "));
    if (data.gene) sub.append(el("span", "gene " + data.gene));
    titleWrap.append(sub);
  }
  topRow.append(titleWrap);

  // Orengo E · A · B taxonomic superkingdom badge
  const sk = data.superkingdom;
  const eab = el("div", "", "eab-badge");
  eab.title = "Taxonomic superkingdom: E = Eukaryota, A = Archaea, B = Bacteria";
  for (const [letter, full] of [["E", "Eukaryota"], ["A", "Archaea"], ["B", "Bacteria"]]) {
    const s = el("span", letter, sk === letter ? "on" : "");
    s.title = full + (sk === letter ? " (present)" : "");
    eab.append(s);
  }
  topRow.append(eab);
  card.append(topRow);

  const badges = el("div", "", "annot-badges");
  if (data.ec) badges.append(el("span", "EC " + data.ec, "annot-badge ec"));
  if (data.uniprot) {
    const a = el("a", "UniProt " + data.uniprot, "annot-badge");
    a.href = "https://www.uniprot.org/uniprotkb/" + encodeURIComponent(data.uniprot);
    a.target = "_blank";
    a.rel = "noopener noreferrer";
    badges.append(a);
  }
  if (data.method || data.resolution != null) {
    const m = (data.method || "").replace("X-RAY DIFFRACTION", "X-Ray").replace("ELECTRON MICROSCOPY", "Cryo-EM").replace("SOLUTION NMR", "NMR");
    const txt = [m, data.resolution != null ? data.resolution.toFixed(2) + " Å" : ""].filter(Boolean).join(" · ");
    if (txt) badges.append(el("span", txt, "annot-badge"));
  }
  if (badges.childElementCount) card.append(badges);

  if (data.pfam?.length) {
    card.append(el("div", "Pfam", "annot-group-label"));
    const pills = el("div", "", "annot-pills");
    for (const pf of data.pfam) {
      const a = el("a", pf.id + " · " + shorten(pf.name, 34), "annot-pill");
      a.href = "https://www.ebi.ac.uk/interpro/entry/pfam/" + encodeURIComponent(pf.id);
      a.target = "_blank";
      a.rel = "noopener noreferrer";
      a.title = pf.id + ": " + pf.name;
      pills.append(a);
    }
    card.append(pills);
  }

  // Orengo 8-category GO Molecular Function Octagon
  if (data.go?.length || data.ec) {
    const activeMap = new Map();
    for (const cat of GO_OCTAGON) activeMap.set(cat.id, []);
    if (data.ec) activeMap.get(3).push("EC " + data.ec);
    for (const g of (data.go || [])) {
      for (const cat of GO_OCTAGON) {
        if (cat.rx.test(g.name)) activeMap.get(cat.id).push(g.name);
      }
    }
    const octWrap = el("div", "", "go-oct-wrap");
    octWrap.append(buildOctagonSVG(activeMap));
    const leg = el("div", "", "go-oct-legend");
    for (const cat of GO_OCTAGON) {
      const hits = activeMap.get(cat.id);
      const item = el("div", "", "go-oct-item" + (hits.length ? " active" : ""));
      const sw = el("i");
      sw.style.background = hits.length ? cat.color : "var(--line-strong)";
      item.append(sw, el("span", cat.id + " " + cat.name));
      item.title = hits.length ? hits.join("; ") : "No annotated GO terms in this category";
      leg.append(item);
    }
    octWrap.append(leg);
    card.append(octWrap);
  }
}

// ---------- Sequence Viewer (selectable 10-aa blocks + Copy FASTA) ----------

function renderSequence(seq) {
  state.sequence = seq || "";
  const grid = byId("seq-grid");
  grid.replaceChildren();
  byId("seq-count").textContent = seq ? "Residues " + fmt(seq.length) : "";
  if (!seq) {
    grid.append(el("span", "Sequence unavailable", "section-note"));
    return;
  }
  for (let start = 0; start < seq.length; start += 10) {
    const end = Math.min(start + 10, seq.length);
    const chunk = el("div", "", "seq-chunk");
    chunk.append(el("small", String(start + 1)), el("code", seq.slice(start, end)));
    grid.append(chunk);
  }
}

// ---------- Inspector ----------

function tag(level) {
  const node = el("span", level === "none" ? "—" : level, "tag tag-" + level);
  node.title = RELATION_TITLE[level];
  return node;
}

function renderLineage(domain) {
  const list = byId("lineage");
  list.replaceChildren();
  LEVELS.forEach((level, depth) => {
    const code = prefix(domain.code, depth + 1);
    const count = atlas.groupCounts.get(code) || 0;
    const button = el("button");
    button.type = "button";
    button.title = "Show " + LEVEL_NAMES[level].toLowerCase() + " " + code + " (" + fmt(count) + " domains) on the map";
    button.append(
      el("span", level, "lvl"),
      el("code", code),
      el("span", CLEAN_NAMES[code] || nameOf(code) || "—"),
      el("span", fmt(count), "lineage-count"),
    );
    button.addEventListener("click", () => setGroup(code));
    const item = el("li");
    item.append(button);
    list.append(item);
  });
}

function buildDomainRows(container, items) {
  container.replaceChildren();
  if (!items.length) {
    container.append(el("p", "No hits within the top-300 128-D search window.", "section-note"));
    return;
  }
  for (const {domain, score, relation: rel} of items) {
    const wrap = el("div", "", "row-wrap");
    const row = el("button", "", "row");
    row.type = "button";
    const sfSize = atlas.groupCounts.get(domain.code) || 1;
    row.title = domain.code + " · " + (nameOf(domain.code) || "") + " (" + fmt(sfSize) + " in SF)";
    const bar = el("i", "", "cos-bar");
    bar.style.width = Math.max(0, Math.min(100, score * 100)) + "%";
    const dot = el("i", "", "dot");
    dot.style.background = rgbHex(CLASS_RGB[domain.classId]);
    row.append(bar, dot, el("strong", domain.id), el("span", CLEAN_NAMES[domain.code] || nameOf(domain.code) || domain.code, "row-name"),
      tag(rel), el("span", score.toFixed(3), "score"));
    row.addEventListener("click", () => selectDomain(domain, true));
    row.addEventListener("pointerenter", () => map.setHighlight(domain));
    row.addEventListener("pointerleave", () => map.setHighlight(null));

    const cmpBtn = el("button", "⇄", "compare-btn");
    cmpBtn.type = "button";
    cmpBtn.title = "Compare " + state.domain.id + " and " + domain.id + " side by side";
    cmpBtn.setAttribute("aria-label", "Compare with " + domain.id);
    cmpBtn.addEventListener("click", () => openCompare(state.domain, domain, score));

    wrap.append(row, cmpBtn);
    container.append(wrap);
  }
}

function renderNeighbors(neighbors, crossNeighbors, sfMembers) {
  state.allNeighbors = neighbors.map(([id, score]) => {
    const domain = atlas.ids.get(id);
    return {domain, score, relation: relation(state.domain.code, domain.code)};
  });
  state.neighbors = state.allNeighbors.slice(0, TOP_NN);
  state.crossNeighbors = (crossNeighbors || []).map(([id, score]) => {
    const domain = atlas.ids.get(id);
    return {domain, score, relation: relation(state.domain.code, domain.code)};
  });
  buildDomainRows(byId("neighbors"), state.neighbors);
  buildDomainRows(byId("cross-neighbors"), state.crossNeighbors);

  const note = byId("small-sf-note");
  if (sfMembers != null && sfMembers <= TOP_NN) {
    note.hidden = state.simTab !== "nearest";
    if (sfMembers === 1) {
      note.textContent = "Singleton superfamily (1 domain) — all " + TOP_NN + " nearest neighbours are from other superfamilies.";
    } else {
      const otherMembers = sfMembers - 1;
      const minCross = TOP_NN - otherMembers;
      note.textContent = "Small superfamily (" + fmt(sfMembers) + " domains; " + otherMembers + " other member" +
        (otherMembers === 1 ? "" : "s") + ") — at least " + minCross + " of the " + TOP_NN +
        " nearest neighbours are necessarily from other superfamilies.";
    }
  } else {
    note.hidden = true;
  }
  syncMapLinks();
}

function syncMapLinks() {
  if (state.simTab === "cross" && state.crossNeighbors.length) {
    map.setLinks(state.crossNeighbors);
  } else {
    map.setLinks(state.neighbors);
  }
}

function renderSuperfamilies(rows) {
  const list = byId("superfamilies");
  list.replaceChildren();
  for (const [code, score] of rows) {
    const sfSize = atlas.groupCounts.get(code) || 0;
    const row = el("button", "", "row sf");
    row.type = "button";
    row.title = "Show superfamily " + code + " (" + fmt(sfSize) + " domains) on the map";
    const bar = el("i", "", "cos-bar");
    bar.style.width = Math.max(0, Math.min(100, score * 100)) + "%";
    const dot = el("i", "", "dot");
    dot.style.background = rgbHex(CLASS_RGB[Number(code[0])]);
    row.append(bar, dot, el("strong", code), el("span", nameOf(code) || "—", "row-name"),
      el("span", "n=" + fmt(sfSize), "sf-size"),
      tag(relation(state.domain.code, code)), el("span", score.toFixed(3), "score"));
    row.addEventListener("click", () => setGroup(code));
    list.append(row);
  }
}

function setSimTab(tab) {
  state.simTab = tab;
  document.querySelectorAll(".sim-tab").forEach(btn => {
    btn.setAttribute("aria-selected", String(btn.dataset.tab === tab));
  });
  byId("neighbors").hidden = tab !== "nearest";
  byId("cross-neighbors").hidden = tab !== "cross";
  byId("superfamilies").hidden = tab !== "sf";
  const sfSize = state.domain ? (atlas.groupCounts.get(state.domain.code) || 0) : 999;
  byId("small-sf-note").hidden = !(tab === "nearest" && sfSize <= TOP_NN);
  byId("sim-note").textContent =
    tab === "nearest" ? "Exact cosine similarity in 128-D. Click a row to inspect, or ⇄ to compare side by side."
    : tab === "cross" ? "Nearest domains in *other* CATH superfamilies (exact 128-D cosine). Click ⇄ to inspect structural analogies."
    : "Closest other-superfamily centroids in 128-D (n = superfamily size). Click a row to filter.";
  syncMapLinks();
}

function deselectDomain() {
  if (!state.domain) return;
  request?.abort();
  state.domain = null;
  state.allNeighbors = [];
  state.neighbors = [];
  state.crossNeighbors = [];
  if (state.showSimilar) {
    state.showSimilar = false;
    byId("toggle-similar").setAttribute("aria-pressed", "false");
    byId("toggle-similar").textContent = "Show Similar";
    updateFilterBanner();
    restyle();
  }
  map.select(null, false);
  map.setLinks([]);
  byId("inspection").hidden = true;
  byId("inspection-empty").hidden = false;
  byId("annot-section").hidden = true;
  writeURL();
}

async function selectDomain(domain, focus, keepSimilar = false) {
  if (!domain) return;
  // Open inspector automatically if collapsed
  if (byId("inspector-panel").hidden) {
    byId("inspector-panel").hidden = false;
    byId("toggle-right").setAttribute("aria-pressed", "true");
  }
  if (!keepSimilar && state.showSimilar) {
    state.showSimilar = false;
    byId("toggle-similar").setAttribute("aria-pressed", "false");
    byId("toggle-similar").textContent = "Show Similar";
    updateFilterBanner();
    restyle();
  }
  if (focus && !(state.classes.has(domain.classId) && matchesGroup(domain.code, state.group))) {
    state.classes.add(domain.classId);
    if (!matchesGroup(domain.code, state.group)) setGroup(null, false);
    else restyle();
  }
  map.select(domain, focus);
  if (state.domain === domain) return;
  state.domain = domain;
  writeURL();
  request?.abort();
  request = new AbortController();
  const {signal} = request;

  byId("inspection-empty").hidden = true;
  byId("group-inspection").hidden = true;
  byId("inspection").hidden = false;
  state.allNeighbors = [];
  state.neighbors = [];
  state.crossNeighbors = [];
  byId("toggle-similar").disabled = true;
  renderDomainId(byId("domain-id"), domain.id);
  byId("domain-name").textContent = nameOf(domain.code) || "Unnamed superfamily " + domain.code;
  byId("cath-link").href = "https://www.cathdb.info/version/v4_4_0/domain/" + encodeURIComponent(domain.id);
  byId("pdb-link").href = "https://www.rcsb.org/structure/" + domain.id.slice(0, 4).toUpperCase();
  const sfSize = atlas.groupCounts.get(domain.code) || 1;
  byId("fact-length").textContent = fmt(domain.length) + " aa";
  byId("fact-members").textContent = fmt(sfSize);
  byId("fact-typicality").textContent = "…";
  byId("typ-fill").style.width = "0%";
  byId("annot-section").hidden = true;
  byId("small-sf-note").hidden = true;
  renderLineage(domain);
  renderSequence("");
  byId("neighbors").replaceChildren(el("p", "Searching 128-D neighbours…", "section-note"));
  byId("cross-neighbors").replaceChildren();
  byId("superfamilies").replaceChildren();
  map.setLinks([]);
  byId("domain-range").textContent = "";

  structure.show(structureURL(domain.id), signal)
    .then(info => {
      if (!signal.aborted && info) {
        const parts = [info.range, info.ss ? info.ss.label : ""].filter(Boolean);
        byId("domain-range").textContent = parts.join(" · ");
      }
    })
    .catch(() => { if (!signal.aborted) structure.setStatus("Structure unavailable from CATH"); });
  fetchAnnotations(domain, signal)
    .then(annot => { if (!signal.aborted) renderAnnotations(annot); })
    .catch(() => { if (!signal.aborted) byId("annot-section").hidden = true; });
  try {
    const detail = await fetchDomainDetail(domain, signal);
    if (signal.aborted) return;
    renderSequence(detail.sequence);
    renderNeighbors(detail.neighbors, detail.crossNeighbors, detail.members);
    renderSuperfamilies(detail.superfamilies);
    byId("toggle-similar").disabled = false;
    const fact = byId("fact-typicality");
    fact.replaceChildren(document.createTextNode(detail.typicality.toFixed(2) + " "),
      el("small", "p" + Math.round(100 * detail.typicalityRank)));
    byId("typ-fill").style.width = Math.max(2, Math.min(100, detail.typicality * 100)) + "%";
    if (keepSimilar) setShowSimilar(true, true);
  } catch (error) {
    if (signal.aborted) return;
    byId("neighbors").replaceChildren(el("p", "Neighbours could not be loaded.", "section-note"));
  }
}

// ---------- Search ----------

function setActive(index) {
  state.active = index;
  const options = [...results.querySelectorAll('[role="option"]')];
  options.forEach((option, i) => option.setAttribute("aria-selected", String(i === index)));
  if (options[index]) {
    search.setAttribute("aria-activedescendant", options[index].id);
    options[index].scrollIntoView({block: "nearest"});
  } else search.removeAttribute("aria-activedescendant");
}

function closeSearch() {
  results.hidden = true;
  search.setAttribute("aria-expanded", "false");
  setActive(-1);
}

function chooseResult(item) {
  search.value = "";
  closeSearch();
  search.blur();
  if (item.domain) selectDomain(item.domain, true);
  else setGroup(item.code);
}

function searchResults() {
  const raw = search.value.trim();
  const query = raw.toLowerCase();
  results.replaceChildren();
  state.results = [];
  if (!query || !atlas) {
    closeSearch();
    return;
  }
  const domains = [];
  const exact = atlas.ids.get(raw) || atlas.lowerIds.get(query);
  if (exact) domains.push(exact);
  if (/^[0-9][a-z0-9]{0,6}$/.test(query) && !/^\d(\.\d*)*$/.test(query)) {
    for (const d of atlas.domains) {
      if (domains.length >= 5) break;
      if (d !== exact && d.lower.startsWith(query)) domains.push(d);
    }
  }
  const words = query.split(/\s+/);
  const groups = atlas.groupList.filter(g => g.code.startsWith(query) || words.every(w => g.lower.includes(w)));
  const score = g => (g.code === query ? 0 : g.code.startsWith(query) ? 1 : g.lower.startsWith(query) ? 2 : 3);
  groups.sort((a, b) => score(a) - score(b) || b.count - a.count);
  const section = text => results.append(el("div", text, "result-kind"));
  const add = (item, key, label, count) => {
    const option = el("button", "", "result");
    option.type = "button";
    option.id = "option-" + state.results.length;
    option.tabIndex = -1;
    option.setAttribute("role", "option");
    option.append(el("strong", key), el("span", label), el("small", count));
    option.addEventListener("pointerdown", event => event.preventDefault());
    option.addEventListener("click", () => chooseResult(item));
    state.results.push(item);
    results.append(option);
  };
  if (domains.length) section("Domains");
  for (const d of domains) add({domain: d}, d.id, nameOf(d.code) || d.code, d.code);
  if (groups.length) section("CATH groups");
  for (const g of groups.slice(0, 10 - domains.length)) {
    add(g, g.code, (CLEAN_NAMES[g.code] || nameOf(g.code) || "—"), LEVEL_NAMES[g.level].split(" ").at(-1) + " · " + fmt(g.count));
  }
  if (!state.results.length) results.append(el("p", "No matching domains or CATH groups.", "result-empty"));
  setActive(state.results.length ? 0 : -1);
  results.hidden = false;
  search.setAttribute("aria-expanded", "true");
}

search.addEventListener("input", searchResults);
search.addEventListener("focus", searchResults);
search.addEventListener("keydown", event => {
  if (event.key === "Escape") {
    closeSearch();
    search.blur();
    return;
  }
  if (results.hidden || !state.results.length) return;
  if (event.key === "ArrowDown" || event.key === "ArrowUp") {
    event.preventDefault();
    const count = state.results.length;
    setActive((Math.max(0, state.active) + (event.key === "ArrowDown" ? 1 : -1) + count) % count);
  } else if (event.key === "Enter") {
    event.preventDefault();
    chooseResult(state.results[Math.max(0, state.active)]);
  }
});

// ---------- Theme, Panels & Wiring ----------

function setTheme(dark) {
  state.dark = dark;
  document.documentElement.setAttribute("data-theme", dark ? "dark" : "light");
  byId("toggle-theme").textContent = dark ? "☀" : "☾";
  structure.setTheme(dark);
  grpStructure.setTheme(dark);
  cmpStructureA.setTheme(dark);
  cmpStructureB.setTheme(dark);
  try { localStorage.setItem("contrasted-theme", dark ? "dark" : "light"); } catch {}
}

byId("toggle-theme").addEventListener("click", () => setTheme(!state.dark));
byId("toggle-left").addEventListener("click", event => {
  const drawer = byId("explorer-drawer");
  const open = drawer.hidden;
  drawer.hidden = !open;
  event.currentTarget.setAttribute("aria-pressed", String(open));
});
byId("toggle-right").addEventListener("click", event => {
  const panel = byId("inspector-panel");
  const open = panel.hidden;
  panel.hidden = !open;
  event.currentTarget.setAttribute("aria-pressed", String(open));
});
async function copyText(text) {
  if (navigator.clipboard?.writeText) {
    try {
      await navigator.clipboard.writeText(text);
      return;
    } catch {
      // Fall through to execCommand fallback
    }
  }
  const ta = document.createElement("textarea");
  ta.value = text;
  ta.style.position = "fixed";
  ta.style.opacity = "0";
  document.body.append(ta);
  ta.select();
  try { document.execCommand("copy"); } catch {}
  ta.remove();
}

byId("share-link").addEventListener("click", async () => {
  await copyText(location.href);
  const btn = byId("share-link");
  const lbl = byId("share-label");
  btn.classList.add("copied");
  lbl.textContent = "Copied";
  setTimeout(() => { btn.classList.remove("copied"); lbl.textContent = "Share"; }, 1400);
});
byId("copy-fasta").addEventListener("click", async () => {
  if (!state.domain || !state.sequence) return;
  const fasta = ">" + state.domain.id + " " + state.domain.code + " " + (nameOf(state.domain.code) || "") + "\n" + state.sequence + "\n";
  await copyText(fasta);
  const btn = byId("copy-fasta");
  btn.textContent = "Copied";
  setTimeout(() => { btn.textContent = "Copy FASTA"; }, 1200);
});

byId("close-domain").addEventListener("click", deselectDomain);
byId("close-group").addEventListener("click", () => setGroup(null));
byId("chart-open").addEventListener("click", () => {
  if (!atlas) return;
  renderFoldChart("all");
  document.querySelectorAll(".chart-tab").forEach(b => b.setAttribute("aria-selected", String(b.dataset.class === "all")));
  byId("chart-dialog").showModal();
});
document.querySelectorAll(".chart-tab").forEach(btn => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".chart-tab").forEach(b => b.setAttribute("aria-selected", String(b === btn)));
    renderFoldChart(btn.dataset.class);
  });
});
byId("toggle-similar").addEventListener("click", () => setShowSimilar(!state.showSimilar, true));
document.querySelectorAll(".sim-tab").forEach(btn => {
  btn.addEventListener("click", () => setSimTab(btn.dataset.tab));
});
byId("batch-apply").addEventListener("click", applyBatchQuery);
byId("batch-clear").addEventListener("click", clearBatchQuery);
document.querySelectorAll(".explorer-preset").forEach(btn => {
  btn.addEventListener("click", () => {
    state.mode = byId("color-mode").value = btn.dataset.mode;
    restyle();
    writeURL();
  });
});

document.addEventListener("pointerdown", event => {
  if (!event.target.closest(".search")) closeSearch();
});
document.addEventListener("keydown", event => {
  if (event.target.closest("input, select, textarea") || byId("about").open || byId("compare-dialog").open || byId("chart-dialog").open) return;
  if (event.key === "/") {
    event.preventDefault();
    search.focus();
  } else if (event.key === "Escape") {
    if (state.showSimilar) setShowSimilar(false, false);
    else if (state.batchSet) clearBatchQuery();
    else if (state.lassoDomains.length) clearLasso();
    else if (map?.lassoMode) byId("toggle-lasso").click();
    else if (state.group) setGroup(null);
    else if (state.domain) deselectDomain();
  } else if (event.key.toLowerCase() === "l") byId("toggle-labels").click();
  else if (event.key.toLowerCase() === "t") byId("toggle-territories").click();
  else if (event.key.toLowerCase() === "s") byId("toggle-lasso").click();
  else if (event.key.toLowerCase() === "q") byId("toggle-left").click();
  else if (event.key.toLowerCase() === "f") byId("chart-open").click();
  else if (event.key === "]") byId("toggle-right").click();
});

byId("about-open").addEventListener("click", () => byId("about").showModal());
byId("zoom-in").addEventListener("click", () => map?.zoom(1.6));
byId("zoom-out").addEventListener("click", () => map?.zoom(1 / 1.6));
byId("zoom-fit").addEventListener("click", () => map?.fit(state.group ? groupIndices(state.group) : null));
byId("clear-filter").addEventListener("click", () => {
  if (state.showSimilar) setShowSimilar(false, false);
  else if (state.batchSet) {
    state.batchSet = null;
    byId("batch-status").hidden = true;
    clearLasso();
    updateFilterBanner();
    restyle();
    map.fit(null);
  } else setGroup(null);
});
byId("center-domain").addEventListener("click", () => state.domain && map.select(state.domain, true));
byId("show-links").addEventListener("change", event => { map.showLinks = event.target.checked; map.schedule(); });
byId("toggle-labels").addEventListener("click", event => {
  const button = event.currentTarget;
  map.showLabels = button.getAttribute("aria-pressed") !== "true";
  button.setAttribute("aria-pressed", String(map.showLabels));
  map.schedule();
});
byId("toggle-territories").addEventListener("click", event => {
  const button = event.currentTarget;
  map.showTerritories = button.getAttribute("aria-pressed") !== "true";
  button.setAttribute("aria-pressed", String(map.showTerritories));
  map.schedule();
});
byId("toggle-lasso").addEventListener("click", event => {
  const button = event.currentTarget;
  const on = button.getAttribute("aria-pressed") !== "true";
  button.setAttribute("aria-pressed", String(on));
  map.setLassoMode(on);
  byId("status-hint").textContent = on
    ? "Lasso active: drag to draw a selection · release to count & export · S or Esc to exit"
    : "Drag to pan · scroll to zoom · click domain or label · Q query · S lasso";
});
byId("lasso-export").addEventListener("click", exportLassoTSV);
byId("lasso-clear").addEventListener("click", clearLasso);

byId("color-mode").addEventListener("change", event => {
  state.mode = event.target.value;
  restyle();
  writeURL();
});
byId("export-png").addEventListener("click", () => {
  const link = document.createElement("a");
  const what = state.group ? " · " + state.group : "";
  link.href = map.exportPNG("ContrasTED · CATH v4.4 S100 · coloured by " + MODE_NAMES[state.mode] + what);
  link.download = "contrasted-atlas-" + state.mode + (state.group ? "-" + state.group : "") + ".png";
  link.click();
});

// ---------- Binary atlas loader ----------

function unpackBinaryDomains(meta, buffer) {
  const view = new DataView(buffer);
  const magic = String.fromCharCode(view.getUint8(0), view.getUint8(1), view.getUint8(2), view.getUint8(3));
  if (magic !== "CTV2") throw new Error("Unsupported binary atlas header");
  const n = view.getUint32(4, true);
  let off = 8;
  const qx = new Uint16Array(buffer, off, n); off += n * 2;
  const qy = new Uint16Array(buffer, off, n); off += n * 2;
  const qc = new Uint16Array(buffer, off, n); off += n * 2;
  const ql = new Uint16Array(buffer, off, n); off += n * 2;
  const qs = new Uint8Array(buffer, off, n);
  const idList = meta.ids.split("\n");
  if (idList.length !== n) throw new Error("Binary domain count mismatch");
  const domains = new Array(n);
  for (let i = 0; i < n; i++) {
    const code = meta.codes[qc[i]];
    domains[i] = {
      index: i,
      id: idList[i],
      lower: idList[i].toLowerCase(),
      x: qx[i] / 65535,
      y: qy[i] / 65535,
      code,
      classId: Number(code[0]),
      length: ql[i],
      split: qs[i],
      sfIndex: qc[i],
    };
  }
  return domains;
}

async function loadAtlasData() {
  const staticHint = document.querySelector('meta[name="atlas-mode"]')?.content === "static";
  if (!staticHint) {
    try {
      const [metaRes, binRes] = await Promise.all([fetch("/api/meta"), fetch("/api/atlas.bin")]);
      if (metaRes.ok && binRes.ok) {
        const [meta, buf] = await Promise.all([metaRes.json(), binRes.arrayBuffer()]);
        state.staticMode = false;
        return {meta, domains: unpackBinaryDomains(meta, buf)};
      }
    } catch {
      // Fall through to static mode
    }
  }
  const [metaRes, binRes] = await Promise.all([fetch("./data/meta.json"), fetch("./data/atlas.bin")]);
  if (!metaRes.ok || !binRes.ok) throw new Error("Could not load atlas data");
  const [meta, buf] = await Promise.all([metaRes.json(), binRes.arrayBuffer()]);
  state.staticMode = true;
  return {meta, domains: unpackBinaryDomains(meta, buf)};
}

async function init() {
  const {meta, domains} = await loadAtlasData();
  const groupCounts = new Map();
  const classCounts = {1: 0, 2: 0, 3: 0};
  const splitCounts = [0, 0, 0, 0];
  for (const d of domains) {
    for (let depth = 1; depth <= 4; depth++) {
      const p = prefix(d.code, depth);
      groupCounts.set(p, (groupCounts.get(p) || 0) + 1);
    }
    classCounts[d.classId]++;
    splitCounts[d.split]++;
  }
  const groupList = [...groupCounts].map(([code, count]) => ({
    code, count, level: LEVELS[code.split(".").length - 1],
    lower: (code + " " + (CLEAN_NAMES[code] || "") + " " + (meta.names[code] || "")).toLowerCase(),
  }));
  // Top 10 most populated topologies = Orengo "Superfolds"
  const superfolds = new Set(
    groupList.filter(g => g.level === "T").sort((a, b) => b.count - a.count).slice(0, 10).map(g => g.code)
  );
  // Precompute mean (SD) length per topology for the Periodic Table of Folds
  const topoSums = new Map();
  for (const d of domains) {
    const t = prefix(d.code, 3);
    let rec = topoSums.get(t);
    if (!rec) topoSums.set(t, rec = {sum: 0, sumSq: 0, n: 0});
    rec.sum += d.length;
    rec.sumSq += d.length * d.length;
    rec.n++;
  }
  const topoStats = new Map();
  for (const [t, rec] of topoSums) {
    const mean = rec.sum / rec.n;
    const sd = Math.sqrt(Math.max(0, rec.sumSq / rec.n - mean * mean));
    topoStats.set(t, {mean: Math.round(mean), sd: Math.round(sd)});
  }

  atlas = {
    domains,
    codes: meta.codes,
    names: meta.names,
    medoids: meta.medoids || {},
    superfolds,
    topoStats,
    ids: new Map(domains.map(d => [d.id, d])),
    lowerIds: new Map(domains.map(d => [d.lower, d])),
    groupCounts,
    classCounts,
    splitCounts,
    groupList,
  };
  const labels = meta.labels.map(([code, level, x, y, core, n]) => ({
    code, level, x, y, core, n,
    named: Boolean(CLEAN_NAMES[code] || meta.names[code]),
    text: labelName(code, meta.names[code]),
  }));
  const stage = byId("map-view");
  const panels = ["legend", "overview-button", "active-filter", "lasso-bar"].map(byId).concat(document.querySelector(".map-controls"));
  const obstacles = () => {
    const origin = stage.getBoundingClientRect();
    return panels.filter(node => node && !node.hidden && node.offsetParent).map(node => {
      const r = node.getBoundingClientRect();
      return {left: r.left - origin.left - 6, right: r.right - origin.left + 6, top: r.top - origin.top - 6, bottom: r.bottom - origin.top + 6};
    });
  };
  map = new DomainMap({
    canvas: byId("map"), overlay: byId("overlay"), overview: byId("overview"), domains, labels,
    callbacks: {
      hover: showHover,
      select: domain => selectDomain(domain, false),
      deselect: () => {
        if (state.domain) deselectDomain();
        else if (state.group) setGroup(null);
        else if (state.batchSet) clearBatchQuery();
      },
      compare: (a, b) => openCompare(a, b, null),
      label: label => setGroup(label.code),
      lasso: handleLasso,
      zoom: zoom => { byId("zoom-value").textContent = zoom.toFixed(1) + "×"; },
    },
  });
  map.obstacles = obstacles;
  byId("method-text").textContent = meta.method.charAt(0).toUpperCase() + meta.method.slice(1);
  byId("coverage").textContent = "The atlas holds " + fmt(meta.count) + " production ContrasTED embeddings: " +
    fmt(meta.classRosterCovered) + " of the " + fmt(meta.classRosterCount) + " CATH v4.4 S100 domains in classes 1–3.";
  byId("stat-domains").textContent = fmt(meta.count);
  byId("stat-sf").textContent = fmt(meta.codes.length);
  byId("stat-t").textContent = fmt(atlas.groupList.filter(g => g.level === "T").length);
  byId("stat-a").textContent = fmt(atlas.groupList.filter(g => g.level === "A").length);

  const landmarkCodes = ["3.20.20", "3.40.50", "2.60.40", "2.60.120", "1.10.510", "3.30.70", "2.30.30", "1.20.1070"];
  const chips = byId("start-chips");
  const explorerFolds = byId("explorer-folds");
  for (const code of landmarkCodes) {
    if (!groupCounts.has(code)) continue;
    const label = labelName(code, meta.names[code] || code);
    const color = rgbHex(CLASS_RGB[Number(code[0])]);

    const chip = el("button", "", "chip");
    chip.type = "button";
    const dot = el("i");
    dot.style.background = color;
    chip.append(dot, el("span", label), el("code", code));
    chip.addEventListener("click", () => setGroup(code));
    chips.append(chip);

    const row = el("button", "", "explorer-preset");
    row.type = "button";
    const sdot = el("i", "", "swatch-dot");
    sdot.style.background = color;
    row.append(sdot, el("span", label), el("small", fmt(groupCounts.get(code))));
    row.addEventListener("click", () => setGroup(code));
    explorerFolds.append(row);
  }

  const params = new URL(location.href).searchParams;
  try {
    const savedTheme = localStorage.getItem("contrasted-theme");
    if (savedTheme === "light") setTheme(false);
  } catch {}
  const mode = params.get("color");
  if (mode && MODE_NAMES[mode]) state.mode = byId("color-mode").value = mode;
  search.disabled = byId("color-mode").disabled = false;
  byId("map-loading").hidden = true;

  const group = params.get("group");
  if (group && groupCounts.has(group)) setGroup(group);
  else restyle();

  const lookupDomain = rawId => rawId ? (atlas.ids.get(rawId) || atlas.lowerIds.get(rawId.toLowerCase())) : null;
  const requested = lookupDomain(params.get("domain"));
  const wantSimilar = params.get("similar") === "1";
  if (requested) await selectDomain(requested, true, wantSimilar);

  const cmpParam = params.get("compare");
  if (cmpParam) {
    const [idA, idB] = cmpParam.split(",");
    const a = lookupDomain(idA), b = lookupDomain(idB);
    if (a && b) openCompare(a, b, null);
  }
}

init().catch(error => {
  byId("map-loading").textContent = "The atlas could not be loaded: " + error.message;
  byId("visible-count").textContent = "Atlas unavailable";
  console.error(error);
});
