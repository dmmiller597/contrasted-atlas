// Cartoon structure viewer built on the vendored 3Dmol.js with dark/light theme,
// N->C / Secondary-Structure (Orengo magenta-helix / yellow-strand) toggle, and subsequence highlighting.

export function segments(pdb) {
  const parts = [];
  let last = null;
  for (const line of pdb.split("\n")) {
    if (line.startsWith("ENDMDL")) break;
    if (!line.startsWith("ATOM  ") || line.slice(12, 16).trim() !== "CA") continue;
    const chain = line[21].trim() || "-";
    const residue = parseInt(line.slice(22, 26), 10);
    if (Number.isNaN(residue)) continue;
    if (last && last.chain === chain && residue - last.end <= 4 && residue >= last.end) last.end = residue;
    else parts.push(last = {chain, start: residue, end: residue});
  }
  const chains = [...new Set(parts.map(p => p.chain))];
  return chains.map(chain => "chain " + chain + " · " + parts.filter(p => p.chain === chain)
    .map(p => p.start === p.end ? p.start : p.start + "–" + p.end).join(", ")).join("; ");
}

// Compute compact secondary-structure summary (e.g. "8α · 8β", "HSHSHS…") from 3Dmol's assigned CA ss.
function computeSSSummary(cas) {
  if (!cas || !cas.length) return null;
  const runs = [];
  let hRes = 0, sRes = 0;
  for (const a of cas) {
    const code = a.ss === "h" ? "H" : a.ss === "s" ? "S" : null;
    if (code === "H") hRes++;
    else if (code === "S") sRes++;
    if (code && (!runs.length || runs.at(-1).code !== code)) {
      runs.push({code, len: 1});
    } else if (code) {
      runs.at(-1).len++;
    }
  }
  // Filter tiny 1-2 residue blips
  const significant = runs.filter(r => r.len >= 3);
  const nH = significant.filter(r => r.code === "H").length;
  const nS = significant.filter(r => r.code === "S").length;
  const raw = significant.map(r => r.code).join("");
  const compressed = raw.replace(/(H{2,}|S{2,})/g, m => m[0] + "(" + m.length + ")");
  const shortStr = compressed.length > 18 ? compressed.slice(0, 17) + "…" : compressed;
  const pctH = Math.round(100 * hRes / cas.length);
  const pctS = Math.round(100 * sRes / cas.length);
  return {
    helices: nH,
    strands: nS,
    pctH,
    pctS,
    topology: shortStr || "Coil",
    label: (nH || nS) ? `${nH}α · ${nS}β (${pctH}% H, ${pctS}% S)` : "Coil",
  };
}

export class StructureView {
  constructor(element, message, {spin, reset, ssToggle}, dark = true) {
    this.element = element;
    this.message = message;
    this.spinButton = spin;
    this.ssToggle = ssToggle || null;
    this.spinning = false;
    this.dark = dark;
    this.colorMode = "spectrum"; // "spectrum" (N->C) or "ss" (Orengo magenta helix / yellow strand)
    this.viewer = null;
    this.caResidues = [];
    this.residueCount = 0;
    this.activeHighlight = null;
    spin.addEventListener("click", () => this.setSpin(!this.spinning));
    reset.addEventListener("click", () => this.viewer?.zoomTo() && this.viewer.render());
    if (this.ssToggle) {
      this.ssToggle.addEventListener("click", () => {
        this.setColorMode(this.colorMode === "spectrum" ? "ss" : "spectrum");
      });
    }
  }

  bgColor() {
    return this.dark ? "#0f1218" : "#f4f6f2";
  }

  setTheme(dark) {
    this.dark = dark;
    if (this.viewer) {
      this.viewer.setBackgroundColor(this.bgColor());
      if (this.activeHighlight) this.highlightRange(this.activeHighlight[0], this.activeHighlight[1]);
      else {
        this.applyBaseStyle();
        this.viewer.render();
      }
    }
  }

  setColorMode(mode) {
    this.colorMode = mode === "ss" ? "ss" : "spectrum";
    const isSS = this.colorMode === "ss";
    if (this.ssToggle) {
      this.ssToggle.setAttribute("aria-pressed", String(isSS));
      this.ssToggle.textContent = isSS ? "SS" : "N→C";
      this.ssToggle.title = isSS
        ? "Coloured by secondary structure (magenta α-helix, gold β-strand). Click for N→C."
        : "Coloured N→C rainbow. Click for Orengo secondary-structure colouring (SS).";
      const key = this.ssToggle.parentElement?.querySelector(".structure-key");
      if (key) {
        key.classList.toggle("ss-mode", isSS);
        key.innerHTML = isSS
          ? '<span class="ss-swatch h"></span>α <span class="ss-swatch s"></span>β'
          : "<i></i>N → C";
      }
    }
    if (this.viewer && !this.activeHighlight) {
      this.applyBaseStyle();
      this.viewer.render();
    }
  }

  ensureViewer() {
    if (this.viewer) return this.viewer;
    if (!window.$3Dmol) throw new Error("3Dmol.js did not load");
    this.viewer = window.$3Dmol.createViewer(this.element, {
      backgroundColor: this.bgColor(),
      antialias: true,
      cartoonQuality: 10,
    });
    new ResizeObserver(() => { this.viewer.resize(); this.viewer.render(); }).observe(this.element);
    return this.viewer;
  }

  setStatus(text) {
    this.message.hidden = !text;
    this.message.textContent = text || "";
  }

  setSpin(on) {
    this.spinning = on;
    this.spinButton.setAttribute("aria-pressed", String(on));
    this.viewer?.spin(on ? "y" : false, .6);
  }

  applyBaseStyle() {
    if (!this.viewer) return;
    if (this.colorMode === "ss") {
      // Classic Orengo Protein Chart secondary-structure palette: magenta α-helices, gold β-strands, slate coils.
      const coil = this.dark ? "#8b97ab" : "#788580";
      this.viewer.setStyle({}, {cartoon: {color: coil, thickness: .34, opacity: 1}});
      this.viewer.setStyle({ss: "h"}, {cartoon: {color: "#d9468f", thickness: .38, opacity: 1}});
      this.viewer.setStyle({ss: "s"}, {cartoon: {color: "#e8c54a", thickness: .38, opacity: 1}});
    } else {
      this.viewer.setStyle({}, {cartoon: {color: "spectrum", thickness: .36, opacity: 1}});
      if (this.residueCount < 25) {
        this.viewer.addStyle({atom: "CA"}, {stick: {radius: .18, colorscheme: "spectrum"}});
      }
    }
    this.viewer.setStyle({hetflag: true}, {});
  }

  // Highlight ONLY the selected 0-based [start, end) subsequence in bright gold while fading the rest to neutral grey.
  highlightRange(start, end) {
    this.activeHighlight = (start != null && end != null) ? [start, end] : null;
    if (!this.viewer || !this.caResidues.length) return;
    if (!this.activeHighlight) {
      this.applyBaseStyle();
      this.viewer.render();
      return;
    }
    const slice = this.caResidues.slice(start, Math.min(end, this.caResidues.length));
    if (!slice.length) return;
    const byChain = new Map();
    for (const r of slice) {
      if (!byChain.has(r.chain)) byChain.set(r.chain, new Set());
      byChain.get(r.chain).add(r.resi);
    }
    const dimColor = this.dark ? "#596475" : "#b8c2be";
    this.viewer.setStyle({}, {cartoon: {color: dimColor, thickness: .26, opacity: 0.28}});
    for (const [chain, resiSet] of byChain) {
      const sel = chain ? {chain, resi: [...resiSet]} : {resi: [...resiSet]};
      this.viewer.setStyle(sel, {
        cartoon: {color: "#ffd166", thickness: .54, opacity: 1},
        stick: {color: "#ffd166", radius: .16, opacity: 0.92},
      });
    }
    this.viewer.setStyle({hetflag: true}, {});
    this.viewer.render();
  }

  async show(url, signal) {
    this.caResidues = [];
    this.activeHighlight = null;
    this.setStatus("Loading structure…");
    const response = await fetch(url, {signal});
    if (!response.ok) throw new Error("Structure unavailable");
    const pdb = await response.text();
    if (signal.aborted) return;
    const viewer = this.ensureViewer();
    viewer.setBackgroundColor(this.bgColor());
    viewer.clear();
    const model = viewer.addModel(pdb, "pdb");
    const cas = model.selectedAtoms({atom: "CA"});
    this.caResidues = cas.map(a => ({chain: a.chain, resi: a.resi}));
    this.residueCount = cas.length || 1;
    this.applyBaseStyle();
    viewer.zoomTo();
    viewer.zoom(1.08);
    viewer.render();
    this.setSpin(this.spinning);
    this.setStatus("");
    return {range: segments(pdb), ss: computeSSSummary(cas)};
  }
}
