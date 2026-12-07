// WebGL2 point map with 2-D overlay for territories, lasso, hierarchical labels, links and markers.
// World coordinates span [0, 1] in both axes, with y increasing downwards.

const GRID = 256;
const MAX_ZOOM = 120;
const TERRITORY_GRID = 128;
const LINK_COLORS = {H: "#f4f8f2", T: "#7fe0a8", A: "#b9cdbf", C: "#7f9488", none: "#f08a6c"};
const CLASS_LABEL_COLORS = {"1": "#f5c56c", "2": "#6ad6db", "3": "#bca8f7"};
const LANDMARK_FOLDS = new Set(["3.20.20", "3.40.50", "2.60.40", "2.60.120", "1.10.510"]);

const clamp = (value, min, max) => Math.max(min, Math.min(max, value));
const ease = t => (t < .5 ? 4 * t * t * t : 1 - (-2 * t + 2) ** 3 / 2);

const VERTEX = `#version 300 es
in vec2 a_pos;
in vec4 a_color;
in vec2 a_jitter;
uniform float u_jitter;
uniform vec2 u_center;
uniform vec2 u_half;
uniform float u_scale;
uniform float u_size;
uniform float u_faint;
uniform float u_boost;
out vec4 v_color;
void main() {
  // A fixed sub-point jitter in pixels lets stacks of near-identical domains read as clumps.
  vec2 p = ((a_pos - u_center) * u_scale + a_jitter * u_jitter) / u_half;
  gl_Position = vec4(p.x, -p.y, 0.0, 1.0);
  bool faint = a_color.a < 0.5;
  gl_PointSize = faint ? max(1.0, u_size * u_faint) : u_size * u_boost;
  v_color = a_color;
}`;

const FRAGMENT = `#version 300 es
precision highp float;
in vec4 v_color;
uniform float u_alpha;
uniform float u_size;
out vec4 color;
void main() {
  vec2 c = gl_PointCoord * 2.0 - 1.0;
  float r = dot(c, c);
  if (r > 1.0) discard;
  float edge = u_size > 2.5 ? smoothstep(1.0, 0.55, r) : 1.0;
  // Alpha below .5 marks a de-emphasised point.
  float a = (v_color.a < 0.5 ? v_color.a * 2.0 * 0.22 : u_alpha) * edge;
  color = vec4(v_color.rgb * a, a);
}`;

function compile(gl, type, source) {
  const shader = gl.createShader(type);
  gl.shaderSource(shader, source);
  gl.compileShader(shader);
  if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(shader));
  return shader;
}

function fitCanvas(canvas) {
  const {width, height} = canvas.getBoundingClientRect();
  const ratio = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.max(1, Math.round(width * ratio));
  const h = Math.max(1, Math.round(height * ratio));
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  return {width, height, ratio};
}

function midpoint(a, b) {
  return {x: (a.x + b.x) / 2, y: (a.y + b.y) / 2, distance: Math.hypot(a.x - b.x, a.y - b.y)};
}

function pointInPolygon(px, py, poly) {
  let inside = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const xi = poly[i].x, yi = poly[i].y;
    const xj = poly[j].x, yj = poly[j].y;
    const intersect = ((yi > py) !== (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi + 1e-12) + xi);
    if (intersect) inside = !inside;
  }
  return inside;
}

// Fast 2-D KDE + marching-squares contour extraction in world coordinates [0, 1]^2.
function computeTerritory(domains, indices, color) {
  if (!indices || indices.length < 8) return null;
  const g = TERRITORY_GRID;
  let field = new Float32Array(g * g);
  for (const idx of indices) {
    const d = domains[idx];
    const gx = clamp(Math.floor(d.x * g), 0, g - 1);
    const gy = clamp(Math.floor(d.y * g), 0, g - 1);
    field[gy * g + gx] += 1;
  }
  // 3 passes of separable 5-tap Gaussian blur for smooth contours
  let tmp = new Float32Array(g * g);
  const kernel = [0.06, 0.24, 0.40, 0.24, 0.06];
  for (let pass = 0; pass < 3; pass++) {
    tmp.fill(0);
    for (let y = 0; y < g; y++) {
      const row = y * g;
      for (let x = 0; x < g; x++) {
        let sum = 0;
        for (let k = -2; k <= 2; k++) {
          const nx = x + k;
          if (nx >= 0 && nx < g) sum += field[row + nx] * kernel[k + 2];
        }
        tmp[row + x] = sum;
      }
    }
    field.fill(0);
    for (let y = 0; y < g; y++) {
      for (let x = 0; x < g; x++) {
        let sum = 0;
        for (let k = -2; k <= 2; k++) {
          const ny = y + k;
          if (ny >= 0 && ny < g) sum += tmp[ny * g + x] * kernel[k + 2];
        }
        field[y * g + x] = sum;
      }
    }
  }
  let maxVal = 0;
  for (let i = 0; i < field.length; i++) if (field[i] > maxVal) maxVal = field[i];
  if (maxVal <= 0) return null;

  // Threshold relative to peak density so both small and huge groups get clean outlines
  const outerLevel = Math.max(0.08, maxVal * 0.06);
  const innerLevel = Math.max(0.20, maxVal * 0.24);

  const extractSegments = level => {
    const segs = [];
    const interp = (v1, v2) => clamp((level - v1) / (v2 - v1 + 1e-9), 0, 1);
    for (let y = 0; y < g - 1; y++) {
      for (let x = 0; x < g - 1; x++) {
        const v0 = field[y * g + x];
        const v1 = field[y * g + x + 1];
        const v2 = field[(y + 1) * g + x + 1];
        const v3 = field[(y + 1) * g + x];
        const code = (v0 >= level ? 1 : 0) | (v1 >= level ? 2 : 0) | (v2 >= level ? 4 : 0) | (v3 >= level ? 8 : 0);
        if (code === 0 || code === 15) continue;
        const top = [(x + interp(v0, v1) + 0.5) / g, (y + 0.5) / g];
        const right = [(x + 1.5) / g, (y + interp(v1, v2) + 0.5) / g];
        const bottom = [(x + interp(v3, v2) + 0.5) / g, (y + 1.5) / g];
        const left = [(x + 0.5) / g, (y + interp(v0, v3) + 0.5) / g];
        const push = (a, b) => segs.push(a[0], a[1], b[0], b[1]);
        switch (code) {
          case 1: case 14: push(left, top); break;
          case 2: case 13: push(top, right); break;
          case 3: case 12: push(left, right); break;
          case 4: case 11: push(right, bottom); break;
          case 5: push(left, top); push(right, bottom); break;
          case 6: case 9: push(top, bottom); break;
          case 7: case 8: push(left, bottom); break;
          case 10: push(top, right); push(left, bottom); break;
        }
      }
    }
    return new Float32Array(segs);
  };

  // Cells above outerLevel for soft translucent territory fill
  const fillCells = [];
  for (let y = 0; y < g; y++) {
    for (let x = 0; x < g; x++) {
      if (field[y * g + x] >= outerLevel) fillCells.push(x, y);
    }
  }
  return {
    color,
    outer: extractSegments(outerLevel),
    inner: extractSegments(innerLevel),
    fillCells: new Uint16Array(fillCells),
  };
}

export class DomainMap {
  constructor({canvas, overlay, overview, domains, labels, callbacks}) {
    this.canvas = canvas;
    this.overlay = overlay;
    this.overview = overview;
    this.ctx = overlay.getContext("2d");
    this.overviewCtx = overview.getContext("2d");
    this.domains = domains;
    this.labels = labels;
    this.callbacks = callbacks;
    this.camera = {x: .5, y: .5, zoom: 1};
    this.selected = null;
    this.hovered = null;
    this.hoveredLabel = null;
    this.highlight = null;
    this.links = [];
    this.comparePair = null;
    this.showLinks = true;
    this.showLabels = true;
    this.showTerritories = true;
    this.territory = null;
    this.hoverTerritory = null;
    this.lassoMode = false;
    this.lassoDrawing = false;
    this.lassoPoly = [];
    this.placed = [];
    this.pointers = new Map();
    this.frame = null;
    this.n = domains.length;
    this.pickable = new Uint8Array(this.n).fill(1);
    this.emphasis = new Uint8Array(this.n).fill(1);
    this.labelFilter = () => true;
    this.obstacles = () => [];
    this.logoImg = new Image();
    this.logoImg.src = "./contrasted-logo.png";
    this.buildGrid();
    this.initGL();
    this.attach();
    new ResizeObserver(() => this.schedule()).observe(canvas);
  }

  buildGrid() {
    const counts = new Uint32Array(GRID * GRID + 1);
    const cell = new Uint32Array(this.n);
    this.domains.forEach((d, i) => {
      cell[i] = Math.min(GRID - 1, Math.floor(d.y * GRID)) * GRID + Math.min(GRID - 1, Math.floor(d.x * GRID));
      counts[cell[i] + 1]++;
    });
    for (let i = 1; i < counts.length; i++) counts[i] += counts[i - 1];
    this.cellStart = counts.slice();
    this.cellItems = new Uint32Array(this.n);
    const fill = counts.slice();
    for (let i = 0; i < this.n; i++) this.cellItems[fill[cell[i]]++] = i;
  }

  initGL() {
    const gl = this.canvas.getContext("webgl2", {antialias: false, premultipliedAlpha: true, preserveDrawingBuffer: true});
    if (!gl) throw new Error("WebGL2 is required");
    this.gl = gl;
    const program = gl.createProgram();
    gl.attachShader(program, compile(gl, gl.VERTEX_SHADER, VERTEX));
    gl.attachShader(program, compile(gl, gl.FRAGMENT_SHADER, FRAGMENT));
    gl.linkProgram(program);
    if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(program));
    this.program = program;
    this.u = Object.fromEntries(["u_center", "u_half", "u_scale", "u_size", "u_alpha", "u_faint", "u_jitter", "u_boost"]
      .map(name => [name, gl.getUniformLocation(program, name)]));
    this.vao = gl.createVertexArray();
    gl.bindVertexArray(this.vao);
    const positions = new Float32Array(this.n * 2);
    this.domains.forEach((d, i) => { positions[2 * i] = d.x; positions[2 * i + 1] = d.y; });
    const positionBuffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, positionBuffer);
    gl.bufferData(gl.ARRAY_BUFFER, positions, gl.STATIC_DRAW);
    const posLoc = gl.getAttribLocation(program, "a_pos");
    gl.enableVertexAttribArray(posLoc);
    gl.vertexAttribPointer(posLoc, 2, gl.FLOAT, false, 0, 0);
    const jitter = new Float32Array(this.n * 2);
    let state = 99;
    const random = () => ((state = (state * 1664525 + 1013904223) >>> 0) / 4294967296);
    for (let i = 0; i < this.n; i++) {
      const angle = 2 * Math.PI * random();
      const radius = Math.sqrt(random());
      jitter[2 * i] = radius * Math.cos(angle);
      jitter[2 * i + 1] = radius * Math.sin(angle);
    }
    const jitterBuffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, jitterBuffer);
    gl.bufferData(gl.ARRAY_BUFFER, jitter, gl.STATIC_DRAW);
    const jitterLoc = gl.getAttribLocation(program, "a_jitter");
    gl.enableVertexAttribArray(jitterLoc);
    gl.vertexAttribPointer(jitterLoc, 2, gl.FLOAT, false, 0, 0);
    this.colorBuffer = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, this.colorBuffer);
    gl.bufferData(gl.ARRAY_BUFFER, this.n * 4, gl.DYNAMIC_DRAW);
    const colorLoc = gl.getAttribLocation(program, "a_color");
    gl.enableVertexAttribArray(colorLoc);
    gl.vertexAttribPointer(colorLoc, 4, gl.UNSIGNED_BYTE, true, 0, 0);
    this.indexBuffer = gl.createBuffer();
    // A fixed shuffle stops one class or superfamily always painting on top.
    this.shuffle = new Uint32Array(this.n).map((_, i) => i);
    let seed = 7;
    for (let i = this.n - 1; i > 0; i--) {
      seed = (seed * 1103515245 + 12345) >>> 0;
      const j = seed % (i + 1);
      [this.shuffle[i], this.shuffle[j]] = [this.shuffle[j], this.shuffle[i]];
    }
  }

  // rgb: Uint8Array of n*3 colours. emphasis: 1 full, 0 faint. pickable: hover/click targets.
  setStyle(rgb, emphasis, pickable) {
    this.rgb = rgb;
    this.emphasis = emphasis;
    this.pickable = pickable;
    const rgba = new Uint8Array(this.n * 4);
    let strong = 0;
    for (let i = 0; i < this.n; i++) {
      rgba[4 * i] = rgb[3 * i];
      rgba[4 * i + 1] = rgb[3 * i + 1];
      rgba[4 * i + 2] = rgb[3 * i + 2];
      rgba[4 * i + 3] = emphasis[i] ? 255 : 100;
      strong += emphasis[i];
    }
    const order = new Uint32Array(this.n);
    let low = 0;
    let high = this.n - strong;
    for (const i of this.shuffle) order[emphasis[i] ? high++ : low++] = i;
    const gl = this.gl;
    gl.bindVertexArray(this.vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.colorBuffer);
    gl.bufferSubData(gl.ARRAY_BUFFER, 0, rgba);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, this.indexBuffer);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, order, gl.DYNAMIC_DRAW);
    this.anyFaint = strong < this.n;
    // A small emphasised set (one fold, the unseen domains) is drawn larger.
    this.boost = strong / this.n < .2 ? 1.7 : 1;
    this.renderOverview();
    this.schedule();
  }

  setTerritory(indices, color) {
    this.territory = indices ? computeTerritory(this.domains, indices, color) : null;
    this.schedule();
  }

  setHoverTerritory(indices, color) {
    this.hoverTerritory = indices ? computeTerritory(this.domains, indices, color) : null;
    this.schedule();
  }

  setLassoMode(on) {
    this.lassoMode = on;
    this.canvas.classList.toggle("lassoing", on);
    if (!on && !this.lassoPoly.length) this.schedule();
  }

  clearLasso() {
    this.lassoPoly = [];
    this.lassoDrawing = false;
    this.schedule();
  }

  setComparePair(a, b, cosine) {
    this.comparePair = a && b ? {a, b, cosine} : null;
    this.schedule();
  }

  setLabelFilter(filter) {
    this.labelFilter = filter;
    this.schedule();
  }

  select(domain, focus) {
    this.selected = domain;
    if (focus && domain) this.animateTo({x: domain.x, y: domain.y, zoom: Math.max(10, this.camera.zoom)});
    this.schedule();
  }

  setLinks(links) {
    this.links = links;
    this.schedule();
  }

  setHighlight(domain) {
    this.highlight = domain;
    this.schedule();
  }

  boundsOf(indices) {
    if (!indices.length) return null;
    // Trim the outer 3% so a few stray members do not zoom the view out.
    const trim = indices.length >= 40 ? .03 : 0;
    const xs = indices.map(i => this.domains[i].x).sort((a, b) => a - b);
    const ys = indices.map(i => this.domains[i].y).sort((a, b) => a - b);
    const at = (values, q) => values[Math.min(values.length - 1, Math.floor(q * values.length))];
    return {left: at(xs, trim), right: at(xs, 1 - trim), top: at(ys, trim), bottom: at(ys, 1 - trim)};
  }

  fit(indices) {
    const bounds = indices ? this.boundsOf(indices) : null;
    if (!bounds) {
      this.animateTo({x: .5, y: .5, zoom: 1});
      return;
    }
    const {width, height} = this.metrics();
    const aspect = width / Math.min(width, height);
    const aspectY = height / Math.min(width, height);
    const span = Math.max((bounds.right - bounds.left) / aspect, (bounds.bottom - bounds.top) / aspectY, .012);
    this.animateTo({
      x: (bounds.left + bounds.right) / 2,
      y: (bounds.top + bounds.bottom) / 2,
      zoom: clamp(.8 / span, 1, MAX_ZOOM),
    });
  }

  animateTo(target, duration = 520) {
    const start = {...this.camera};
    const began = performance.now();
    cancelAnimationFrame(this.animation);
    const step = now => {
      const t = ease(Math.min(1, (now - began) / duration));
      this.camera = {
        x: start.x + (target.x - start.x) * t,
        y: start.y + (target.y - start.y) * t,
        zoom: Math.exp(Math.log(start.zoom) + (Math.log(target.zoom) - Math.log(start.zoom)) * t),
      };
      this.draw();
      if (t < 1) this.animation = requestAnimationFrame(step);
      else this.callbacks.view?.(this.camera);
    };
    this.animation = requestAnimationFrame(step);
  }

  metrics() {
    const width = this.canvas.clientWidth;
    const height = this.canvas.clientHeight;
    return {width, height, scale: Math.min(width, height) * .96 * this.camera.zoom};
  }

  toScreen(x, y) {
    const {width, height, scale} = this.metrics();
    return [width / 2 + (x - this.camera.x) * scale, height / 2 + (y - this.camera.y) * scale];
  }

  worldPoint(x, y) {
    const {width, height, scale} = this.metrics();
    return {x: this.camera.x + (x - width / 2) / scale, y: this.camera.y + (y - height / 2) / scale};
  }

  move(dx, dy) {
    const {scale} = this.metrics();
    this.camera.x = clamp(this.camera.x - dx / scale, 0, 1);
    this.camera.y = clamp(this.camera.y - dy / scale, 0, 1);
    this.schedule();
  }

  zoom(factor, x, y) {
    const {width, height} = this.metrics();
    x ??= width / 2;
    y ??= height / 2;
    const before = this.worldPoint(x, y);
    this.camera.zoom = clamp(this.camera.zoom * factor, 1, MAX_ZOOM);
    const after = this.worldPoint(x, y);
    this.camera.x = clamp(this.camera.x + before.x - after.x, 0, 1);
    this.camera.y = clamp(this.camera.y + before.y - after.y, 0, 1);
    this.schedule();
  }

  nearest(x, y) {
    const {scale} = this.metrics();
    const p = this.worldPoint(x, y);
    const radius = Math.max(6, this.pointSize()) / scale;
    const minX = clamp(Math.floor((p.x - radius) * GRID), 0, GRID - 1);
    const maxX = clamp(Math.floor((p.x + radius) * GRID), 0, GRID - 1);
    const minY = clamp(Math.floor((p.y - radius) * GRID), 0, GRID - 1);
    const maxY = clamp(Math.floor((p.y + radius) * GRID), 0, GRID - 1);
    let best = -1;
    let distance = radius * radius;
    for (let cy = minY; cy <= maxY; cy++) {
      for (let cx = minX; cx <= maxX; cx++) {
        const c = cy * GRID + cx;
        for (let k = this.cellStart[c]; k < this.cellStart[c + 1]; k++) {
          const i = this.cellItems[k];
          if (!this.pickable[i]) continue;
          const d = this.domains[i];
          const squared = (p.x - d.x) ** 2 + (p.y - d.y) ** 2;
          if (squared < distance) { best = i; distance = squared; }
        }
      }
    }
    return best >= 0 ? this.domains[best] : null;
  }

  labelAt(x, y) {
    for (const item of this.placed) {
      if (x >= item.left && x <= item.right && y >= item.top && y <= item.bottom) return item.label;
    }
    return null;
  }

  pointSize() {
    return clamp(1.9 * this.camera.zoom ** .5, 1.9, 9);
  }

  schedule() {
    if (this.frame === null) {
      this.frame = requestAnimationFrame(() => {
        this.frame = null;
        this.draw();
      });
    }
  }

  draw() {
    const gl = this.gl;
    const {width, height, ratio} = fitCanvas(this.canvas);
    fitCanvas(this.overlay);
    const {scale} = this.metrics();
    if (!scale) return;
    gl.viewport(0, 0, this.canvas.width, this.canvas.height);
    gl.clearColor(0, 0, 0, 0);
    gl.clear(gl.COLOR_BUFFER_BIT);
    gl.enable(gl.BLEND);
    gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(this.program);
    gl.bindVertexArray(this.vao);
    const size = this.pointSize();
    gl.uniform2f(this.u.u_center, this.camera.x, this.camera.y);
    gl.uniform2f(this.u.u_half, width / 2, height / 2);
    gl.uniform1f(this.u.u_scale, scale);
    gl.uniform1f(this.u.u_size, size * ratio);
    gl.uniform1f(this.u.u_faint, .75);
    gl.uniform1f(this.u.u_jitter, size * .9);
    gl.uniform1f(this.u.u_boost, this.boost ?? 1);
    gl.uniform1f(this.u.u_alpha, clamp(.78 + .05 * Math.log2(this.camera.zoom), .78, .95));
    gl.drawElements(gl.POINTS, this.n, gl.UNSIGNED_INT, 0);

    const ctx = this.ctx;
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.clearRect(0, 0, width, height);

    if (this.showTerritories) {
      if (this.territory) this.drawTerritory(ctx, this.territory, false);
      if (this.hoverTerritory) this.drawTerritory(ctx, this.hoverTerritory, true);
    }

    this.drawLinks(ctx);
    if (this.comparePair) this.drawCompareArc(ctx);
    if (this.lassoPoly.length > 1) this.drawLasso(ctx);

    // Compute selected-domain callout pill box first so labels never overlap it.
    this.badgeBox = null;
    if (this.selected) {
      this.badgeBox = this.computeBadgeBox(ctx, width, height);
    }

    if (this.showLabels) this.drawLabels(ctx, width, height);
    else this.placed = [];

    if (this.highlight) this.mark(ctx, this.highlight, "hover");
    if (this.hovered && this.hovered !== this.selected) this.mark(ctx, this.hovered, "hover");
    if (this.selected) this.mark(ctx, this.selected, "selected");
    if (this.comparePair) {
      this.mark(ctx, this.comparePair.a, "selected");
      this.mark(ctx, this.comparePair.b, "compare");
    }
    if (this.badgeBox) this.drawBadge(ctx, this.badgeBox);
    this.drawOverview(width, height, scale);
    this.callbacks.zoom?.(this.camera.zoom);
  }

  drawTerritory(ctx, territory, isHover) {
    const {scale} = this.metrics();
    const cellPx = scale / TERRITORY_GRID;
    ctx.save();
    // Soft translucent density wash
    ctx.fillStyle = territory.color;
    ctx.globalAlpha = isHover ? 0.08 : 0.09;
    const cells = territory.fillCells;
    for (let i = 0; i < cells.length; i += 2) {
      const [sx, sy] = this.toScreen(cells[i] / TERRITORY_GRID, cells[i + 1] / TERRITORY_GRID);
      ctx.fillRect(sx, sy, cellPx + 0.6, cellPx + 0.6);
    }
    // Outer contour outline
    const strokeSegs = (segs, alpha, lw, dash) => {
      if (!segs.length) return;
      ctx.beginPath();
      for (let i = 0; i < segs.length; i += 4) {
        const [x1, y1] = this.toScreen(segs[i], segs[i + 1]);
        const [x2, y2] = this.toScreen(segs[i + 2], segs[i + 3]);
        ctx.moveTo(x1, y1);
        ctx.lineTo(x2, y2);
      }
      ctx.setLineDash(dash);
      ctx.strokeStyle = territory.color;
      ctx.globalAlpha = alpha;
      ctx.lineWidth = lw;
      ctx.lineCap = "round";
      ctx.stroke();
    };
    strokeSegs(territory.outer, isHover ? 0.65 : 0.72, isHover ? 1.4 : 1.7, isHover ? [5, 4] : []);
    strokeSegs(territory.inner, isHover ? 0.35 : 0.42, 1.0, [3, 4]);
    ctx.restore();
  }

  drawLasso(ctx) {
    ctx.save();
    ctx.beginPath();
    this.lassoPoly.forEach((pt, idx) => {
      const [sx, sy] = this.toScreen(pt.x, pt.y);
      if (idx === 0) ctx.moveTo(sx, sy);
      else ctx.lineTo(sx, sy);
    });
    if (!this.lassoDrawing) ctx.closePath();
    ctx.fillStyle = "rgba(127, 224, 168, 0.12)";
    ctx.fill();
    ctx.strokeStyle = "#9ef0c0";
    ctx.lineWidth = 1.8;
    ctx.setLineDash([6, 4]);
    ctx.stroke();
    ctx.restore();
  }

  drawCompareArc(ctx) {
    const {a, b, cosine} = this.comparePair;
    const [ax, ay] = this.toScreen(a.x, a.y);
    const [bx, by] = this.toScreen(b.x, b.y);
    const mx = (ax + bx) / 2 - (by - ay) * .16;
    const my = (ay + by) / 2 + (bx - ax) * .16;
    ctx.save();
    ctx.beginPath();
    ctx.moveTo(ax, ay);
    ctx.quadraticCurveTo(mx, my, bx, by);
    ctx.strokeStyle = "#060b09cc";
    ctx.lineWidth = 4.5;
    ctx.stroke();
    ctx.strokeStyle = "#ffd166";
    ctx.lineWidth = 2;
    ctx.setLineDash([6, 4]);
    ctx.stroke();
    if (cosine != null && Math.hypot(bx - ax, by - ay) > 40) {
      const label = "cos " + cosine.toFixed(3);
      ctx.setLineDash([]);
      ctx.font = "600 11px IBM Plex Mono, ui-monospace, monospace";
      const w = ctx.measureText(label).width + 12;
      ctx.fillStyle = "#ffd166";
      ctx.beginPath();
      ctx.roundRect(mx - w / 2, my - 10, w, 20, 10);
      ctx.fill();
      ctx.fillStyle = "#15231e";
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(label, mx, my + 0.5);
    }
    ctx.restore();
  }

  drawLinks(ctx) {
    this.stacked = 0;
    if (!this.selected || !this.showLinks || !this.links.length) return;
    const [sx, sy] = this.toScreen(this.selected.x, this.selected.y);
    ctx.lineCap = "round";
    const stacked = this.links.filter(({domain}) => {
      const [x, y] = this.toScreen(domain.x, domain.y);
      return Math.hypot(x - sx, y - sy) < 6;
    }).length;
    this.stacked = stacked;
    for (const {domain, relation} of [...this.links].reverse()) {
      const [x, y] = this.toScreen(domain.x, domain.y);
      const color = LINK_COLORS[relation];
      const mx = (sx + x) / 2 - (y - sy) * .12;
      const my = (sy + y) / 2 + (x - sx) * .12;
      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.quadraticCurveTo(mx, my, x, y);
      ctx.strokeStyle = "#060b09bb";
      ctx.lineWidth = 3;
      ctx.stroke();
      ctx.strokeStyle = color;
      ctx.globalAlpha = .85;
      ctx.lineWidth = 1.2;
      ctx.stroke();
      ctx.globalAlpha = 1;
      ctx.beginPath();
      ctx.arc(x, y, 3.6, 0, 2 * Math.PI);
      ctx.fillStyle = "#060b09";
      ctx.fill();
      ctx.lineWidth = 1.5;
      ctx.strokeStyle = color;
      ctx.stroke();
    }
  }

  drawLabels(ctx, width, height) {
    const zoom = this.camera.zoom;
    const placed = [];
    const budget = Math.round(width * height / 34000 * clamp(zoom ** .25, 1, 1.45));
    const showC = zoom < 2.4;
    const showH = zoom >= 2.0;
    const minCore = zoom < 1.6 ? 45 : zoom < 3 ? 20 : 0;
    const candidates = [];

    for (const label of this.labels) {
      if (label.level === "C" && !showC) continue;
      if (label.level === "H" && !showH) continue;
      if (label.level !== "C" && !LANDMARK_FOLDS.has(label.code) && label.core < minCore) continue;
      if (!label.named && zoom < 14) continue;
      if (!this.labelFilter(label)) continue;
      const [x, y] = this.toScreen(label.x, label.y);
      if (x < -80 || y < -24 || x > width + 80 || y > height + 24) continue;

      let priority;
      if (label.level === "C") {
        // Class headers always get top priority at overview zoom
        priority = 1e7 + label.n;
      } else if (label.level === "T") {
        const landmarkBoost = LANDMARK_FOLDS.has(label.code) ? 5e5 : 0;
        priority = landmarkBoost + label.core;
      } else {
        const weight = clamp((zoom - 1.5) / 5.5, .15, .95);
        priority = label.core * weight;
      }
      candidates.push({label, x, y, priority});
    }
    candidates.sort((a, b) => b.priority - a.priority);

    const blocked = this.obstacles();
    if (this.badgeBox) {
      blocked.push({
        left: this.badgeBox.left - 6,
        right: this.badgeBox.left + this.badgeBox.w + 6,
        top: this.badgeBox.top - 6,
        bottom: this.badgeBox.top + this.badgeBox.h + 6,
      });
    }

    const placedByText = new Map();
    for (const item of candidates) {
      if (placed.length >= budget) break;
      const {label} = item;
      // Allow multi-cluster labels for the same group if separated by >= 180 px on screen
      const prev = placedByText.get(label.text);
      if (prev && prev.some(p => Math.hypot(p.x - item.x, p.y - item.y) < 180)) continue;

      const isC = label.level === "C";
      const isT = label.level === "T";
      const isLandmark = isT && LANDMARK_FOLDS.has(label.code);
      const font = isC
        ? "700 15px Inter, -apple-system, Helvetica Neue, sans-serif"
        : isLandmark
          ? "700 12.5px Inter, -apple-system, Helvetica Neue, sans-serif"
          : isT
            ? "600 11.5px Inter, -apple-system, Helvetica Neue, sans-serif"
            : "italic 500 11px Inter, -apple-system, Helvetica Neue, sans-serif";
      const displayText = label.text;
      ctx.font = font;
      const w = ctx.measureText(displayText).width;
      const h = isC ? 17 : isT ? 15 : 13;
      const padX = isC ? 8 : 5;
      const box = {left: item.x - w / 2 - padX, right: item.x + w / 2 + padX, top: item.y - h - 4, bottom: item.y + 3};
      if (box.left < 6 || box.right > width - 6 || box.top < 6 || box.bottom > height - 32) continue;
      const hits = o => box.left < o.right && box.right > o.left && box.top < o.bottom && box.bottom > o.top;
      if (placed.some(hits) || blocked.some(hits)) continue;
      placed.push({...box, label, displayText, font, x: item.x, y: item.y, isC, isT, isLandmark});
      if (!placedByText.has(label.text)) placedByText.set(label.text, []);
      placedByText.get(label.text).push(item);
    }

    ctx.textAlign = "center";
    ctx.textBaseline = "bottom";
    ctx.lineJoin = "round";
    for (const item of placed) {
      const hovered = this.hoveredLabel === item.label;
      ctx.font = item.font;
      if (item.isC) {
        const classColor = CLASS_LABEL_COLORS[item.label.code] || "#eef6f1";
        ctx.lineWidth = 5;
        ctx.strokeStyle = "#070e0be6";
        ctx.strokeText(item.displayText, item.x, item.y - 2);
        ctx.fillStyle = hovered ? "#ffffff" : classColor;
        ctx.globalAlpha = hovered ? 1 : 0.92;
        ctx.fillText(item.displayText, item.x, item.y - 2);
        ctx.globalAlpha = 1;
      } else {
        ctx.beginPath();
        ctx.arc(item.x, item.y + 1, item.isLandmark ? 2.2 : 1.6, 0, 2 * Math.PI);
        ctx.fillStyle = item.isLandmark ? "#fff6c8" : item.isT ? "#eef6f1" : "#bcd2c5";
        ctx.fill();
        ctx.lineWidth = 4;
        ctx.strokeStyle = "#08100de0";
        ctx.strokeText(item.displayText, item.x, item.y - 3);
        ctx.fillStyle = hovered ? "#ffffff" : item.isLandmark ? "#fff9db" : item.isT ? "#eef6f1" : "#c0d5c8";
        ctx.fillText(item.displayText, item.x, item.y - 3);
        if (hovered) {
          ctx.fillRect(item.left + 4, item.y - 1, item.right - item.left - 8, 1);
        }
      }
    }
    this.placed = placed;
  }

  mark(ctx, domain, kind) {
    const [x, y] = this.toScreen(domain.x, domain.y);
    const selected = kind === "selected";
    const compare = kind === "compare";
    ctx.beginPath();
    ctx.arc(x, y, selected || compare ? 9 : 6, 0, 2 * Math.PI);
    ctx.lineWidth = selected || compare ? 5 : 4;
    ctx.strokeStyle = "#060b09cc";
    ctx.stroke();
    ctx.lineWidth = selected || compare ? 2 : 1.4;
    ctx.strokeStyle = compare ? "#ffd166" : selected ? "#fff6c8" : "#e8f3ec";
    ctx.stroke();
    if (selected || compare) {
      ctx.beginPath();
      ctx.arc(x, y, 2.6, 0, 2 * Math.PI);
      ctx.fillStyle = compare ? "#ffd166" : "#fff6c8";
      ctx.fill();
    }
  }

  computeBadgeBox(ctx, width, height) {
    const [x, y] = this.toScreen(this.selected.x, this.selected.y);
    const stackedText = this.showLinks && this.stacked
      ? " · " + this.stacked + " of " + this.links.length + " nearest here"
      : "";
    const text = this.selected.id + stackedText;
    ctx.font = "600 11px IBM Plex Mono, ui-monospace, monospace";
    const w = ctx.measureText(text).width + 16;
    const h = 22;
    let left = x + 14;
    if (left + w > width - 10) left = x - 14 - w;
    const top = clamp(y - 11, 10, height - 38 - h);
    return {left, top, w, h, text};
  }

  drawBadge(ctx, box) {
    ctx.save();
    ctx.fillStyle = "#161b24eb";
    ctx.strokeStyle = "#ffd166cc";
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.roundRect(box.left, box.top, box.w, box.h, 11);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = "#fff6d6";
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    ctx.font = "600 11px IBM Plex Mono, ui-monospace, monospace";
    ctx.fillText(box.text, box.left + 8, box.top + 11.5);
    ctx.restore();
  }

  renderOverview() {
    const size = 264;
    const canvas = this.overviewImage ?? document.createElement("canvas");
    canvas.width = canvas.height = size;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "#0a110e";
    ctx.fillRect(0, 0, size, size);
    const image = ctx.getImageData(0, 0, size, size);
    for (let i = 0; i < this.n; i++) {
      const d = this.domains[i];
      const o = 4 * (Math.floor(d.y * size) * size + Math.floor(d.x * size));
      const a = this.emphasis[i] ? .5 : .08;
      for (let c = 0; c < 3; c++) image.data[o + c] = Math.min(255, image.data[o + c] * (1 - a) + this.rgb[3 * i + c] * a + 6);
    }
    ctx.putImageData(image, 0, 0);
    this.overviewImage = canvas;
  }

  drawOverview(mapWidth, mapHeight, mapScale) {
    if (!this.overviewImage) return;
    this.overview.parentElement.hidden = this.camera.zoom <= 1.05;
    const ctx = this.overviewCtx;
    const {width, height, ratio} = fitCanvas(this.overview);
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    const size = Math.min(width, height);
    const x = (width - size) / 2;
    const y = (height - size) / 2;
    this.overviewBounds = {x, y, size};
    ctx.clearRect(0, 0, width, height);
    ctx.imageSmoothingEnabled = true;
    ctx.drawImage(this.overviewImage, x, y, size, size);
    if (this.camera.zoom <= 1.01) return;
    const halfW = mapWidth / mapScale / 2;
    const halfH = mapHeight / mapScale / 2;
    const left = Math.max(0, this.camera.x - halfW);
    const top = Math.max(0, this.camera.y - halfH);
    const right = Math.min(1, this.camera.x + halfW);
    const bottom = Math.min(1, this.camera.y + halfH);
    ctx.fillStyle = "#00000066";
    ctx.fillRect(x, y, size, size);
    ctx.drawImage(this.overviewImage, left * 264, top * 264, (right - left) * 264, (bottom - top) * 264,
      x + left * size, y + top * size, (right - left) * size, (bottom - top) * size);
    ctx.strokeStyle = "#e6f2ea";
    ctx.lineWidth = 1;
    ctx.strokeRect(x + left * size + .5, y + top * size + .5, Math.max(2, (right - left) * size - 1), Math.max(2, (bottom - top) * size - 1));
  }

  exportPNG(caption) {
    this.draw();
    const {width, height, ratio} = fitCanvas(this.canvas);
    const out = document.createElement("canvas");
    out.width = this.canvas.width;
    out.height = this.canvas.height;
    const ctx = out.getContext("2d");
    const gradient = ctx.createRadialGradient(out.width / 2, out.height * .45, 0, out.width / 2, out.height * .45, out.width * .7);
    gradient.addColorStop(0, "#13201b");
    gradient.addColorStop(1, "#0a110e");
    ctx.fillStyle = gradient;
    ctx.fillRect(0, 0, out.width, out.height);
    ctx.drawImage(this.canvas, 0, 0);
    ctx.drawImage(this.overlay, 0, 0);
    ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
    ctx.font = "500 11px Inter, -apple-system, Helvetica Neue, sans-serif";
    ctx.fillStyle = "#9fb7a9";
    ctx.textAlign = "left";
    ctx.textBaseline = "bottom";
    ctx.fillText(caption, 14, height - 12);
    if (this.logoImg && this.logoImg.complete && this.logoImg.naturalWidth > 0) {
      const lh = 22;
      const lw = lh * (this.logoImg.naturalWidth / this.logoImg.naturalHeight);
      ctx.globalAlpha = 0.85;
      ctx.drawImage(this.logoImg, width - lw - 14, height - lh - 10, lw, lh);
      ctx.globalAlpha = 1;
    }
    return out.toDataURL("image/png");
  }

  attach() {
    const canvas = this.canvas;
    const position = event => {
      const box = canvas.getBoundingClientRect();
      return {x: event.clientX - box.left, y: event.clientY - box.top};
    };
    canvas.addEventListener("wheel", event => {
      event.preventDefault();
      cancelAnimationFrame(this.animation);
      const p = position(event);
      const units = event.deltaMode === 1 ? 16 : event.deltaMode === 2 ? canvas.clientHeight : 1;
      this.zoom(Math.exp(clamp(-event.deltaY * units * .0022, -.6, .6)), p.x, p.y);
    }, {passive: false});
    canvas.addEventListener("pointerdown", event => {
      if (event.button !== 0) return;
      cancelAnimationFrame(this.animation);
      canvas.setPointerCapture(event.pointerId);
      const pt = position(event);
      if (this.lassoMode) {
        this.lassoDrawing = true;
        this.lassoPoly = [this.worldPoint(pt.x, pt.y)];
        this.schedule();
        return;
      }
      this.pointers.set(event.pointerId, pt);
      this.tap = this.pointers.size === 1 ? pt : null;
    });
    canvas.addEventListener("pointermove", event => {
      const point = position(event);
      if (this.lassoDrawing) {
        const wp = this.worldPoint(point.x, point.y);
        const last = this.lassoPoly.at(-1);
        if (!last || Math.hypot(wp.x - last.x, wp.y - last.y) > 0.002 / this.camera.zoom) {
          this.lassoPoly.push(wp);
          this.schedule();
        }
        return;
      }
      if (this.pointers.has(event.pointerId)) {
        const before = [...this.pointers.values()];
        this.pointers.set(event.pointerId, point);
        if (this.pointers.size === 1) {
          if (this.tap && Math.hypot(point.x - this.tap.x, point.y - this.tap.y) < 4) {
            this.pointers.set(event.pointerId, before[0]);
            return;
          }
          this.tap = null;
          if (this.hovered) { this.hovered = null; this.callbacks.hover(null); }
          this.move(point.x - before[0].x, point.y - before[0].y);
        } else {
          const old = midpoint(...before);
          const now = midpoint(...this.pointers.values());
          if (old.distance > 0 && now.distance > 0) this.zoom(now.distance / old.distance, old.x, old.y);
          this.move(now.x - old.x, now.y - old.y);
        }
      } else if (!this.pointers.size && !this.lassoMode) {
        const label = this.labelAt(point.x, point.y);
        const domain = label ? null : this.nearest(point.x, point.y);
        if (label !== this.hoveredLabel || domain !== this.hovered) {
          this.hoveredLabel = label;
          this.hovered = domain;
          this.callbacks.hover(domain, point, label);
          canvas.classList.toggle("pointing", Boolean(label || domain));
          this.schedule();
        } else if (domain || label) {
          this.callbacks.hover(domain, point, label);
        }
      }
    });
    canvas.addEventListener("pointerup", event => {
      const point = position(event);
      if (this.lassoDrawing) {
        this.lassoDrawing = false;
        if (this.lassoPoly.length >= 3) {
          let minX = 1, maxX = 0, minY = 1, maxY = 0;
          for (const p of this.lassoPoly) {
            if (p.x < minX) minX = p.x;
            if (p.x > maxX) maxX = p.x;
            if (p.y < minY) minY = p.y;
            if (p.y > maxY) maxY = p.y;
          }
          const picked = [];
          for (let i = 0; i < this.n; i++) {
            if (!this.pickable[i]) continue;
            const d = this.domains[i];
            if (d.x < minX || d.x > maxX || d.y < minY || d.y > maxY) continue;
            if (pointInPolygon(d.x, d.y, this.lassoPoly)) picked.push(d);
          }
          this.callbacks.lasso?.(picked);
        } else {
          this.lassoPoly = [];
        }
        this.schedule();
        return;
      }
      const click = this.tap && Math.hypot(point.x - this.tap.x, point.y - this.tap.y) < 5;
      this.pointers.delete(event.pointerId);
      this.tap = null;
      if (!click) {
        this.callbacks.view?.(this.camera);
        return;
      }
      const label = this.labelAt(point.x, point.y);
      if (label) {
        this.callbacks.label(label);
        return;
      }
      const domain = this.nearest(point.x, point.y);
      if (domain) {
        if (event.shiftKey && this.selected && this.selected !== domain) {
          this.callbacks.compare?.(this.selected, domain);
        } else {
          this.callbacks.select(domain);
        }
      } else {
        this.callbacks.deselect?.();
      }
    });
    canvas.addEventListener("lostpointercapture", event => {
      this.pointers.delete(event.pointerId);
      if (this.pointers.size === 0) this.tap = null;
      this.lassoDrawing = false;
    });
    canvas.addEventListener("pointerleave", () => {
      this.hovered = null;
      this.hoveredLabel = null;
      this.callbacks.hover(null);
      this.schedule();
    });
    canvas.addEventListener("keydown", event => {
      const actions = {
        "+": () => this.zoom(1.5), "=": () => this.zoom(1.5), "-": () => this.zoom(1 / 1.5),
        Home: () => this.fit(),
        ArrowLeft: () => this.move(70, 0), ArrowRight: () => this.move(-70, 0),
        ArrowUp: () => this.move(0, 70), ArrowDown: () => this.move(0, -70),
      };
      if (actions[event.key]) {
        event.preventDefault();
        actions[event.key]();
      }
    });
    this.overview.parentElement.addEventListener("click", event => {
      if (!this.overviewBounds) return;
      const box = this.overview.getBoundingClientRect();
      const {x, y, size} = this.overviewBounds;
      this.animateTo({
        x: clamp((event.clientX - box.left - x) / size, 0, 1),
        y: clamp((event.clientY - box.top - y) / size, 0, 1),
        zoom: Math.max(this.camera.zoom, 3),
      }, 380);
    });
  }
}
