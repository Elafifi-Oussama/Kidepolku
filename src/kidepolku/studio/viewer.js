/* Orthographic ball-and-stick renderer. All measurements use unprojected nm. */
class MoleculeView {
  constructor(canvas, change) {
    this.canvas = canvas;
    this.ctx = canvas.getContext("2d");
    this.change = change;
    this.labels = false;
    this.hydrogen = true;
    this.picks = [];
    this.pointers = new Map();
    this.observer = new ResizeObserver(() => this.draw());
    this.observer.observe(canvas);
    canvas.addEventListener("pointerdown", (e) => {
      if (!this.data) return;
      canvas.setPointerCapture(e.pointerId);
      this.pointers.set(e.pointerId, [e.clientX, e.clientY]);
      this.moving = this.pointers.size === 1 && this.onMove && this.hit(e) === this.editId;
      this.origin = [e.clientX, e.clientY];
      this.dragged = this.pointers.size > 1;
    });
    const spread = () => {
      const [a, b] = this.pointers.values();
      return Math.hypot(a[0] - b[0], a[1] - b[1]);
    };
    canvas.addEventListener("pointermove", (e) => {
      const prev = this.pointers.get(e.pointerId);
      if (!prev) {
        canvas.style.cursor = this.hit(e) ? "pointer" : "grab";
        return;
      }
      if (!this.dragged && Math.hypot(e.clientX - this.origin[0], e.clientY - this.origin[1]) < 4)
        return;
      this.dragged = true;
      const before = this.pointers.size === 2 ? spread() : 0;
      this.pointers.set(e.pointerId, [e.clientX, e.clientY]);
      if (before) this.zoom(spread() / before);
      else if (this.moving) {
        const dx = ((e.clientX - prev[0]) * this.pixel) / this.unit;
        const dy = ((prev[1] - e.clientY) * this.pixel) / this.unit;
        // Project a screen-plane displacement back onto the three molecular axes.
        const position = this.data.points[this.editId - 1];
        this.onMove(this.axes.map(([u, v], k) => position[k] + u * dx + v * dy));
      } else this.turn((e.clientX - prev[0]) * 0.009, (e.clientY - prev[1]) * 0.009);
    });
    canvas.addEventListener("pointerup", (e) => {
      if (this.pointers.delete(e.pointerId) && !this.dragged) {
        const id = this.hit(e);
        if (id && !this.onMove) this.select(id);
      }
    });
    canvas.addEventListener("pointercancel", (e) => this.pointers.delete(e.pointerId));
    canvas.addEventListener(
      "wheel",
      (e) => {
        e.preventDefault();
        this.zoom(Math.exp(-Math.sign(e.deltaY) * 0.12));
      },
      { passive: false },
    );
    canvas.addEventListener("keydown", (e) => {
      const delta = {
        ArrowLeft: [-0.16, 0],
        ArrowRight: [0.16, 0],
        ArrowUp: [0, -0.16],
        ArrowDown: [0, 0.16],
      }[e.key];
      if (delta) {
        e.preventDefault();
        this.turn(...delta);
      }
    });
  }
  load(data) {
    this.data = data;
    this.picks = [];
    this.pointers.clear();
    this.reset();
    this.change();
  }
  reset() {
    this.scale = 1;
    if (!this.data) {
      this.draw();
      return;
    }
    const mid = [0, 1, 2].map((k) => {
      const v = this.data.points.map((x) => x[k]);
      return (Math.min(...v) + Math.max(...v)) / 2;
    });
    this.mid = mid;
    this.axes = [
      [1, 0, 0],
      [0, 1, 0],
      [0, 0, 1],
    ];
    this.xyz = this.data.points.map((p) => p.map((x, j) => x - mid[j]));
    this.turn(-0.3, 0.42);
    const extents = [0, 1].map((k) => this.xyz.map((p) => p[k]));
    this.extents = extents.map((v) => Math.max(...v) - Math.min(...v) + 0.125);
    this.shift = extents.map((v) => (Math.max(...v) + Math.min(...v)) / 2);
    this.draw();
  }
  turn(a, b) {
    if (!this.data) return;
    const rotate = ([x, y, z]) => {
      const h = z * Math.cos(a) - x * Math.sin(a);
      return [
        x * Math.cos(a) + z * Math.sin(a),
        y * Math.cos(b) - h * Math.sin(b),
        y * Math.sin(b) + h * Math.cos(b),
      ];
    };
    this.xyz = this.xyz.map(rotate);
    this.axes = this.axes.map(rotate);
    this.draw();
  }
  displace(vectors, scale) {
    // Always transform from the fixed equilibrium positions. Never accumulate screen shifts.
    this.xyz = this.data.points.map((point, i) =>
      [0, 1, 2].map((j) =>
        this.axes.reduce(
          (value, axis, k) => value + (point[k] - this.mid[k] + vectors[i][k] * scale) * axis[j],
          0,
        ),
      ),
    );
    this.draw();
  }
  frame(points) {
    // Reproject saved 3D coordinates through the current camera without refitting.
    this.data.points = points;
    this.xyz = points.map((point) =>
      [0, 1, 2].map((j) =>
        this.axes.reduce((v, axis, k) => v + (point[k] - this.mid[k]) * axis[j], 0),
      ),
    );
    this.draw();
  }
  dispose() {
    this.observer.disconnect();
    if (this.pending) cancelAnimationFrame(this.pending);
  }
  moveAtom(point) {
    const i = this.editId - 1,
      prev = this.data.points[i];
    for (let k = 0; k < 3; k++) {
      for (let j = 0; j < 3; j++) this.xyz[i][j] += (point[k] - prev[k]) * this.axes[k][j];
    }
    this.data.points[i] = point.slice();
    this.draw();
  }
  zoom(f) {
    this.scale = Math.max(0.35, Math.min(4, this.scale * f));
    this.draw();
  }
  hit(e) {
    if (!this.data || !this.projected) return 0;
    const rect = this.canvas.getBoundingClientRect();
    const x = (e.clientX - rect.left) * this.pixel,
      y = (e.clientY - rect.top) * this.pixel;
    let id = 0,
      front = -Infinity;
    for (const a of this.projected) {
      if (!a.show) continue;
      const d = (x - a.x) ** 2 + (y - a.y) ** 2;
      if (d > a.r * a.r) continue;
      const z = a.z + Math.sqrt(a.r * a.r - d);
      if (z > front) {
        id = a.id;
        front = z;
      }
    }
    return id;
  }
  select(id) {
    if (this.picks.includes(id)) this.picks = this.picks.filter((n) => n !== id);
    else this.picks = this.picks.length === 3 ? [id] : [...this.picks, id];
    if (this.data.symbols[id - 1] === "H") this.hydrogen = true;
    this.draw();
    this.change();
  }
  measurement() {
    const p = this.picks.map((i) => this.data.points[i - 1]);
    if (p.length < 2) return "";
    const delta = (v) => v.map((x, i) => x - p[1][i]);
    const a = delta(p[0]);
    if (p.length === 2) return Math.hypot(...a).toFixed(5) + " nm";
    const b = delta(p[2]);
    const dot = a.reduce((s, x, i) => s + x * b[i], 0) / (Math.hypot(...a) * Math.hypot(...b));
    return (Math.acos(Math.max(-1, Math.min(1, dot))) * 180) / Math.PI;
  }
  draw() {
    if (this.pending) return;
    this.pending = requestAnimationFrame(() => {
      this.pending = 0;
      this.paint();
    });
  }
  paint() {
    const canvas = this.canvas,
      ctx = this.ctx;
    if (!canvas.clientWidth || !canvas.clientHeight) return;
    const d = (this.pixel = Math.min(
      2,
      Math.max(1.5, devicePixelRatio),
      1500 / Math.max(canvas.clientWidth, canvas.clientHeight),
    ));
    const w = (canvas.width = Math.round(canvas.clientWidth * d)),
      h = (canvas.height = Math.round(canvas.clientHeight * d));
    if (!this.data) return;
    const unit = (this.unit =
      this.scale * Math.min((w - 74 * d) / this.extents[0], (h - 18 * d) / this.extents[1], 880 * d));
    const colors = {
      H: [230, 236, 242],
      C: [54, 67, 84],
      O: [225, 48, 53],
      N: [36, 95, 215],
      F: [47, 179, 128],
      S: [215, 161, 41],
      P: [194, 91, 28],
    };
    const radii = { H: 0.0295, C: 0.047, O: 0.044, N: 0.046, F: 0.044 };
    const atoms = (this.projected = this.xyz.map(([x, y, z], i) => {
      const symbol = this.data.symbols[i];
      return {
        id: i + 1,
        symbol,
        x: w / 2 - 13 * d + (x - this.shift[0]) * unit,
        y: h / 2 - (y - this.shift[1]) * unit,
        z: z * unit,
        r: (this.data.ca ? 0.095 : radii[symbol] || 0.052) * unit,
        show: this.hydrogen || symbol !== "H",
      };
    }));
    const image = ctx.createImageData(w, h),
      rgba = image.data;
    const depth = new Float32Array(w * h).fill(-Infinity);
    // Orthographic near-surface intersections with spheres and bond cylinders.
    function shade(x, y, z, nx, ny, nz, color, ambient) {
      const offset = y * w + x;
      if (z <= depth[offset]) return;
      depth[offset] = z;
      const diffuse = Math.max(0, -nx * 0.38 - ny * 0.56 + nz * 0.734);
      const bounce = Math.max(0, nx * 0.34 + ny * 0.78 - nz * 0.32);
      const spec = Math.max(0, -nx * 0.205 - ny * 0.3 + nz * 0.9315);
      const edge = (1 - nz) ** 3;
      const light = (0.55 + 0.57 * diffuse + 0.15 * bounce) * ambient;
      const shine = ambient * (100 * spec ** 32 + 28 * spec ** 6 + 55 * edge);
      for (let k = 0; k < 3; k++) rgba[4 * offset + k] = color[k] * light + shine;
      rgba[4 * offset + 3] = 255;
    }
    const shaft = [162, 176, 189];
    for (const [i, j] of this.data.bonds) {
      const a = atoms[i - 1],
        b = atoms[j - 1];
      if (!a.show || !b.show) continue;
      const vx = b.x - a.x,
        vy = b.y - a.y,
        vz = b.z - a.z,
        flat = Math.hypot(vx, vy),
        len = Math.hypot(flat, vz);
      if (flat < 0.001) continue;
      const r = unit * (this.data.ca ? 0.054 : 0.0128),
        ux = vx / flat,
        uy = vy / flat;
      const left = Math.max(0, Math.floor(Math.min(a.x, b.x) - r)),
        right = Math.min(w, Math.ceil(Math.max(a.x, b.x) + r));
      const top = Math.max(0, Math.floor(Math.min(a.y, b.y) - r)),
        bottom = Math.min(h, Math.ceil(Math.max(a.y, b.y) + r));
      for (let y = top; y < bottom; y++)
        for (let x = left; x < right; x++) {
          const side = ((x - a.x) * uy - (y - a.y) * ux) / r;
          if (Math.abs(side) > 1) continue;
          const u = (x - a.x) * ux + (y - a.y) * uy;
          const c = Math.sqrt(1 - side * side),
            t = (u + (r * c * vz) / len) / flat;
          if (t < 0 || t > 1) continue;
          const ao =
            0.72 +
            0.28 * Math.min(1, Math.max(0, Math.min(t * len - a.r, (1 - t) * len - b.r) / (r * 1.6)));
          shade(
            x,
            y,
            a.z + t * vz + (r * c * flat) / len,
            side * uy - (c * ux * vz) / len,
            -side * ux - (c * uy * vz) / len,
            (c * flat) / len,
            this.data.palette?.[i - 1] || shaft,
            ao,
          );
        }
    }
    for (const a of atoms) {
      if (!a.show) continue;
      const color = this.data.palette?.[a.id - 1] || colors[a.symbol] || [63, 135, 156];
      const left = Math.max(0, Math.floor(a.x - a.r)),
        right = Math.min(w, Math.ceil(a.x + a.r));
      const top = Math.max(0, Math.floor(a.y - a.r)),
        bottom = Math.min(h, Math.ceil(a.y + a.r));
      for (let y = top; y < bottom; y++)
        for (let x = left; x < right; x++) {
          const dx = (x - a.x) / a.r,
            dy = (y - a.y) / a.r,
            disc = 1 - dx * dx - dy * dy;
          if (disc < 0) continue;
          const dz = Math.sqrt(disc);
          shade(x, y, a.z + a.r * dz, dx, dy, dz, color, 1);
        }
    }
    ctx.putImageData(image, 0, 0);
    const picked = this.picks.map((i) => atoms[i - 1]);
    ctx.strokeStyle = "#008576";
    ctx.lineWidth = 2.5 * d;
    ctx.setLineDash([6 * d, 4 * d]);
    ctx.beginPath();
    for (const a of picked) ctx.lineTo(a.x, a.y);
    ctx.stroke();
    ctx.setLineDash([]);
    for (const a of atoms) {
      if (!a.show) continue;
      if (picked.includes(a)) {
        ctx.beginPath();
        ctx.arc(a.x, a.y, a.r + 3 * d, 0, 2 * Math.PI);
        ctx.stroke();
      }
      if (
        picked.includes(a) ||
        (this.labels && depth[Math.floor(a.y) * w + Math.floor(a.x)] <= a.z + a.r + 0.1)
      ) {
        ctx.font = "bold " + Math.round(d * 11) + "px system-ui";
        ctx.textAlign = "center";
        ctx.textBaseline = "middle";
        ctx.fillStyle = a.symbol === "H" ? "#192d40" : "white";
        ctx.fillText(this.data.serials?.[a.id - 1] ?? a.symbol + a.id, a.x, a.y);
      }
    }
  }
}
