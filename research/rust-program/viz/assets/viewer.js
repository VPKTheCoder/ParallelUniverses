
(() => {
  "use strict";
  const canvas = document.getElementById("view");
  if (!canvas) return;
  const ctx = canvas.getContext("2d");
  const data = document.getElementById("scene-data");
  if (!ctx || !data) return;

  const prims = [];
  for (const line of data.textContent.split("\n")) {
    const text = line.trim();
    if (!text) continue;
    const parts = text.split(" ");
    prims.push({ kind: parts[0], n: parts.slice(1).map(Number) });
  }

  const lo = [Infinity, Infinity, Infinity];
  const hi = [-Infinity, -Infinity, -Infinity];
  const visit = (x, y, z) => {
    lo[0] = Math.min(lo[0], x); hi[0] = Math.max(hi[0], x);
    lo[1] = Math.min(lo[1], y); hi[1] = Math.max(hi[1], y);
    lo[2] = Math.min(lo[2], z); hi[2] = Math.max(hi[2], z);
  };
  for (const { kind, n } of prims) {
    if (kind === "p") visit(n[0], n[1], n[2]);
    else if (kind === "l") { visit(n[0], n[1], n[2]); visit(n[3], n[4], n[5]); }
    else for (let i = 0; i < 4; i++) visit(n[i * 3], n[i * 3 + 1], n[i * 3 + 2]);
  }
  const center = [0, 1, 2].map(i => (lo[i] + hi[i]) / 2);
  const radius = Math.max(0.2, Math.hypot(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) / 2);

  const AZ0 = Number(canvas.dataset.az) || 0.9;
  const EL0 = Number(canvas.dataset.el) || 0.35;
  let az = AZ0, el = EL0;
  let drag = null, auto = false, raf = 0;

  const norm = v => { const l = Math.hypot(v[0], v[1], v[2]) || 1; return [v[0]/l, v[1]/l, v[2]/l]; };
  const cross = (a, b) => [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];
  const dot = (a, b) => a[0]*b[0] + a[1]*b[1] + a[2]*b[2];

  function camera(w, h) {
    const fov = 40 * Math.PI / 180;
    const dist = radius / Math.tan(fov / 2) * 1.15;
    const dir = [Math.cos(el)*Math.cos(az), Math.sin(el), Math.cos(el)*Math.sin(az)];
    const eye = [center[0]+dir[0]*dist, center[1]+dir[1]*dist, center[2]+dir[2]*dist];
    const fwd = norm([center[0]-eye[0], center[1]-eye[1], center[2]-eye[2]]);
    const right = norm(cross(fwd, [0, 1, 0]));
    const up = cross(right, fwd);
    return { eye, fwd, right, up, focal: (h/2) / Math.tan(fov/2), w, h };
  }

  const project = (p, cam) => {
    const d = [p[0]-cam.eye[0], p[1]-cam.eye[1], p[2]-cam.eye[2]];
    const depth = dot(d, cam.fwd);
    if (depth <= 0.05) return null;
    return [cam.w/2 + dot(d, cam.right)*cam.focal/depth, cam.h/2 - dot(d, cam.up)*cam.focal/depth, depth];
  };

  function draw() {
    const dpr = window.devicePixelRatio || 1;
    const w = Math.max(280, Math.floor(canvas.clientWidth));
    const h = Math.max(280, Math.floor(canvas.clientHeight));
    if (canvas.width !== Math.round(w*dpr) || canvas.height !== Math.round(h*dpr)) {
      canvas.width = Math.round(w*dpr);
      canvas.height = Math.round(h*dpr);
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#f7f6f3";
    ctx.fillRect(0, 0, w, h);
    const cam = camera(w, h);
    const items = [];
    for (const { kind, n } of prims) {
      if (kind === "p") {
        const q = project([n[0], n[1], n[2]], cam);
        if (q) items.push({ depth: q[2], kind, q, n });
      } else if (kind === "l") {
        const a = project([n[0], n[1], n[2]], cam);
        const b = project([n[3], n[4], n[5]], cam);
        if (a && b) items.push({ depth: (a[2]+b[2])/2, kind, a, b, n });
      } else {
        const q = [];
        for (let i = 0; i < 4; i++) {
          const v = project([n[i*3], n[i*3+1], n[i*3+2]], cam);
          if (v) q.push(v);
        }
        if (q.length === 4) items.push({ depth: q.reduce((s, v) => s + v[2], 0)/4, kind, q, n });
      }
    }
    items.sort((a, b) => b.depth - a.depth);
    for (const it of items) {
      const n = it.n;
      if (it.kind === "p") {
        ctx.globalAlpha = n[7];
        ctx.fillStyle = "rgb(" + n[4] + "," + n[5] + "," + n[6] + ")";
        ctx.beginPath();
        ctx.arc(it.q[0], it.q[1], Math.min(6, Math.max(0.5, n[3]*cam.focal/it.q[2])), 0, Math.PI*2);
        ctx.fill();
      } else if (it.kind === "l") {
        ctx.globalAlpha = n[10];
        ctx.strokeStyle = "rgb(" + n[7] + "," + n[8] + "," + n[9] + ")";
        ctx.lineWidth = Math.max(0.4, n[6]*(h/540));
        ctx.beginPath();
        ctx.moveTo(it.a[0], it.a[1]);
        ctx.lineTo(it.b[0], it.b[1]);
        ctx.stroke();
      } else {
        ctx.globalAlpha = n[15];
        ctx.fillStyle = "rgb(" + n[12] + "," + n[13] + "," + n[14] + ")";
        ctx.beginPath();
        ctx.moveTo(it.q[0][0], it.q[0][1]);
        for (let i = 1; i < 4; i++) ctx.lineTo(it.q[i][0], it.q[i][1]);
        ctx.closePath();
        ctx.fill();
        ctx.globalAlpha = n[15] * 0.6;
        ctx.strokeStyle = ctx.fillStyle;
        ctx.lineWidth = 0.4;
        ctx.stroke();
      }
    }
    ctx.globalAlpha = 1;
  }

  const clampEl = v => Math.max(-1.35, Math.min(1.35, v));
  canvas.addEventListener("pointerdown", e => {
    drag = [e.clientX, e.clientY];
    canvas.setPointerCapture(e.pointerId);
    canvas.classList.add("dragging");
  });
  canvas.addEventListener("pointermove", e => {
    if (!drag) return;
    az += (e.clientX - drag[0]) * 0.012;
    el = clampEl(el - (e.clientY - drag[1]) * 0.012);
    drag = [e.clientX, e.clientY];
    draw();
  });
  const end = () => { drag = null; canvas.classList.remove("dragging"); };
  canvas.addEventListener("pointerup", end);
  canvas.addEventListener("pointercancel", end);
  canvas.addEventListener("dblclick", () => { az = AZ0; el = EL0; draw(); });
  canvas.addEventListener("keydown", e => {
    const step = 0.08;
    if (e.key === "ArrowLeft") az -= step;
    else if (e.key === "ArrowRight") az += step;
    else if (e.key === "ArrowUp") el = clampEl(el + step);
    else if (e.key === "ArrowDown") el = clampEl(el - step);
    else return;
    e.preventDefault();
    draw();
  });

  const spin = document.getElementById("spin");
  const reduce = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  function tick() {
    if (!auto) return;
    az += 0.006;
    draw();
    raf = requestAnimationFrame(tick);
  }
  if (spin) {
    spin.addEventListener("click", () => {
      auto = !auto;
      spin.setAttribute("aria-pressed", String(auto));
      if (auto && reduce) {
        az += 0.15;
        draw();
        auto = false;
        spin.setAttribute("aria-pressed", "false");
      } else if (auto) {
        tick();
      } else {
        cancelAnimationFrame(raf);
      }
    });
  }
  window.addEventListener("resize", draw);
  draw();
})();
