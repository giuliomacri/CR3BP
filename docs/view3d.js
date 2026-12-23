// 3D view of the rotating frame: primaries, Lagrange points, the forbidden region of the plane z = 0
// for the current Jacobi constant, the family, the current orbit and its invariant manifolds.
import * as THREE from "three";
import { OrbitControls } from "./vendor/OrbitControls.js";
import { twoOmega } from "./cr3bp.js";

const INK = 0x1d1d1f, WU = 0x2357c6, WS = 0xd2352b;

// Sphere with z up whose texture longitude lon (east, radians) sits at body direction
// (-cos lat cos lon, -cos lat sin lon, sin lat): longitude 0 faces the other primary for a
// body on the +x side, as for a synchronously rotating satellite.
function bodyGeometry(lonOfU) {
  const nu = 96, nv = 48, pos = [], uv = [], idx = [];
  for (let j = 0; j <= nv; j++) {
    const v = j / nv, lat = Math.PI / 2 - v * Math.PI;
    for (let i = 0; i <= nu; i++) {
      const u = i / nu, lon = lonOfU(u);
      pos.push(-Math.cos(lat) * Math.cos(lon), -Math.cos(lat) * Math.sin(lon), Math.sin(lat));
      uv.push(u, 1 - v);
    }
  }
  for (let j = 0; j < nv; j++) for (let i = 0; i < nu; i++) {
    const a = j * (nu + 1) + i, b = a + nu + 1;
    idx.push(a, b, a + 1, b, b + 1, a + 1);
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
  g.setAttribute("normal", new THREE.Float32BufferAttribute(pos, 3));
  g.setAttribute("uv", new THREE.Float32BufferAttribute(uv, 2));
  g.setIndex(idx);
  return g;
}
// texture conventions of docs/assets/textures (see docs/tools/make_textures.py)
const LON = {
  earth: (u) => (u - 0.5) * 2 * Math.PI + Math.PI,       // map centred on Greenwich; Greenwich faces +x
  moon: (u) => (u - 0.5) * 2 * Math.PI,                  // centred on longitude 0, which faces the Earth
  jupiter: (u) => u * 2 * Math.PI,
  ganymede: (u) => u * 2 * Math.PI,                      // 0..360 east from the left edge; 0 faces Jupiter
};


// Lines of constant width on screen (WebGL draws ordinary lines one pixel wide): each segment
// is a quad widened in clip space by the vertex shader.
function fatLine(points, color, widthPx) {
  const n = points.length - 1, A = new Float32Array(n * 18), B = new Float32Array(n * 18), S = new Float32Array(n * 6), T = new Float32Array(n * 6);
  const corner = [[0, -1], [0, 1], [1, 1], [0, -1], [1, 1], [1, -1]];
  for (let i = 0; i < n; i++) {
    const a = points[i], b = points[i + 1];
    corner.forEach(([t, sd], c) => {
      const v = 6 * i + c;
      A.set([a.x, a.y, a.z], 3 * v); B.set([b.x, b.y, b.z], 3 * v); S[v] = sd; T[v] = t;
    });
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.BufferAttribute(A, 3));
  g.setAttribute("aEnd", new THREE.BufferAttribute(B, 3));
  g.setAttribute("aSide", new THREE.BufferAttribute(S, 1));
  g.setAttribute("aT", new THREE.BufferAttribute(T, 1));
  const m = new THREE.ShaderMaterial({
    uniforms: { uRes: { value: new THREE.Vector2(1, 1) }, uWidth: { value: widthPx }, uColor: { value: new THREE.Color(color) } },
    vertexShader: `
      uniform vec2 uRes; uniform float uWidth;
      attribute vec3 aEnd; attribute float aSide; attribute float aT;
      void main() {
        vec4 s = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
        vec4 e = projectionMatrix * modelViewMatrix * vec4(aEnd, 1.0);
        vec2 d = e.xy / e.w * uRes - s.xy / s.w * uRes;
        vec2 nrm = length(d) > 0.0 ? normalize(vec2(-d.y, d.x)) : vec2(0.0, 1.0);
        vec4 p = mix(s, e, aT);
        p.xy += nrm * aSide * uWidth / uRes * p.w;
        gl_Position = p;
      }`,
    fragmentShader: `uniform vec3 uColor; void main() { gl_FragColor = vec4(uColor, 1.0); }`,
    side: THREE.DoubleSide, depthTest: false, transparent: true,   // drawn after the translucent lines
  });
  const mesh = new THREE.Mesh(g, m); mesh.frustumCulled = false; mesh.renderOrder = 10;   // always on top
  return mesh;
}

// Many polylines of constant width on screen in one mesh, each with its own colour (sRGB),
// translucent and hidden behind the primaries.
const FAM_WIDTH = 1.7, CONN_WIDTH = 2.6;
function colorLines(lines, widthPx, opacity) {
  let n = 0;
  for (const l of lines) n += l.pts.length / 3 - 1;
  const A = new Float32Array(n * 18), B = new Float32Array(n * 18), S = new Float32Array(n * 6), T = new Float32Array(n * 6), K = new Float32Array(n * 18);
  const corner = [[0, -1], [0, 1], [1, 1], [0, -1], [1, 1], [1, -1]];
  let v = 0;
  for (const l of lines) {
    const c = new THREE.Color().setRGB(...l.color, THREE.SRGBColorSpace), p = l.pts;
    for (let i = 0; i < p.length / 3 - 1; i++) {
      for (const [t, sd] of corner) {
        A.set([p[3 * i], p[3 * i + 1], p[3 * i + 2]], 3 * v); B.set([p[3 * i + 3], p[3 * i + 4], p[3 * i + 5]], 3 * v);
        K.set([c.r, c.g, c.b], 3 * v); S[v] = sd; T[v] = t; v++;
      }
    }
  }
  const g = new THREE.BufferGeometry();
  g.setAttribute("position", new THREE.BufferAttribute(A, 3));
  g.setAttribute("aEnd", new THREE.BufferAttribute(B, 3));
  g.setAttribute("aSide", new THREE.BufferAttribute(S, 1));
  g.setAttribute("aT", new THREE.BufferAttribute(T, 1));
  g.setAttribute("aColor", new THREE.BufferAttribute(K, 3));
  const m = new THREE.ShaderMaterial({
    uniforms: { uRes: { value: new THREE.Vector2(1, 1) }, uWidth: { value: widthPx }, uOpacity: { value: opacity } },
    vertexShader: `
      uniform vec2 uRes; uniform float uWidth;
      attribute vec3 aEnd; attribute float aSide; attribute float aT; attribute vec3 aColor;
      varying vec3 vColor;
      void main() {
        vColor = aColor;
        vec4 s = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
        vec4 e = projectionMatrix * modelViewMatrix * vec4(aEnd, 1.0);
        vec2 d = e.xy / e.w * uRes - s.xy / s.w * uRes;
        vec2 nrm = length(d) > 0.0 ? normalize(vec2(-d.y, d.x)) : vec2(0.0, 1.0);
        vec4 p = mix(s, e, aT);
        p.xy += nrm * aSide * uWidth / uRes * p.w;
        gl_Position = p;
      }`,
    fragmentShader: `uniform float uOpacity; varying vec3 vColor;
      void main() { gl_FragColor = linearToOutputTexel(vec4(vColor, uOpacity)); }`,
    side: THREE.DoubleSide, transparent: true, depthWrite: false,
  });
  const mesh = new THREE.Mesh(g, m); mesh.frustumCulled = false;
  return mesh;
}

export class View3D {
  constructor(host, labelsHost) {
    this.host = host; this.labelsHost = labelsHost;
    this.renderer = new THREE.WebGLRenderer({ antialias: true });
    this.renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
    this.renderer.setClearColor(0xffffff, 1);
    host.appendChild(this.renderer.domElement);
    this.scene = new THREE.Scene();
    this.camera = new THREE.PerspectiveCamera(30, 1, 1e-5, 100);
    this.camera.up.set(0, 0, 1);
    this.controls = new OrbitControls(this.camera, this.renderer.domElement);
    this.controls.enableDamping = true; this.controls.dampingFactor = 0.12;
    this.controls.addEventListener("change", () => this.request());
    // the arrow keys move the view once it has focus (a click on it gives it focus)
    const cv = this.renderer.domElement;
    cv.tabIndex = 0; cv.setAttribute("aria-label", "Orbit view: drag to rotate or move, arrow keys to move, scroll to zoom");
    this.controls.listenToKeyEvents(cv); this.controls.keyPanSpeed = 24;
    cv.addEventListener("pointerdown", () => cv.focus({ preventScroll: true }));
    this.setDrag("3d");
    this.scene.add(new THREE.AmbientLight(0xffffff, 1.6));
    const sun = new THREE.DirectionalLight(0xffffff, 1.5); sun.position.set(-0.4, -1, 0.6); this.scene.add(sun);
    this.loader = new THREE.TextureLoader();
    this.groups = {};
    for (const k of ["bodies", "points", "zvc", "family", "orbit", "manifolds", "conn"]) { this.groups[k] = new THREE.Group(); this.scene.add(this.groups[k]); }
    this.labels = [];
    this.marker = new THREE.Mesh(new THREE.SphereGeometry(1, 20, 12), new THREE.MeshBasicMaterial({ color: 0x2c6aa5, depthTest: false, transparent: true }));
    this.marker.renderOrder = 11;
    this.groups.orbit.add(this.marker);
    this.states = null; this.anim = true; this.t0 = performance.now();
    new ResizeObserver(() => this.resize()).observe(host);
    this.resize();
    this.loop = this.loop.bind(this);
    requestAnimationFrame(this.loop);
  }

  resize() {
    const w = this.host.clientWidth, h = this.host.clientHeight;
    this.renderer.setSize(w, h, false);
    this.camera.aspect = w / Math.max(1, h); this.camera.updateProjectionMatrix();
    this.request();
  }
  request() { this.dirty = true; }

  clear(g) { for (const o of [...g.children]) { if (o === this.marker) continue; g.remove(o); o.geometry?.dispose(); if (o.material) { o.material.map?.dispose(); o.material.dispose(); } } }

  setSystem(sys, mu) {
    this.mu = mu; this.sys = sys;
    this.clear(this.groups.bodies); this.clear(this.groups.points);
    const tex = (name) => { const t = this.loader.load(`assets/textures/${name}.jpg`, () => this.request()); t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = 4; return t; };
    const names = sys.primary === "Earth" ? ["earth", "moon"] : ["jupiter", "ganymede"];
    const R = [sys.r1_km / sys.d_km, sys.r2_km / sys.d_km], X = [-mu, 1 - mu];
    this.bodies = [];
    names.forEach((n, i) => {
      const m = new THREE.Mesh(bodyGeometry(LON[n]), new THREE.MeshLambertMaterial({ map: tex(n) }));
      m.scale.setScalar(R[i]); m.position.set(X[i], 0, 0);
      this.groups.bodies.add(m); this.bodies.push({ x: X[i], r: R[i] });
    });
    this.setLabels([{ text: sys.primary, p: [X[0], 0, 0], body: 0 }, { text: sys.secondary, p: [X[1], 0, 0], body: 1 }]);
  }

  setLagrange(L) {
    this.clear(this.groups.points);
    const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.Float32BufferAttribute(L.flat(), 3));
    this.groups.points.add(new THREE.Points(g, new THREE.PointsMaterial({ color: INK, size: 5, sizeAttenuation: false })));
    this.lagrange = L;
    this.setLabels(this.labels.filter((l) => l.body !== undefined).map((l) => ({ text: l.text, p: l.p, body: l.body }))
      .concat(L.map((p, i) => ({ text: `L<sub>${i + 1}</sub>`, p, lp: true }))));
  }

  setLabels(list) {
    this.labelsHost.innerHTML = "";
    this.labels = list.map((l) => { const el = document.createElement("div"); el.className = "lab" + (l.lp ? " lp" : ""); el.innerHTML = l.text; this.labelsHost.appendChild(el); return { ...l, el }; });
    this.request();
  }

  // family: array of {pts: Float32Array xyz, color: [r,g,b]}, drawn as one mesh of lines FAM_WIDTH px wide
  setFamily(lines) {
    this.clear(this.groups.family);
    this.famMesh = lines.length ? colorLines(lines, FAM_WIDTH, 0.8) : null;
    if (this.famMesh) this.groups.family.add(this.famMesh);
    this.request();
  }

  // homoclinic connections: array of {pts: Float32Array xyz, color: [r,g,b]}, thicker than the family
  setConnections(lines) {
    this.clear(this.groups.conn);
    this.connMesh = lines.length ? colorLines(lines, CONN_WIDTH, 1) : null;
    if (this.connMesh) { this.connMesh.renderOrder = 5; this.groups.conn.add(this.connMesh); }
    this.request();
  }

  setOrbit(states, times, scale) {
    this.clear(this.groups.orbit);
    this.times = times; this.states = states;
    const pts = states.map((s) => new THREE.Vector3(s[0], s[1], s[2]));
    // the recorded integration steps (at most T/300 apart) drawn as a polyline of constant width
    const keep = [pts[0]];
    for (const p of pts) if (p.distanceToSquared(keep[keep.length - 1]) > (1e-7 * scale) ** 2) keep.push(p);
    this.fat = fatLine(keep, INK, 2.6);
    this.groups.orbit.add(this.fat);
    this.marker.scale.setScalar((this.frameR ?? scale) * 0.0137);
    this.request();
  }

  setManifolds(unstable, stable) {
    this.clear(this.groups.manifolds);
    const add = (arr, color) => { for (const p of arr) {
      const g = new THREE.BufferGeometry(); g.setAttribute("position", new THREE.BufferAttribute(p, 3));
      this.groups.manifolds.add(new THREE.Line(g, new THREE.LineBasicMaterial({ color, transparent: true, opacity: 0.55 })));
    } };
    add(unstable, WU); add(stable, WS);
    this.request();
  }

  // Shade the region of the plane z = 0 where 2 Omega < C (motion impossible) and draw its edge,
  // the zero-velocity curve, by marching squares.
  setZVC(C, box) {
    this.clear(this.groups.zvc);
    const N = 420, [x0, x1, y0, y1] = box, mu = this.mu, W = N + 1;
    const X = (i) => x0 + (x1 - x0) * i / N, Y = (j) => y1 - (y1 - y0) * j / N;
    const F = new Float64Array(W * W);
    for (let j = 0; j < W; j++) for (let i = 0; i < W; i++) F[j * W + i] = twoOmega(mu, X(i), Y(j)) - C;
    const fadeAt = (i, j) => { const rr = Math.hypot(i / N - 0.5, j / N - 0.5) * 2; return Math.max(0, Math.min(1, (1 - rr) / 0.3)); };
    // fill
    const cv = document.createElement("canvas"); cv.width = N; cv.height = N;
    const ctx = cv.getContext("2d"), img = ctx.createImageData(N, N), d = img.data;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const neg = (F[j * W + i] < 0) + (F[j * W + i + 1] < 0) + (F[(j + 1) * W + i] < 0) + (F[(j + 1) * W + i + 1] < 0), o = 4 * (j * N + i);
      d[o] = 120; d[o + 1] = 120; d[o + 2] = 128; d[o + 3] = Math.round(62 * neg / 4 * fadeAt(i + 0.5, j + 0.5));
    }
    ctx.putImageData(img, 0, 0);
    const t = new THREE.CanvasTexture(cv); t.colorSpace = THREE.SRGBColorSpace;
    const m = new THREE.Mesh(new THREE.PlaneGeometry(x1 - x0, y1 - y0), new THREE.MeshBasicMaterial({ map: t, transparent: true, depthWrite: false, side: THREE.DoubleSide }));
    m.position.set((x0 + x1) / 2, (y0 + y1) / 2, 0); m.renderOrder = -1;
    this.groups.zvc.add(m);
    // edge
    const pos = [], col = [];
    const cross = (fa, fb) => fa / (fa - fb);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const a = F[j * W + i], b = F[j * W + i + 1], c = F[(j + 1) * W + i + 1], e = F[(j + 1) * W + i];
      const pts = [];
      if ((a < 0) !== (b < 0)) pts.push([i + cross(a, b), j]);
      if ((b < 0) !== (c < 0)) pts.push([i + 1, j + cross(b, c)]);
      if ((c < 0) !== (e < 0)) pts.push([i + 1 - cross(c, e), j + 1]);
      if ((e < 0) !== (a < 0)) pts.push([i, j + 1 - cross(e, a)]);
      if (pts.length < 2) continue;
      const f = fadeAt(i + 0.5, j + 0.5); if (f <= 0) continue;
      const g = 1 - 0.62 * f;                    // fades into the white background
      const seg = pts.length === 4 ? [pts[0], pts[1], pts[2], pts[3]] : [pts[0], pts[1]];
      for (const [pi, pj] of seg) { pos.push(X(pi), Y(pj), 0); col.push(g, g, g + 0.02); }
    }
    const lg = new THREE.BufferGeometry();
    lg.setAttribute("position", new THREE.Float32BufferAttribute(pos, 3));
    lg.setAttribute("color", new THREE.Float32BufferAttribute(col, 3));
    this.groups.zvc.add(new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ vertexColors: true })));
    this.request();
  }

  show(name, on) { this.groups[name].visible = on; this.request(); }

  // Camera presets around the centre c with radius r of what should be in view.
  // in 3D a drag rotates and a right-drag (or shift-drag, or two fingers) moves the view; in the flat views a drag
  // moves it and a right-drag rotates it
  setDrag(view) {
    const flat = view !== "3d", M = THREE.MOUSE, T = THREE.TOUCH;
    this.controls.mouseButtons = { LEFT: flat ? M.PAN : M.ROTATE, MIDDLE: M.DOLLY, RIGHT: flat ? M.ROTATE : M.PAN };
    this.controls.touches = { ONE: flat ? T.PAN : T.ROTATE, TWO: T.DOLLY_PAN };
  }

  frame(c, r, view = "3d") {
    this.setDrag(view);
    this.frameR = r; this.marker.scale.setScalar(r * 0.0137);     // the dot keeps its size on screen
    const tv = Math.tan((this.camera.fov / 2) * Math.PI / 180), dist = r / Math.min(tv, tv * this.camera.aspect) * 1.02;
    const dirs = { "3d": [-0.62, -0.95, 0.62], xy: [0, 0, 1], xz: [0, -1, 0], yz: [1, 0, 0] };
    const v = new THREE.Vector3(...dirs[view]).normalize();
    this.camera.up.set(...(view === "xy" ? [0, 1, 0] : [0, 0, 1]));
    this.camera.position.set(c[0] + v.x * dist, c[1] + v.y * dist, c[2] + v.z * dist);
    this.camera.near = dist / 500; this.camera.far = dist * 50; this.camera.updateProjectionMatrix();
    this.controls.target.set(...c); this.controls.update();
    this.request();
  }

  setPeriodAnim(on) { this.anim = on; this.request(); }

  loop(now) {
    requestAnimationFrame(this.loop);
    this.controls.update();
    if (this.states) {
      // move the marker in time along the orbit: one period every 7 s
      const T = this.times[this.times.length - 1], tq = this.anim ? ((now - this.t0) / 7000 % 1) * T : 0;
      let lo = 0, hi = this.times.length - 1;
      while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (this.times[mid] <= tq) lo = mid; else hi = mid; }
      const f = (tq - this.times[lo]) / ((this.times[hi] - this.times[lo]) || 1), a = this.states[lo], b = this.states[hi];
      this.marker.position.set(a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2]));
      if (this.anim) this.dirty = true;
    }
    if (!this.dirty) return;
    this.dirty = false;
    if (this.fat || this.famMesh || this.connMesh) {
      const v2 = new THREE.Vector2(), pr = this.renderer.getPixelRatio(); this.renderer.getDrawingBufferSize(v2);
      if (this.fat) { this.fat.material.uniforms.uRes.value.copy(v2); this.fat.material.uniforms.uWidth.value = 2.6 * pr; }
      if (this.famMesh) { this.famMesh.material.uniforms.uRes.value.copy(v2); this.famMesh.material.uniforms.uWidth.value = FAM_WIDTH * pr; }
      if (this.connMesh) { this.connMesh.material.uniforms.uRes.value.copy(v2); this.connMesh.material.uniforms.uWidth.value = CONN_WIDTH * pr; }
    }
    this.renderer.render(this.scene, this.camera);
    const w = this.host.clientWidth, h = this.host.clientHeight, v = new THREE.Vector3();
    for (const l of this.labels) {
      v.set(...l.p).project(this.camera);
      const px = (v.x + 1) / 2 * w, py = (1 - v.y) / 2 * h;
      if (v.z > 1 || px < 4 || py < 24 || px > w - 40 || py > h - 4) { l.el.style.display = "none"; continue; }
      l.el.style.display = "";
      l.el.style.transform = `translate(${px.toFixed(1)}px, ${py.toFixed(1)}px)`;
    }
  }
}
