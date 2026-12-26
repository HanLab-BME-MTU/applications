// TFM3D 3D viewer. Plain script: tfm3dViewer.m puts it into the HTML file after three.js
// (extern/threejs), which defines the global THREE. Edit and rerun tfm3dViewer, no build step.
(() => {
const { OrbitControls } = THREE;

const $ = id => document.getElementById(id);
const meta = JSON.parse($('meta').textContent);
const bytes = id => { const s = atob($(id).textContent.trim()), a = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) a[i] = s.charCodeAt(i); return a; };
const f32 = id => new Float32Array(bytes(id).buffer);
const nT = meta.nFrames, G = meta.grid, V = meta.vol, box = meta.box; // um; z up, 0 = relaxed gel surface

// ---------- colour maps: sequential = one hue, diverging = two hues with neutral middle
const ramp = stops => { const c = stops.map(h => new THREE.Color().setStyle(h, THREE.SRGBColorSpace));
  return t => { t = Math.min(1, Math.max(0, t)) * (c.length - 1); const i = Math.min(c.length - 2, Math.floor(t)); return c[i].clone().lerp(c[i + 1], t - i); }; };
const SEQ = ramp(['#22303f', '#1f4e86', '#257de0', '#7fb6f2', '#e8f2fd']);
const DIV = ramp(['#7fb6f2', '#257de0', '#39424d', '#f47230', '#ffc9a8']);
const css = c => '#' + c.getHexString(THREE.SRGBColorSpace);

// ---------- fields. t: traction Pa (x,y,z), u: surface displacement um
const F = { t: f32('dT'), u: f32('dU') };
const nG = G.nx * G.ny, at = (A, f, i, c) => A[(f * 3 + c) * nG + i];
const mag = (...v) => Math.hypot(...v);
const FIELDS = {
  tmag: { name: 'Traction magnitude', unit: 'Pa', v: (f, i) => mag(at(F.t, f, i, 0), at(F.t, f, i, 1), at(F.t, f, i, 2)) },
  tsh: { name: 'Shear traction', unit: 'Pa', v: (f, i) => mag(at(F.t, f, i, 0), at(F.t, f, i, 1)) },
  tz: { name: 'Normal traction (+ up)', unit: 'Pa', div: 1, v: (f, i) => at(F.t, f, i, 2) },
  umag: { name: 'Displacement magnitude', unit: 'µm', v: (f, i) => mag(at(F.u, f, i, 0), at(F.u, f, i, 1), at(F.u, f, i, 2)) },
  uz: { name: 'Vertical displacement (+ up)', unit: 'µm', div: 1, v: (f, i) => at(F.u, f, i, 2) },
};
for (const k in FIELDS) { let m = 0; for (let f = 0; f < nT; f++) for (let i = 0; i < nG; i++) m = Math.max(m, Math.abs(FIELDS[k].v(f, i))); FIELDS[k].max = m || 1; }

const st = { frame: nT - 1, field: 'tmag', warp: 5, surf: true, arrT: true, arrU: false, vecB: false, beads: true, cell: !!V.cell, ref: false, gain: 0.4, cgain: 0.8, slice: 1, sliceY: 0, arrow: 1, range: 1 };

// ---------- scene (three.js world is z-up; image y points down, so world y = H - y)
const renderer = new THREE.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true });
renderer.setPixelRatio(Math.min(2, devicePixelRatio)); $('view').appendChild(renderer.domElement);
const scene = new THREE.Scene(); scene.background = new THREE.Color('#11161c');
const cam = new THREE.PerspectiveCamera(35, 1, 0.1, 2000); cam.up.set(0, 0, 1);
const ctl = new OrbitControls(cam, renderer.domElement);
const W = box.x, H = box.y, zc = 0;
scene.add(new THREE.HemisphereLight(0xffffff, 0x667788, 2.0)); const sun = new THREE.DirectionalLight(0xffffff, 1.6); sun.position.set(-W, H * 2, W * 2); scene.add(sun);
const wx = x => x, wy = y => H - y;

// ---------- volumes: ray casting in a box, maximum-intensity projection
const vs = `varying vec3 p; void main(){ p=position; gl_Position=projectionMatrix*modelViewMatrix*vec4(position,1.); }`;
const fs = `precision highp float; precision highp sampler3D; varying vec3 p;
uniform sampler3D tex; uniform vec3 eye, lo, hi, clipLo, clipHi, tint; uniform float gain; uniform bool soft;
void main(){ vec3 d=normalize(p-eye); vec3 a=(clipLo-eye)/d, b=(clipHi-eye)/d; vec3 mn=min(a,b), mx=max(a,b);
 float t0=max(max(mn.x,mn.y),max(mn.z,0.)), t1=min(mx.x,min(mx.y,mx.z)); if(t1<=t0) discard;
 const int N=220; float s=(t1-t0)/float(N), m=0., acc=0.; for(int i=0;i<N;i++){ vec3 q=(eye+d*(t0+s*(float(i)+.5))-lo)/(hi-lo);
  float v=texture(tex,vec3(q.x,1.-q.y,q.z)).r; m=max(m,v); acc+=(1.-acc)*(1.-exp(-v*v*s*.9)); }
 float al=clamp((soft?acc:m)*gain,0.,1.); if(al<.015) discard; gl_FragColor=vec4(tint*(soft?1.:.35+.65*al),al*(soft?.8:1.)); }`;
function volume(id, tint, soft) {
  const raw = bytes(id), n = V.nx * V.ny * V.nz, tex = [], frames = raw.length / n;
  for (let f = 0; f < frames; f++) { const t = new THREE.Data3DTexture(raw.subarray(f * n, (f + 1) * n), V.nx, V.ny, V.nz);
    t.format = THREE.RedFormat; t.type = THREE.UnsignedByteType; t.minFilter = t.magFilter = THREE.LinearFilter; t.unpackAlignment = 1; t.needsUpdate = true; tex.push(t); }
  const lo = new THREE.Vector3(0, 0, V.z0), hi = new THREE.Vector3(W, H, V.z1);
  const g = new THREE.BoxGeometry(W, H, V.z1 - V.z0); g.translate(W / 2, H / 2, (V.z0 + V.z1) / 2);
  const m = new THREE.ShaderMaterial({ vertexShader: vs, fragmentShader: fs, side: THREE.BackSide, transparent: true, depthWrite: false, depthTest: false,
    uniforms: { tex: { value: tex[0] }, eye: { value: new THREE.Vector3() }, lo: { value: lo }, hi: { value: hi }, clipLo: { value: lo.clone() }, clipHi: { value: hi.clone() }, tint: { value: new THREE.Color(tint) }, gain: { value: 1 }, soft: { value: soft } } });
  const o = new THREE.Mesh(g, m); o.tex = tex; scene.add(o); return o;
}
const vol = { beads: V.beads && volume('dBeads', '#7CF0C5', false), ref: V.ref && volume('dRef', '#ff7ab0', false), cell: V.cell && volume('dCell', '#f2c14e', true) };
Object.values(vol).forEach((v, i) => { if (v) v.renderOrder = 10 + i; });

// ---------- deformed gel surface
const sg = new THREE.PlaneGeometry(1, 1, G.nx - 1, G.ny - 1), pos = sg.attributes.position;
sg.setAttribute('color', new THREE.BufferAttribute(new Float32Array(nG * 3), 3));
const surf = new THREE.Mesh(sg, new THREE.MeshStandardMaterial({ vertexColors: true, side: THREE.DoubleSide, roughness: .75, metalness: 0, transparent: true, opacity: .96 })); surf.renderOrder = 1; scene.add(surf);
const wireMat = new THREE.LineBasicMaterial({ color: 0xffffff, transparent: true, opacity: .13 });
let wire = null;
const gx = i => G.x0 + (i % G.nx) * G.dx, gy = i => G.y0 + Math.floor(i / G.nx) * G.dx;

// ---------- arrows (instanced cone + shaft)
function arrows(n, color) {
  const c = new THREE.ConeGeometry(1, 1, 12), s = new THREE.CylinderGeometry(1, 1, 1, 8), m = new THREE.MeshStandardMaterial({ color, roughness: .5, emissive: color, emissiveIntensity: .25 });
  const g = new THREE.Group(); g.c = new THREE.InstancedMesh(c, m, n); g.s = new THREE.InstancedMesh(s, m, n); g.add(g.c, g.s); g.c.frustumCulled = g.s.frustumCulled = false; g.n = 0;
  const q = new THREE.Quaternion(), up = new THREE.Vector3(0, 1, 0), M = new THREE.Matrix4(), S = new THREE.Vector3(), P = new THREE.Vector3(), d = new THREE.Vector3();
  g.reset = () => { g.n = 0; }; g.put = (x, y, z, vx, vy, vz, w) => { d.set(vx, vy, vz); const L = d.length(); if (!(L > 1e-6)) return; d.divideScalar(L); q.setFromUnitVectors(up, d);
    const h = Math.min(L * .4, w * 4.5), r = Math.min(w, L * .1);
    M.compose(P.set(x, y, z).addScaledVector(d, (L - h) / 2), q, S.set(r * .42, L - h, r * .42)); g.s.setMatrixAt(g.n, M);
    M.compose(P.set(x, y, z).addScaledVector(d, L - h / 2), q, S.set(r * 1.25, h, r * 1.25)); g.c.setMatrixAt(g.n++, M); };
  g.done = () => { g.c.count = g.s.count = g.n; g.c.instanceMatrix.needsUpdate = g.s.instanceMatrix.needsUpdate = true; }; scene.add(g); return g;
}
const arrT = arrows(nG, '#ffffff'), arrU = arrows(nG, '#ee7fac');
const B = f32('dVec'), nB = Math.max(0, ...meta.beadOffsets.map((o, i, a) => i ? o - a[i - 1] : 0)), arrB = arrows(Math.max(1, nB), '#00d3aa');

// frame box and scale ticks
const L = []; const seg = (...a) => L.push(...a);
for (const z of [V.z0]) seg(0, 0, z, W, 0, z, W, 0, z, W, H, z, W, H, z, 0, H, z, 0, H, z, 0, 0, z);
for (const [x, y] of [[0, 0], [W, 0], [W, H], [0, H]]) seg(x, y, V.z0, x, y, V.z1);
const tick = 10; for (let x = 0; x <= W; x += tick) seg(x, 0, V.z0, x, -1, V.z0); for (let y = 0; y <= H; y += tick) seg(0, y, V.z0, -1, y, V.z0);
const lg = new THREE.BufferGeometry(); lg.setAttribute('position', new THREE.Float32BufferAttribute(L, 3)); scene.add(new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ color: 0x5b6875 })));
function label(t, x, y, z) { const c = document.createElement('canvas'); c.width = 256; c.height = 64; const g = c.getContext('2d'); g.font = '34px system-ui,sans-serif'; g.fillStyle = '#aab6c2'; g.textAlign = 'center'; g.fillText(t, 128, 44);
  const s = new THREE.Sprite(new THREE.SpriteMaterial({ map: new THREE.CanvasTexture(c), depthTest: false })); s.scale.set(W * .16, W * .04, 1); s.position.set(x, y, z); scene.add(s); }
for (let x = 0; x <= W; x += tick) label(x + (x ? '' : ' µm'), x, -2.6, V.z0); for (let y = tick; y <= H; y += tick) label('' + y, -2.8, y, V.z0);

// ---------- update
let rng = 1;
function update() {
  const f = st.frame, fd = FIELDS[st.field]; rng = fd.max * st.range; const map = fd.div ? DIV : SEQ, col = sg.attributes.color, w = st.warp;
  for (let i = 0; i < nG; i++) {
    const ux = at(F.u, f, i, 0), uy = at(F.u, f, i, 1), uz = at(F.u, f, i, 2);
    pos.setXYZ(i, wx(gx(i) + w * ux), wy(gy(i) + w * uy), zc + w * uz);
    const v = fd.v(f, i), c = map(fd.div ? .5 + .5 * v / rng : v / rng); col.setXYZ(i, c.r, c.g, c.b);
  }
  pos.needsUpdate = col.needsUpdate = true; sg.computeVertexNormals(); surf.visible = st.surf;
  if (wire) { scene.remove(wire); wire.geometry.dispose(); }
  const P = [], sk = Math.max(1, Math.round(1.5 / G.dx)); const pt = i => [pos.getX(i), pos.getY(i), pos.getZ(i) + .02];
  for (let r = 0; r < G.ny; r += sk) for (let c = 0; c < G.nx - 1; c++) P.push(...pt(r * G.nx + c), ...pt(r * G.nx + c + 1));
  for (let c = 0; c < G.nx; c += sk) for (let r = 0; r < G.ny - 1; r++) P.push(...pt(r * G.nx + c), ...pt((r + 1) * G.nx + c));
  const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(P, 3)); wire = new THREE.LineSegments(g, wireMat); wire.visible = st.surf; wire.renderOrder = 2; scene.add(wire);
  const sT = 5 * st.arrow / FIELDS.tmag.max, sU = 5 * st.arrow / FIELDS.umag.max;
  arrT.reset(); arrU.reset(); arrB.reset(); arrT.visible = st.arrT; arrU.visible = st.arrU; arrB.visible = st.vecB;
  for (let i = 0; i < nG; i++) {
    const p = pt(i), t = [0, 1, 2].map(c => at(F.t, f, i, c)), u = [0, 1, 2].map(c => at(F.u, f, i, c));
    if (st.arrT && mag(...t) > .12 * FIELDS.tmag.max) arrT.put(...p, t[0] * sT, -t[1] * sT, t[2] * sT, .22);
    if (st.arrU && mag(...u) > .08 * FIELDS.umag.max) arrU.put(...p, u[0] * sU, -u[1] * sU, u[2] * sU, .18);
  }
  if (st.vecB) for (let k = meta.beadOffsets[f]; k < meta.beadOffsets[f + 1]; k++) { const b = B.subarray(k * 6, k * 6 + 6); arrB.put(wx(b[0]), wy(b[1]), b[2], b[3] * sU, -b[4] * sU, b[5] * sU, .12); }
  arrT.done(); arrU.done(); arrB.done();
  $('kT').textContent = fmt(FIELDS.tmag.max / st.arrow) + ' Pa = 5 µm arrow'; $('kU').textContent = fmt(FIELDS.umag.max / st.arrow) + ' µm = 5 µm arrow';
  for (const k of ['beads', 'ref', 'cell']) if (vol[k]) { const u = vol[k].material.uniforms; vol[k].visible = st[k]; u.tex.value = vol[k].tex[Math.min(f, vol[k].tex.length - 1)]; u.gain.value = k == 'cell' ? st.cgain : st.gain;
    u.clipHi.value.set(W, H, V.z0 + (V.z1 - V.z0) * st.slice); u.clipLo.value.set(0, H * st.sliceY, V.z0); }
  // legend
  const N = 24, a = []; for (let i = 0; i <= N; i++) a.push(css(map(i / N))); $('bar').style.background = `linear-gradient(90deg,${a.join(',')})`;
  $('legName').textContent = `${fd.name} (${fd.unit})`; $('l0').textContent = fd.div ? '−' + fmt(rng) : '0'; $('l1').textContent = fmt(fd.div ? 0 : rng / 2); $('l2').textContent = fmt(rng);
  $('time').textContent = `${f + 1} / ${nT}` + (meta.dt ? `  ·  ${fmt(f * meta.dt)} s` : '');
  const s = meta.summary[f]; $('sum').innerHTML = [['Shear force', s.shear, 'nN'], ['Up / down force', fmt(s.up) + ' / ' + fmt(s.down), 'nN'], ['Strain energy', s.energy, 'fJ'], ['Max shear', s.maxShear, 'Pa'], ['Max normal', s.maxNormal, 'Pa']].map(([n, v, u]) => `<tr><td>${n}</td><td>${typeof v == 'number' ? fmt(v) : v} ${u}</td></tr>`).join('');
  draw();
}
const fmt = v => { const a = Math.abs(v); return a >= 100 ? v.toFixed(0) : a >= 10 ? v.toFixed(1) : a >= 1 ? v.toFixed(2) : v.toFixed(3).replace(/0+$/, '').replace(/\.$/, ''); };
let pend = false; function draw() { if (pend) return; pend = true; requestAnimationFrame(() => { pend = false; for (const k in vol) if (vol[k]) vol[k].material.uniforms.eye.value.copy(cam.position); renderer.render(scene, cam); }); }
ctl.addEventListener('change', draw);
function resize() { const r = $('view').getBoundingClientRect(); renderer.setSize(r.width, r.height); cam.aspect = r.width / r.height; cam.updateProjectionMatrix(); draw(); } addEventListener('resize', resize);
function view(k) { const D = 1.4 * Math.max(W, H * 1.0) / Math.min(1, cam.aspect); ctl.target.set(W / 2, H / 2, k == 'side' ? 0 : -1.5);
  const d = { iso: [-.55, -.95, .72], top: [0, -.001, 1.05], side: [0, -1.1, .06], below: [-.45, -.8, -.7] }[k]; cam.position.set(W / 2 + d[0] * D, H / 2 + d[1] * D, d[2] * D); ctl.update(); draw(); }

// ---------- controls
for (const k in FIELDS) $('field').add(new Option(FIELDS[k].name, k)); $('field').value = st.field; $('field').onchange = e => { st.field = e.target.value; update(); };
document.querySelectorAll('[data-t]').forEach(e => { const k = e.dataset.t; if (k in vol && !vol[k]) { e.closest('label').hidden = true; return; } e.checked = st[k]; e.onchange = () => { st[k] = e.checked; update(); }; });
document.querySelectorAll('[data-r]').forEach(e => { const k = e.dataset.r, o = e.parentElement.querySelector('output'); e.value = st[k]; const s = () => { if (o) o.textContent = (+e.value).toFixed(e.step < .1 ? 2 : 1).replace(/\.0$/, ''); }; s(); e.oninput = () => { st[k] = +e.value; s(); update(); }; });
$('frame').max = nT; $('frame').value = st.frame + 1; $('frame').oninput = e => { st.frame = e.target.value - 1; update(); };
let timer = null; $('play').onclick = () => { if (timer) { clearInterval(timer); timer = null; $('play').textContent = 'Play'; } else { $('play').textContent = 'Pause'; timer = setInterval(() => { st.frame = (st.frame + 1) % nT; $('frame').value = st.frame + 1; update(); }, 450); } };
if (nT < 2) $('timebar').hidden = true;
document.querySelectorAll('[data-v]').forEach(b => b.onclick = () => view(b.dataset.v));
$('png').onclick = () => { renderer.render(scene, cam); const a = document.createElement('a'); a.href = renderer.domElement.toDataURL('image/png'); a.download = meta.title.replace(/\W+/g, '_') + `_t${st.frame + 1}.png`; a.click(); };
$('title').textContent = document.title = meta.title;
// hover: value on the gel surface
const ray = new THREE.Raycaster(), m2 = new THREE.Vector2();
renderer.domElement.addEventListener('pointermove', e => { const r = renderer.domElement.getBoundingClientRect(); m2.set((e.clientX - r.left) / r.width * 2 - 1, 1 - (e.clientY - r.top) / r.height * 2); const tip = $('tip');
  if (!st.surf || e.buttons) { tip.hidden = true; return; } ray.setFromCamera(m2, cam); const h = ray.intersectObject(surf)[0]; if (!h) { tip.hidden = true; return; }
  const i = h.face.a, f = st.frame, t = [0, 1, 2].map(c => at(F.t, f, i, c)), u = [0, 1, 2].map(c => at(F.u, f, i, c)); tip.hidden = false; tip.style.left = Math.min(e.clientX + 14, innerWidth - 220) + 'px'; tip.style.top = e.clientY + 14 + 'px';
  tip.textContent = `x ${gx(i).toFixed(1)}, y ${gy(i).toFixed(1)} µm\ntraction  x ${fmt(t[0])}, y ${fmt(t[1])}, z ${fmt(t[2])} Pa\ndisplacement  x ${fmt(u[0])}, y ${fmt(u[1])}, z ${fmt(u[2])} µm`; });
window.tfm3d = { st, update, view }; resize(); view('iso'); update();
})();
