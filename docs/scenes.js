// Every scene is a pure function of u in [0, 1), so each loop can be filmed frame by frame.
// Scenes are nested. The next one sits, very small, at the centre of the one before it.
import * as THREE from 'three';
import { TextGeometry } from 'three/addons/geometries/TextGeometry.js';
import { FontLoader } from 'three/addons/loaders/FontLoader.js';

const TAU = Math.PI * 2, V = (x, y, z = 0) => new THREE.Vector3(x, y, z), clamp = x => Math.min(1, Math.max(0, x)), mix = THREE.MathUtils.lerp;
export const ease = (u, a, b) => { const x = clamp((u - a) / (b - a)); return x * x * x * (x * (6 * x - 15) + 10); };
const hash = (i, k = 0) => { const x = Math.sin(i * 127.1 + k * 311.7) * 43758.5453; return x - Math.floor(x); };
const always = () => 1, wrap = u => ease(u, 0, 0.16) * (1 - ease(u, 0.93, 1));
const GRAPE = new THREE.Color(0x8a2be0), ICE = new THREE.Color(0x58b8f2), PLAT = new THREE.Color(0xd9dce6);
const phys = o => new THREE.MeshPhysicalMaterial(o);
const platinum = o => phys({ color: 0xcfd3dd, metalness: 1, roughness: 0.17, clearcoat: 0.6, clearcoatRoughness: 0.1, ...o });
const grape = o => phys({ color: 0x6a1bb8, roughness: 0.12, clearcoat: 1, emissive: 0x4a0f96, emissiveIntensity: 0.6, iridescence: 0.5, ...o });
const ice = o => phys({ color: 0x6fc4f5, roughness: 0.12, clearcoat: 1, emissive: 0x1a6fae, emissiveIntensity: 0.5, iridescence: 0.4, ...o });
const bead = o => phys({ roughness: 0.16, clearcoat: 1, clearcoatRoughness: 0.05, iridescence: 0.45, ...o });
// Real refraction with dispersion: what stands behind the glass is bent, and its edges split into colour.
const glass = o => phys({ color: 0xffffff, transmission: 1, roughness: 0.02, ior: 1.48, thickness: 0.6, dispersion: 7, attenuationColor: 0xd9ccff, attenuationDistance: 7, ...o });

function mesh(geometry, material, at, shadow = true) { const m = new THREE.Mesh(geometry, material); if (at) m.position.copy(at); m.castShadow = m.receiveShadow = shadow; return m; }
const ring = (r, w, m = platinum()) => mesh(new THREE.TorusGeometry(r, w, 18, 200), m);
const flat = (r, w, at, m) => { const x = ring(r, w, m); x.rotation.x = Math.PI / 2; x.position.copy(at); return x; };
const rod = (r, h, m, at) => mesh(new THREE.CylinderGeometry(r, r, h, 40), m, at);
const ball = (r, m, at) => mesh(new THREE.SphereGeometry(r, 64, 48), m, at);
function many(count, geometry, material, shadow = true) {
  const it = new THREE.InstancedMesh(geometry, material, count), o = new THREE.Object3D(); it.frustumCulled = false; it.castShadow = shadow;
  for (let i = 0; i < count; i++) it.setColorAt(i, PLAT);
  it.put = (i, p, s, c, r) => { o.position.copy(p); typeof s === 'number' ? o.scale.setScalar(Math.max(s, 1e-4)) : o.scale.copy(s); r ? o.rotation.set(r.x, r.y, r.z) : o.rotation.set(0, 0, 0); o.updateMatrix(); it.setMatrixAt(i, o.matrix); if (c) it.setColorAt(i, c); };
  it.done = () => { it.instanceMatrix.needsUpdate = true; it.instanceColor.needsUpdate = true; }; return it;
}
const font = new FontLoader().parse(await fetch('vendor/type.json').then(r => r.json()));
export function type(text, size, material = platinum(), depth = 0.16) {
  const g = new TextGeometry(text, { font, size, depth: size * depth, curveSegments: 10, bevelEnabled: true, bevelThickness: size * 0.025, bevelSize: size * 0.014, bevelSegments: 4 });
  g.computeBoundingBox(); g.translate(-(g.boundingBox.min.x + g.boundingBox.max.x) / 2, 0, 0); return mesh(g, material);
}
// An eleven-sided prism, one side for each gene of the score.
export function prism(r, h, m = glass({ thickness: 1.1 })) {
  const g = new THREE.Group(), geo = new THREE.CylinderGeometry(r, r, h, 11, 1).toNonIndexed(); geo.computeVertexNormals(); g.add(mesh(geo, m));
  const edge = platinum();
  for (let i = 0; i < 11; i++) { const a = i / 11 * TAU, b = (i + 1) / 11 * TAU, p = V(Math.sin(a) * r, 0, Math.cos(a) * r), q = V(Math.sin(b) * r, 0, Math.cos(b) * r); g.add(rod(0.012, h, edge, p));
    for (const y of [-h / 2, h / 2]) { const l = p.distanceTo(q), e = rod(0.014, l, edge, V((p.x + q.x) / 2, y, (p.z + q.z) / 2)); e.quaternion.setFromUnitVectors(V(0, 1, 0), q.clone().sub(p).normalize()); g.add(e); } }
  return g;
}
const curve = pts => new THREE.CatmullRomCurve3(pts.map(p => V(...p)));

// ------------------------------------------------ two streams, two causes, one prism
export function streams() {
  const g = new THREE.Group();
  // The septic vessel is wide and slack. The cardiogenic vessel is tight and is fed by a faint pulse.
  const wide = curve([[-3.3, 3.2, -0.5], [-2.9, 1.7, 0.1], [-2.3, 0.7, 0.2], [-1.2, 0.15, 0], [-0.4, 0, 0]]), tight = curve([[3.3, 3.2, -0.5], [2.9, 1.7, 0.1], [2.3, 0.7, 0.2], [1.2, 0.15, 0], [0.4, 0, 0]]);
  g.add(mesh(new THREE.TubeGeometry(wide, 120, 0.52, 40), glass({ side: THREE.DoubleSide, thickness: 0.2, attenuationColor: 0xc9a6ff })), mesh(new THREE.TubeGeometry(tight, 120, 0.3, 40), glass({ side: THREE.DoubleSide, thickness: 0.2, attenuationColor: 0xbfe6ff })));
  for (const [c, r] of [[wide, 0.54], [tight, 0.32]]) for (const t of [0.02, 0.3, 0.62]) { const x = ring(r, 0.03); x.position.copy(c.getPointAt(t)); x.quaternion.setFromUnitVectors(V(0, 0, 1), c.getTangentAt(t)); g.add(x); }
  const core = prism(0.92, 2.1); g.add(core);
  const N = 420, drops = many(N, new THREE.SphereGeometry(0.075, 20, 14), bead()), p = V(0, 0);
  g.add(drops);
  // Below the prism the two colours fall apart again.
  for (const [x, m] of [[-1.7, grape()], [1.7, ice()]]) { const cup = mesh(new THREE.LatheGeometry([[0, 0], [0.62, 0.02], [0.74, 0.2], [0.78, 0.75]].map(q => new THREE.Vector2(...q)), 80), glass({ side: THREE.DoubleSide, thickness: 0.15 }), V(x, -2.98, 0.4)); g.add(cup, flat(0.78, 0.022, V(x, -2.23, 0.4))); const pool = mesh(new THREE.CylinderGeometry(0.7, 0.6, 0.42, 60), m, V(x, -2.72, 0.4)); g.add(pool); }
  const tags = [{ text: 'septic shock', cls: 'grape', at: V(-1.3, 2.75, 0.5), show: always }, { text: 'cardiogenic shock', cls: 'ice', at: V(1.3, 2.75, 0.5), show: always }, { text: 'eleven genes', cls: 'small', at: V(0, 1.42, 0.8), show: always }];
  return { group: g, tags, z: 13.4, update(u) {
    core.rotation.y = u * TAU / 11 * 2;
    for (let i = 0; i < N; i++) {
      const septic = i % 2 === 0, c = septic ? wide : tight, R = septic ? 0.38 : 0.17, beat = septic ? 0 : 0.018 * Math.sin(u * TAU * 6), t = (hash(i) + u * (septic ? 2 : 1)) % 1, a = hash(i, 2) * TAU, r = R * Math.sqrt(hash(i, 3));
      if (t < 0.72) { const k = t / 0.72 + beat * (1 - t); c.getPointAt(clamp(k), p); p.x += Math.cos(a) * r; p.y += Math.sin(a) * r; p.z += Math.sin(a * 2) * r * 0.8; }
      else { const k = (t - 0.72) / 0.28, x = septic ? -1.7 : 1.7; p.set(mix(0, x, ease(k, 0, 0.8)) + Math.cos(a) * 0.12, mix(-0.3, -2.5, k * k), mix(0, 0.4, k) + Math.sin(a) * 0.12); }
      drops.put(i, p, 0.75 + hash(i, 5) * 0.55, septic ? GRAPE : ICE);
    }
    drops.done();
  } };
}

// ------------------------------------------------ inside a vessel
export function vessel() {
  const g = new THREE.Group(), R = 2.35, L = 8, C = -2.05;
  const wall = mesh(new THREE.CylinderGeometry(R, R, L, 96, 1, true, Math.PI * 0.55, Math.PI * 0.98), phys({ color: 0x3b1356, roughness: 0.3, clearcoat: 1, side: THREE.DoubleSide, emissive: 0x16052a })); wall.rotation.z = Math.PI / 2; wall.position.x = C; g.add(wall);
  for (const x of [-4.6, -1.4, 1.95]) { const r = ring(R + 0.05, 0.035); r.rotation.y = Math.PI / 2; r.position.x = x; g.add(r); }
  const disc = [[0, 0.05], [0.09, 0.052], [0.2, 0.1], [0.29, 0.1], [0.345, 0.03], [0.345, -0.03], [0.29, -0.1], [0.2, -0.1], [0.09, -0.052], [0, -0.05]].map(q => new THREE.Vector2(...q));
  const N = 160, reds = many(N, new THREE.LatheGeometry(disc, 36), phys({ roughness: 0.3, clearcoat: 0.8 })), tint = new THREE.Color(0xa5264f), deep = new THREE.Color(0x5c1240), c = new THREE.Color(); g.add(reds);
  const cell = ball(0.82, glass({ thickness: 0.9, roughness: 0.12, attenuationColor: 0xb9a2ff })), core = new THREE.Group(); for (const [x, y] of [[-0.3, 0.1], [0.02, -0.2], [0.32, 0.12]]) core.add(ball(0.27, grape(), V(x, y, 0))); g.add(cell, core);
  return { group: g, tags: [{ text: 'a white cell', cls: 'big', at: V(0, 1.2, 0.8), show: always }], z: 10.4, update(u) {
    for (let i = 0; i < N; i++) { const a = hash(i) * TAU, r = 1.05 + 1.1 * Math.sqrt(hash(i, 1)), x = ((hash(i, 2) + u) % 1 - 0.5) * L + C, z = Math.sin(a) * r; reds.put(i, V(x, Math.cos(a) * r, z > 1.15 ? -z * 0.7 : z), Math.min(1, (L / 2 - Math.abs(x - C)) * 1.5) * (0.85 + hash(i, 4) * 0.4), c.copy(tint).lerp(deep, hash(i, 6)), { x: hash(i, 7) * 6 + u * TAU, y: hash(i, 8) * 6, z: hash(i, 9) * 6 }); }
    reds.done(); core.rotation.set(Math.sin(u * TAU) * 0.2, u * TAU, 0); cell.position.y = core.position.y = Math.sin(u * TAU) * 0.06;
  } };
}

// ------------------------------------------------ the white cell and its nucleus
export function leukocyte() {
  const g = new THREE.Group(), geo = new THREE.SphereGeometry(2.45, 160, 110), a = geo.attributes.position, q = V(0, 0);
  for (let i = 0; i < a.count; i++) { q.fromBufferAttribute(a, i); const n = 1 + 0.018 * Math.sin(q.x * 5) * Math.sin(q.y * 6 + 1) + 0.014 * Math.sin(q.z * 9 + q.x * 4); a.setXYZ(i, q.x * n, q.y * n, q.z * n); } geo.computeVertexNormals();
  g.add(mesh(geo, glass({ thickness: 1.6, roughness: 0.05, attenuationColor: 0xb79dff, attenuationDistance: 4 })));
  const lobes = new THREE.Group(), m = phys({ color: 0x45108a, roughness: 0.35, clearcoat: 0.7, emissive: 0x2d0a66, emissiveIntensity: 0.7 }); for (const [x, y, z, r] of [[-1.0, 0.42, 0, 0.62], [-0.3, -0.42, 0.15, 0.6], [0.55, -0.3, -0.1, 0.62], [1.05, 0.5, 0.05, 0.56]]) lobes.add(ball(r, m, V(x, y, z)));
  lobes.add(mesh(new THREE.TubeGeometry(curve([[-1.0, 0.42, 0], [-0.3, -0.42, 0.15], [0.55, -0.3, -0.1], [1.05, 0.5, 0.05]]), 60, 0.22, 20), m)); g.add(lobes);
  const N = 340, dust = many(N, new THREE.SphereGeometry(0.045, 14, 10), bead()); g.add(dust); const orbit = flat(3.0, 0.014, V(0, 0, 0)); orbit.rotation.x = 1.25; g.add(orbit);
  return { group: g, tags: [{ text: 'nucleus', cls: 'big', at: V(0, 0.0, 1.9), show: always }], z: 10.6, update(u) {
    lobes.rotation.set(0.1, Math.sin(u * TAU) * 0.35, 0.06 * Math.sin(u * TAU));
    for (let i = 0; i < N; i++) { const t = hash(i) * TAU + u * TAU * (hash(i, 3) > 0.5 ? 1 : -1), f = Math.acos(2 * hash(i, 1) - 1), r = 1.55 + 0.7 * hash(i, 2); dust.put(i, V(Math.sin(f) * Math.cos(t) * r, Math.cos(f) * r, Math.sin(f) * Math.sin(t) * r), 0.6 + hash(i, 5), i % 3 ? PLAT : ICE); } dust.done();
  } };
}

// ------------------------------------------------ RNA, with the eleven transcripts that make up the score
export function rna({ evidence }) {
  const g = new THREE.Group(), genes = evidence.genes, N = 150, base = many(N, new THREE.CylinderGeometry(0.03, 0.03, 0.5, 12), platinum()), knot = many(N, new THREE.SphereGeometry(0.1, 24, 18), bead()), big = many(11, new THREE.SphereGeometry(0.3, 48, 32), bead({ emissive: 0x301060, emissiveIntensity: 0.3 })); g.add(base, knot, big);
  const at = (t, u) => { const a = t * TAU * 3.2 + u * TAU; return V(Math.cos(a) * 1.15, mix(2.55, -2.35, t), Math.sin(a) * 1.15); }, spot = genes.map((_, i) => V(0, 0));
  const tags = genes.map((d, i) => ({ text: d.name, cls: d.up ? 'grape' : 'ice', at: spot[i], show: () => spot[i].z > 0.1 ? 1 : 0.16 }));
  return { group: g, tags, z: 12.2, update(u) {
    for (let i = 0; i < N; i++) { const t = i / (N - 1), p = at(t, u), b = p.clone().multiplyScalar(0.8); b.y = p.y; knot.put(i, p, 0.85 + 0.25 * Math.sin(i), PLAT); base.put(i, b, 1, PLAT, { x: 0, y: -(t * TAU * 3.2 + u * TAU), z: Math.PI / 2 }); }
    genes.forEach((d, i) => { const p = at((i + 0.5) / 11, u); big.put(i, p, 1, d.up ? GRAPE : ICE); spot[i].set(p.x + 0.95 * Math.tanh(p.x * 5), p.y, p.z); }); knot.done(); base.done(); big.done();
  } };
}

// Beads that pack sideways when their heights are alike, like a swarm in a glass column.
function pack(values, y, r) { const o = []; values.map((v, i) => [y(v), i]).sort((a, b) => a[0] - b[0]).forEach(([h, i]) => { let x = 0, k = 0; while (o.some(p => p && Math.hypot(p.x - x, p.y - h) < r * 2)) { k++; x = (k % 2 ? 1 : -1) * Math.ceil(k / 2) * r * 0.55; } o[i] = V(x, h); }); return o; }
const stand = (g, x, w, m) => { g.add(mesh(new THREE.CylinderGeometry(w, w * 1.05, 0.16, 90), platinum({ color: 0x3a3550, roughness: 0.3 }), V(x, -2.9)), flat(w, 0.025, V(x, -2.82), m)); };

// ------------------------------------------------ 32 patients sorted by the score
export function sorting({ evidence }) {
  const g = new THREE.Group(), all = evidence.shock.scores, lo = Math.min(...all.map(d => d[1])), hi = Math.max(...all.map(d => d[1])), y = v => mix(-2.1, 2.3, (v - lo) / (hi - lo)), R = 0.135;
  const sets = [all.filter(d => d[0]), all.filter(d => !d[0])], X = [-1.55, 1.55], M = [grape(), ice()], C = [GRAPE, ICE];
  const items = sets.flatMap((s, k) => pack(s.map(d => d[1]), y, R).map(p => ({ p: V(X[k] + p.x, p.y), c: C[k] })));
  sets.forEach((_, k) => { stand(g, X[k], 1.15, M[k]); g.add(mesh(new THREE.CylinderGeometry(1.1, 1.1, 5.55, 90, 1, true), glass({ thickness: 0.12, side: THREE.DoubleSide }), V(X[k], -0.02)), flat(1.1, 0.02, V(X[k], 2.76))); });
  const beads = many(items.length, new THREE.SphereGeometry(R, 40, 28), bead({ emissive: 0x201040, emissiveIntensity: 0.25 })); g.add(beads);
  return { group: g, tags: [{ text: 'septic', cls: 'grape', at: V(-1.55, 3.2), show: always }, { text: 'cardiogenic', cls: 'ice', at: V(1.55, 3.2), show: always }, { text: 'higher score', cls: 'small', at: V(0, 2.2), show: always }], z: 13.2, update(u) {
    const k = wrap(u); items.forEach((d, i) => { const e = ease(k, hash(i) * 0.4, 0.6 + hash(i) * 0.4), a = i * 2.4 + u * TAU; beads.put(i, V(mix(Math.cos(a) * 0.5, d.p.x, e), mix(3.6 + hash(i) * 0.6, d.p.y, e), mix(Math.sin(a) * 0.5, 0, e)), e < 0.02 ? 0.001 : 1, d.c); }); beads.done();
  } };
}

// ------------------------------------------------ the locked test: one rod for each cohort and one for the pooled result
export function test({ evidence }) {
  const g = new THREE.Group(), rows = evidence.external, X = i => (i - (rows.length - 1) / 2) * 1.55, y = v => mix(-2.75, 2.75, (v - 0.4) / 0.6);
  const gate = mesh(new THREE.BoxGeometry(6.9, 0.02, 1.6), phys({ color: 0xff5470, emissive: 0xff2850, emissiveIntensity: 1.3, transparent: true, opacity: 0.5 }), V(0, y(0.5)), false); gate.layers.set(1); g.add(gate);
  for (const t of [0.6, 0.7, 0.8, 0.9, 1]) g.add(mesh(new THREE.BoxGeometry(6.9, 0.008, 0.02), platinum(), V(0, y(t), -0.7), false));
  const parts = rows.map((d, i) => { const pooled = d.pooled, m = pooled ? platinum() : grape(), t = mesh(new THREE.CylinderGeometry(0.34, 0.34, 5.6, 64, 1, true), glass({ thickness: 0.1, side: THREE.DoubleSide }), V(X(i), 0)), r = rod(0.075, 1, m), b = pooled ? prism(0.4, 0.34, grape()) : ball(0.23, m); g.add(t, r, b, flat(0.34, 0.018, V(X(i), 2.8))); stand(g, X(i), 0.5, m); return { r, b }; });
  const tags = rows.flatMap((d, i) => [{ text: d.auc.toFixed(2), cls: 'big', at: V(X(i), 3.12), show: u => ease(u, 0.3, 0.5) * (1 - ease(u, 0.95, 1)) }, { text: d.label, cls: 'small', at: V(X(i), -3.3 - (i % 2) * 0.34, 0.5), show: always }]); tags.push({ text: 'chance', cls: 'rose', at: V(3.05, y(0.5) + 0.42, 0.6), show: always });
  return { group: g, tags, z: 15.4, update(u) { const k = wrap(u); parts.forEach(({ r, b }, i) => { const d = rows[i], e = ease(k, i * 0.12, 0.45 + i * 0.12), lo = y(mix(d.auc, d.low, e)), hi = y(mix(d.auc, d.high, e)); r.scale.y = Math.max(0.01, hi - lo); r.position.set(X(i), (hi + lo) / 2, 0); b.position.set(X(i), mix(-2.6, y(d.auc), e), 0); b.rotation.y = u * TAU; }); } };
}

// ------------------------------------------------ 5,000 random scores, and where the published one falls
export function random({ evidence }) {
  const g = new THREE.Group(), { counts, low, high, observed } = evidence.random, n = counts.length, top = Math.max(...counts), W = 6.4, x = v => ((v - low) / (high - low) - 0.5) * W, bars = many(n, new THREE.CylinderGeometry(0.5, 0.5, 1, 11), bead({ metalness: 0.2 })), c = new THREE.Color(), w = W / n; g.add(bars);
  const blade = mesh(new THREE.BoxGeometry(0.05, 5.2, 1.1), grape({ emissiveIntensity: 2.2 }), V(x(observed), 0)); g.add(blade); const base = mesh(new THREE.BoxGeometry(W + 0.6, 0.12, 1.3), platinum({ color: 0x3a3550, roughness: 0.3 }), V(0, -2.92)); g.add(base);
  return { group: g, tags: [{ text: 'published score', cls: 'big grape', at: V(x(observed), 2.95), show: always }, { text: '5,000 random scores', cls: 'ice', at: V(-1.4, 1.75), show: always }], z: 13, update(u) { const k = wrap(u); counts.forEach((v, i) => { const e = ease(k, i / n * 0.5, 0.5 + i / n * 0.5), h = v / top * 4.1 * e + 0.02; bars.put(i, V((i + 0.5) / n * W - W / 2, -2.86 + h / 2), V(w * 0.92, h, w * 0.92), c.copy(ICE).lerp(PLAT, 0.35 + 0.3 * hash(i))); }); bars.done(); blade.position.y = mix(5.5, -0.25, ease(k, 0.35, 0.8)); } };
}

// ------------------------------------------------ before and after adjustment for white cells
export function cells({ evidence }) {
  const g = new THREE.Group(), rows = evidence.adjusted, y = v => mix(-2.75, 2.75, (v - 0.4) / 0.6), X = i => (i - (rows.length - 1) / 2) * 1.7; const gate = mesh(new THREE.BoxGeometry(6.6, 0.02, 1.6), phys({ color: 0xff5470, emissive: 0xff2850, emissiveIntensity: 1.3, transparent: true, opacity: 0.5 }), V(0, y(0.5)), false); gate.layers.set(1); g.add(gate);
  const N = 90, dust = many(N * rows.length, new THREE.SphereGeometry(0.045, 14, 10), bead()), balls = rows.map((d, i) => { stand(g, X(i), 0.55, platinum()); const t = rod(0.018, 5.6, platinum(), V(X(i), 0)), ghost = ball(0.27, glass({ thickness: 0.3 }), V(X(i), y(d.before))), b = ball(0.24, grape()); g.add(t, ghost, b); return b; }); g.add(dust);
  const tags = rows.flatMap((d, i) => [{ text: d.label, cls: 'small', at: V(X(i), -3.3 - (i % 2) * 0.34, 0.5), show: always }, { text: `${d.before.toFixed(2)} → ${d.after.toFixed(2)}`, cls: 'mid', at: V(X(i), 3.1), show: always }]);
  return { group: g, tags, z: 15.4, update(u) { const e = ease(u, 0.2, 0.62) * (1 - ease(u, 0.93, 1)); rows.forEach((d, i) => { const h = y(mix(d.before, d.after, e)); balls[i].position.set(X(i), h, 0); for (let j = 0; j < N; j++) { const a = hash(j, i) * TAU + u * TAU, r = 0.35 + 0.35 * hash(j, i + 5) + e * 1.1 * hash(j, i + 9); dust.put(i * N + j, V(X(i) + Math.cos(a) * r, y(d.before) + (hash(j, i + 2) - 0.5) * 0.8 - e * 2.2 * hash(j, i + 4), Math.sin(a) * r), 1 - e * 0.85, j % 2 ? ICE : PLAT); } }); dust.done(); } };
}

// ------------------------------------------------ vasoplegia, where the two colours no longer part
export function boundary({ evidence }) {
  const g = new THREE.Group(), sets = evidence.boundary, all = sets.flatMap(s => s.scores), lo = Math.min(...all), hi = Math.max(...all), y = v => mix(-2.1, 2.4, (v - lo) / (hi - lo)), X = i => (i - (sets.length - 1) / 2) * 2.05, cols = [GRAPE, new THREE.Color(0xc08cff), ICE], R = 0.15;
  const items = sets.flatMap((s, i) => pack(s.scores, y, R).map(p => ({ p: V(X(i) + p.x, p.y), c: cols[i] }))), beads = many(items.length, new THREE.SphereGeometry(R, 40, 28), bead({ emissive: 0x201040, emissiveIntensity: 0.25 })); g.add(beads);
  sets.forEach((s, i) => { stand(g, X(i), 0.8, platinum()); g.add(mesh(new THREE.CylinderGeometry(0.78, 0.78, 5.5, 80, 1, true), glass({ thickness: 0.1, side: THREE.DoubleSide }), V(X(i), 0)), flat(0.78, 0.018, V(X(i), 2.75))); });
  return { group: g, tags: sets.map((s, i) => ({ text: s.label, cls: ['grape', '', 'ice'][i], at: V(X(i), 3.2), show: always })), z: 13.8, update(u) { const k = wrap(u); items.forEach((d, i) => { const e = ease(k, hash(i, 1) * 0.4, 0.6 + hash(i, 1) * 0.4); beads.put(i, V(d.p.x, mix(3.8, d.p.y, e), 0), e < 0.02 ? 0.001 : 1, d.c); }); beads.done(); } };
}
