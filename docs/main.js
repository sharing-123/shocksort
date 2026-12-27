import * as THREE from 'three';
import { RoomEnvironment } from 'three/addons/environments/RoomEnvironment.js';
import { Reflector } from 'three/addons/objects/Reflector.js';
import { EffectComposer } from 'three/addons/postprocessing/EffectComposer.js';
import { RenderPass } from 'three/addons/postprocessing/RenderPass.js';
import { BokehPass } from 'three/addons/postprocessing/BokehPass.js';
import { UnrealBloomPass } from 'three/addons/postprocessing/UnrealBloomPass.js';
import { ShaderPass } from 'three/addons/postprocessing/ShaderPass.js';
import { OutputPass } from 'three/addons/postprocessing/OutputPass.js';
import * as build from './scenes.js';
import { story } from './story.js';

const evidence = await fetch('evidence.json').then(r => r.json()), { ease } = build, $ = s => document.querySelector(s), CHAPTERS = story(evidence), capture = location.search.includes('capture');
let renderer;
try { renderer = new THREE.WebGLRenderer({ canvas: $('#gl'), antialias: false, preserveDrawingBuffer: capture, powerPreference: 'high-performance' }); } catch { document.body.className = 'plain'; $('#panel').innerHTML = CHAPTERS.map(c => `<section>${c.html}</section>`).join(''); throw new Error('WebGL is unavailable, so the page shows its text only'); }
await Promise.all(['400 40px Marcellus', '500 20px Figtree', '600 20px Figtree'].map(f => document.fonts.load(f)));
renderer.toneMapping = THREE.ACESFilmicToneMapping; renderer.toneMappingExposure = 1.05; renderer.shadowMap.enabled = true; renderer.shadowMap.type = THREE.PCFSoftShadowMap;
const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(31, 1, 0.1, 200); camera.layers.enable(1); /* the red line of chance is kept out of the reflection */ scene.fog = new THREE.Fog(0x0d0716, 18, 46);
scene.add(new THREE.Mesh(new THREE.SphereGeometry(90, 48, 32), new THREE.ShaderMaterial({ side: THREE.BackSide, depthWrite: false, fog: false,
  vertexShader: 'varying vec3 p; void main(){ p = normalize(position); gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }',
  fragmentShader: `varying vec3 p; float n(vec2 q){ return fract(sin(dot(q, vec2(12.9898, 78.233))) * 43758.5453); }
    void main(){ float h = p.y + 0.03; vec3 c = vec3(0.0060, 0.0030, 0.0115) + vec3(0.060, 0.016, 0.115) * exp(-h * h * 16.0) * exp(-pow(p.x + 0.22, 2.0) * 9.0) + vec3(0.012, 0.050, 0.085) * exp(-h * h * 22.0) * exp(-pow(p.x - 0.24, 2.0) * 9.0);
      gl_FragColor = vec4(c + (n(gl_FragCoord.xy) - 0.5) * 0.004, 1.0); }` })));
scene.environment = new THREE.PMREMGenerator(renderer).fromScene(new RoomEnvironment(), 0.03).texture; scene.environmentIntensity = 0.6;
const key = new THREE.SpotLight(0xf3ecff, 620, 40, 0.62, 0.8), left = new THREE.SpotLight(0x9a4bff, 460, 40, 0.9, 1), right = new THREE.SpotLight(0x5cc4ff, 380, 40, 0.9, 1);
key.position.set(4, 10, 8); left.position.set(-9, 4, -5); right.position.set(9, 4, -5); key.castShadow = true; key.shadow.mapSize.set(2048, 2048); key.shadow.radius = 9; key.shadow.bias = -0.0004; key.shadow.normalBias = 0.02; key.shadow.camera.near = 4; key.shadow.camera.far = 24; scene.add(key, left, right);

// A polished floor. The mirror blurs and fades with distance, and a second sheet takes the soft shadows.
const mirror = new Reflector(new THREE.PlaneGeometry(120, 90), { textureWidth: 1280, textureHeight: 640, clipBias: 0.002, multisample: 4 });
mirror.material.vertexShader = 'uniform mat4 textureMatrix; varying vec4 vUv; void main(){ vUv = textureMatrix * vec4(position, 1.0); gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }';
mirror.material.fragmentShader = `uniform sampler2D tDiffuse; varying vec4 vUv; void main(){ vec2 q = vUv.xy / vUv.w; vec3 c = vec3(0.0); float w = 0.0; for (int i = -3; i <= 3; i++) for (int j = -1; j <= 1; j++) { float k = exp(-float(i * i) * 0.18); c += texture2D(tDiffuse, q + vec2(float(j) * 0.0012, float(i) * 0.0028)).rgb * k; w += k; }
  gl_FragColor = vec4(c / w * 0.36 + vec3(0.0050, 0.0028, 0.0100), 1.0 - smoothstep(13.0, 38.0, vUv.w)); }`;
mirror.material.transparent = true; mirror.rotation.x = -Math.PI / 2; mirror.position.y = -3.01; scene.add(mirror);
// Reflector assumes a centred picture. Ours is shifted beside the text, and a mirror image has to shift the other way.
const reflect = mirror.onBeforeRender; mirror.onBeforeRender = (r, s, c) => { c.projectionMatrix.elements[8] *= -1; reflect(r, s, c); c.projectionMatrix.elements[8] *= -1; };
const shade = new THREE.Mesh(new THREE.PlaneGeometry(120, 90), new THREE.ShadowMaterial({ opacity: 0.55 })); shade.rotation.x = -Math.PI / 2; shade.position.y = -3; shade.receiveShadow = true; scene.add(shade);

const composer = new EffectComposer(renderer, new THREE.WebGLRenderTarget(4, 4, { type: THREE.HalfFloatType, samples: 4 })), blur = new BokehPass(scene, camera, { focus: 12, aperture: 0.0006, maxblur: 0.006 });
composer.addPass(new RenderPass(scene, camera)); composer.addPass(blur);
// Highlights on thin glass are far brighter than white. Without a ceiling they bloom into squares.
composer.addPass(new ShaderPass({ uniforms: { tDiffuse: { value: null } }, vertexShader: 'varying vec2 q; void main(){ q = uv; gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }', fragmentShader: 'uniform sampler2D tDiffuse; varying vec2 q; void main(){ gl_FragColor = min(texture2D(tDiffuse, q), vec4(2.2)); }' }));
composer.addPass(new UnrealBloomPass(new THREE.Vector2(1, 1), 0.3, 0.6, 0.9)); composer.addPass(new OutputPass());
const small = () => innerWidth <= 820;
function size() { const r = Math.min(devicePixelRatio, 2); renderer.setPixelRatio(r); composer.setPixelRatio(r); renderer.setSize(innerWidth, innerHeight, false); composer.setSize(innerWidth, innerHeight); }
addEventListener('resize', size); size();

const stages = CHAPTERS.map(c => { const s = build[c.id]({ evidence }); scene.add(s.group); return s; }), box = $('#tags'), v = new THREE.Vector3(), pointer = { x: 0, y: 0 };
stages.forEach(s => { s.nodes = s.tags.map(t => { const d = document.createElement('div'); d.textContent = t.text; d.className = 't ' + (t.cls || ''); return box.appendChild(d); }); });
const STEP = 13, sideOf = i => i % 2 ? -0.2 : 0.21;

// `s` is the depth of the zoom. At a whole number one stage fills the picture. Between two, the first opens up and the next grows out of its centre.
function draw(s, us, label = 1, side) {
  const i = Math.min(stages.length - 1, Math.floor(s)), k = Math.min(stages.length - 1, i + 1), f = s - i, w = innerWidth, h = innerHeight, far = small() ? 1.95 : Math.max(1, 1.95 / (w / h));
  const z = THREE.MathUtils.lerp(stages[i].z, stages[k].z, f) * far, u = us[f > 0.5 ? k : i], shift = small() ? 0 : side ?? THREE.MathUtils.lerp(sideOf(i), sideOf(k), ease(f, 0, 1));
  camera.aspect = w / h; camera.position.set(Math.sin(u * 6.2832) * 0.32 + pointer.x * 1.1, 0.55 + pointer.y * 0.5, z); camera.lookAt(0, 0, 0); camera.setViewOffset(w, h, -shift * w, small() ? h * 0.2 : 0, w, h); camera.updateProjectionMatrix(); camera.updateMatrixWorld();
  blur.uniforms.focus.value = z; blur.uniforms.aspect.value = w / h;
  stages.forEach((g, j) => {
    const d = s - j; g.group.visible = d > -0.62 && d < 0.66; if (g.group.visible) { g.group.scale.setScalar(Math.pow(STEP, d)); g.group.rotation.y = d * 0.9; g.update(us[j]); g.group.updateWorldMatrix(true, false); }
    const near = label * (1 - ease(Math.abs(d), 0.03, 0.14));
    g.tags.forEach((t, m) => { const o = g.group.visible ? near * t.show(us[j]) : 0, n = g.nodes[m]; n.style.opacity = o; if (o > 0) { v.copy(t.at).applyMatrix4(g.group.matrixWorld).project(camera); const half = n.offsetWidth / 2 + 12; n.style.transform = `translate(${Math.min(w - half, Math.max(half, (v.x + 1) / 2 * w)).toFixed(1)}px, ${Math.min(h - 26, Math.max(small() ? 66 : 28, (1 - v.y) / 2 * h)).toFixed(1)}px) translate(-50%, -50%)`; } });
  });
  composer.render();
}
const panel = $('#panel'); let shown = '';
function write(html, cls, opacity = 1) { if (html !== shown) { panel.innerHTML = html; shown = html; } panel.className = cls; document.body.classList.toggle('flip', cls === 'right'); panel.style.opacity = opacity; }
function travel(s, us) { const i = Math.round(s); draw(s, us); write(CHAPTERS[i].html, i % 2 ? 'right' : 'left', 1 - ease(Math.abs(s - i), 0.03, 0.2)); }
const pace = t => { const x = t * (CHAPTERS.length - 1), i = Math.floor(x); return i + ease(x - i, 0.34, 1); };

let words;
window.shot = {
  chapters: CHAPTERS.map(({ id, seconds }) => ({ id, seconds })),
  clip(id, u) { travel(CHAPTERS.findIndex(c => c.id === id), CHAPTERS.map(() => u)); },
  // The pointer is filmed too: it sways the view as a visitor would.
  touch(id, u) { pointer.x = Math.sin(u * 6.2832) * 0.9; pointer.y = Math.cos(u * 6.2832) * 0.6; this.clip(id, 0.7); $('#cursor').style.cssText = `opacity:1;transform:translate(${(pointer.x + 1) / 2 * innerWidth}px,${(1 - pointer.y) / 2 * innerHeight}px)`; pointer.x = pointer.y = 0; },
  journey(t) { const x = t * (CHAPTERS.length - 1) * 1.04; travel(pace(Math.min(1, t * 1.04)), CHAPTERS.map((_, i) => Math.min(0.92, Math.max(0, 0.7 + (x - i) * 0.4)))); },
  banner(u) {
    document.body.className = 'banner'; if (!words) { words = build.type('shocksort', 1.5); words.position.set(0, -1.95, 2.2); scene.add(words); }
    words.rotation.y = Math.sin(u * 6.2832) * 0.07; stages[0].z = 12.8; draw(0, CHAPTERS.map(() => u), 0, 0); write(CHAPTERS[0].banner, '');
  },
};
if (!capture) {
  $('#scroll').style.height = CHAPTERS.length * 170 + 'vh';
  const still = matchMedia('(prefers-reduced-motion: reduce)').matches, want = { x: 0, y: 0 }; let at = 0;
  if (!still) addEventListener('pointermove', e => { want.x = e.clientX / innerWidth * 2 - 1; want.y = 1 - e.clientY / innerHeight * 2; });
  const rail = $('#rail'), stops = CHAPTERS.map((c, i) => { const b = document.createElement('button'); b.innerHTML = `<i></i><span>${c.name}</span>`; b.onclick = () => scrollTo({ top: (i + 0.1) / (CHAPTERS.length - 1) * (document.documentElement.scrollHeight - innerHeight), behavior: still ? 'auto' : 'smooth' }); return rail.appendChild(b); });
  const tick = now => {
    const to = pace(scrollY / Math.max(1, document.documentElement.scrollHeight - innerHeight)); at += (to - at) * (still ? 1 : 0.09); pointer.x += (want.x - pointer.x) * 0.05; pointer.y += (want.y - pointer.y) * 0.05;
    travel(still ? Math.round(at) : at, CHAPTERS.map(c => still ? 0.8 : now / 1000 / c.seconds % 1)); stops.forEach((b, i) => b.classList.toggle('on', i === Math.round(at))); requestAnimationFrame(tick);
  }; requestAnimationFrame(tick);
}
window.ready = true;
