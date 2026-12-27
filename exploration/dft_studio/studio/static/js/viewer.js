/* 3D crystal viewer. WebGL2: spheres are ray-cast (perfectly round at any zoom), bonds and cell edges are cylinders, isosurfaces are
   meshes made by marching tetrahedra. Drag turns, wheel zooms once the picture was clicked, right-drag or shift-drag moves, clicks read an atom, a distance, an angle. */
import { LESS, MORE } from './colors.js';
import { save } from './dialogs.js';
import { clear, css, h, icon } from './dom.js';
import { select } from './fields.js';
import { keep, S } from './state.js';

const CPK = {
  H: '#e8e8ea',
  He: '#d9ffff',
  Li: '#a86bd6',
  Be: '#a8d600',
  B: '#f2a7a2',
  C: '#54585e',
  N: '#3a5fd9',
  O: '#e0332b',
  F: '#6fd04a',
  Ne: '#a5dbe8',
  Na: '#9a5bd0',
  Mg: '#4fae3a',
  Al: '#a9a3a8',
  Si: '#d9b48a',
  P: '#f08a24',
  S: '#e5c52b',
  Cl: '#35c93a',
  Ar: '#74c6d6',
  K: '#8547bf',
  Ca: '#52c43f',
  Sc: '#c4c4c8',
  Ti: '#aeb3b8',
  V: '#9b9ba2',
  Cr: '#7f91bd',
  Mn: '#8f71bb',
  Fe: '#d2632f',
  Co: '#e07f95',
  Ni: '#55bf55',
  Cu: '#c47a38',
  Zn: '#7a7fab',
  Ga: '#c08c8c',
  Ge: '#6a9393',
  As: '#b678d8',
  Se: '#f2a01c',
  Br: '#a03427',
  Kr: '#5fb5cc',
  Rb: '#6d33a6',
  Sr: '#3fbf4c',
  Y: '#86dcdc',
  Zr: '#83c6c6',
  Nb: '#6dabb0',
  Mo: '#51a5a8',
  Ru: '#2d8d8d',
  Rh: '#1d8090',
  Pd: '#19708a',
  Ag: '#b4b9c1',
  Cd: '#e6cd87',
  In: '#a37573',
  Sn: '#6d8895',
  Sb: '#a067b8',
  Te: '#cf7a12',
  I: '#8a1d8f',
  Xe: '#4a9db0',
  Cs: '#59238c',
  Ba: '#2faa2f',
  La: '#70bfe0',
  Hf: '#59b4e6',
  Ta: '#57a4e6',
  W: '#3b86c4',
  Re: '#3a7ba8',
  Os: '#386c94',
  Ir: '#2c5c86',
  Pt: '#b9bcc6',
  Au: '#e8b923',
  Hg: '#a9a9bf',
  Tl: '#a35549',
  Pb: '#5b5f66',
  Bi: '#9650ab',
  X: '#f4a',
  Eu: '#61e7c7',
  Gd: '#45e2c7',
  Er: '#24d18f',
};
const RAD = {
  H: 0.31,
  Li: 1.28,
  Be: 0.96,
  B: 0.84,
  C: 0.76,
  N: 0.71,
  O: 0.66,
  F: 0.57,
  Na: 1.66,
  Mg: 1.41,
  Al: 1.21,
  Si: 1.11,
  P: 1.07,
  S: 1.05,
  Cl: 1.02,
  K: 2.03,
  Ca: 1.76,
  Ga: 1.22,
  Ge: 1.2,
  As: 1.19,
  Se: 1.2,
  Br: 1.2,
  Sr: 1.95,
  In: 1.42,
  Sn: 1.39,
  Sb: 1.39,
  Te: 1.38,
  I: 1.39,
  Cs: 2.44,
  Ba: 2.15,
  Pb: 1.46,
  Bi: 1.48,
};
/* places of a lattice have names of their own instead of elements */
const PLACES = ['#5b82f5', '#f08a4b', '#2fb89a', '#e6b32e', '#e07aa8', '#7c6ae0'];
export const elColor = e => CPK[e] || PLACES[[...e].reduce((n, c) => n + c.charCodeAt(0), 1) % 6];
export const elRad = e => RAD[e] || 1.4;
export const rgb = c => [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16) / 255);
export const V = {
  sub: (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]],
  add: (a, b) => [a[0] + b[0], a[1] + b[1], a[2] + b[2]],
  mul: (a, s) => [a[0] * s, a[1] * s, a[2] * s],
  dot: (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2],
  len: a => Math.hypot(a[0], a[1], a[2]),
  cross: (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]],
  norm: a => {
    const l = Math.hypot(...a) || 1;
    return [a[0] / l, a[1] / l, a[2] / l];
  },
  frac: (f, C) => [0, 1, 2].map(k => f[0] * C[0][k] + f[1] * C[1][k] + f[2] * C[2][k]),
};
const VS_S = `#version 300 es
in vec2 q;in vec3 c;in float r;in vec3 k;in float id;uniform mat3 R;uniform vec3 o;uniform float s,asp;out vec2 u;out vec3 col;out vec3 vc;out float rr;
void main(){vec3 p=R*(c-o);vc=p;rr=r;u=q*1.02;col=k;vec2 x=(p.xy+u*r)*s;gl_Position=vec4(x.x/asp,x.y,-p.z*.002,1.);}`;
const LIGHT = `vec3 shade(vec3 col,vec3 n,float z){vec3 l=normalize(vec3(.35,.55,.85));float d=max(dot(n,l),0.);float a=.5+.5*n.y;float sp=pow(max(reflect(-l,n).z,0.),42.);float rim=pow(1.-max(n.z,0.),3.);vec3 c=col*(.34+.12*a+.66*d)+vec3(sp*.33);c=mix(c,col*.45,rim*.4);return mix(c,bg,clamp((zf-z)*fog,0.,.62));}`;
const FS_S = `#version 300 es
precision highp float;in vec2 u;in vec3 col;in vec3 vc;in float rr;uniform vec3 bg;uniform float zf,fog,alpha;out vec4 f;${LIGHT}
void main(){float d=dot(u,u);float w=fwidth(d);if(d>1.)discard;float z=sqrt(1.-d);vec3 n=vec3(u,z);float pz=vc.z+z*rr;gl_FragDepth=.5-pz*.001;f=vec4(shade(col,n,pz),clamp((1.-d)/w+.25,0.,1.));}`;
const VS_M = `#version 300 es
in vec3 p;in vec3 n;in vec3 a;in vec3 b;in float r;in vec3 k;uniform mat3 R;uniform vec3 o;uniform float s,asp,tip;uniform int mode;out vec3 nn;out vec3 col;out float pz;
void main(){vec3 w,m;if(mode==0){vec3 d=b-a;float L=length(d);vec3 z=d/max(L,1e-6);vec3 h=abs(z.x)<.9?vec3(1,0,0):vec3(0,1,0);vec3 x=normalize(cross(z,h));vec3 y=cross(z,x);float q=r*(1.-tip*p.z);w=a+x*p.x*q+y*p.y*q+d*p.z;m=x*n.x+y*n.y+z*tip*r/max(L,1e-6);}else{w=p;m=n;}vec3 v=R*(w-o);nn=R*m;pz=v.z;col=k;gl_Position=vec4(v.x*s/asp,v.y*s,-v.z*.002,1.);}`;
const FS_M = `#version 300 es
precision highp float;in vec3 nn;in vec3 col;in float pz;uniform vec3 bg;uniform float zf,fog,alpha,plain;out vec4 f;${LIGHT}
void main(){vec3 n=normalize(nn);if(n.z<0.)n=-n;gl_FragDepth=.5-pz*.001;f=plain>1.5?vec4(col,alpha):plain>.5?vec4(col*(.5+.54*pow(.5+.5*dot(n,normalize(vec3(.35,.55,.85))),1.5)),alpha):vec4(shade(col,n,pz),alpha+(1.-alpha)*.5*pow(1.-n.z,2.));}`;
/* isosurface of a periodic grid (fractional space) by marching tetrahedra -> {pos, nor} in Cartesian coordinates */
/* surface where a 3D array crosses `level`. o.origin: corner of the array; o.periodic false: the array ends at its edges */
export function isosurface(D, sh, C, level, o = {}) {
  const [nx, ny, nz] = sh;
  const origin = o.origin || [0, 0, 0];
  const last = o.periodic === false ? 1 : 0;
  const at = (i, j, k) =>
    D[(((i % nx) + nx) % nx) * ny * nz + (((j % ny) + ny) % ny) * nz + (((k % nz) + nz) % nz)];
  const pos = [];
  const nor = [];
  const inv = inv3(C);
  const TET = [
    [0, 5, 1, 6],
    [0, 1, 2, 6],
    [0, 2, 3, 6],
    [0, 3, 7, 6],
    [0, 7, 4, 6],
    [0, 4, 5, 6],
  ];
  const CN = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
  ];
  const grad = (i, j, k) => [
    (at(i + 1, j, k) - at(i - 1, j, k)) * nx,
    (at(i, j + 1, k) - at(i, j - 1, k)) * ny,
    (at(i, j, k + 1) - at(i, j, k - 1)) * nz,
  ];
  const val = new Array(8);
  const cart = f => V.add(origin, V.frac([f[0] / nx, f[1] / ny, f[2] / nz], C));
  const gc = g =>
    V.norm(
      [0, 1, 2].map(r => -(g[0] * inv[r][0] + g[1] * inv[r][1] + g[2] * inv[r][2]) * Math.sign(level || 1)),
    );
  for (let i = 0; i < nx - last; i++)
    for (let j = 0; j < ny - last; j++)
      for (let k = 0; k < nz - last; k++) {
        let lo = 0;
        for (let c = 0; c < 8; c++) {
          val[c] = at(i + CN[c][0], j + CN[c][1], k + CN[c][2]);
          if (val[c] > level) lo++;
        }
        if (!lo || lo === 8) continue;
        const mid = (a, b) => {
          const t = (level - val[a]) / (val[b] - val[a] || 1e-12);
          const A = CN[a];
          const B = CN[b];
          const ga = grad(i + A[0], j + A[1], k + A[2]);
          const gb = grad(i + B[0], j + B[1], k + B[2]);
          return [
            cart([i + A[0] + t * (B[0] - A[0]), j + A[1] + t * (B[1] - A[1]), k + A[2] + t * (B[2] - A[2])]),
            gc([0, 1, 2].map(m => ga[m] + t * (gb[m] - ga[m]))),
          ];
        };
        const tri = (...v) => {
          for (const [p, n] of v) {
            pos.push(...p);
            nor.push(...n);
          }
        };
        for (const T of TET) {
          const up = T.filter(c => val[c] > level);
          const dn = T.filter(c => val[c] <= level);
          if (up.length === 1 || up.length === 3) {
            const [a, r] = up.length === 1 ? [up[0], dn] : [dn[0], up];
            tri(mid(a, r[0]), mid(a, r[1]), mid(a, r[2]));
          } else if (up.length === 2) {
            const p = mid(up[0], dn[0]);
            const q = mid(up[0], dn[1]);
            const r = mid(up[1], dn[1]);
            const s = mid(up[1], dn[0]);
            tri(p, q, r);
            tri(p, r, s);
          }
        }
      }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor) };
}
function inv3(C) {
  const [a, b, c] = C;
  const v = V.dot(a, V.cross(b, c));
  const x = V.mul(V.cross(b, c), 1 / v);
  const y = V.mul(V.cross(c, a), 1 / v);
  const z = V.mul(V.cross(a, b), 1 / v);
  return [
    [x[0], y[0], z[0]],
    [x[1], y[1], z[1]],
    [x[2], y[2], z[2]],
  ];
}
/* places that are taken, within a few hundredths of an Å */
class Places {
  constructor() {
    this.taken = new Set();
  }
  has(p) {
    const near = p.map(x => [...new Set([-0.03, 0.03].map(e => Math.floor((x + e) * 10)))]);
    return near[0].some(i => near[1].some(j => near[2].some(k => this.taken.has(`${i},${j},${k}`))));
  }
  /* true if the place was free */
  add(p) {
    if (this.has(p)) return false;
    this.taken.add(p.map(x => Math.floor(x * 10)).join());
    return true;
  }
}
/* Where the atoms of a vibration are: (place at rest, number in d.atoms, time in rad) -> place. The wave runs through the crystal as
   exp(2πi q·x) with the whole position x, so a copy in the next cell swings later, and at the border of the zone the opposite way. */
export function swinging(d, vec, q, amp) {
  const inv = inv3(d.cell);
  const wave = [0, 1, 2].map(r => 2 * Math.PI * V.dot(inv[r], q));
  return (p, i, time) => {
    const v = vec[d.owner ? d.owner[i] : i];
    const a = V.dot(wave, p) - time;
    return V.add(
      p,
      v.map(z => amp * (z[0] * Math.cos(a) - z[1] * Math.sin(a))),
    );
  };
}
/* an atom colour moved towards the background, for atoms that are only context */
const pale = c => {
  const bg = document.documentElement.dataset.theme === 'dark' ? 0.13 : 0.95;
  return rgb(c).map(x => 0.35 * x + 0.65 * bg);
};
/* new Viewer(): .el is the DOM node; set({cell, atoms: [[el, x, y, z]], bonds: [[i, j]], near: neighbours outside the cell, spins: moment of each atom,
   axis}); iso([{grid, level, color}]); vectors([[x,y,z]]). Options: height, cells: how many at first, a key of CELLS, bare: without the row of controls, still: without the buttons in the corner */
export const CELLS = { 1: [1, 1, 1], 2: [2, 2, 2], 3: [3, 3, 3], p: [2, 2, 1], l: [4, 4, 1], c: [6, 1, 1] };
export class Viewer {
  constructor(o = {}) {
    this.o = o;
    this.R = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    this.zoom = 1;
    this.pan = [0, 0];
    this.style = o.style || keep.get('style', 'ball');
    this.rep = CELLS[o.cells || '1'];
    this.showCell = true;
    this.meshes = [];
    this.arrows = null;
    this.off = null; // how far each atom is drawn from its place: [x, y, z] in Å
    this.phase = null;
    this.spin = false;
    this.mark = new Set();
    this.guest = null; // a Set of atoms that keep their colour while the others go pale
    this.canvas = h('canvas', { tabindex: 0, 'aria-label': 'Crystal structure in 3D. Arrow keys turn it.' });
    this.leg = h('div.leg');
    this.info = h('div.pickinfo', { 'aria-live': 'polite' });
    this.picked = [];
    this.bar = h('div.bar');
    this.el = h(
      'div.viewer',
      { style: o.height ? { height: o.height + 'px' } : null },
      this.canvas,
      this.leg,
      this.info,
      this.bar,
    );
    this.el.viewer = this; // for the tests
    const gl = (this.gl = this.canvas.getContext('webgl2', {
      antialias: true,
      alpha: false,
      preserveDrawingBuffer: true,
    }));
    if (!gl) {
      this.canvas.replaceWith(
        h('div.empty', h('p', 'This browser has no WebGL2, so the 3D view is off. Everything else works.')),
      );
    } else {
      this.ps = this.prog(VS_S, FS_S);
      this.pm = this.prog(VS_M, FS_M);
      this.buf = {};
      const n = 14;
      const cy = [];
      for (let i = 0; i < n; i++) {
        const a = (2 * Math.PI * i) / n;
        const b = (2 * Math.PI * (i + 1)) / n;
        const p = [Math.cos(a), Math.sin(a)];
        const q = [Math.cos(b), Math.sin(b)];
        cy.push(
          ...p,
          0,
          ...p,
          0,
          ...q,
          0,
          ...q,
          0,
          ...q,
          1,
          ...q,
          0,
          ...p,
          0,
          ...p,
          0,
          ...q,
          1,
          ...q,
          0,
          ...p,
          1,
          ...p,
          0,
        );
      }
      this.cyl = new Float32Array(cy);
      this.ncyl = n * 6;
      this.events();
    }
    if (!o.bare) {
      this.el.classList.add('barred');
      this.controls(o);
    }
    if (gl && !o.still) this.corner();
    this.look([1, 0.55, 0.32]);
    const ro = new ResizeObserver(() => this.draw());
    ro.observe(this.el);
    /* what is scrolled out of the window stands still */
    this.seen = true;
    const eye = new IntersectionObserver(L => (this.seen = L[L.length - 1].isIntersecting));
    eye.observe(this.el);
    S.cleanup.push(() => {
      ro.disconnect();
      eye.disconnect();
      cancelAnimationFrame(this.raf);
      this.dead = true;
      const x = gl && gl.getExtension('WEBGL_lose_context');
      if (x) x.loseContext();
    });
    this.media = () => this.draw();
    window.addEventListener('themechange', this.media);
    S.cleanup.push(() => window.removeEventListener('themechange', this.media));
  }
  prog(v, f) {
    const gl = this.gl;
    const p = gl.createProgram();
    for (const [t, s] of [
      [gl.VERTEX_SHADER, v],
      [gl.FRAGMENT_SHADER, f],
    ]) {
      const x = gl.createShader(t);
      gl.shaderSource(x, s);
      gl.compileShader(x);
      if (!gl.getShaderParameter(x, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(x));
      gl.attachShader(p, x);
    }
    gl.linkProgram(p);
    return p;
  }
  controls(o) {
    const b = (t, f, title) => h('button', { type: 'button', title, onclick: f }, t);
    const axis = (t, i) =>
      b(
        t,
        () => {
          const C = this.data && this.data.cell;
          this.look(C ? C[i] : [1, 0, 0], C ? C[(i + 2) % 3] : null);
          this.draw();
        },
        `Look along ${t}`,
      );
    const st = select(
      [
        ['ball', 'Balls and sticks'],
        ['fill', 'Space filling'],
        ['stick', 'Sticks'],
        ['poly', 'Polyhedra'],
      ],
      this.style,
      v => {
        this.style = v;
        keep.set('style', v);
        this.build();
      },
      { 'aria-label': 'Drawing style' },
    );
    const rp = select(
      [
        ['1', '1 cell'],
        ['2', '2 × 2 × 2'],
        ['3', '3 × 3 × 3'],
        ['p', '2 × 2 × 1'],
        ['l', '4 × 4 × 1'],
        ['c', '6 × 1 × 1'],
      ],
      o.cells || '1',
      v => {
        this.rep = CELLS[v];
        this.build();
        this.fit();
      },
      { 'aria-label': 'Cells shown' },
    );
    this.repSel = rp;
    const sp = b(
      'Turn',
      () => {
        this.spin = !this.spin;
        sp.setAttribute('aria-pressed', String(this.spin));
        this.loop();
      },
      'Keep turning',
    );
    this.bar.append(
      h('span', 'Along'),
      axis('a', 0),
      axis('b', 1),
      axis('c', 2),
      st,
      ...(o.piece ? [] : [rp]),
      sp,
      b(
        'Image',
        () => {
          this.draw();
          this.canvas.toBlob(x => save('structure.png', x));
        },
        'Save as picture',
      ),
    );
  }
  /* full screen and back to the first view, on every 3D picture */
  corner() {
    const b = (path, title, f) =>
      h('button', { type: 'button', title, 'aria-label': title, onclick: f }, icon(path));
    const GROW = '<path d="M4 9V4h5M20 9V4h-5M4 15v5h5M20 15v5h-5"/>';
    const SHRINK = '<path d="M9 4v5H4M15 4v5h5M9 20v-5H4M15 20v-5h5"/>';
    const big = b(GROW, 'Full screen', () => size(!this.el.classList.contains('full')));
    const escape = e => {
      if (e.key !== 'Escape') return;
      e.stopPropagation();
      size(false);
    };
    const size = on => {
      this.el.classList.toggle('full', on);
      document.documentElement.classList.toggle('covered', on);
      clear(big, icon(on ? SHRINK : GROW));
      big.title = on ? 'Back to the page (Esc)' : 'Full screen';
      big.setAttribute('aria-label', big.title);
      window[on ? 'addEventListener' : 'removeEventListener']('keydown', escape, true);
      this.draw();
    };
    S.cleanup.push(() => size(false));
    this.el.append(
      h(
        'div.corner',
        b('<path d="M4 12a8 8 0 1 0 2.6-5.9M4 4v4.5h4.5"/>', 'Back to the first view', () => {
          if (this.first) this.R = [...this.first];
          this.home();
          this.draw();
        }),
        big,
      ),
    );
    if (keep.get('turned')) return;
    const finger = matchMedia('(pointer: coarse)').matches;
    this.hint = h(
      'div.hint',
      finger ? 'Drag to turn, two fingers to zoom' : 'Drag to turn, then scroll to zoom, shift-drag to move',
    );
    if (this.el.classList.contains('barred')) this.bar.prepend(this.hint);
    else this.el.append(this.hint);
  }
  look(d, up) {
    const z = V.norm(d);
    let u = up || [0, 0, 1];
    if (Math.abs(V.dot(z, V.norm(u))) > 0.98) u = [0, 1, 0];
    if (Math.abs(V.dot(z, V.norm(u))) > 0.98) u = [1, 0, 0];
    const x = V.norm(V.cross(u, z));
    const y = V.cross(z, x);
    this.R = [x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]];
    this.first = this.first || [...this.R];
  }
  turn(ax, ay) {
    const c = Math.cos(ax);
    const s = Math.sin(ax);
    const d = Math.cos(ay);
    const t = Math.sin(ay);
    const M = [d, 0, t, s * t, c, -s * d, -c * t, s, c * d];
    const R = this.R;
    const N = new Array(9);
    for (let i = 0; i < 3; i++)
      for (let j = 0; j < 3; j++)
        N[j * 3 + i] = M[i * 3] * R[j * 3] + M[i * 3 + 1] * R[j * 3 + 1] + M[i * 3 + 2] * R[j * 3 + 2];
    this.R = N;
  }
  /* at: the place on the canvas (0 to 1 from the left and the top) that stays where it is */
  magnify(times, at = [0.5, 0.5]) {
    const old = this.scale();
    this.zoom = Math.max(0.2, Math.min(25, this.zoom * times));
    const c = this.canvas;
    const shift = 1 / this.scale() - 1 / old;
    this.pan[0] += ((at[0] * 2 - 1) * c.clientWidth * shift) / Math.max(1, c.clientHeight);
    this.pan[1] += (1 - at[1] * 2) * shift;
  }
  /* where an event lies on the canvas */
  place(e) {
    const r = this.canvas.getBoundingClientRect();
    return [(e.clientX - r.left) / r.width, (e.clientY - r.top) / r.height];
  }
  events() {
    const c = this.canvas;
    let p = null;
    let moved = 0;
    const pts = new Map();
    c.addEventListener('contextmenu', e => e.preventDefault());
    c.addEventListener('pointerdown', e => {
      moved = pts.size ? 4 : 0; // two fingers are never a click
      pts.set(e.pointerId, [e.clientX, e.clientY]);
      p = [e.clientX, e.clientY];
      c.setPointerCapture(e.pointerId);
    });
    c.addEventListener('pointermove', e => {
      if (!pts.has(e.pointerId)) return;
      if (pts.size === 2) {
        const o = [...pts.entries()].find(([k]) => k !== e.pointerId)[1];
        const a = pts.get(e.pointerId);
        const d0 = Math.hypot(a[0] - o[0], a[1] - o[1]);
        const d1 = Math.hypot(e.clientX - o[0], e.clientY - o[1]);
        this.magnify(Math.max(0.8, Math.min(1.25, d1 / (d0 || 1))), this.place(e));
        pts.set(e.pointerId, [e.clientX, e.clientY]);
        return this.draw();
      }
      const dx = e.clientX - p[0];
      const dy = e.clientY - p[1];
      p = [e.clientX, e.clientY];
      pts.set(e.pointerId, p);
      moved += Math.abs(dx) + Math.abs(dy);
      if (e.buttons === 2 || e.shiftKey) {
        const s = 2 / (c.clientHeight * this.scale());
        this.pan[0] += dx * s;
        this.pan[1] -= dy * s;
      } else this.turn(dy * 0.0085, dx * 0.0085);
      if (this.o.bare) this.spin = false; // it turned by itself until someone took hold of it
      if (moved > 60 && this.hint) {
        keep.set('turned', true);
        this.hint.style.visibility = 'hidden'; // its line stays: the drawing must not jump under the mouse
        this.hint = null;
      }
      this.draw();
    });
    c.addEventListener('pointerup', e => {
      pts.delete(e.pointerId);
      if (pts.size)
        p = [...pts.values()][0]; // the finger that stays goes on turning from where it is
      else if (moved < 4) this.click(e);
    });
    c.addEventListener('pointercancel', e => pts.delete(e.pointerId));
    c.addEventListener('pointerleave', () => c.matches(':focus-visible') || c.blur());
    c.addEventListener(
      'wheel',
      e => {
        /* the wheel belongs to the page until the picture was clicked or turned */
        const mine = document.activeElement === c || e.ctrlKey || this.el.classList.contains('full');
        if (!mine) return;
        e.preventDefault();
        this.magnify(Math.exp(-e.deltaY * 0.0012), this.place(e));
        this.draw();
      },
      { passive: false },
    );
    c.addEventListener('dblclick', () => {
      this.home();
      this.draw();
    });
    c.addEventListener('keydown', e => {
      const k = { ArrowLeft: [0, -0.12], ArrowRight: [0, 0.12], ArrowUp: [-0.12, 0], ArrowDown: [0.12, 0] }[
        e.key
      ];
      if (k) {
        this.turn(...k);
        this.draw();
        e.preventDefault();
      }
      if (e.key === '+' || e.key === '-') {
        this.magnify(e.key === '+' ? 1.15 : 0.87);
        this.draw();
      }
    });
  }
  set(d, keepView) {
    this.data = d;
    this.unpick();
    if (!keepView) {
      this.meshes = [];
      this.arrows = null;
      this.first = null;
    }
    const els = [...new Set(d.atoms.map(a => a[0]))];
    clear(
      this.leg,
      els.slice(0, 9).map(e => h('span', h('i', { style: { background: elColor(e) } }), e)),
    );
    if (d.cell && !keepView) {
      const n = V.norm(V.cross(d.cell[0], d.cell[1]));
      const f = V.norm(V.cross(d.cell[1], d.cell[2]));
      this.look(V.add(V.add(f, V.mul(n, 0.32)), V.mul(V.norm(d.cell[1]), 0.24)), n);
    }
    this.first = this.first || [...this.R];
    this.build();
    if (!keepView) this.fit();
    return this;
  }
  build() {
    const d = this.data;
    if (!d) return;
    const [na, nb, nc] = this.rep;
    const C = d.cell;
    this.sph = [];
    this.sticks = [];
    this.shafts = [];
    this.heads = [];
    this.hulls = [];
    this.rims = [];
    const largest = Math.max(1e-9, ...(d.spins || []).map(Math.abs));
    const seen = new Set();
    const places = new Places();
    const solid = this.style === 'poly';
    const thin = d.spins ? 0.035 : this.style === 'stick' ? 0.16 : solid ? 0.05 : 0.095;
    const size = el =>
      this.style === 'stick'
        ? 0.16
        : this.style === 'fill'
          ? elRad(el) * 1.35
          : solid
            ? elRad(el) * 0.16 + 0.08
            : elRad(el) * 0.33 + 0.13;
    const join = (A, B, a, b) => {
      const M = V.mul(V.add(A, B), 0.5);
      const key = [A, B]
        .map(p => p.map(x => x.toFixed(2)).join())
        .sort()
        .join('b');
      if (seen.has(key)) return;
      seen.add(key);
      this.sticks.push(
        [A, M, thin, rgb(elColor(d.atoms[a][0])), a, b],
        [B, M, thin, rgb(elColor(d.atoms[b][0])), b, a],
      );
    };
    const around = solid ? neighbours(d) : null;
    /* the atoms outside the cell that finish the surroundings of those inside; for polyhedra also of those on its border */
    const outer = this.style === 'fill' || d.spins ? [] : (d.near || []).filter(q => solid || !q[5]);
    const shifts = [];
    for (let i = 0; i < na; i++)
      for (let j = 0; j < nb; j++)
        for (let k = 0; k < nc; k++) {
          const T = C ? V.frac([i, j, k], C) : [0, 0, 0];
          const m = d.atoms.map((a, q) => {
            const p = V.add([a[1], a[2], a[3]], T);
            const r = size(a[0]);
            if (places.add(p)) {
              const m = d.spins ? d.spins[q] / largest : null;
              const plain = m !== null && Math.abs(m) < 0.08;
              this.sph.push({ p, r: m === null ? r : plain ? 0.13 : 0.3, el: a[0], i: q, plain });
              if (m && !plain) this.moment(p, m, d.axis);
            }
            return p;
          });
          if (this.style !== 'fill')
            for (const [a, b] of d.bonds || []) {
              /* with moments: only the bonds between a magnetic atom and its other neighbours */
              if (d.spins && Math.abs(d.spins[a]) > 0.3 === Math.abs(d.spins[b]) > 0.3) continue;
              join(m[a], m[b], a, b);
            }
          shifts.push([T, m]);
        }
    for (const [T, m] of shifts) {
      for (const [a, b, ...at] of outer) {
        const p = V.add(at.slice(0, 3), T);
        if (places.add(p)) {
          this.sph.push({ p, r: size(d.atoms[b][0]), el: d.atoms[b][0], i: b });
        }
        join(m[a], p, a, b);
      }
      /* bonds from one cell to the next, where both atoms are drawn */
      if (shifts.length > 1 && this.style !== 'fill')
        for (const [a, b, ...at] of d.links || []) {
          if (d.spins && Math.abs(d.spins[a]) > 0.3 === Math.abs(d.spins[b]) > 0.3) continue;
          const p = V.add(at.slice(0, 3), T);
          if (places.has(p)) join(m[a], p, a, b);
        }
      for (const [a, P] of around || []) {
        const key = 'h' + m[a].map(x => x.toFixed(2)).join();
        if (seen.has(key)) continue;
        seen.add(key);
        const body = hull(
          P.map(p => V.add(p, T)),
          rgb(elColor(d.atoms[a][0])),
        );
        this.hulls.push(body);
        this.rims.push(...body.rims);
      }
    }
    this.edges = [];
    if (this.showCell && C && !d.nocell) {
      const F = [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [1, 0, 1],
        [0, 1, 1],
        [1, 1, 1],
      ].map(f => V.frac(f, C));
      for (const [a, b] of [
        [0, 1],
        [0, 2],
        [0, 3],
        [1, 4],
        [1, 5],
        [2, 4],
        [2, 6],
        [3, 5],
        [3, 6],
        [4, 7],
        [5, 7],
        [6, 7],
      ])
        this.edges.push([F[a], F[b]]);
    }
    this.up = null;
    this.draw();
  }
  /* a magnetic moment: an arrow through the atom, one colour for each sense */
  moment(p, m, axis) {
    const u = V.mul(V.norm(axis || [0, 0, 1]), Math.sign(m));
    const color = rgb(m > 0 ? MORE : LESS);
    const half = 0.75 + 0.55 * Math.abs(m);
    const neck = V.add(p, V.mul(u, half - 0.62));
    this.shafts.push([V.add(p, V.mul(u, -half)), neck, 0.13, color]);
    this.heads.push([neck, V.add(p, V.mul(u, half)), 0.34, color]);
  }
  fit() {
    const P = (this.sph || []).map(s => s.p).concat((this.edges || []).flat());
    if (!P.length) return;
    const lo = [0, 1, 2].map(k => Math.min(...P.map(p => p[k])));
    const hi = [0, 1, 2].map(k => Math.max(...P.map(p => p[k])));
    this.center = V.mul(V.add(lo, hi), 0.5);
    this.radius = Math.max(1.6, ...P.map(p => V.len(V.sub(p, this.center)))) + 0.5;
    this.home();
    this.draw();
  }
  /* the whole crystal, a little above the middle so that the buttons do not cover it */
  home() {
    this.zoom = this.start || 1;
    this.pan = [0, this.o.bare ? 0 : 0.09 * this.radius]; // room for the row of controls
  }
  scale() {
    const asp = Math.min(1, this.canvas.clientWidth / Math.max(1, this.canvas.clientHeight));
    return (0.83 * asp * this.zoom) / (this.radius || 5);
  }
  iso(L) {
    this.meshes = L.map(m => ({ ...m, color: rgb(m.color) }));
    this.draw();
  }
  /* a vibration: vec holds [[re, im] x 3] for every atom of the cell, q the momentum as fractions of the reciprocal vectors */
  animate(vec, q = [0, 0, 0], amp = 0.55) {
    this.swing = swinging(this.data, vec, q, amp);
    this.t0 = performance.now();
    this.loop();
  }
  loop() {
    cancelAnimationFrame(this.raf);
    const f = () => {
      if (this.dead || !this.el.isConnected) return;
      if (this.seen) {
        if (this.spin) this.turn(0, 0.006);
        this.draw();
      }
      if (this.spin || this.swing) this.raf = requestAnimationFrame(f);
    };
    f();
  }
  /* where a point is on the picture, in pixels from its upper left corner, and how near to the reader */
  project(p) {
    const R = this.R;
    const d = V.sub(p, this.center);
    const s = this.scale();
    const W = this.canvas.clientWidth;
    const H = this.canvas.clientHeight;
    const x = R[0] * d[0] + R[3] * d[1] + R[6] * d[2] + this.pan[0];
    const y = R[1] * d[0] + R[4] * d[1] + R[7] * d[2] + this.pan[1];
    return [W / 2 + (x * s * H) / 2, H / 2 - (y * s * H) / 2, R[2] * d[0] + R[5] * d[1] + R[8] * d[2]];
  }
  click(e) {
    const at = this.place(e);
    const x = at[0] * this.canvas.clientWidth;
    const y = at[1] * this.canvas.clientHeight;
    const pixels = (this.scale() * this.canvas.clientHeight) / 2; // of one Å
    let b = null;
    for (const a of this.sph || []) {
      const [px, py, z] = this.project(a.p);
      if (Math.hypot(px - x, py - y) < Math.max(a.r, 0.18) * pixels && (!b || z > b.z)) b = { a, z };
    }
    if (!b) {
      this.unpick();
      this.draw();
      return;
    }
    if (this.picked.length === 3 || this.picked.includes(b.a)) this.unpick();
    this.picked.push(b.a);
    const [p, q, r] = this.picked.map(a => a.p);
    const names = this.picked.map(a => a.el).join('–');
    const far = (x, y) => `${V.len(V.sub(x, y)).toFixed(3)} Å`;
    this.info.textContent = r
      ? `${names}: ${((180 / Math.PI) * Math.acos(Math.max(-1, Math.min(1, V.dot(V.norm(V.sub(p, q)), V.norm(V.sub(r, q))))))).toFixed(1)}°, ${far(p, q)} and ${far(q, r)}`
      : q
        ? `${names}: ${far(p, q)}. Click a third atom for the angle at ${this.picked[1].el}`
        : `${names} at (${p.map(v => v.toFixed(2)).join(', ')}) Å. Click another for the distance`;
    this.draw();
    if (this.o.onpick) this.o.onpick(b.a, this);
  }
  unpick() {
    this.picked = [];
    this.info.textContent = '';
  }
  attr(p, name, data, size, div) {
    const gl = this.gl;
    const l = gl.getAttribLocation(p, name);
    if (l < 0) return;
    const key = name + size + div;
    const b = this.buf[key] || (this.buf[key] = gl.createBuffer());
    gl.bindBuffer(gl.ARRAY_BUFFER, b);
    gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW);
    gl.enableVertexAttribArray(l);
    gl.vertexAttribPointer(l, size, gl.FLOAT, false, 0, 0);
    gl.vertexAttribDivisor(l, div);
  }
  draw() {
    const gl = this.gl;
    if (!gl || this.dead) return;
    const c = this.canvas;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = Math.round(c.clientWidth * dpr);
    const hh = Math.round(c.clientHeight * dpr);
    if (!w || !hh) return;
    if (c.width !== w || c.height !== hh) {
      c.width = w;
      c.height = hh;
    }
    gl.viewport(0, 0, w, hh);
    const bg = rgb((css('--stage') || '#f3f3f2').replace(/^#(.)(.)(.)$/, '#$1$1$2$2$3$3'));
    gl.clearColor(...bg, 1);
    gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    if (!this.sph || !this.center) return; // no structure yet: only the background
    gl.enable(gl.DEPTH_TEST);
    gl.disable(gl.BLEND);
    const s = this.scale();
    const R = this.R;
    const o = V.sub(
      this.center,
      [0, 1, 2].map(k => R[k * 3] * this.pan[0] + R[k * 3 + 1] * this.pan[1]),
    );
    const uni = p => {
      gl.useProgram(p);
      const u = n => gl.getUniformLocation(p, n);
      gl.uniformMatrix3fv(u('R'), false, R);
      gl.uniform3fv(u('o'), o);
      gl.uniform1f(u('s'), s);
      gl.uniform1f(u('asp'), w / hh);
      gl.uniform3fv(u('bg'), bg);
      gl.uniform1f(u('zf'), this.radius * 0.25);
      gl.uniform1f(u('fog'), 0.42 / this.radius);
      gl.uniform1f(u('alpha'), 1);
      return u;
    };
    for (let i = 0; i < 8; i++) gl.disableVertexAttribArray(i);
    const time = ((performance.now() - this.t0) / 1000) * 2 * Math.PI * 0.8;
    const off = this.off;
    const mv = (p, i) => (this.swing ? this.swing(p, i, time) : off && off[i] ? V.add(p, off[i]) : p);
    /* half a bond ends in the middle between two atoms that both move. M: the middle at rest, A: the atom at this end */
    const middle = (A, M, i, j) =>
      this.swing || off ? V.mul(V.add(mv(A, i), mv(V.sub(V.mul(M, 2), A), j)), 0.5) : M;
    const A = this.sph;
    const n = A.length;
    if (n) {
      uni(this.ps);
      const cc = new Float32Array(n * 3);
      const rr = new Float32Array(n);
      const kk = new Float32Array(n * 3);
      A.forEach((a, i) => {
        cc.set(mv(a.p, a.i), i * 3);
        const on = this.mark.has(a.i) || this.picked.includes(a);
        rr[i] = a.r * (this.mark.has(a.i) ? 1.35 : this.faded ? 0.6 : 1);
        kk.set(
          on
            ? rgb('#f47230')
            : this.faded || a.plain || (this.guest && !this.guest.has(a.i))
              ? pale(elColor(a.el))
              : rgb(elColor(a.el)),
          i * 3,
        );
      });
      this.attr(this.ps, 'q', new Float32Array([-1, -1, 1, -1, -1, 1, 1, 1]), 2, 0);
      this.attr(this.ps, 'c', cc, 3, 1);
      this.attr(this.ps, 'r', rr, 1, 1);
      this.attr(this.ps, 'k', kk, 3, 1);
      gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE); // smooth rims
      gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, n);
      gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    }
    for (let i = 0; i < 8; i++) gl.disableVertexAttribArray(i);
    let u = uni(this.pm);
    gl.uniform1i(u('mode'), 0);
    const line = rgb(document.documentElement.dataset.theme === 'dark' ? '#7d8792' : '#8d97a3');
    const E = this.sticks
      .map(([a, b, r, k, i, j]) => [mv(a, i), middle(a, b, i, j), r, k])
      .concat((this.edges || []).map(([a, b]) => [a, b, 0.02 * Math.max(1, this.radius / 7), line]))
      .concat(this.shafts || [], this.rims || []);
    /* cylinders from a to b; tip 1 narrows them to a cone */
    const tubes = (E, tip) => {
      if (!E.length) return;
      gl.uniform1f(u('tip'), tip);
      const m = E.length;
      const a = new Float32Array(m * 3);
      const b = new Float32Array(m * 3);
      const r = new Float32Array(m);
      const k = new Float32Array(m * 3);
      E.forEach((e, i) => {
        a.set(e[0], i * 3);
        b.set(e[1], i * 3);
        r[i] = e[2];
        k.set(e[3], i * 3);
      });
      const P = new Float32Array(this.ncyl * 3);
      const N = new Float32Array(this.ncyl * 3);
      for (let i = 0; i < this.ncyl; i++) {
        P.set(this.cyl.subarray(i * 6, i * 6 + 3), i * 3);
        N.set(this.cyl.subarray(i * 6 + 3, i * 6 + 6), i * 3);
      }
      this.attr(this.pm, 'p', P, 3, 0);
      this.attr(this.pm, 'n', N, 3, 0);
      this.attr(this.pm, 'a', a, 3, 1);
      this.attr(this.pm, 'b', b, 3, 1);
      this.attr(this.pm, 'r', r, 1, 1);
      this.attr(this.pm, 'k', k, 3, 1);
      gl.drawArraysInstanced(gl.TRIANGLES, 0, this.ncyl, m);
    };
    tubes(E, 0);
    tubes(this.heads || [], 1);
    const meshes = [...this.meshes, ...(this.hulls || [])];
    if (meshes.length) {
      for (let i = 0; i < 8; i++) gl.disableVertexAttribArray(i);
      u = uni(this.pm);
      gl.uniform1i(u('mode'), 1);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
      for (const m of meshes) {
        if (!m.pos.length) continue;
        this.attr(this.pm, 'p', m.pos, 3, 0);
        this.attr(this.pm, 'n', m.nor, 3, 0);
        const lk = gl.getAttribLocation(this.pm, 'k');
        if (m.colors) this.attr(this.pm, 'k', m.colors, 3, 0);
        else {
          gl.disableVertexAttribArray(lk);
          gl.vertexAttrib3f(lk, ...m.color);
        }
        gl.uniform1f(u('alpha'), m.alpha || 0.55);
        /* colours that stand for values: no shine and no haze on a body, on a flat cut no light at all */
        gl.uniform1f(u('plain'), m.plain ? 2 : m.colors ? 1 : 0);
        gl.colorMask(false, false, false, false);
        gl.drawArrays(gl.TRIANGLES, 0, m.pos.length / 3);
        gl.colorMask(true, true, true, true);
        gl.depthFunc(gl.LEQUAL);
        gl.drawArrays(gl.TRIANGLES, 0, m.pos.length / 3);
        gl.depthFunc(gl.LESS);
      }
      gl.disable(gl.BLEND);
    }
  }
}
export const viewer = (d, o) => {
  const v = new Viewer(o);
  if (d) v.set(d);
  return v;
};
/* the neighbours of every atom that has at least four, for polyhedra: [[atom, their places]]. Bonds to more electronegative atoms, as the server says. */
function neighbours(d) {
  const centre = new Set((d.near || []).map(q => q[0]));
  const kinds = new Set([...centre].map(i => d.atoms[i][0]));
  const out = d.atoms.map(() => []);
  const place = i => d.atoms[i].slice(1, 4);
  for (const [a, b] of d.bonds || []) {
    if (d.atoms[a][0] === d.atoms[b][0]) continue;
    out[a].push(place(b));
    out[b].push(place(a));
  }
  for (const [a, , x, y, z] of d.near || []) out[a].push([x, y, z]);
  return out
    .map((P, i) => [i, P])
    .filter(([i, P]) => kinds.has(d.atoms[i][0]) && P.length >= 4 && P.length <= 14);
}
/* the convex body around a few points -> a mesh. Every three points whose plane has all others on one side make a triangle. */
function hull(P, color) {
  const pos = [];
  const nor = [];
  const sides = new Map();
  const middle = V.mul(P.reduce(V.add), 1 / P.length);
  const n = P.length;
  for (let i = 0; i < n; i++)
    for (let j = i + 1; j < n; j++)
      for (let k = j + 1; k < n; k++) {
        const c = V.cross(V.sub(P[j], P[i]), V.sub(P[k], P[i]));
        if (V.len(c) < 1e-3) continue;
        let u = V.norm(c);
        if (V.dot(u, V.sub(P[i], middle)) < 0) u = V.mul(u, -1);
        if (P.some(p => V.dot(u, V.sub(p, P[i])) > 0.02)) continue;
        pos.push(...P[i], ...P[j], ...P[k]);
        nor.push(...u, ...u, ...u);
        for (const [a, b] of [
          [i, j],
          [i, k],
          [j, k],
        ])
          sides.set(a + '-' + b, [...(sides.get(a + '-' + b) || []), u]);
      }
  /* edges where two faces meet at an angle; the lines across a flat face are none */
  const rims = [];
  for (const [key, U] of sides)
    if (U.some(u => V.dot(u, U[0]) < 0.99)) {
      const [a, b] = key.split('-').map(Number);
      rims.push([P[a], P[b], 0.018, color.map(x => 0.6 * x)]);
    }
  return { pos: new Float32Array(pos), nor: new Float32Array(nor), color, alpha: 0.5, rims };
}
/* names that stay at their places while the picture turns: [[text, [x, y, z]]…]. With several places for one name it stands left of the leftmost.
   Returns a function that replaces them */
export function pinned(v, first = []) {
  let L = [];
  const put = names => {
    L.forEach(l => l[0].remove());
    L = names.map(([t, p]) => [h(typeof p[0] === 'number' ? 'span.pin' : 'span.pin.left', t), p]);
    L.forEach(l => v.el.append(l[0]));
  };
  put(first);
  const draw = v.draw.bind(v);
  v.draw = () => {
    draw();
    if (!v.gl) return;
    const W = v.canvas.clientWidth;
    const H = v.canvas.clientHeight;
    for (const [e, p] of L) {
      const [x, y] =
        typeof p[0] === 'number' ? v.project(p) : p.map(q => v.project(q)).sort((a, b) => a[0] - b[0])[0];
      e.style.left = `${typeof p[0] === 'number' ? x : Math.max(x, e.offsetWidth + 12)}px`;
      e.style.top = `${y}px`;
      e.hidden = x < 0 || y < 0 || x > W || y > H;
    }
  };
  return names => {
    put(names);
    v.draw();
  };
}

/* Brillouin zone: faces as polygons, path and special points. o.meshes: surfaces inside it instead of the faces */
export function bzView(b, o = {}) {
  const v = new Viewer({ bare: true, height: o.height || 330 });
  const F = b.faces;
  v.data = { atoms: [], bonds: [], nocell: true };
  v.sph = Object.entries(b.points).map(([k, p]) => ({ p, r: 0.045, el: 'O', i: 0, name: k }));
  v.sticks = [];
  v.edges = [];
  const seen = new Set();
  for (const f of F)
    f.forEach((p, i) => {
      const q = f[(i + 1) % f.length];
      const m = V.mul(V.add(p, q), 0.5)
        .map(x => x.toFixed(3))
        .join();
      if (!seen.has(m)) {
        seen.add(m);
        v.edges.push([p, q]);
      }
    });
  for (const part of (b.path || '').split(',')) {
    const L = part.match(/[A-Z]\d*/g) || [];
    for (let i = 0; i + 1 < L.length; i++)
      if (b.points[L[i]] && b.points[L[i + 1]])
        v.sticks.push([b.points[L[i]], b.points[L[i + 1]], 0.022, rgb('#f47230'), 0]);
  }
  v.center = [0, 0, 0];
  v.radius = Math.max(...F.flat().map(V.len)) * 1.12;
  const pos = [];
  const nor = [];
  for (const f of F) {
    const n = V.norm(V.cross(V.sub(f[1], f[0]), V.sub(f[2], f[0])));
    for (let i = 1; i + 1 < f.length; i++) {
      pos.push(...f[0], ...f[i], ...f[i + 1]);
      nor.push(...n, ...n, ...n);
    }
  }
  v.meshes = o.meshes || [
    { pos: new Float32Array(pos), nor: new Float32Array(nor), color: rgb('#257de0'), alpha: 0.16 },
  ];
  pinned(
    v,
    Object.entries(b.points).map(([k, p]) => [k === 'G' ? 'Γ' : k, p]),
  );
  v.first = null;
  v.look([1, 0.5, 0.35]);
  requestAnimationFrame(() => v.draw());
  return v;
}
