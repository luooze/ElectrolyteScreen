/* ElectrolyteScreen Lite: forward pass for one early, two-target D-MPNN.
 * No training structures, reference fingerprints or optimizer state are needed.
 * Input scope deliberately excludes stereochemistry and charged species. */
'use strict';
function createRedoxEngine(rdkit, parameters) {
  const width = 300;
  let offset = 0;
  function read(n) {
    const block = parameters.subarray(offset, offset + n);
    offset += n;
    return block;
  }
  const input = read(86 * width), update = read(width * width);
  const atom = read(372 * width), atomBias = read(width);
  const fc1 = read(width * width), bias1 = read(width);
  const fc2 = read(width * width), bias2 = read(width);
  const head = read(2 * width), bias3 = read(2), center = read(2), scale = read(2);
  if (offset !== parameters.length) throw Error('模型大小不匹配');

  const elements = {6:['C',12.011], 7:['N',14.007], 8:['O',15.999],
                    9:['F',18.998], 15:['P',30.974], 16:['S',32.067]};
  const hybQueries = [[63,'[^1]'], [64,'[^2]'], [66,'[^3]']].map(([index, q]) => [index, rdkit.get_qmol(q)]);
  const matchBonds = rdkit.get_qmol('*@*');
  function matches(mol, query) {
    const groups = JSON.parse(mol.get_substruct_matches(query));
    return Array.isArray(groups) ? groups : [];
  }
  function parse(smiles, draw = false) {
    const s = smiles.trim();
    if (!s || s.length > 160 || /[\s|]/.test(s)) throw Error('请只输入一条 SMILES，长度不超过 160 字符。');
    if (s.includes('.')) throw Error('暂不支持多片段、盐或混合物。');
    if (/[\[\]@/\\:]/.test(s)) throw Error('轻量版不接受方括号、显式立体标记或原子映射。');
    if (!/^[A-Za-z0-9=#%()\-]+$/.test(s)) throw Error('请检查 SMILES 中的符号与电荷。');
    let mol;
    try { mol = rdkit.get_mol(s); } catch { throw Error('无法解析 SMILES。'); }
    if (!mol) throw Error('无法解析 SMILES，请检查环编号、价态及括号。');
    try {
      const graph = JSON.parse(mol.get_json()).molecules[0];
      const atoms = graph.atoms.map(a => ({z:6, impHs:0, ...a}));
      if (!atoms.length || atoms.length > 24) throw Error('轻量版限 1–24 个重原子。');
      if (atoms.some(a => !elements[a.z])) throw Error('元素超出范围；仅支持含碳的 C、H、N、O、F、P、S 有机分子。');
      if (!atoms.some(a => a.z === 6)) throw Error('请提供含碳有机分子。');
      if (atoms.some(a => a.chg || a.isotope || a.nRad || (a.stereo && a.stereo !== 'unspecified'))) throw Error('不支持电荷、自由基、同位素或指定立体化学。');
      const ext = graph.extensions.find(e => e.name === 'rdkitRepresentation') || {};
      const aa = new Set(ext.aromaticAtoms || []), ab = new Set(ext.aromaticBonds || []);
      const rings = new Set(matches(mol, matchBonds).flatMap(m => m.bonds));
      const hybrid = new Array(atoms.length).fill(0);
      for (const [j, pattern] of hybQueries) {
        for (const m of matches(mol, pattern)) hybrid[m.atoms[0]] = j;
      }
      if (hybrid.includes(0)) throw Error('该结构包含轻量版未覆盖的杂化类型。');
      const adj = atoms.map(() => []);
      const edges = graph.bonds.map((b, i) => {
        const [u, v] = b.atoms;
        adj[u].push([v, i]); adj[v].push([u, i]);
        return {u, v, kind:ab.has(i) ? 4 : (b.bo ?? 1)};
      });
      const degree = atoms.map((a, i) => a.impHs + adj[i].length);
      // Conjugation for supported neutral valences. Aromatic bonds are always included.
      const active = atoms.map(({z}, i) => z === 6 ? degree[i] < 4 :
        z === 7 || z === 8 || (z === 16 && degree[i] === 1));
      const conjugated = new Set(ab);
      adj.forEach((bonds, i) => {
        if (!active[i] || degree[i] < 2 || degree[i] > 3) return;
        const eligible = bonds.filter(([n]) => active[n] && degree[n] <= 3);
        if (eligible.length > 1 && eligible.some(([,k]) => edges[k].kind !== 1)) {
          for (const [,k] of eligible) conjugated.add(k);
        }
      });
      // Chemprop V2-style features; excluded input categories never get guessed.
      const vectors = atoms.map((a, i) => {
        const x = new Float32Array(72);
        x[a.z-1] = x[38+Math.min(6, degree[i])] = x[49] = x[51] = 1;
        x[56+Math.min(5, a.impHs)] = x[hybrid[i]] = 1;
        x[70] = Number(aa.has(i)); x[71] = elements[a.z][1] / 100;
        return x;
      });
      const bonds = edges.map((e, i) => {
        const v = new Float32Array(14);
        v[e.kind] = v[7] = 1;
        v[5] = Number(conjugated.has(i)); v[6] = Number(rings.has(i));
        return v;
      });
      const count = {C:0, H:0};
      for (const {z,impHs} of atoms) {
        const name = elements[z][0]; count[name] = (count[name] || 0) + 1; count.H += impHs;
      }
      const formula = ['C','H','F','N','O','P','S'].filter(k => count[k]).map(k => k+(count[k]===1?'':count[k])).join('');
      const d = JSON.parse(mol.get_descriptors());
      return {vectors, bonds, edges, formula, atoms:d.NumAtoms, mw:d.amw, tpsa:d.tpsa,
              canonical:mol.get_smiles(), svg:draw ? mol.get_svg(400, 212) : ''};
    } finally { mol.delete(); }
  }

  // Each edge has two directed states; consecutive entries point in opposite directions.
  function dense(w, x, b, rectify = true) {
    const n = x.length, y = new Float32Array(w.length / n);
    for (let i = 0, k = 0; i < y.length; i++) {
      let a = b ? b[i] : 0;
      for (let j = 0; j < n; j++) a += x[j] * w[k++];
      y[i] = rectify ? Math.max(0, a) : a;
    }
    return y;
  }
  function join(a,b) {
    const r = new Float32Array(a.length+b.length);
    r.set(a); r.set(b,a.length); return r;
  }
  function predict(g) {
    const src = [], dst = [], init = [];
    for (const [i, {u, v}] of g.edges.entries()) {
      src.push(u,v); dst.push(v,u);
      for (const a of [u,v]) init.push(dense(input, join(g.vectors[a], g.bonds[i]), null, false));
    }
    let state = init.map(t => t.map(v => Math.max(v,0)));
    function accumulate() {
      const received = g.vectors.map(() => new Float32Array(width));
      for (let e = 0; e < state.length; e++) {
        const v = received[dst[e]];
        for (let j=0; j<width; j++) v[j] += state[e][j];
      }
      return received;
    }
    for (let t=1; t<3; t++) {
      const received = accumulate();
      state = src.map((a, e) => {
        const msg = new Float32Array(width), reverse = state[e ^ 1];
        for (let j=0; j<width; j++) msg[j] = received[a][j] - reverse[j];
        return dense(update, msg, init[e]);
      });
    }
    const received = accumulate(), pooled = new Float32Array(width);
    g.vectors.forEach((v,i) => {
      const h = dense(atom, join(v,received[i]), atomBias);
      for (let j=0; j<width; j++) pooled[j] += h[j];
    });
    for (let j=0; j<width; j++) pooled[j] /= 100;
    const f = dense(fc2, dense(fc1, pooled, bias1), bias2);
    const [ie,ea] = dense(head,f,bias3,false).map((v,i) => v*scale[i]+center[i]);
    if (!Number.isFinite(ie+ea)) throw Error('推理结果异常，请重新加载。');
    return {ie,ea,delta:ie-ea};
  }
  return {parse, predict};
}
if (typeof module !== 'undefined') module.exports = createRedoxEngine;
