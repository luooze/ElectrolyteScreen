'use strict';
const el = id => document.getElementById(id);
const show = (id, on) => el(id).hidden = !on;
const put = (id, txt) => el(id).textContent = txt;
const number = x => Number.isFinite(x) ? x.toFixed(3) : '—';
const samples = [
  ['PC','碳酸丙烯酯','CC1COC(=O)O1'],
  ['EC','碳酸乙烯酯','O=C1OCCO1'],
  ['FEC','氟代碳酸乙烯酯','O=C1OCC(F)O1'],
  ['DMC','碳酸二甲酯','COC(=O)OC'],
  ['EMC','碳酸甲乙酯','CCOC(=O)OC'],
  ['DME','乙二醇二甲醚','COCCOC']
];
let engine, single, rows = [], chosen = [], active = false, imageUrl;
function navigate(id) {
  for (const tab of ['one','many','info']) {
    show(tab, tab === id);
    el('nav'+tab[0].toUpperCase()+tab.slice(1)).setAttribute('aria-pressed', String(tab===id));
  }
  window.scrollTo(0,0);
}
el('navOne').onclick = () => navigate('one');
el('navMany').onclick = () => navigate('many');
el('navInfo').onclick = () => navigate('info');
function read(smiles, id, draw) {
  const g = engine.parse(smiles, draw);
  const meta = samples.find(s => s[2] === smiles);
  const {canonical, formula, mw, tpsa, atoms, svg} = g;
  return {id, smiles, canonical, formula, mw, tpsa, atoms, svg,
    name:meta ? meta[1]+' · '+meta[0] : '自定义分子', ...engine.predict(g)};
}
function axis({ie, ea}) {
  const min = Math.min(0, Math.floor(Math.min(ie,ea))-1);
  const max = Math.max(1, Math.ceil(Math.max(ie,ea))+1);
  const pos = x => 20 + 450*(x-min)/(max-min);
  let svg = '<svg viewBox="0 0 490 106" role="img" aria-label="IE 与 EA 的相对位置，单位 eV">';
  const marker = (x, y, t, col) => `<text x="${x}" y="${y}" font-size="14" fill="${col}" text-anchor="middle">${t}</text>`;
  svg += '<path d="M20 49 H470" stroke="#d3e2e2" stroke-width="3"/>';
  for(let n=min; n<=max; n+=Math.ceil((max-min)/10)) {
    svg += `<path d="M${pos(n)} 58v5" stroke="#839ea4"/>`+marker(pos(n),82,n,'#536e79');
  }
  svg += `<path d="M${pos(ea)} 49 H${pos(ie)}" stroke="#24a08f" stroke-width="4"/>`;
  for (const [v,t,c] of [[ea,'EA','#3e70ac'],[ie,'IE','#007362']]) {
    svg += `<circle cx="${pos(v)}" cy="49" r="8" fill="${c}" stroke="white" stroke-width="2"/>`;
    svg += marker(pos(v), Math.abs(pos(ea)-pos(ie))<34 && t==='IE'?14:31,t,c);
  }
  el('plot').innerHTML = svg+'</svg>';
}
function invalidate() {
  single = null; show('result',false); show('error',false);
  for (const b of el('chips').querySelectorAll('button')) b.setAttribute('aria-pressed',String(b.dataset.s===el('smi').value.trim()));
}
function runOne() {
  invalidate(); if (!engine) return;
  try {
    const r = read(el('smi').value.trim(),1,true);
    put('name',r.name); put('formula',r.formula.replace(/\d/g,c=>'₀₁₂₃₄₅₆₇₈₉'[Number(c)]));
    put('mass',r.mw.toFixed(2)); put('area',r.tpsa.toFixed(2));
    if (imageUrl) URL.revokeObjectURL(imageUrl);
    imageUrl = URL.createObjectURL(new Blob([r.svg], {type:'image/svg+xml'}));
    el('structure').src = imageUrl;
    for (const k of ['ie','ea','delta']) put(k,number(r[k]));
    axis(r);
    put('note',(r.atoms > 22 ? '补氢后超过早期训练集的原子数上限，外推风险较高。' : '')+
      'Δ 是计算自由能差的组合，不是实测稳定窗口。此处为一个早期模型的估计，可能与五模型集成版不同；不检查训练集重合或相似度。');
    single = r; show('result',true);
  } catch (e) {
    put('error',e.message || '无法处理此结构。'); show('error',true);
  }
}
el('query').onsubmit = e => { e.preventDefault(); runOne(); };
el('smi').oninput = invalidate;
el('clear').onclick = () => { el('smi').value=''; invalidate(); el('smi').focus(); };
for (const [k, name, s] of samples) {
  const b=document.createElement('button'); b.type='button'; b.textContent=k; b.title=name; b.dataset.s=s;
  b.onclick=()=>{el('smi').value=s; runOne();}; el('chips').append(b);
}
function lines() { return el('lines').value.split(/\r?\n/).map(s => s.trim()).filter(Boolean); }
function reset() {
  show('sheet',false); show('batchError',false); rows=[]; chosen=[];
  put('progress',`${lines().length} / 24 条`);
}
el('lines').oninput=reset;
el('fill').onclick=()=>{el('lines').value=samples.map(s=>s[2]).join('\n');reset();};
el('erase').onclick=()=>{el('lines').value='';reset();};
el('send').onclick=()=>{
  if(!single || active) return;
  const list=lines();
  if (!list.includes(single.smiles)) {
    if(list.length>=24){navigate('many');put('batchError','列表已满，未添加新分子。');show('batchError',true);return;}
    list.push(single.smiles); el('lines').value=list.join('\n');reset();
  }
  navigate('many');
};
function difference() {
  if(chosen.length<2) {
    put('difference',chosen.length?'请再选一个分子，计算后选减先选的差值。':'在表格中勾选两个分子，查看三个指标分别相差多少。'); return;
  }
  const [a,b]=chosen.map(i=>rows.find(r=>r.id===i));
  const change=k=>((b[k]-a[k])>=0?'+':'')+number(b[k]-a[k]);
  put('difference',`#${b.id} − #${a.id}　｜　IE ${change('ie')} eV　 EA ${change('ea')} eV　 Δ ${change('delta')} eV`);
}
function renderRows(){
  const key=el('order').value;
  rows.sort((a,b)=>{
    if(key==='id') return a.id-b.id;
    if(a.error || b.error) return Number(!!a.error)-Number(!!b.error) || a.id-b.id;
    return (key==='ea'?1:-1)*(a[key]-b[key]) || a.id-b.id;
  });
  const body=el('rows'); body.replaceChildren();
  for(const r of rows){
    const tr=body.insertRow(), cell=txt=>{const td=tr.insertCell();td.textContent=txt;return td;};
    const td=cell('');
    if(!r.error){
      const box=document.createElement('input');box.type='checkbox';box.checked=chosen.includes(r.id);
      box.setAttribute('aria-label','选择第 '+r.id+' 行比较');
      box.onchange=()=>{
        if(box.checked){if(chosen.length===2)chosen.shift();chosen.push(r.id);}
        else chosen=chosen.filter(i=>i!==r.id);
        renderRows();
      };
      td.append(box);
    }
    cell(r.id);const name=cell(''),btn=document.createElement('button');btn.className='link';
    btn.textContent=r.error?'检查输入':r.name==='自定义分子'?r.formula:r.name;
    btn.onclick=()=>{el('smi').value=r.smiles;navigate('one');runOne();};
    const sub=document.createElement('small');sub.textContent=r.smiles;name.append(btn,sub);
    cell(number(r.ie));cell(number(r.ea));cell(number(r.delta)).style.fontWeight='bold';
    const status=cell(r.error || (r.atoms>22?'超出训练尺寸':'未检查训练相似度'));
    if(r.error || r.atoms>22)status.className='issue';
  }
  put('tally',`预测成功 ${rows.filter(r=>!r.error).length} / ${rows.length}`);
  difference();show('sheet',true);
}
el('order').onchange=renderRows;
async function runMany(){
  if(!engine||active)return;
  reset(); const list=lines();
  if(!list.length || list.length>24){put('batchError','请提供 1–24 条非空输入。');show('batchError',true);return;}
  active=true;const controls=['lines','fill','erase','runMany','send']; controls.forEach(k=>el(k).disabled=true);
  try{
    for(const [i,s] of list.entries()){
      put('progress',`正在处理 ${i+1} / ${list.length}`);
      await new Promise(res=>setTimeout(res,0));
      try {rows.push(read(s,i+1,false));}
      catch(e){rows.push({id:i+1, smiles:s,error:e.message||'解析失败'});}
    }
    put('progress',`已处理 ${list.length} 条 · 未通过项保留原始编号`);renderRows();
  }finally{active=false;controls.forEach(k=>el(k).disabled=false);}
}
el('batch').onsubmit=e=>{e.preventDefault();runMany();};
function save(data){
  const cell=v=>{
    if(typeof v==='string'&&/^[\s]*[=+@-]/.test(v))v="'"+v;
    return '"'+String(v??'').replaceAll('"','""')+'"';
  };
  const csv=['id,smiles,canonical,formula,ie_eV,ea_eV,delta_eV,atoms_with_H,above_size_limit,error,model',
    ...data.map(r=>[r.id,r.smiles,r.canonical,r.formula,r.ie,r.ea,r.delta,r.atoms,r.error?'':r.atoms>22,r.error,'Lite-0.2.0-single'].map(cell).join(','))].join('\r\n');
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\ufeff'+csv],{type:'text/csv;charset=utf-8'}));
  a.download='ElectrolyteScreen-Lite.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000);
}
el('saveOne').onclick=()=>save([single]); el('saveMany').onclick=()=>save(rows);
async function inflate(text){
  const bytes=Uint8Array.from(atob(text),c=>c.charCodeAt(0));
  const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
  return new Response(stream).arrayBuffer();
}
async function start(){
  reset();invalidate();
  try {
    const [wasm,raw]=await Promise.all([inflate(RDKIT_GZ),inflate(MEMBER_GZ)]);
    const compiled = await WebAssembly.compile(wasm);
    const rdkit = await initRDKitModule({
      instantiateWasm(imports, done) {
        const instance = new WebAssembly.Instance(compiled, imports);
        done(instance, compiled);
        return instance.exports;
      }
    });
    const candidate=createRedoxEngine(rdkit,new Float32Array(raw));
    const pc=candidate.predict(candidate.parse(samples[0][2]));
    if(Math.abs(pc.ie-7.386838)>1e-4||Math.abs(pc.ea-1.309753)>1e-4)throw Error('self-check failed');
    engine=candidate;put('status','本地推理就绪');el('run').disabled=el('runMany').disabled=false;
    if(el('smi').value.trim())runOne();
  }catch(e){
    console.error(e);put('status','加载失败');put('fatal','模型未通过启动检查。请下载完整文件，用支持 WebAssembly 的新版 Edge 或 Chrome 打开，勿使用邮件或聊天软件的内嵌预览。');show('fatal',true);
  }
}
start();

