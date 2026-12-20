'use strict';
const groups=[
 ['All studies','#0b736b','#dcf4ef','M3 3h7v7H3z M14 3h7v7h-7z M3 14h7v7H3z M14 14h7v7h-7z'],
 ['Favorites','#976116','#fcf1db','M12 2l3 6.5 7 1-5 5 1.2 7L12 18l-6.2 3.5L7 14.5l-5-5 7-1z'],
 ['Layout & import','#08776b','#ddf5ef','M3 3h18v18H3z M3 9h6l3 3v5 M21 15h-4l-3-3V7 M10 17h4 M12 7h4'],
 ['Signal integrity','#285fba','#e6effe','M2 12h4l3-8 5 16 3-8h5'],
 ['Power integrity','#965f12','#fff2d5','M14 2L4 14h7l-1 8 10-13h-7z'],
 ['Timing & memory','#7755b9','#f0eafa','M2 17h4V6h6v11h6V6h4 M2 21h20'],
 ['Thermal & mechanical','#b85227','#ffebe2','M9 14V5a3 3 0 016 0v9a5 5 0 11-6 0 M12 9v9 M18 6h3 M18 10h2'],
 ['Fields & RF','#19748a','#e0f3f8','M9 8a5 5 0 000 8 M15 8a5 5 0 010 8 M6 4a10 10 0 000 16 M18 4a10 10 0 010 16 M12 11v2'],
 ['Validation & sweeps','#6252a9','#edeafa','M3 3v17h18 M7 15l4-6 4 3 6-8 M16 4h5v5']
];
const priority=['osfp','channels','correlation','portstudy','strobe','board','assembly3d','ipc_extended','network','cutout','timing','pdn','portstudy_edges','ami','linkmargin','port_control'];
let group=0,historyMode=false,jobs=[],running=false,previousScroll=0,starred=new Set();
try{starred=new Set(JSON.parse(localStorage.getItem('emlab-stars')||'[]'))}catch{}
const node=(tag,text,cls)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;if(cls)n.className=cls;return n};
function icon(i,size=19){
 const box=node('span',undefined,'icon');
 box.innerHTML='<svg width="'+size+'" height="'+size+'" viewBox="0 0 24 24" aria-hidden="true"><path d="'+groups[i][3]+'"/></svg>';
 return box;
}
function badge(p){
 const i=Math.max(0,groups.findIndex(g=>g[0]===p.group)), row=node('div',undefined,'tilehead');
 row.style.setProperty('--tone',groups[i][1]);row.style.setProperty('--wash',groups[i][2]);
 row.append(icon(i,21),p.group);return row;
}
function makeArt(){
 let lines='',parts='',stack='';
 const path=(d,c,w)=>'<path d="'+d+'" fill="none" stroke="'+c+'" stroke-width="'+w+'" stroke-linecap="round" stroke-linejoin="round"/>';
 const via=(x,y,r)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="#0b2d37" stroke="#ffce87" stroke-width="3"/>';
 const rect=(x,y,w,h,r,fill,stroke)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="'+r+'" fill="'+fill+'" stroke="'+stroke+'"/>';
 for(let i=0;i<18;i++){
  let y=16+i*10,bend=110-Math.abs(8-i)*6,dy=i<9?22:-22;
  lines+=path('M18 '+y+'h'+bend+'l22 '+dy+'h'+(147-bend),i%4<2?'#ffb568':'#68cfbf',3);
  lines+=via(18,y,3);
  lines+=rect(365,y-3,54,6,2,'#efb06a','#f9cf84');
  lines+=path('M365 '+y+'h-39l-18 '+dy+'h-80','#ecb271',3);
 }
 for(let i=0;i<14;i++){
  for(let j of [0,1]){
   parts+=rect(158+9*i,12+j*158,4,22,1,'#d4ecea','#8eaab1');
   parts+=rect(131+j*155,43+9*i,22,4,1,'#d4ecea','#8eaab1');
  }
 }
 for(let i=0;i<4;i++){
  parts+=rect(35+i*18,88,11,24,2,'#273d51','#d1e4e3');
  for(let y of [88,107])parts+=rect(35+i*18,y,11,5,1,'#d1e4e3','none');
 }
 for(let j=3;j>=0;j--){
  stack+='<g transform="translate(0 '+j*18+')">'+rect(0,5,424,200,10,'#0a2433','#27787c')+rect(0,0,424,200,10,j?'#124754':'url(#board)','#79e1cc')+
   (j?'<g opacity=".55">'+lines+'</g>':lines+parts+rect(148,34,143,137,8,'#0a1c30','#7fb7c4')+
     rect(148,26,143,137,8,'url(#chip)','#a3cfdb')+rect(162,40,115,109,5,'#172b43','#41637b')+
     '<circle cx="173" cy="51" r="4" fill="#8acfc8"/>'+
     path('M185 96h18l10-22 12 40 10-18h18','#65e4d1',4))+'</g>';
 }
 el('art').innerHTML='<svg viewBox="0 0 630 255" preserveAspectRatio="xMidYMid slice" aria-hidden="true"><defs>'+
  '<linearGradient id="board" x2="1" y2="1"><stop stop-color="#1d807f"/><stop offset="1" stop-color="#0b4b52"/></linearGradient>'+
  '<linearGradient id="chip" x2="1" y2="1"><stop stop-color="#335369"/><stop offset="1" stop-color="#0c1b32"/></linearGradient>'+
  '<pattern id="grid" width="48" height="24" patternUnits="userSpaceOnUse"><path d="M0 0l48 24M0 24L48 0" stroke="#4fa7ae" opacity=".23" stroke-width=".7"/></pattern></defs>'+
  '<rect width="100%" height="100%" fill="url(#grid)"/><g transform="matrix(.92 -.38 .89 .44 68 144)">'+stack+'</g></svg>';
}
function browse(index){
 group=index;el('query').value='';draw();
}
function draw(){
 const query=el('query').value.trim().toLowerCase().split(/\s+/);
 const all=Object.entries(conf.options),options=historyMode?jobs.filter(j=>conf.options[j.preset]).map(j=>[j.preset,conf.options[j.preset],j]):all;
 const matches=options.filter(([id,p,j])=>query.every(term=>[id,p.title,p.description,p.kind,p.group,j?.id,j?.headline].join(' ').toLowerCase().includes(term)));
 const include=([id,p],i)=>i===0||(i===1?starred.has(id):p.group===groups[i][0]);
 const list=matches.filter(x=>include(x,group));
 if(!historyMode){
  if(el('sort').value==='az')list.sort((a,b)=>a[1].title.localeCompare(b[1].title));
  else list.sort((a,b)=>(priority.includes(a[0])?priority.indexOf(a[0]):500)-(priority.includes(b[0])?priority.indexOf(b[0]):500));
 }
 el('groups').replaceChildren();
 groups.forEach(([label],i)=>{
  if(i===2)el('groups').append(node('hr'));
  const b=node('button',undefined,'group'+(group===i?' active':''));
  b.setAttribute('aria-pressed',group===i);
  b.append(icon(i),label,node('span',matches.filter(x=>include(x,i)).length,'count'));
  b.onclick=()=>{group=i;draw()};el('groups').append(b);
 });
 el('heading').textContent=historyMode?'Run history':'Study library';
 el('subtitle').textContent=historyMode?'The latest 100 completed runs on this server.':all.length+' local studies across '+(groups.length-2)+' engineering areas';
 el('feature').hidden=!!(group||query[0]||historyMode);
 el('sort').hidden=historyMode;
 el('sectionTitle').textContent=(group?groups[group][0]:historyMode?'Completed runs':query[0]?'Search results':'All studies')+' ('+list.length+')';
 el('cards').replaceChildren();el('empty').hidden=list.length>0;
 el('empty').textContent=historyMode&&!jobs.length?'Completed studies will appear here.':group===1&&!starred.size?'Select the star on a study to keep it here.':'No matches. Try a different term or category.';
 for(const [id,p,job] of list){
  const card=node('article',undefined,'tile'),tag=badge(p),star=node('button',undefined,'star');
  star.append(icon(1,18));star.setAttribute('aria-label',(starred.has(id)?'Remove favorite ':'Favorite ')+p.title);
  star.setAttribute('aria-pressed',starred.has(id));
  star.onclick=()=>{
   if(starred.has(id))starred.delete(id);else starred.add(id);
   try{localStorage.setItem('emlab-stars',JSON.stringify([...starred]))}catch{}
   draw()
  };
  tag.append(star);
  const title=node('h3'),open=node('button',p.title);
  open.onclick=()=>enter(id,job);title.append(open);
  card.append(tag,title,node('p',job?job.headline||job.id:p.description));
  if(job)card.append(node('p',new Date(job.timestamp*1000).toLocaleString()+' · '+job.warning_count+' warnings'));
  el('cards').append(card);
 }
}
async function library(archive=false,back=false){
 if(!conf||running)return;
 historyMode=archive;
 el('workspace').hidden=true;el('catalog').hidden=false;
 el('library').classList.toggle('active',!archive);el('recent').classList.toggle('active',archive);
 el('query').placeholder=archive?'Search runs or job IDs':'Search studies, solvers or formats';
 if(!back){group=0;el('query').value=''}
 if(archive){
  const r=await fetch('/history',{headers:{'X-Study-Token':conf.token},cache:'no-store'});
  jobs=(await r.json()).jobs;
 }
 draw();window.scrollTo(0,back?previousScroll:0)
}
function enter(id,job){
 previousScroll=window.scrollY;
 el('workspace').hidden=false;el('catalog').hidden=true;
 el('workspace').classList.toggle('archived',!!job);el('historyBack').hidden=!job;
 study.value=id;configure();
 if(job)showRun(job,true);
 window.scrollTo(0,0);
}
function caseFields(spec){
 const area=el('caseFields');
 area.replaceChildren();
 el('provenance').checked=false;
 if(spec.cases?.length!==1){
  area.append(node('small','Use Study JSON and project files for multi-case runs.'));
  return;
 }
 const c=spec.cases[0];
 function field(label,value,apply,options){
  const wrap=node('label',label),input=node(options?'select':'input');
  if(options)for(const v of options)input.add(new Option(v,v));
  input.value=value??'';
  input.onchange=()=>{
   try{
    const data=JSON.parse(raw.value);
    apply(data,input.value.trim());
    raw.value=JSON.stringify(data,null,2);
    el('provenance').checked=false;
    preview({...conf.options[study.value],spec:data,custom:true});
   }catch(e){el('state').textContent=e.message}
  };
  wrap.append(input);area.append(wrap);
 }
 field('Reference type',c.kind,(s,v)=>s.cases[0].kind=v,['synthetic','measurement']);
 for(const key of ['reference','simulation']){
  field(key==='reference'?'Reference ports':'Simulation ports',c[key]?.order?.join(', '),
        (s,v)=>s.cases[0][key].order=v.split(/[,\s]+/).map(Number));
 }
 field('Band start (Hz)',spec.band_hz?.[0],(s,v)=>s.band_hz[0]=Number(v));
 field('Band stop (Hz)',spec.band_hz?.[1],(s,v)=>s.band_hz[1]=Number(v));
 field('Delay bound (ps)',spec.max_delay_ps,(s,v)=>s.max_delay_ps=Number(v));
 for(const [k,label] of Object.entries({name:'Lane',coupon:'Coupon ID',stackup:'Stackup',model_revision:'Model revision',reference_planes:'Reference planes',source:'Reference source'})){
  field(label,c[k],(s,v)=>s.cases[0][k]=v);
 }
}
for(const id of ['referenceFile','simulationFile'])el(id).onchange=()=>el('provenance').checked=false;
function preview(p){
 el('studyTitle').textContent=p.title;el('runStamp').textContent='Ready';
 el('download').hidden=true;el('download').open=false;
 el('report').hidden=true;el('report').src='about:blank';
 const area=el('preview'),card=node('div',undefined,'ready'),top=node('div');
 area.hidden=false;area.replaceChildren(card);card.append(top);
 top.append(badge(p),node('h2',p.title),node('p',p.description));
 const key=node('div',undefined,'key');
 let fields=[['Solver',p.kind],['Input',p.kind==='network'?'Touchstone required':p.custom?'Edited settings':'Example settings']];
 if(p.kind==='osfp'&&Number.isInteger(p.spec.lanes)&&p.spec.lanes>0){
  fields.push(['Full network','channel.s'+4*p.spec.lanes+'p'],['Differential only','differential.s'+2*p.spec.lanes+'p']);
 }
 for(const [k,v] of Object.entries(p.spec)){
  if(typeof v==='number'||typeof v==='string')fields.push([k.replaceAll('_',' '),v]);
 }
 for(const [label,v] of fields.slice(0,8)){
  const box=node('div');box.append(node('small',label),node('strong',v));key.append(box)
 }
 card.append(key);
 const foot=node('div');foot.append(node('strong','Before running'),node('p','Review the preset and change inputs in the setup panel. The report and downloadable files will appear here.'));card.append(foot);
}
function busy(active){
 running=active;
 for(let b of document.querySelectorAll('.back,header button,#reset'))b.disabled=active;
 run.disabled=study.disabled=active;
 if(active){
  el('state').className='';el('runStamp').textContent='Solving…';el('download').hidden=true;
  el('report').hidden=true;el('preview').hidden=false;
 }
}
function showRun(data,archived){
 const prefix='/jobs/'+data.id+'/';
 el('links').replaceChildren();el('download').hidden=false;el('download').open=false;
 el('runStamp').textContent=archived?new Date(data.timestamp*1000).toLocaleString():'Completed';
 el('preview').hidden=true;el('report').hidden=false;el('report').src=prefix+'report.html';
 for(let file of data.files){
  let a=node('a',file);a.download=file;a.href=prefix+encodeURIComponent(file);el('links').append(a)
 }
 if(data.files.includes('imported.kicad_pcb')){
  const open=node('button','Inspect imported layout');
  open.onclick=()=>{
   enter('layout');raw.value=JSON.stringify({board:'runs/jobs/'+data.id+'/imported.kicad_pcb'},null,2);
   raw.onchange();run.click()
  };el('links').prepend(open)
 }
 if(matchMedia('(max-width:670px)').matches)el('stage').scrollIntoView();
}
el('home').onclick=el('library').onclick=()=>library();
el('recent').onclick=()=>library(true);
for(let b of document.querySelectorAll('.back'))b.onclick=()=>library(historyMode,true);
el('reset').onclick=configure;
el('query').oninput=draw;el('sort').onchange=draw;
el('explore').onclick=()=>enter('layout');
document.addEventListener('keydown',e=>{
 if(e.key==='/'&&!el('catalog').hidden&&document.activeElement!==el('query')){
  e.preventDefault();el('query').focus()
 }
});
makeArt();
fetch('/presets').then(r=>r.json()).then(data=>{
 conf=data;
 for(let [id,p] of Object.entries(data.options))study.add(new Option(p.title,id));
 return library()
}).catch(e=>{el('subtitle').textContent='Could not load the local study library. '+e.message});
