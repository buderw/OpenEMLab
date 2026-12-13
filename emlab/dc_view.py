"""Portable, self-contained viewer for linear-triangle DC fields."""
from __future__ import annotations

import json
from pathlib import Path


def render(result: dict, path: Path) -> None:
    """Write an offline HTML report. Does not launch a browser or web server."""
    if "fields" not in result:
        raise ValueError("Enable fields in the DC study to render the heatmap")
    # Keep raw labels out of markup, including names that look like closing tags.
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")
    Path(path).write_text(_PAGE.replace("__PAYLOAD__", payload), encoding="utf-8")


_PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>OpenEMLab · DC field explorer</title>
<style>
:root{color-scheme:dark;--border:#294658;--muted:#9db6c4;--aqua:#64edd9}
*{box-sizing:border-box}
body{margin:auto;padding:24px;max-width:1550px;background:#091622;color:#eef6f9;font:14px/1.5 system-ui,sans-serif}
header,.row,.bar{display:flex;align-items:center;justify-content:space-between;gap:14px;flex-wrap:wrap}
header{margin-bottom:20px}
small,h2,label{font-size:12px;color:var(--muted)}
h1{font-size:25px;font-weight:560;margin:0}
h2{letter-spacing:.1em;text-transform:uppercase;margin:6px 0}
b{color:var(--aqua);font-weight:550}
.panel{background:#102434;border:1px solid var(--border);border-radius:12px;padding:16px;min-width:0}
main{display:grid;grid-template-columns:minmax(0,1fr) minmax(235px,24%);gap:16px;align-items:start}
#stats{display:grid;gap:10px;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));margin-bottom:16px}
#stats strong{display:block;font-size:22px;font-weight:530;font-variant-numeric:tabular-nums}
#stats div{padding:10px 15px}
button,select{padding:7px 10px;border:1px solid #395c72;background:#172f43;color:#e9f2f8;border-radius:6px;font:inherit;cursor:pointer;max-width:100%}
button:hover,button:focus,select:focus{border-color:var(--aqua)}
input{accent-color:var(--aqua)}
.bar{justify-content:flex-start;gap:10px}
#map{width:100%;height:clamp(260px,49vh,680px);display:block;border-radius:7px;margin:14px 0;cursor:crosshair;touch-action:none;background:#091521}
#scale{height:9px;border-radius:4px;margin:6px 0 12px}
#probe{font:13px/1.6 ui-monospace,monospace;min-height:3.2em;color:var(--aqua);margin-top:12px}
aside section+section{margin-top:24px}
aside .row{font-size:13px;padding:6px 0;border-bottom:1px solid var(--border);overflow-wrap:anywhere;font-variant-numeric:tabular-nums}
#notes{color:#ffca78}
#notes p{margin:8px 0}
@media(max-width:850px){main{grid-template-columns:1fr}body{padding:12px}}
</style>
</head>
<body>
<header><div><small>OPENEMLAB &nbsp; / &nbsp; POWER INTEGRITY</small><h1>DC field explorer</h1></div><small id="meshSize"></small></header>
<div id="notes" role="alert"></div>
<div id="stats"></div>
<main>
<section class="panel">
<div class="bar">
<select id="sheet" aria-label="Sheet"></select>
<select id="field" aria-label="Field">
<option value="V">Voltage · V</option>
<option value="J">Current density · A/mm²</option>
<option value="P">Sheet heating · mW/mm²</option>
<option value="X">Current density X · A/mm²</option>
<option value="Y">Current density Y · A/mm²</option>
</select>
<label><input id="wire" type="checkbox">Mesh</label>
<label><input id="stretch" type="checkbox">Stretch axes</label>
<button id="fit">Fit view</button>
</div>
<canvas id="map" aria-label="DC field heatmap"></canvas>
<div class="row"><span id="low"></span><small id="units"></small><span id="high"></span></div>
<div id="scale"></div>
<small>Wheel to zoom · Drag to pan · Click to pin a probe · Double-click to reset</small>
<div id="probe"></div>
<small>Colors span the selected sheet. Gray indicates unpowered copper. Voltage is interpolated inside each element. Current and heating are element averages. Corner peaks depend on the mesh.</small>
</section>
<aside id="totals" class="panel"></aside>
</main>
<script type="application/json" id="study">__PAYLOAD__</script>
<script>
"use strict";
const get=id=>document.getElementById(id);
const result=JSON.parse(get("study").textContent);
const {nodes_m:xy,triangles:tris,node_V:v,J_A_per_m2:j,element_loss_W:loss}=result.fields;
const cv=get("map"), ctx=cv.getContext("2d");
const fmt=x=>x==null?"—":String(Number(x.toPrecision(6)));
const add=(parent,tag,text,cls="")=>{
  const el=document.createElement(tag);el.className=cls;el.textContent=text;parent.appendChild(el);return el;
};
function metric(name,value){
  const el=add(get("stats"),"div","","panel");
  add(el,"small",name);add(el,"strong",value);
}
function table(title,rows){
  if(!rows.length)return;
  const el=add(get("totals"),"section","");
  add(el,"h2",title);
  for(const [label,val] of rows){
    const row=add(el,"div","","row");
    add(row,"span",label);add(row,"b",val);
  }
}
for(const note of result.warnings)add(get("notes"),"p",note);
get("meshSize").textContent=xy.length.toLocaleString()+" nodes  ·  "+tris.length.toLocaleString()+" triangles";
metric("Supply",fmt(result.source.voltage_V)+" V");
metric("Source current",fmt(result.source.current_A)+" A");
if(result.drop_V!=null)metric("Loop drop",fmt(result.drop_V*1000)+" mV");
metric("Total dissipation",fmt(result.loss_W)+" W");
table("Load voltage",Object.entries(result.loads).map(([n,a])=>[n,fmt(a.load_V)+" V"]));
table("Loop drop",Object.entries(result.loads).map(([n,a])=>[n,fmt(a.drop_V*1000)+" mV"]));
table("Terminal voltage",Object.entries(result.terminals).map(([n,x])=>[n,fmt(x)+" V"]));
table("Via current",Object.entries(result.vias).map(([n,a])=>[n,fmt(a.current_A)+" A"]));
table("Power loss",["sheet","via","contact"].map((k,i)=>[
  ["Copper sheets","Via barrels","Contacts"][i],
  fmt(1000*(i?Object.values(result[k+"s"]).reduce((a,b)=>a+b.loss_W,0):result.sheet_loss_W))+" mW"]));
table("Relative error",[["Current balance",result.checks.relative_kcl.toExponential(2)],["Power balance",result.checks.relative_power.toExponential(2)]]);
const groups=Object.entries(result.mesh.sheets||{"Mesh":{first_triangle:0,triangle_count:tris.length}});
for(const [name] of groups)add(get("sheet"),"option",name);
const colors=[[36,62,151],[24,146,199],[42,208,180],[232,219,94],[240,108,46],[210,39,76]];
const rgb=colors.map(c=>"rgb("+c.join(",")+")");
const palette=Array.from({length:256},(_,i)=>{
  const x=i*(colors.length-1)/255,k=Math.min(colors.length-2,Math.floor(x));
  return colors[k].map((c,n)=>Math.round(c+(colors[k+1][n]-c)*(x-k)));
});
const p=xy.map(([x,y])=>[x*1000,y*1000]);
const heat=tris.map(([a,b,c],i)=>{
  const [x,y]=p[a],[u,w]=p[b],[m,n]=p[c];
  return loss[i]==null?null:2000*loss[i]/Math.abs((u-x)*(n-y)-(w-y)*(m-x));
});
let start,end,lower,upper,centerX,centerY,extentX,extentY;
let zoom=1,panX=0,panY=0,sx,sy,ox,oy,pixelToTriangle,pinned=null,drag=null,pending=false;
const val=(i,k)=>{
  if(j[i]==null)return null;
  switch(get("field").value){
    case "V":return v[tris[i][k]];
    case "P":return heat[i];
    case "X":return j[i][0]/1e6;
    case "Y":return j[i][1]/1e6;
    default:return Math.hypot(...j[i])/1e6;
  }
};
function select(){
  const g=groups[get("sheet").selectedIndex][1];
  start=g.first_triangle;end=start+g.triangle_count;
  let minX=Infinity,minY=Infinity,maxX=-Infinity,maxY=-Infinity;
  lower=Infinity;upper=-Infinity;
  for(let i=start;i<end;i++)for(let k=0;k<3;k++){
    const [x,y]=p[tris[i][k]],q=val(i,k);
    minX=Math.min(x,minX);minY=Math.min(y,minY);maxX=Math.max(x,maxX);maxY=Math.max(y,maxY);
    if(q!=null){lower=Math.min(lower,q);upper=Math.max(upper,q);}
  }
  centerX=(minX+maxX)/2;centerY=(minY+maxY)/2;extentX=maxX-minX;extentY=maxY-minY;
  const flat=upper-lower<=1e-9*Math.max(1,Math.abs(lower),Math.abs(upper));
  if(flat)upper=lower;
  get("low").textContent=isFinite(lower)?fmt(lower):"Unpowered";
  get("high").textContent=!flat?fmt(upper):"";
  get("units").textContent=get("field").selectedOptions[0].textContent;
  get("scale").style.background=flat?(isFinite(lower)?rgb[2]:"#617181"):"linear-gradient(to right,"+rgb.join(",")+")";
  schedule();
}
function fit(){zoom=1;panX=panY=0;pinned=null;get("probe").textContent="Move over the copper to inspect a point.";schedule();}
function schedule(){
  if(!pending){pending=true;requestAnimationFrame(draw);}
}
function draw(){
  pending=false;
  const ratio=Math.min(2,window.devicePixelRatio||1);
  const W=cv.width=Math.max(1,Math.round(cv.clientWidth*ratio));
  const H=cv.height=Math.max(1,Math.round(cv.clientHeight*ratio));
  sx=.9*W*zoom/extentX;sy=.9*H*zoom/extentY;
  if(!get("stretch").checked)sx=sy=Math.min(sx,sy);
  if(!result.board)sy*=-1;
  ox=W*(.5+panX)-centerX*sx;oy=H*(.5+panY)-centerY*sy;
  const image=ctx.createImageData(W,H);
  pixelToTriangle=new Int32Array(W*H).fill(-1);
  const pts=p.map(([x,y])=>[sx*x+ox,sy*y+oy]);
  const wire=get("wire").checked;
  ctx.beginPath();
  for(let i=start;i<end;i++){
    const [a,b,c]=tris[i], [x,y]=pts[a], [u,w]=pts[b], [m,n]=pts[c];
    const x0=Math.max(0,Math.floor(Math.min(x,u,m))),x1=Math.min(W-1,Math.ceil(Math.max(x,u,m)));
    const y0=Math.max(0,Math.floor(Math.min(y,w,n))),y1=Math.min(H-1,Math.ceil(Math.max(y,w,n)));
    if(x0>x1||y0>y1)continue;
    if(wire){ctx.moveTo(x,y);ctx.lineTo(u,w);ctx.lineTo(m,n);ctx.closePath();}
    const det=(u-x)*(n-y)-(m-x)*(w-y);
    const q=val(i,0), du=val(i,1)-q, dv=val(i,2)-q;
    for(let py=y0;py<=y1;py++)for(let px=x0;px<=x1;px++){
      const dx=px+.5-x,dy=py+.5-y;
      const s=(dx*(n-y)-dy*(m-x))/det,t=(dy*(u-x)-dx*(w-y))/det;
      if(s< -1e-9||t< -1e-9||s+t>1+1e-9)continue;
      const k=py*W+px;
      pixelToTriangle[k]=i;
      const color=q==null?[97,113,129]:lower===upper?colors[2]:
        palette[Math.min(255,Math.max(0,Math.round(255*(q+du*s+dv*t-lower)/(upper-lower))))];
      image.data[4*k]=color[0];image.data[4*k+1]=color[1];image.data[4*k+2]=color[2];image.data[4*k+3]=255;
    }
  }
  ctx.putImageData(image,0,0);
  if(wire){ctx.lineWidth=.75*ratio;ctx.strokeStyle="rgba(6,18,32,.52)";ctx.stroke();}
  if(pinned){
    const [x,y]=pinned;
    ctx.beginPath();ctx.arc(x*sx+ox,y*sy+oy,5*ratio,0,2*Math.PI);ctx.lineWidth=3*ratio;
    ctx.strokeStyle="#091521";ctx.stroke();ctx.lineWidth=1.5*ratio;ctx.strokeStyle="white";ctx.stroke();
  }
}
function probe(e,pin){
  if(!pixelToTriangle||pending)return;
  const px=Math.floor(e.offsetX*cv.width/cv.clientWidth),py=Math.floor(e.offsetY*cv.height/cv.clientHeight);
  const i=pixelToTriangle[py*cv.width+px];
  if(i==null||i<0){get("probe").textContent="Outside copper";return;}
  const x=(px+.5-ox)/sx,y=(py+.5-oy)/sy;
  let text="x "+fmt(x)+" mm   y "+fmt(y)+" mm   element "+i;
  if(j[i]==null)text+=" · Unpowered";
  else {
    const [a,b,c]=tris[i], [x0,y0]=p[a], [u,w]=p[b], [m,n]=p[c];
    const det=(u-x0)*(n-y0)-(m-x0)*(w-y0);
    const s=((x-x0)*(n-y0)-(y-y0)*(m-x0))/det, t=((y-y0)*(u-x0)-(x-x0)*(w-y0))/det;
    const voltage=v[a]+s*(v[b]-v[a])+t*(v[c]-v[a]);
    text+=" · "+fmt(voltage)+" V · J ("+j[i].map(v=>fmt(v/1e6)).join(", ")+") A/mm² · |J| "+fmt(Math.hypot(...j[i])/1e6)+" A/mm² · "+fmt(heat[i])+" mW/mm²";
  }
  if(pin){pinned=pinned?null:[x,y];schedule();}
  get("probe").textContent=(pinned?"Pinned · ":"")+text;
}
get("sheet").onchange=()=>{select();fit();};
get("field").onchange=select;
get("wire").onchange=schedule;
get("stretch").onchange=fit;
get("fit").onclick=cv.ondblclick=fit;
cv.onwheel=e=>{
  e.preventDefault();
  const next=Math.max(1,Math.min(160,zoom*Math.exp(-e.deltaY*.0015)));
  const fx=e.offsetX/cv.clientWidth-.5,fy=e.offsetY/cv.clientHeight-.5;
  panX=fx+(panX-fx)*next/zoom;panY=fy+(panY-fy)*next/zoom;
  zoom=next;schedule();
};
cv.onpointerdown=e=>{cv.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,panX,panY];};
cv.onpointermove=e=>{
  if(drag){
    panX=drag[2]+(e.clientX-drag[0])/cv.clientWidth;
    panY=drag[3]+(e.clientY-drag[1])/cv.clientHeight;
    schedule();
  }else if(!pinned)probe(e,false);
};
cv.onpointerup=e=>{
  if(drag&&Math.hypot(e.clientX-drag[0],e.clientY-drag[1])<3)probe(e,true);
  drag=null;
};
cv.onpointercancel=()=>{drag=null;};
window.addEventListener("resize",schedule);
select();fit();
</script>
</body>
</html>
"""
