"""Portable reports with embedded data and no external assets."""
import html
import json
import numpy as np


def _acceptance(rows):
    if not rows:
        return ""
    content=[]
    for row in rows:
        cells="".join("<td>"+html.escape(str(row[k]))+"</td>" for k in ("comparison","metric"))
        cells+="".join(f"<td>{v:.5g}</td>" for v in (row["value"],row["limit"],row["limit"]-row["value"]))
        status="Pass" if row["passed"] else "Fail"
        content.append(f'<tr>{cells}<td class="{status}">{status}</td></tr>')
    return ('<section style="overflow:auto"><h3>Acceptance checks</h3><table><thead><tr>'
            '<th>Comparison</th><th>Metric</th><th>Peak error</th><th>Limit</th><th>Margin</th>'
            '<th>Status</th></tr></thead><tbody>'+"".join(content)+"</tbody></table></section>")


def render(path, title, summary, charts, field=None, *, acceptance=None):
    cards = ""
    for key,val in summary.items():
        if isinstance(val,(int,float)) and not isinstance(val,bool):
            cards += "<div><small>"+html.escape(key.replace("_"," "))+"</small><strong>"+f"{val:.6g}</strong></div>"
    payload = json.dumps(charts,allow_nan=False,default=lambda a:a.tolist()).replace("<","\\u003c")
    path.write_text("""<!doctype html><html lang=en><meta charset=utf-8>
<meta name=viewport content="width=device-width,initial-scale=1"><title>OpenEMLab</title>
<style>
*{box-sizing:border-box}body{margin:auto;max-width:1160px;background:#f3f6fa;color:#10273c;
font:15px/1.5 system-ui;padding:28px}b{color:#06766f;letter-spacing:2px}h1{font-size:28px}
section,pre{background:white;border:1px solid #dbe1eb;border-radius:12px;margin:18px 0;padding:20px}
article{display:flex;flex-wrap:wrap;gap:10px}article div{background:#122f49;color:white;padding:12px 18px;
border-radius:8px;flex:auto}small{color:#a7c8db}strong{display:block;font-size:21px}
canvas{width:100%;height:290px;touch-action:pan-y}pre{white-space:pre-wrap;overflow-wrap:anywhere}
table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:14px}
td,th{padding:8px 10px;text-align:right;border-bottom:1px solid #e6ebf1;white-space:nowrap}
td:nth-child(-n+2),th:nth-child(-n+2){text-align:left}
th{color:#53697b;background:#f6f9fb}.Fail{color:#a83218;background:#fff1ed;font-weight:700}.Pass{color:#087467}
h3{margin:0 0 8px}output{display:block;min-height:26px;font-variant-numeric:tabular-nums}
</style><b>OPENEMLAB &nbsp; / &nbsp; ENGINEERING PREVIEW</b><h1>"""+html.escape(title)+"""</h1>
<article>"""+cards+"""</article>"""+_acceptance(acceptance)+"""<main></main><details open><summary>Measurements and assumptions</summary>
<pre>"""+html.escape(json.dumps(summary,indent=2,allow_nan=False))+"""</pre></details>
<script>
const charts="""+payload+""";
const colors=['#037973','#cb5121','#2859b6','#8635a6','#368234','#ba2970','#897329','#435162'];
const views=charts.map(({name,x,xunit,yunit,lines,eye,xlog,mask})=>{
 const scale=xlog?Math.log10:a=>a,inv=xlog?a=>10**a:a=>a;
 const start=scale(x[0]),span=scale(x.at(-1))-start||1;
 let el=document.createElement('section'); document.querySelector('main').append(el);
 let h=document.createElement('h3');h.textContent=name+'  ·  '+yunit;el.append(h);
 let c=document.createElement('canvas'),o=document.createElement('output');el.append(c,o);
 const entries=Object.entries(lines);
 let pins=[],probe=null;
 const controls=document.createElement('div'),clear=document.createElement('button');
 clear.textContent='Clear markers';clear.type='button';clear.disabled=true;
 controls.append(clear,'  Click the plot to place A and B. A third click starts again.');
 const readout=document.createElement('output');
 el.append(controls,readout);
 const nearest=v=>x.reduce((p,a,i)=>Math.abs(a-v)<Math.abs(x[p]-v)?i:p,0);
 const fmt=v=>Number(v.toPrecision(6));
 function measure(){
   readout.replaceChildren();clear.disabled=!pins.length;
   if(!pins.length)return;
   let [i,j]=pins;
   let title='A = '+fmt(x[i])+' '+xunit;
   if(j!=null)title+='   B = '+fmt(x[j])+' '+xunit+'   Delta = '+fmt(x[j]-x[i])+' '+xunit;
   readout.append(title);
   for(let [label,a] of entries){
     let line=document.createElement('div');
     line.textContent=label+'   A '+fmt(a[i]);
     if(j!=null){
       let low=Infinity,high=-Infinity,squares=0;
       for(let k=Math.min(i,j);k<=Math.max(i,j);k++){
         low=Math.min(low,a[k]);high=Math.max(high,a[k]);squares+=a[k]*a[k];
       }
       line.textContent+='   B '+fmt(a[j])+'   Delta '+fmt(a[j]-a[i])+
         '   Peak to peak '+fmt(high-low)+'   Sample RMS '+fmt(Math.sqrt(squares/(Math.abs(i-j)+1)));
     }
     line.textContent+=' '+yunit;readout.append(line);
   }
 }

 let lo=Infinity,hi=-Infinity;
 for(let a of [...Object.values(lines),...(eye||[])])for(let y of a){lo=Math.min(y,lo);hi=Math.max(y,hi)}
 let pad=Math.max((hi-lo)*.09,0.01);lo-=pad;hi+=pad;
 function draw(v){
 let W=c.clientWidth,H=c.clientHeight,r=devicePixelRatio||1;c.width=W*r;c.height=H*r;
 let ctx=c.getContext('2d');ctx.scale(r,r);ctx.font='12px system-ui';
 const X=a=>66+(W-95)*(scale(a)-start)/span,Y=a=>H-36-(H-52)*(a-lo)/(hi-lo);
 function line(a,b,d,e,color){ctx.strokeStyle=color;ctx.beginPath();ctx.moveTo(a,b);ctx.lineTo(d,e);ctx.stroke()}
 ctx.fillStyle='#4e667e';ctx.textAlign='right';
 for(let i=0;i<=5;i++){let y=lo+(hi-lo)*i/5;line(66,Y(y),W-29,Y(y),'#dde4ec');ctx.fillText(+y.toPrecision(4),60,Y(y)+4)}
 ctx.textAlign='center';let count=W>500?8:4;
 for(let i=0;i<=count;i++){let a=inv(start+span*i/count);ctx.fillText(+a.toPrecision(4),X(a),H-17)}
 function curve(a,color,width){ctx.lineWidth=width;ctx.strokeStyle=color;ctx.beginPath();
 a.forEach((y,i)=>ctx.lineTo(X(x[i]),Y(y)));ctx.stroke()}
 if(eye)eye.forEach(a=>curve(a,'#3165a126',1));
 if(mask){
  const l=X(mask.time_ps[0]),r=X(mask.time_ps[1]),top=Y(mask.high[0]),bottom=Y(mask.low[0]);
  ctx.fillStyle='#d1452522';ctx.fillRect(l,top,r-l,bottom-top);
  ctx.strokeStyle='#b13b21';ctx.strokeRect(l,top,r-l,bottom-top)
 }
 entries.forEach(([,a],i)=>curve(a,colors[i%colors.length],2));
 let k=nearest(v);probe=v;
 pins.forEach((index,i)=>{
   const px=X(x[index]),color=i?'#9c306c':'#126783';
   line(px,14,px,H-36,color);ctx.fillStyle=color;ctx.fillText(i?'B':'A',px,11);
 });
 line(X(x[k]),14,X(x[k]),H-36,'#8195a9');
 o.textContent=(+x[k].toPrecision(6))+' '+xunit+'    ';
 entries.forEach(([label,a],i)=>{let s=document.createElement('span');s.style.color=colors[i%colors.length];
 s.textContent='  •  '+label+' '+(+a[k].toPrecision(5))+' '+yunit+'   ';o.append(s)})}
 const fromPointer=e=>inv(start+span*(e.offsetX-66)/(c.clientWidth-95));
 c.onclick=e=>{
   if(pins.length===2)pins=[];
   pins.push(nearest(fromPointer(e)));measure();draw(fromPointer(e));
 };
 clear.onclick=()=>{pins=[];measure();draw(probe)};
 c.onpointermove=e=>{let v=fromPointer(e);
 views.forEach(q=>{if(q.xunit==xunit)q.draw(v)})};
 const reset=()=>draw(inv(start+span/2));reset();window.addEventListener('resize',reset);
 return {draw,xunit};
});
</script>"""+(field_html(field) if field else "")+"</html>", encoding="utf-8")


def field_html(data):
    return """<script>
{
const {x,y,odd,even}=REPLACE_FIELD;
let box=document.createElement('section');
document.querySelector('main').prepend(box);
box.innerHTML='<h3>Cross-section potential · V</h3><select aria-label="Mode"><option>Odd · differential</option><option>Even · common</option></select> <label><input type=checkbox> Mesh</label><canvas></canvas><output>Move over the section to probe the field.</output>';
const c=box.querySelector('canvas'),mode=box.querySelector('select'),grid=box.querySelector('input'),out=box.querySelector('output');
function drawField(){
 const W=c.clientWidth,H=c.clientHeight,r=devicePixelRatio||1;c.width=W*r;c.height=H*r;
 const ctx=c.getContext('2d');ctx.scale(r,r);
 const scale=Math.min((W-12)/(2*x.at(-1)),(H-20)/y.at(-1));
 const X=a=>W/2+scale*a,Y=b=>H-10-scale*b;
 const v=mode.selectedIndex?even:odd;
 for(let sign of [-1,1])for(let j=0;j<y.length-1;j++)for(let i=0;i<x.length-1;i++){
  let a=X(sign*x[i]),b=Y(y[j+1]),w=scale*(x[i+1]-x[i]),h=scale*(y[j+1]-y[j]);
  let z=(v[j][i]+v[j][i+1]+v[j+1][i]+v[j+1][i+1])/4*(mode.selectedIndex?1:sign);
  let weight=Math.min(1,Math.abs(z))**0.65;
  let rgb=(z>=0?[220,80,26]:[17,145,211]).map((p,k)=>Math.round([15,38,60][k]*(1-weight)+p*weight));
  ctx.fillStyle='rgb('+rgb.join(',')+')';let left=sign<0?a-w:a;
  ctx.fillRect(left,b,w+.6,h+.6);
  if(grid.checked){ctx.strokeStyle='#ffffff45';ctx.lineWidth=.45;ctx.strokeRect(left,b,w,h)}
 }
 c.onpointermove=e=>{
  let a=(e.offsetX-W/2)/scale,b=(H-10-e.offsetY)/scale;
  if(b<0||b>y.at(-1)||Math.abs(a)>x.at(-1))return;
  function nearest(arr,num){return arr.reduce((k,val,i)=>Math.abs(val-num)<Math.abs(arr[k]-num)?i:k,0)}
  let i=nearest(x,Math.abs(a)),j=nearest(y,b),sign=a<0?-1:1;
  out.textContent='Node · x '+(x[i]*sign).toFixed(5)+' mm · y '+y[j].toFixed(5)+' mm · '+(v[j][i]*(mode.selectedIndex?1:sign)).toFixed(5)+' V';
 };
}
mode.onchange=grid.onchange=drawField;window.addEventListener('resize',drawField);drawField();
}
</script>""".replace("REPLACE_FIELD",json.dumps(data,allow_nan=False).replace("<","\\u003c"))


def _route_map(model):
    """Plot only selected signal copper and validated section boundaries."""
    import shapely as sh
    from .board import Board
    from .layout import _path

    plan = model["route_plan"]
    parts = plan["sections"]
    board = Board(model["section_inputs"][0])
    if board.digest != plan["sha256"]:
        raise ValueError("Board changed before route map generation.")
    board.build(set(board.inventory()["named_nets"]))
    x0,y0,_,y1 = parts[0]["bounds_mm"]
    x1 = parts[-1]["bounds_mm"][2]
    window = sh.box(x0,y0,x1,y1)
    svg = [f'<svg role="img" aria-label="Projected signal copper and solver windows" '
           f'viewBox="{x0} {y0} {x1-x0} {y1-y0}" style="width:100%;max-height:320px;background:#132942">']
    rows = []
    for part in parts:
        a,_,b,_ = part["bounds_mm"]
        if part["method"] == "Maxwell":
            svg.append(f'<rect x="{a}" y="{y0}" width="{b-a}" height="{y1-y0}" fill="#345579"/>')
            layers = part["near_layers"][0]+" to "+part["far_layers"][0]
        else:
            layers = part["layer"]
        rows.append(f'<tr><td>{part["method"]}</td><td>{a:.4f} to {b:.4f}</td>'
                    f'<td>{html.escape(layers)}</td></tr>')
    legend = []
    for net,color in zip(plan["nets"],["#4adfc4","#ffb279"]):
        legend.append(f'<span style="color:{color}">{html.escape(net)}</span>')
        for (name,layer),shape in board.copper.items():
            if net != name:
                continue
            for poly in sh.get_parts(shape.intersection(window)):
                if poly.area:
                    svg.append(f'<path fill="{color}" fill-rule="evenodd" d="{_path(poly)}">'
                               f'<title>{html.escape(net)} / {html.escape(layer)}</title></path>')
    return ('<section><h3>Hybrid route · projected signal copper</h3>'
            '<div style="background:#132942;padding:8px">'+" &nbsp; ".join(legend)+
            '<span style="color:white"> &nbsp; Lighter blue marks 3D windows</span></div>'+
            "".join(svg)+'</svg><table style="width:100%;text-align:left">'
            '<tr><th>Solver</th><th>X span (mm)</th><th>Signal layer</th></tr>'+
            "".join(rows)+'</table></section>')


def network(path, result, traces, extra=(), model=None):
    x = np.asarray(traces["frequency_Hz"])/1e9
    charts = []
    for title, keys in [
        ("Differential insertion loss",["insertion_loss_dB"]),
        ("Differential return loss",["return_loss_near_dB","return_loss_far_dB"]),
        ("Differential transmission and reflection",["Sdd21_dB","Sdd12_dB","Sdd11_dB","Sdd22_dB"]),
        ("Mode conversion",["Scd21_dB","Sdc21_dB","Scd11_dB","Scd22_dB"]),
        ("Differential group delay",["group_delay_ps"])]:
        lines={k.rsplit("_",1)[0]:traces[k] for k in keys}
        axis=x
        if keys[0] in ("insertion_loss_dB","return_loss_near_dB"):
            prefix=keys[0].split("_")[0]
            if prefix+"_limit_dB" in traces:
                lines["limit"]=traces[prefix+"_limit_dB"]
                if "loss_mask" in result:
                    mask=result["loss_mask"]
                    grid=np.asarray(mask["frequency_Hz"])/1e9
                    axis=np.union1d(x,grid[(grid>=x[0])&(grid<=x[-1])])
                    lines={key:np.interp(axis,x,line) for key,line in lines.items()}
                    limit=mask["max_il_dB" if prefix=="insertion" else "min_rl_dB"]
                    lines["limit"]=np.interp(axis,grid,np.broadcast_to(limit,grid.shape))
        charts.append(dict(name=title,x=axis,xunit="GHz",yunit=keys[0].split("_")[-1],lines=lines))
    charts.append(dict(name="Single-ended return loss",x=x,xunit="GHz",yunit="dB",
        lines={name:traces[f"port_{i}_return_loss_dB"] for i,name in enumerate(("near+","near-","far+","far-"),1)}))
    if "smooth_insertion_loss_dB" in traces:
        for title,key,unit in [("Insertion loss","insertion_loss_dB","dB"),
                               ("Near return loss","return_loss_near_dB","dB"),
                               ("Group delay","group_delay_ps","ps")]:
            charts.append(dict(name=title+" · same geometry",x=x,xunit="GHz",yunit=unit,
                lines={"specified copper":traces[key],"smooth copper":traces["smooth_"+key]}))
        charts.insert(1,dict(name="Insertion loss change from copper roughness",x=x,xunit="GHz",yunit="dB",
                       lines={"change":traces["delta_insertion_loss_dB"]}))
    if model and "power_fractions" in model:
        parts=list(model["power_fractions"][0])
        for i in range(0,len(parts),8):
            charts.append(dict(name="Absorbed power · near differential excitation",x=x,xunit="GHz",yunit="%",
                lines={part:100*traces["absorbed_"+part] for part in parts[i:i+8]}))
    if "loss_fractions" in result:
        charts.append(dict(name="Estimated conductor dissipation · differential drive",x=x,xunit="GHz",yunit="%",
            lines={key:100*traces[key+"_loss_fraction"] for key in result["loss_fractions"][0]}))
    field=None
    if model and "potential_v" in model.get("modes",{}).get("odd",{}):
        field=dict(x=model["mesh"]["x_mm"],y=model["mesh"]["y_mm"],
                   odd=model["modes"]["odd"]["potential_v"],even=model["modes"]["even"]["potential_v"])
    render(path,"Differential channel",result,charts+list(extra),field)
    data=[[np.round(traces[f"S{i}{j}_dB"],3).tolist() for j in range(1,5)] for i in range(1,5)]
    widget="""<section><h3>Single-ended scattering matrix · dB</h3>
<label>Frequency <input id=mf type=range min=0 value=0 style="width:65%"></label> <output id=mh></output>
<table id=mt style="width:100%;text-align:center;border-spacing:4px"></table>
<p>Rows are receiving ports. Columns are driven ports. Darker cells indicate higher magnitude.</p></section>
<script>{
const matrix=MATRIX, freq=FREQUENCIES, slider=document.getElementById('mf'), table=document.getElementById('mt');
slider.max=freq.length-1;
const labels=['near+','near−','far+','far−'];
slider.oninput=()=>{
 const k=Number(slider.value||0);
 document.getElementById('mh').textContent=freq[k]+' GHz';
 table.innerHTML='<tr><th></th>'+labels.map(v=>'<th>'+v+'</th>').join('')+'</tr>'+
 matrix.map((row,i)=>'<tr><th>'+labels[i]+'</th>'+row.map(arr=>{
 const a=Math.max(0,Math.min(1,1+arr[k]/60));
 return '<td style="padding:8px;background:rgba(4,93,97,'+a+');color:'+(a>.56?'white':'#10273c')+'">'+arr[k]+'</td>';
 }).join('')+'</tr>').join('');
};slider.oninput();
}</script>""".replace("MATRIX",json.dumps(data,allow_nan=False)).replace("FREQUENCIES",json.dumps(x.tolist()))
    page=path.read_text(encoding="utf8")
    if model and "route_plan" in model:
        page = page.replace("<main>", _route_map(model)+"<main>", 1)
    path.write_text(page.replace("</main>","</main>"+widget,1),encoding="utf8")


def timing(path,result,eyes):
    result=dict(result)
    sweep=result.pop("phase_sweep")
    result.update(best_adjust_ps=sweep["best_adjust_ps"],best_margin_ps=sweep["best_margin_ps"])
    training=result.get("training",{}).get("sweep",{})
    charts=[]
    if len(training.get("margin_ps",[]))>1:
        charts.append(dict(name="Best per-bit settings at each strobe tap",
            x=training["strobe_adjust_ps"],xunit="ps",yunit="ps",
            lines={"worst margin":training["margin_ps"],"required":[0]*len(training["margin_ps"])}))
    for name,e in eyes.items():
        if "statistics" in e:
            st=e["statistics"]
            phase=st["phase_ps"]
            charts.append(dict(name=name+" · error contour at "+str(st["target_ber"]),x=phase,
                xunit="ps",yunit="normalized",lines={"lower":st["contour_low"],"upper":st["contour_high"]}))
            charts.append(dict(name=name+" · zero-threshold error estimate",x=phase,xunit="ps",yunit="log10 BER",
                lines={"estimate":st["bathtub_log10"],"target":[float(np.log10(st["target_ber"]))]*len(phase)}))
    render(path,"Timing relative to the sampling strobe",result,charts+[
        dict(name="Worst lane margin vs sampling adjustment",x=sweep["offset_ps"],xunit="ps",yunit="ps",
             lines={"minimum margin":sweep["margin_ps"],"required":[0]*len(sweep["offset_ps"])})
    ]+[
        dict(name=name+" · eye centered on sample",x=e["time_ps"],xunit="ps",yunit="normalized",
             lines={"high minimum":e["high_min"],"low maximum":e["low_max"]},eye=e["traces"],mask=e.get("mask"))
        for name,e in eyes.items()])
