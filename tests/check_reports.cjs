// Optional headless smoke test. Run from the project directory after emlab.demo.
const fs=require('fs'), vm=require('vm'), assert=require('assert');
const read=p=>fs.readFileSync(p,"utf8");
new vm.Script(read("emlab/studio.js"));
const links=Array.from(read("runs/index.html").matchAll(/href="([^"]+)"/g),m=>m[1]);
const noop=()=>{};
for(const path of links){
  const filename="runs/"+path;
  assert(fs.existsSync(filename),filename);
  if(!path.endsWith(".html"))continue;
  const canvases=[];
  function element(tag){
    const nodes={};
    const item={append:noop,before:noop,after:noop,prepend:noop,replaceChildren:noop,style:{},addEventListener:noop,add:noop,
      clientWidth:870,clientHeight:290,selectedIndex:0,options:[{}],
      querySelector:k=>nodes[k]??=element(k),
      getContext:()=>new Proxy({},{get:()=>noop})};
    if(tag==="canvas")canvases.push(item);
    return item;
  }
  const page=read(filename);
  const document=element("document");document.createElement=element;
  const widgets={};
  document.getElementById=id=>widgets[id]??=Object.assign(element(id==="scene"?"canvas":id),
    {value:({mode:"region",layer:"all",stretch:"1"})[id]??""});
  const env=vm.createContext({document,window:element("window"),devicePixelRatio:1,Option:class{},requestAnimationFrame:f=>f()});
  for(const [,code] of page.matchAll(/<script>([\s\S]*?)<\/script>/g)){
    const script=new vm.Script(code,{filename});
    if(code.includes("const matrix=")||code.includes("const charts=")||code.includes("drawField")||code.includes("const names=new Map(data.regions")||code.includes("const rows=[{"))script.runInContext(env);
  }
  if(path.endsWith("coverage.html")){
    assert(widgets.count.textContent.endsWith("of 465"));
    widgets.q.value="impedance";widgets.q.oninput();
    assert(!widgets.count.textContent.endsWith("of 465")&&widgets.count.textContent!=="No matches");
    widgets.reset.onclick();widgets.next.onclick();assert(widgets.count.textContent.startsWith("31"));
  }
  for(const c of canvases){
    c.onpointermove?.({offsetX:345,offsetY:123});
    if(page.includes("Clear markers") && c.onclick){
      for(const offsetX of [120,380,245])c.onclick({offsetX,offsetY:90});
    }
  }
  if(page.includes("const charts=")&&!page.includes("const charts=[]"))assert(canvases.length>0);
  console.log(path,canvases.length);
}
const workbench=read("emlab/workbench.html");
new vm.Script(workbench.match(/<script>([\s\S]*?)<\/script>/)[1]);
