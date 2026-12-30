import {Renderer,prepare} from "./draw.js";

const $=id=>document.getElementById(id);
const fmt=n=>n.toLocaleString("en-US");
const code=n=>"#"+String(n).padStart(6,"0");
const bytes=n=>n<1048576?(n/1024).toFixed(1)+" KB":(n/1048576).toFixed(2)+" MB";
const tags={"xt-mesh":"XT 网格","xt-display":"XT 显示网格","xt-partial":"XT 混合预览","xt-wire":"XT 线框"};
const stage=new Renderer($("viewer"));
const card=document.createElement("canvas");
const thumb=new Renderer(card,true);
const axes=$("axes").getContext("2d");
stage.onTurn=r=>{
  axes.clearRect(0,0,184,184);
  axes.font="bold 22px Segoe UI";axes.textAlign="center";axes.textBaseline="middle";
  axes.lineWidth=4;axes.lineCap="round";
  for(const i of [0,1,2].sort((a,b)=>r[3*a+2]-r[3*b+2])){
    const x=r[3*i],y=-r[3*i+1];
    if(Math.hypot(x,y)<.15)continue;
    axes.strokeStyle=axes.fillStyle=["#c84441","#23855b","#2261d5"][i];
    axes.beginPath();axes.moveTo(92,92);axes.lineTo(92+48*x,92+48*y);axes.stroke();
    axes.fillText("XYZ"[i],92+x*68,92+y*68);
  }
  axes.beginPath();axes.arc(92,92,5,0,Math.PI*2);axes.fillStyle="#64798e";axes.fill();
};

let group="selection", query="", data=null, selected=-1, pageEpoch=0, partEpoch=0;
let listController=null, toastTimer;
let tiles=[], tasks=[], working=0;
const scenes=new Map();
let totalWeight=0;
function remember(key,model){
  const size=["positions","triangles","normals","lines"].reduce((s,k)=>s+model[k].byteLength,0);
  scenes.set(key,{model,size});totalWeight+=size;
  while((totalWeight>80*1024*1024 || scenes.size>40) && scenes.size>1){
    const first=scenes.keys().next().value;
    totalWeight-=scenes.get(first).size;scenes.delete(first);
  }
}
function toast(text){
  $("toast").textContent=text;$("toast").hidden=false;clearTimeout(toastTimer);
  toastTimer=setTimeout(()=>$("toast").hidden=true,2200);
}
async function get(path,signal){
  // Disk previews are keyed by renderer version and source CRC. Reopening the
  // gallery must not resurrect a stale response from the browser's HTTP cache.
  const response=await fetch(path,{signal,cache:"no-store"});
  const value=await response.json();
  if(!response.ok)throw Error(value.error||"请求失败");
  return value;
}
function message(text="",retry=false){
  $("message").hidden=!text;$("message").classList.toggle("busy",!retry);
  $("msgText").textContent=text;$("retry").hidden=!retry;
}
function pump(){
  while(working<4 && tasks.length){
    const job=tasks.shift();
    if(job.signal.aborted){job.reject(new DOMException("Aborted","AbortError"));continue;}
    working++;
    get("/api/xt/"+job.id,job.signal)
      .then(raw=>{
        const model=prepare(raw);
        remember(job.key,model); job.resolve(model);
      }).catch(job.reject).finally(()=>{working--;pump();});
  }
}
let pending=new Map();
function load(id,priority=false){
  const key=id;
  if(scenes.has(key))return Promise.resolve(scenes.get(key).model);
  if(pending.has(key)){
    const waiting=tasks.findIndex(t=>t.key===key);
    if(priority && waiting>=0)tasks.unshift(...tasks.splice(waiting,1));
    return pending.get(key);
  }
  const cache=pending;
  const promise=new Promise((resolve,reject)=>{
    const task={id,key,resolve,reject,signal:listController.signal};
    if(priority)tasks.unshift(task);else tasks.push(task);
    pump();
  }).finally(()=>cache.delete(key));
  cache.set(key,promise);
  return promise;
}
function paint(canvas,model){
  const w=Math.max(200,Math.ceil(canvas.clientWidth*2)),h=Math.max(140,Math.ceil(canvas.clientHeight*2));
  card.width=canvas.width=w;card.height=canvas.height=h;
  thumb.set(model);
  canvas.getContext("2d").drawImage(card,0,0);
}
async function miniature(tile,item,epoch){
  tile.dataset.loading="";tile.classList.remove("failed");
  try{
    const model=await load(item.id);
    if(epoch!==pageEpoch)return;
    paint(tile.querySelector("canvas"),model);
    tile.dataset.source=model.kind;
    tile.classList.toggle("incomplete",!!model.missing_edges);
    tile.title=code(item.id)+" · "+tags[model.kind]+" · "+item.name+".x_t";
    tile.setAttribute("aria-label",tile.title);
  }catch(err){
    if(epoch===pageEpoch){tile.classList.add("failed");tile.title=err.message;}
  }finally{delete tile.dataset.loading;}
}
function createTile(item,index){
  const tile=document.createElement("button");
  tile.className="tile";tile.title=item.name+".x_t";tile.dataset.id=item.id;
  const title=document.createElement("span");title.className="tile-label";title.textContent=code(item.id);
  const canvas=document.createElement("canvas");canvas.setAttribute("aria-hidden","true");
  tile.append(canvas,title);
  tile.addEventListener("click",()=>{
    if(tile.classList.contains("failed"))miniature(tile,item,pageEpoch);
    select(index);
    if(matchMedia("(max-width:900px)").matches)$("stage").scrollIntoView({block:"center"});
  });
  return tile;
}
function view(key){
  for(const b of $("views").children)b.classList.toggle("active",b.dataset.view===key);
  if(key==="iso")stage.view();
  if(key==="front")stage.view(0,0);
  if(key==="right")stage.view(Math.PI/2,0);
  if(key==="top")stage.view(0,Math.PI/2);
}
function info(model){
  $("kind").textContent=tags[model.kind];$("kind").dataset.kind=model.kind;$("kind").hidden=false;
  const surface=!!model.triangles.length;
  $("dimensions").textContent=model.size.map(n=>Number((n*1000).toPrecision(5))).join(" × ");
  $("nLabel").textContent=surface?"三角面片":"线段";
  $("faces").textContent=fmt(surface?model.triangles.length/3:model.lines.length/2);
  const control=$("renderMode");
  control.disabled=!surface;
  control.options[2].disabled=!model.lines.length;
  if(!surface)control.value="wire";
  else if(stage.mode==="wire"&&!model.lines.length)control.value="solid";
  else control.value=stage.mode;
  const notes=[];
  $("coverage").textContent=model.checked?"体检查通过":model.face_mesh?"按面解析":"仅边线";
  if(model.face_mesh){
    const m=model.face_mesh;
    notes.push("覆盖 "+fmt(m.meshed_faces)+" / "+fmt(m.source_faces)+" 张 XT 面，共边检查通过。");
    if(m.interpolated_faces)notes.push(fmt(m.interpolated_faces)+" 张面按边界插值。");
    if(!model.checked)notes.push("仅供显示，未确认实体有效。");
  }
  if(model.kind==="xt-partial")notes.push("已生成网格的体数为 "+model.meshed_bodies+" / "+model.bodies+"。");
  if(model.kind==="xt-wire")notes.push("当前显示原始 XT 边线，未生成实体网格。");
  if(model.missing_edges)notes.push("有 "+model.missing_edges+" 条边未能显示。");
  else if(model.warning && model.kind!=="xt-partial")notes.push("部分几何可能不完整，请查看解析信息。");
  $("note").textContent=notes.join(" ");$("note").hidden=!notes.length;
  $("detail").textContent=[model.schema, "XT CRC32 "+model.xt_crc32, model.warning,model.diagnostic].filter(Boolean).join(" · ");
  $("details").hidden=false;
}
async function select(index){
  const item=data?.items[index];if(!item)return;
  const epoch=++partEpoch;selected=index;
  tiles.forEach((el,j)=>{el.classList.toggle("selected",index===j);el.setAttribute("aria-pressed",String(index===j));});
  $("number").textContent="零件 "+code(item.id);$("kind").hidden=true;
  $("bytes").textContent=bytes(item.xsize);$("faces").textContent=$("dimensions").textContent="—";
  $("filename").title=$("filename").textContent=item.name+".x_t";
  $("download").href="/source/"+item.id+".x_t";$("download").download=item.name+".x_t";
  $("download").title="下载原始 XT · "+bytes(item.xsize);
  $("coverage").textContent="—";
  $("note").hidden=true;$("details").hidden=true;$("details").open=false;
  $("prevPart").disabled=!index && data.page===1;
  $("nextPart").disabled=index===data.items.length-1 && data.page===data.pages;
  stage.set(null);
  message("正在读取零件…");
  const params=new URLSearchParams({group,page:data.page,id:item.id});
  if(query)params.set("q",query);
  history.replaceState(null,"","?"+params);
  try{
    const model=await load(item.id,true);
    if(epoch!==partEpoch)return;
    message();stage.set(model);view("iso");info(model);
  }catch(err){
    if(epoch!==partEpoch)return;
    message("预览失败，仍可下载 XT 原文件。",true);
    $("details").hidden=false;$("detail").textContent=err.message;
  }
}
async function browse(which,page=1,search="",focus=0){
  group=which;query=search;$("query").value=query;
  const epoch=++pageEpoch;++partEpoch;
  listController?.abort();listController=new AbortController();
  for(const task of tasks)task.reject(new DOMException("Aborted","AbortError"));
  tasks=[];pending=new Map();
  for(const b of $("filters").querySelectorAll("button")){
    b.classList.toggle("active",b.dataset.group===group);
    b.setAttribute("aria-pressed",String(b.dataset.group===group));
  }
  try{
    const result=await get("/api/parts?"+new URLSearchParams({group,page,q:query}),listController.signal);
    if(epoch!==pageEpoch)return;
    data=result;
    $("count").textContent=fmt(result.all)+" 件";
    $("range").textContent=which==="selection"?"":fmt(result.total)+" 项";
    $("page").value=result.page;$("page").max=result.pages;$("pages").textContent="/ "+fmt(result.pages)+" 页";
    $("prevPage").disabled=result.page===1;$("nextPage").disabled=result.page===result.pages;
    for(const el of [$("prevPage"),$("page").parentElement,$("nextPage")])el.hidden=which==="selection";
    $("seeAll").hidden=which!=="selection";
    tiles=result.items.map(createTile);
    $("tiles").replaceChildren(...tiles);
    $("empty").hidden=!!tiles.length;$("tiles").hidden=!tiles.length;
    if(!tiles.length){
      $("empty").textContent=group==="cached"?"还没有缓存的 XT 预览。":"没有找到零件。可尝试 #122 或文件 ID 的一部分。";
      $("number").textContent="暂无结果";$("filename").textContent="";$("kind").hidden=true;
      $("download").removeAttribute("href");$("download").removeAttribute("download");
      $("prevPart").disabled=$("nextPart").disabled=true;
      $("bytes").textContent=$("faces").textContent=$("dimensions").textContent=$("coverage").textContent="—";
      $("details").hidden=$("note").hidden=true;
      message();stage.set(null);return;
    }
    const index=focus===-1?tiles.length-1:Math.max(0,result.items.findIndex(x=>x.id===focus));
    select(index);
    tiles.forEach((tile,j)=>miniature(tile,result.items[j],epoch));
  }catch(err){if(epoch===pageEpoch)message("目录加载失败，请刷新页面。",true);}
}
function adjacent(direction){
  if(!data?.items.length)return;
  const next=selected+direction;
  if(data.items[next])select(next);
  else if(next<0 && data.page>1)browse(group,data.page-1,query,-1);
  else if(next>=data.items.length && data.page<data.pages)browse(group,data.page+1,query);
}
const cohorts=["wire441","large14"];
const searchGroup=()=>cohorts.includes(group)?group:"all";
$("search").onsubmit=e=>{
  e.preventDefault();let q=$("query").value.trim();
  if(/^[0-9]{1,6}$/.test(q))q="#"+q;
  browse(searchGroup(),1,q);
};
$("query").onsearch=()=>{if(!$("query").value)browse(searchGroup());};
for(const b of $("filters").querySelectorAll("button"))b.onclick=()=>browse(b.dataset.group);
$("seeAll").onclick=()=>browse("all");
$("page").onchange=()=>browse(group,Math.min(data.pages,Math.max(1,Math.floor(Number($("page").value)||1))),query);
$("page").onkeydown=e=>{if(e.key==="Enter")$("page").blur();};
$("prevPage").onclick=()=>browse(group,data.page-1,query);
$("nextPage").onclick=()=>browse(group,data.page+1,query);
$("prevPart").onclick=()=>adjacent(-1);$("nextPart").onclick=()=>adjacent(1);
$("random").onclick=()=>{
  if(!data)return;
  const id=1+Math.floor(Math.random()*data.all);
  browse("all",Math.ceil(id/data.pageSize),"",id);
};
$("copy").onclick=async()=>{
  try{await navigator.clipboard.writeText($("filename").textContent);toast("文件名已复制");}
  catch{toast("复制失败，请手动选择文件名");}
};
$("retry").onclick=()=>{if(!data)location.reload();else select(selected);};
$("renderMode").onchange=e=>{stage.mode=e.target.value;stage.draw();};
for(const b of $("views").children)b.onclick=()=>view(b.dataset.view);
function zoom(factor){
  stage.zoom=Math.min(32,Math.max(.12,stage.zoom*factor));stage.draw();
}
$("plus").onclick=()=>zoom(1.25);$("minus").onclick=()=>zoom(.8);$("fit").onclick=()=>stage.fit();
const canvas=$("viewer"), fingers=new Map();
canvas.oncontextmenu=e=>e.preventDefault();
canvas.onwheel=e=>{e.preventDefault();zoom(Math.exp(-e.deltaY*.0012));};
canvas.ondblclick=()=>stage.fit();
canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);fingers.set(e.pointerId,[e.clientX,e.clientY]);};
canvas.onlostpointercapture=e=>fingers.delete(e.pointerId);
canvas.onpointermove=e=>{
  if(!fingers.has(e.pointerId))return;
  const [x,y]=fingers.get(e.pointerId);
  fingers.set(e.pointerId,[e.clientX,e.clientY]);
  if(fingers.size===2){
    const [a,b]=[...fingers.entries()].find(([id])=>id!==e.pointerId)[1];
    zoom(Math.hypot(e.clientX-a,e.clientY-b)/Math.max(1,Math.hypot(x-a,y-b)));return;
  }
  if(e.buttons===2||e.buttons===4||e.shiftKey){
    stage.dx+=(e.clientX-x)/canvas.clientWidth;stage.dy+=(e.clientY-y)/canvas.clientHeight;
  }else{
    stage.az-=(e.clientX-x)*.009;stage.el+=(e.clientY-y)*.009;
    view("custom");
  }
  stage.draw();
};
window.addEventListener("keydown",e=>{
  if(/INPUT|SELECT/.test(e.target.tagName)||e.ctrlKey||e.altKey||e.metaKey)return;
  if(e.key==="ArrowLeft")adjacent(-1);
  if(e.key==="ArrowRight")adjacent(1);
  if(e.key.toLowerCase()==="f")stage.fit();
});
new ResizeObserver(()=>stage.draw()).observe(canvas);
let resize;
window.addEventListener("resize",()=>{
  clearTimeout(resize);
  resize=setTimeout(()=>tiles.forEach(tile=>{
    const cached=scenes.get(Number(tile.dataset.id));
    if(cached)paint(tile.querySelector("canvas"),cached.model);
  }),120);
});
const params=new URLSearchParams(location.search);
const id=Number(params.get("id"));
const initial=["selection","cached","all",...cohorts].includes(params.get("group"))?params.get("group"):(id?"all":"selection");
browse(initial, Number(params.get("page"))||Math.ceil(id/12)||1,params.get("q")||"",id);
