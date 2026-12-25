// Orthographic CAD preview in source coordinates. One renderer for the stage
// and one reusable offscreen renderer for all the gallery thumbnails.
const vertex = `#version 300 es
layout (location = 0) in vec3 p;
layout (location = 1) in vec3 n;
uniform mat3 rot;
uniform vec2 fit, pan;
out vec3 pos;
out vec3 normal;
void main(){
  pos = rot*p;
  normal = rot*n;
  gl_Position = vec4(pos.xy*fit+pan, -pos.z*0.44, 1.);
}`;
const fragment = `#version 300 es
precision highp float;
in vec3 pos;
in vec3 normal;
uniform int wire;
out vec4 color;
void main(){
  if (wire != 0) {
    color = wire == 1 ? vec4(.075,.17,.28,.75) : vec4(.05,.28,.58,.86);
    return;
  }
  // Use a single side for the whole primitive. Flipping at normal.z == 0
  // inside a triangle creates a specular seam as a silhouette rotates.
  vec3 face=cross(dFdx(pos),dFdy(pos));
  vec3 n=gl_FrontFacing ? normal : -normal;
  n=normalize(dot(n,n)>0. ? n : face);
  float key=max(dot(n,normalize(vec3(-.45,.76,.53))),0.);
  float fill=max(dot(n,normalize(vec3(.78,.23,.38))),0.);
  float top=clamp(n.y*.5+.5,0.,1.);
  float shine=pow(max(dot(n,normalize(vec3(-.35,.47,.82))),0.),29.);
  float rim=pow(1.-clamp(n.z,0.,1.),3.);
  vec3 base=mix(vec3(.16,.28,.42),vec3(.76,.855,.956),.20*top+.65*key+.32*fill);
  color=vec4(base+shine*.14+rim*vec3(.07,.09,.105),1.);
}`;

const crease=Math.cos(Math.PI/6);
const next=i=>i%3===2 ? i-2 : i+1;

// Bucket half-edges by their lower endpoint. Within each bucket the higher
// endpoint directly indexes the partner, including at high-valence vertices.
function edgeMates(t,count) {
  const head=new Int32Array(count).fill(-1), link=new Int32Array(t.length);
  for(let i=0;i<t.length;i++){
    const low=Math.min(t[i],t[next(i)]);
    link[i]=head[low];
    head[low]=i;
  }
  const seen=new Int32Array(count).fill(-1), mate=new Int32Array(t.length).fill(-1);
  for(let low=0;low<count;low++){
    for(let i=head[low];i>=0;i=link[i]){
      const high=Math.max(t[i],t[next(i)]),j=seen[high];
      if(low===high)continue;
      if(j<0 || Math.min(t[j],t[next(j)])!==low){
        seen[high]=i;
      }else if(mate[j]===-1){
        mate[i]=j; mate[j]=i;
      }else if(mate[j]>=0){
        // Three or more triangles incident to this edge.
        mate[mate[j]]=-1;
        mate[j]=-2;
      }
    }
  }
  return mate;
}

// Only join corners across a two-sided, consistently oriented edge. In
// particular, two sheets touching at just one point have independent normals.
function smoothingGroups(t,count,faces) {
  const mate=edgeMates(t,count);
  const parent=new Uint32Array(t.length);
  for(let i=0;i<t.length;i++)parent[i]=i;
  function root(i) {
    while(parent[i]!==i){
      parent[i]=parent[parent[i]];
      i=parent[i];
    }
    return i;
  }
  function join(a,b) {
    a=root(a); b=root(b);
    parent[Math.max(a,b)]=Math.min(a,b);
  }
  for(let i=0;i<t.length;i++){
    const j=mate[i];
    if(j<=i || t[i]!==t[next(j)])continue;
    const a=i-i%3,b=j-j%3;
    const dot=faces[a]*faces[b]+faces[a+1]*faces[b+1]+faces[a+2]*faces[b+2];
    if(dot>=crease){
      join(i,next(j));join(next(i),j);
      mate[i]=mate[j]=-1;
    }
  }
  for(let i=0;i<t.length;i++)parent[i]=root(i);
  // A crease can end at a vertex surrounded by a smooth fan. In that
  // case walking around the other side must not reunite the two normals.
  const separate=new Uint8Array(t.length);
  for(let i=0;i<t.length;i++){
    const j=mate[i];
    if(j<0)continue;
    if(parent[i]===parent[next(j)] || parent[i]===parent[j])separate[parent[i]]=1;
  }
  return {groups:parent,separate};
}

function lighting(p,t) {
  const count=p.length/3;
  const faces=new Float64Array(t.length),angle=new Float64Array(t.length);
  // Do the cross products on the source doubles. Converting a thin trim
  // triangle to GPU coordinates first can collapse or even reverse it.
  for(let i=0;i<t.length;i+=3){
    const a=3*t[i],b=3*t[i+1],c=3*t[i+2];
    const u=p[b]-p[a], v=p[b+1]-p[a+1], w=p[b+2]-p[a+2];
    const x=p[c]-p[a], y=p[c+1]-p[a+1], z=p[c+2]-p[a+2];
    const nx=v*z-w*y,ny=w*x-u*z,nz=u*y-v*x,len=Math.hypot(nx,ny,nz);
    if(!len)continue;
    faces[i]=nx/len;faces[i+1]=ny/len;faces[i+2]=nz/len;
    angle[i]=Math.atan2(len,u*x+v*y+w*z);
    angle[i+1]=Math.atan2(len,u*(u-x)+v*(v-y)+w*(w-z));
    angle[i+2]=Math.atan2(len,x*(x-u)+y*(y-v)+z*(z-w));
  }
  const {groups,separate}=smoothingGroups(t,count,faces);
  const sums=new Float64Array(t.length*3);
  for(let i=0;i<t.length;i++){
    const a=i-i%3,k=3*groups[i],weight=angle[i];
    sums[k]+=weight*faces[a];sums[k+1]+=weight*faces[a+1];sums[k+2]+=weight*faces[a+2];
  }
  // A long fan of small dihedral angles can still fold back on itself.
  // Retain the original face directions at an ambiguous fan.
  for(let i=0;i<t.length;i++){
    const root=groups[i],k=3*root,a=i-i%3;
    if(root===i){
      const len=Math.hypot(sums[k],sums[k+1],sums[k+2])||1;
      sums[k]/=len;sums[k+1]/=len;sums[k+2]/=len;
    }
    if(sums[k]*faces[a]+sums[k+1]*faces[a+1]+sums[k+2]*faces[a+2]<crease)
      separate[root]=1;
  }
  const used=new Uint8Array(count),triangles=new Uint32Array(t.length);
  let vertices=count;
  for(let i=0;i<t.length;i++){
    const id=t[i],root=groups[i];
    if(root!==i && !separate[root])triangles[i]=triangles[root];
    else{
      triangles[i]=used[id]?vertices++:id;
      used[id]=1;
    }
  }
  const normals=new Float32Array(3*vertices);
  for(let i=0;i<t.length;i++){
    const root=groups[i],dst=3*triangles[i];
    if(root!==i && !separate[root])continue;
    const src=separate[root]?faces:sums;
    const k=separate[root]?i-i%3:3*root;
    normals[dst]=src[k];normals[dst+1]=src[k+1];normals[dst+2]=src[k+2];
  }
  return {triangles,normals};
}

export function prepare(model) {
  const {positions:p, triangles:t, lines:l} = model;
  const mn=[Infinity,Infinity,Infinity],mx=[-Infinity,-Infinity,-Infinity];
  for (let i=0;i<p.length;i++) {
    const k=i%3; mn[k]=Math.min(mn[k],p[i]); mx[k]=Math.max(mx[k],p[i]);
  }
  const size=mx.map((v,i)=>v-mn[i]), scale=Math.max(...size) || 1;
  const center=mn.map((v,i)=>(v+mx[i])/2);
  const {triangles,normals}=lighting(p,t);
  // Duplicates carry different normals only. Lines retain the original
  // vertex pool, and every triangle still uses its original three points.
  const positions=new Float32Array(normals.length);
  for(let i=0;i<p.length;i++)positions[i]=(p[i]-center[i%3])/scale;
  for(let i=0;i<t.length;i++){
    const a=3*t[i],b=3*triangles[i];
    if(a===b)continue;
    positions[b]=positions[a];positions[b+1]=positions[a+1];positions[b+2]=positions[a+2];
  }
  return {...model,size,positions,normals,triangles,lines:Uint32Array.from(l)};
}

function rotation(az,el) {
  const a=Math.cos(az),b=Math.sin(az),c=Math.cos(el),d=Math.sin(el);
  return [a,-b*d,b*c, b,a*d,-a*c, 0,c,d];
}
const project=(x,y,z,r,k)=>r[k]*x+r[k+3]*y+r[k+6]*z;
function projectedBounds(p,r) {
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity;
  for(let i=0;i<p.length;i+=3){
    const x=project(p[i],p[i+1],p[i+2],r,0), y=project(p[i],p[i+1],p[i+2],r,1);
    x0=Math.min(x0,x); y0=Math.min(y0,y); x1=Math.max(x1,x); y1=Math.max(y1,y);
  }
  return [(x1+x0)/2,(y1+y0)/2,x1-x0,y1-y0];
}

export class Renderer {
  constructor(canvas,thumb=false) {
    this.canvas=canvas;
    this.thumb=thumb;
    this.mode="edges";
    const gl=this.gl=canvas.getContext("webgl2",{antialias:true,alpha:true,preserveDrawingBuffer:true});
    if(!gl){this.ctx=canvas.getContext("2d");this.view();return;}
    const program=gl.createProgram();
    for (const [type,src] of [[gl.VERTEX_SHADER,vertex],[gl.FRAGMENT_SHADER,fragment]]) {
      const s=gl.createShader(type); gl.shaderSource(s,src); gl.compileShader(s);
      if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(s));
      gl.attachShader(program,s);
    }
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    this.uniform={};
    for(const n of ["fit","pan","rot","wire"]) this.uniform[n]=gl.getUniformLocation(program,n);
    this.buffers=[0,1,2,3].map(()=>gl.createBuffer());
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    this.view();
  }
  set(scene) {
    this.scene=scene;
    const gl=this.gl;
    if(gl&&scene) {
      [scene.positions,scene.normals,scene.triangles,scene.lines].forEach((data,i)=>{
        let type=i<2 ? gl.ARRAY_BUFFER:gl.ELEMENT_ARRAY_BUFFER;
        gl.bindBuffer(type,this.buffers[i]);
        gl.bufferData(type,data,gl.STATIC_DRAW);
        if(i<2){gl.vertexAttribPointer(i,3,gl.FLOAT,false,0,0);gl.enableVertexAttribArray(i);}
      });
    }
    this.view();
  }
  view(az=Math.PI/4,el=Math.asin(1/Math.sqrt(3))) {
    this.az=az; this.el=el; this.zoom=1; this.dx=0; this.dy=0;
    this.fit();
  }
  fit() {
    this.base=this.scene ? projectedBounds(this.scene.positions,rotation(this.az,this.el)):null;
    this.zoom=1; this.dx=0; this.dy=0;
    this.draw();
  }
  draw() {
    const canvas=this.canvas, m=this.scene, gl=this.gl;
    const ratio=Math.min(2,window.devicePixelRatio||1);
    if(!this.thumb){
      const w=Math.max(1,Math.round(canvas.clientWidth*ratio)),h=Math.max(1,Math.round(canvas.clientHeight*ratio));
      if(canvas.width!==w || canvas.height!==h){canvas.width=w;canvas.height=h;}
    }
    const w=canvas.width,h=canvas.height;
    if(gl){gl.viewport(0,0,w,h); gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);}
    else this.ctx.clearRect(0,0,w,h);
    if(!m) return;
    const r=rotation(this.az,this.el);
    const [ox,oy,sw,sh]=this.base;
    const k=Math.min(w/(sw||1),h/(sh||1))*.76*this.zoom;
    const cx=w/2-ox*k+this.dx*w,cy=h/2+oy*k+this.dy*h;
    const surface=m.triangles.length && (this.mode!=="wire" || !m.lines.length);
    const lines=m.lines.length && (this.mode!=="solid" || !surface);
    if(this.onTurn)this.onTurn(r);
    if(!gl){this.fallback(r,k,cx,cy,surface,lines);return;}
    const u=this.uniform;
    gl.uniformMatrix3fv(u.rot,false,r);
    gl.uniform2f(u.fit,2*k/w,2*k/h);gl.uniform2f(u.pan,cx*2/w-1,1-cy*2/h);
    if(surface){
      if(lines){
        gl.enable(gl.POLYGON_OFFSET_FILL);
        gl.polygonOffset(1.5,2);
      }
      gl.uniform1i(u.wire,0);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,this.buffers[2]);
      gl.drawElements(gl.TRIANGLES,m.triangles.length,gl.UNSIGNED_INT,0);
      if(lines)gl.disable(gl.POLYGON_OFFSET_FILL);
    }
    if(lines){
      gl.uniform1i(u.wire,surface?1:2);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,this.buffers[3]);
      gl.drawElements(gl.LINES,m.lines.length,gl.UNSIGNED_INT,0);
    }
    if(!surface&&!lines) {
      gl.uniform1i(u.wire,2);gl.drawArrays(gl.POINTS,0,m.positions.length/3);
    }
  }
  // Orthographic painter for machines without an accelerated WebGL2 context.
  fallback(r,k,cx,cy,surface,lines) {
    const {positions:p,triangles:t,lines:l,normals:n}=this.scene,ctx=this.ctx;
    const key=[0,3,6].map(i=>-.45*r[i]+.76*r[i+1]+.53*r[i+2]);
    const v=[];
    for(let i=0;i<p.length;i+=3){
      const f=j=>project(p[i],p[i+1],p[i+2],r,j);
      v.push([cx+f(0)*k,cy-f(1)*k,f(2)*k]);
    }
    const draw=[];
    if(surface) for(let i=0;i<t.length;i+=3){
      const a=v[t[i]],b=v[t[i+1]],c=v[t[i+2]];
      draw.push([(a[2]+b[2]+c[2])/3,a,b,c,i]);
    }
    if(lines)for(let i=0;i<l.length;i+=2){
      const a=v[l[i]],b=v[l[i+1]]; draw.push([(a[2]+b[2])/2+.1,a,b]);
    }
    draw.sort((a,b)=>a[0]-b[0]);
    for(const [,a,b,c,i] of draw){
      ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);
      if(c) {
        // The 2D painter has a single fill per triangle. Evaluate the same
        // vertex normals at its centroid, accounting for the inverted Y axis.
        const side=Math.sign((b[1]-a[1])*(c[0]-a[0])-(b[0]-a[0])*(c[1]-a[1]));
        const u=3*t[i],v=3*t[i+1],w=3*t[i+2];
        const x=n[u]+n[v]+n[w],y=n[u+1]+n[v+1]+n[w+1],z=n[u+2]+n[v+2]+n[w+2];
        const lit=(key[0]*x+key[1]*y+key[2]*z)*side/(Math.hypot(x,y,z)||1);
        ctx.lineTo(c[0],c[1]);ctx.closePath();
        ctx.strokeStyle=ctx.fillStyle="hsl(211 35% "+(47+Math.max(0,lit)*37)+"%)";
        ctx.fill();
      }else ctx.strokeStyle="#294970";
      ctx.stroke();
    }
  }
}
