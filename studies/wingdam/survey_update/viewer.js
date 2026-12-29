"use strict";
const $=s=>document.querySelector(s), $$=s=>Array.from(document.querySelectorAll(s));
const G=DATA.geometry, SEEDS=DATA.members, focus=[8,18], mm=DATA.sizes;
const calendarRun=()=>$("#surface").value==="chronological";
const canCompareBeds=()=>calendarRun()&&$("#method").value==="linear";
const profileRun=()=>canCompareBeds()?$("#bedShape").value==="profile":$("#surface").value==="relief";
const windowScene=(block=Math.floor((state.day-1)/35))=>calendarRun()?
  (profileRun()?["relief1938","relief","relief1940"]:["aligned1938","combined","aligned1940"])[block]:$("#surface").value;
const flow=block=>DATA.flow[windowScene(block)], peak=()=>Math.max(...[0,1,2].map(k=>flow(k)[19][1]));
const dpr=()=>Math.max(1,Math.min(3,window.devicePixelRatio||1));
const colors={ink:"#143937", teal:"#076d64", rust:"#a65332", pale:"#ccddd4", muted:"#506a64", gold:"#ffbd3b"};
const num=(v,d=1)=>v.toLocaleString("en-US",{minimumFractionDigits:d,maximumFractionDigits:d});
const zid=n=>String(n).padStart(2,"0"), word=n=>n===1?"parcel":"parcels";
const pct=(n,b)=>b?num(100*n/b)+"%":"—";
const methodNames={reach:"Reach average",cell:"2D cell shear",linear:"2D continuous shear"};
const state={day:105,size:-1,view:"replay",layer:"depth",metric:"number",zone:8,playing:0};
const mobile=()=>window.innerWidth<510;
function decode(raw,Type){
  const code=atob(raw),b=new Uint8Array(code.length);
  for(let i=0;i<code.length;i++)b[i]=code.charCodeAt(i);
  return new Type(b.buffer);
}
const loaded=[];
function asset(src){
  const image=new Image();
  loaded.push(new Promise((resolve,reject)=>{image.onload=resolve;image.onerror=reject}));
  image.src=src;return image;
}
function canvas(el){
  const box=el.getBoundingClientRect(),w=box.width,h=box.height,d=dpr();
  el.width=Math.round(w*d);el.height=Math.round(h*d);
  const c=el.getContext("2d");
  c.setTransform(d,0,0,d,0,0);c.lineJoin="round";c.lineCap="round";
  return {c,w,h};
}
function drawLine(c,points,color,size,dash=[]){
  if(!points.length)return;
  c.beginPath();
  for(let p of points)c.lineTo(p[0],p[1]);
  c.setLineDash(dash);c.strokeStyle=color;c.lineWidth=size;c.stroke();c.setLineDash([]);
}
function circle(c,x,y,r,fill,stroke,l=1){
  c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fillStyle=fill;c.fill();
  if(stroke){c.lineWidth=l;c.strokeStyle=stroke;c.stroke()}
}
function font(c,px,color,align="left",bold=false){
  c.font=(bold?650:500)+" "+px+"px -apple-system,BlinkMacSystemFont,'Segoe UI',Arial,sans-serif";
  c.textAlign=align;c.textBaseline="middle";c.fillStyle=color;
}
function pill(c,x,y,label,ink=colors.ink,fill="rgba(255,254,248,.94)",align="center",size=12) {
  c.save();font(c,size,ink,"center",true);
  let w=c.measureText(label).width+15;
  x=align==="right"?x-w/2:align==="left"?x+w/2:x;
  c.fillStyle=fill;c.beginPath();c.roundRect(x-w/2,y-11,w,22,5);c.fill();
  c.fillStyle=ink;c.fillText(label,x,y+.4);c.restore();
}
function distanceBar(c,w,h,pixels){
  const length=pixels<.3?250:pixels<.9?100:pixels<1.75?25:50;
  let x=14,y=h-15,r=pixels*length;
  c.save();c.fillStyle="rgba(255,254,248,.87)";
  c.beginPath();c.roundRect(x-6,y-20,r+12,28,5);c.fill();
  drawLine(c,[[x,y-4],[x,y],[x+r,y],[x+r,y-4]],colors.ink,1.6);
  font(c,11,colors.ink,"center",true);c.fillText(length+" m",x+r/2,y-11);
  c.restore();
}
function north(c,w){
  c.save();c.translate(w-20,16);
  font(c,12,colors.ink,"center",true);c.fillText("N",0,0);
  c.beginPath();c.moveTo(0,8);c.lineTo(-5.5,25);c.lineTo(0,22);c.lineTo(5.5,25);c.closePath();
  c.fillStyle=colors.ink;c.fill();c.restore();
}
const images={}, counts={}, maps={};
const motion=DATA.motion,back=asset(motion.bg);
for(const [key,raw] of Object.entries(DATA.counts))counts[key]=decode(raw,Uint16Array);
for(const z of focus){
  const a=G.zones[z]; images[z]=asset(a.image);
  for(const f of Object.values(a.flow)){
    f.xy=decode(f.xy,Int16Array);f.h=decode(f.h,Uint16Array);f.t=decode(f.t,Uint16Array);
  }
  for(const key of Object.keys(a.population)){
    const data=decode(a.population[key],Int16Array),p=[];
    for(let i=0;i<data.length;i+=13)p.push(data.subarray(i,i+13));
    a.population[key]=p;
  }
  const el=document.createElement("article");el.className="panel";el.id="zone"+z;
  const km=n=>num(G.length*n/20000,2);
  el.innerHTML='<div class="maphead"><div class="mapname"><span class="square"></span><div><b>Zone '+zid(z)+'</b><small>'+km(z-1)+'–'+km(z)+' km</small></div></div><div class="mapstat"></div></div>'+
    '<div class="mapframe"><canvas class="map" tabindex="0" aria-label="Zone '+zid(z)+' grain map. Select a point or use the arrow keys to inspect a grain."></canvas></div>'+
    '<div class="mapnote" aria-live="polite"></div>'+
    '<table class="halfstats" aria-label="Counts pooled over 16 releases, zone '+zid(z)+'"><thead><tr><th>Half · 16 runs</th><th>Held / day 2</th><th>Stayed</th><th>Share</th></tr></thead><tbody></tbody></table>';
  $("#maps").appendChild(el);
  maps[z]={canvas:el.querySelector(".map"),note:el.querySelector(".mapnote"),stat:el.querySelector(".mapstat"),selected:null,index:-1};
}
function key(){
  if(canCompareBeds()){
    const coarse=$("#bedContact").value==="combined";
    const contact=coarse&&$("#gate").value!=="100"?$("#gate").value:$("#bedContact").value;
    const sample=$("#bedShape").value+"_"+contact;
    if(sample!=="terrain_combined")return sample+"_linear";
  }
  return $("#surface").value+"_"+$("#method").value;
}
const qindex=()=>G.q[windowScene()].indexOf(flow()[(state.day-1)%35][1]);
function number(zone,day=state.day){
  let n=0;
  for(let s=0;s<5;s++)if(state.size===-1||s===state.size)n+=counts[key()][((zone-1)*5+s)*104+day-2];
  return n;
}
function pressed(group,active){
  for(let b of $$(group+" button"))b.setAttribute("aria-pressed",b===active?"true":"false");
}
function chooseSize(s,b){
  state.size=s;pressed("#sizes",b);render(true);
}
for(let [i,text] of ["All",...mm.map(n=>n+" mm")].entries()){
  const b=document.createElement("button");b.textContent=text;b.setAttribute("aria-pressed",i?"false":"true");
  b.onclick=()=>chooseSize(i-1,b);$("#sizes").appendChild(b);
}
const waterColors={
  depth:["#c0e6dd","#91d1d1","#68b7c1","#469bac","#33849f","#236b8a","#1a5672","#103d57"],
  shear:["#d8edf3","#adc8d8","#718eb5","#536798","#715b8a","#9b4e70","#a73249","#771d36"]
};
function background(z,ctx,w,h,s){
  let a=G.zones[z],f=a.flow[windowScene()];
  ctx.drawImage(images[z],0,0,w,h);
  const project=([x,y])=>[(x-a.bounds[0])*s,h-(y-a.bounds[1])*s];
  if(state.layer!=="bare"){
    let xy=f.xy,dep=f.h,tau=f.t,offset=qindex()*f.n;
    const colors=waterColors[state.layer];
    ctx.save();ctx.lineWidth=.8;ctx.globalAlpha=.94;
    for(let j=0;j<f.n;j++){
      let r=offset+j;
      if(!dep[r])continue;
      let index=state.layer==="depth"?Math.floor(dep[r]/125):Math.floor(tau[r]/125);
      ctx.fillStyle=colors[Math.min(7,index)];ctx.strokeStyle=ctx.fillStyle;
      let k=6*j;ctx.beginPath();
      for(let v=k;v<k+6;v+=2)ctx.lineTo(xy[v]*s/100,h-xy[v+1]*s/100);
      ctx.closePath();ctx.fill();ctx.stroke();
    }
    ctx.restore();
  }else{
    drawLine(ctx,G.route.map(project),"#326673",2.5,[5,5]);
  }
  const path=a.line.map(project);
  for(const index of [0,path.length-1]){
    let [x,y]=path[index],[x2,y2]=path[index===0?1:index-1];
    const len=Math.hypot(x2-x,y2-y),dx=(y2-y)/len,dy=-(x2-x)/len;
    let side=index===0?-1:1;
    let endpoints=[-15,15].map(t=>[x+dx*s*t,y+dy*s*t]);
    drawLine(ctx,endpoints,"rgba(20,52,52,.83)",1.5,[4,3]);
    const posX=x+(index===0?1:-1)*s*27;
    const posY=Math.max(14,Math.min(h-15,y+(z===8?-side:side)*8));
    pill(ctx,posX,posY,index===0?"In":"Out",colors.ink,"rgba(255,254,247,.89)","center",11);
  }
}
function annotations(z,ctx,w,h,s){
  const a=G.zones[z],project=([x,y])=>[(x-a.bounds[0])*s,h-(y-a.bounds[1])*s];
  if($("#showSurvey").checked){
    for(let [x0,y0,x1,y1] of a.photos){
      let line=[project([x0,y0]),project([x1,y1])];
      drawLine(ctx,line,"rgba(35,85,95,.67)",3);drawLine(ctx,line,"#fff",1.4);
    }
    if(z===18){
      const b=G.seismic, f=project(b[0]),l=project(b.at(-1)),v=[l[0]-f[0],l[1]-f[1]];
      let points=[f.map((t,i)=>t-.42*v[i]),l.map((t,i)=>t+.42*v[i])];
      drawLine(ctx,points,"rgba(255,251,249,.8)",3.4);
      drawLine(ctx,points,"#902764",1.9,[5,4]);
      pill(ctx,points[0][0]+8,points[0][1]+5,"SL15-5","#80255c","rgba(255,254,248,.95)","left",11);
    }
  }
}
// Keep the full-precision assignment from the solver. Grains near a bend can project
// onto the other side of the illustrative cross-section in map coordinates.
function halfCounts(z,day=state.day){
  const bins=[{start:0,held:0},{start:0,held:0}];
  for(const p of G.zones[z].population[key()]){
    if(state.size>=0 && p[4]!==state.size)continue;
    const b=bins[p[12]];
    b.start++;
    if(p[5]>=day)b.held++;
  }
  return bins;
}
function halves(z,c,h,s){
  const table=$("#zone"+z+" .halfstats"),a=G.zones[z];
  table.hidden=!$("#showHalves").checked;
  if(table.hidden)return;
  const total=number(z);
  table.tBodies[0].innerHTML=halfCounts(z).map(({start,held},i)=>
    "<tr><td>"+(i?"Downstream":"Upstream")+"</td><td>"+num(held,0)+" / "+num(start,0)+"</td><td>"+pct(held,start)+"</td><td>"+pct(held,total)+"</td></tr>"
  ).join("");
  const line=a.divider.map(([x,y])=>[(x-a.bounds[0])*s,h-(y-a.bounds[1])*s]);
  drawLine(c,line,"rgba(255,255,251,.85)",3);
  drawLine(c,line,colors.ink,1.5,[3,3]);
  pill(c,line[1][0],Math.max(15,line[1][1]),"½",colors.ink,"rgba(255,254,248,.94)","center",13);
}
const showHistory=()=>state.day===105&&key()==="chronological_linear";
function commonToAll(z) {
  return G.zones[z].population.chronological_linear.filter(p=>p[11]===5&&(state.size===-1||p[4]===state.size)).length;
}
function selectedNote(z) {
  const m=maps[z], p=m.selected;
  let n=number(z),initial=number(z,2);
  if(!p){
    if(!$("#showGrains").checked){m.note.innerHTML="<span>Particle layer hidden · "+(state.layer==="bare"?"2024 surface and model centreline":state.layer==="depth"?"Model water depth in metres":"Total model bed shear in pascals")+".</span>";return}
    let rank=n?1+Array.from({length:20},(_,i)=>number(i+1)).filter(v=>v>n).length:0;
    m.note.innerHTML=initial?'<span>'+(rank?'<b>Rank '+rank+' of 20</b> &nbsp;·&nbsp; ':'')+(showHistory()?commonToAll(z).toLocaleString("en-US")+" of "+initial.toLocaleString("en-US")+" stayed in all five histories · "+pct(commonToAll(z),initial):n.toLocaleString("en-US")+" held across 16 runs. Select a dot for its history.")+"</span>":
      '<span>No '+(state.size>=0?mm[state.size]+' mm ':'')+'parcel had moved and stopped here by day 2.</span>';
    return;
  }
  const i=[2,35,70,105].indexOf(state.day);
  const status=state.day<=p[5]?("Held through day "+state.day+(i>=0?" · "+p[i+7]+" mm cover":"")):"First restart on day "+(p[5]+1);
  m.note.innerHTML="<span><b>"+mm[p[4]]+" mm</b> · ID "+p[1]+" · Seed "+(p[0]+42026)+" · "+num(p[6]/10,0)+" m · "+status+(showHistory()?" · Held in "+p[11]+"/5 histories":"")+"</span>";
}
function map(z,reset=false){
  let m=maps[z],a=G.zones[z];const {c,w,h}=canvas(m.canvas), s=w/(a.bounds[2]-a.bounds[0]);
  m.scale=s;m.height=h;
  if(reset){m.selected=null;m.index=-1}
  const n=number(z),den=number(z,2);
  m.stat.innerHTML='<b>'+num(n/SEEDS)+'</b> <span>of '+num(den/SEEDS)+' held</span><span class="percent">'+pct(n,den)+'</span>';
  background(z,c,w,h,s);
  m.visible=[];
  const plot=p=>[p[2]*s/100,h-p[3]*s/100];
  for(const live of ($("#showGrains").checked?[false,true]:[])){
    if(!live&&!$("#showLost").checked)continue;
    const r=live?Math.min(3.25,1.1+.62*s):Math.min(2.45,.8+.6*s);
    for(let p of a.population[key()]){
      if((p[5]>=state.day)!==live||state.size>=0&&p[4]!==state.size)continue;
      const [x,y]=plot(p);
      if(live&&showHistory()&&p[11]!==5)circle(c,x,y,r+0.36,"#dc97c9","#632946",.9);
      else circle(c,x,y,r,live?"rgba(255,194,56,.93)":"rgba(227,236,237,.68)",live?"#67451b":"#658493",live?.72:.58);
      m.visible.push(p);
    }
  }
  halves(z,c,h,s);
  annotations(z,c,w,h,s);
  if($("#showSurvey").checked&&z===8){
    const [id,x,y]=G.gravel.find(r=>r[0]===59503),px=(x-a.bounds[0])*s,py=h-(y-a.bounds[1])*s;
    drawLine(c,[[px,py],[px+28,py-14],[px+37,py-14]],"#86351c",1.6);
    c.save();c.translate(px,py);c.rotate(Math.PI/4);c.fillStyle="#b34222";c.fillRect(-5,-5,10,10);
    c.lineWidth=1.5;c.strokeStyle="#fff";c.strokeRect(-5,-5,10,10);c.restore();
    pill(c,px+37,py-14,"Bar "+id,"#902e17","rgba(255,254,248,.94)","left",11);
  }
  if(m.selected&&!m.visible.includes(m.selected))m.selected=null;
  if(m.selected){
    const [x,y]=plot(m.selected);
    circle(c,x,y,7,"#ffffff40","#fff",4);circle(c,x,y,7,"#ffffff00",colors.ink,1.7);
  }
  distanceBar(c,w,h,s);north(c,w);
  selectedNote(z);
}
for(const z of focus){
  let m=maps[z];
  m.canvas.onclick=e=>{
    const box=m.canvas.getBoundingClientRect(),x=e.clientX-box.left,y=e.clientY-box.top;
    let min=15;m.selected=null;
    for(const p of m.visible){
      const dist=Math.hypot(p[2]*m.scale/100-x,m.height-p[3]*m.scale/100-y);
      if(dist<=min){min=dist;m.selected=p}
    }
    m.index=m.visible.indexOf(m.selected);map(z);
  };
  m.canvas.onkeydown=e=>{
    if(e.key==="Escape"){m.selected=null;map(z);return}
    if(!["ArrowLeft","ArrowRight"].includes(e.key)||!m.visible.length)return;
    e.preventDefault();m.index=(m.visible.indexOf(m.selected)+(e.key==="ArrowLeft"?-1:1)+m.visible.length)%m.visible.length;
    m.selected=m.visible[m.index];map(z);
  };
}


function hydrograph(){
  const {c,w,h}=canvas($("#hydrograph")),x=d=>7+(d-2)/103*(w-14);
  const y=q=>h-4-q/peak()*(h-11);
  for(let k=0;k<3;k++){
    const line=flow(k).map(([,q],i)=>[x(i+1+35*k),y(q)]);
    const col=k===Math.floor((state.day-1)/35)?"#217776":"#93a9a3";
    c.beginPath();c.moveTo(line[0][0],h);
    for(const p of line)c.lineTo(...p);
    c.lineTo(line.at(-1)[0],h);c.closePath();
    c.fillStyle=k===Math.floor((state.day-1)/35)?"#c7e6e0":"#ebefed";c.fill();
    drawLine(c,line,col,1.8);
    if(k)drawLine(c,[[x(35*k+.5),0],[x(35*k+.5),h]],"#99b7ab",.8,[3,4]);
    const peakX=x(k*35+20);
    if(!mobile())pill(c,peakX+31,11,String(flow(k)[19][1]),col,"rgba(255,254,248,.9)","center",11);
    flow(k).forEach((v,i)=>{if(v[2]&&!mobile())circle(c,...line[i],1.85,"#fff",col,1)});
  }
  const d=state.day,xx=x(d),q=flow()[(d-1)%35][1];
  drawLine(c,[[xx,0],[xx,h]],"#9c552d",1.7);circle(c,xx,y(q),4.3,colors.gold,"#7d4e14",1.4);
}
function rankNote(){
  const z=state.zone,n=number(z),den=number(z,2),rank=1+Array.from({length:20},(_,i)=>number(i+1)).filter(v=>v>n).length;
  $("#rankNote").innerHTML='<b>Zone '+zid(z)+'</b> &nbsp;·&nbsp; '+(den?num(n/SEEDS)+" of "+num(den/SEEDS)+" held per run · "+pct(n,den)+" retained"+(n?" · Rank "+rank+" by count":""):"No eligible parcel on day 2.");
}
function bars(){
  const el=$("#rankBars"),{c,w,h}=canvas(el),ratio=state.metric==="ratio";
  const start=Array.from({length:20},(_,i)=>number(i+1,2)),end=start.map((n,i)=>number(i+1));
  const vals=start.map((v,i)=>ratio?(v?100*end[i]/v:0):end[i]/SEEDS);
  const max=ratio?100:Math.max(1,Math.ceil(Math.max(...start)/SEEDS/10)*10);
  const left=mobile()?31:48,step=(w-left-5)/20,X=z=>left+step*(z-.5),base=h-31;
  const y=n=>base-(base-15)*n/max;
  for(let i=0;i<=4;i++){
    const val=max*i/4;
    drawLine(c,[[left,y(val)],[w-5,y(val)]],"#dfe6df",1);
    font(c,mobile()?10:12,colors.muted,"right");c.fillText(num(val,Number.isInteger(val)?0:1)+(ratio?"%":""),left-6,y(val));
  }
  for(let z=1;z<=20;z++){
    const k=z-1,x=X(z),n=vals[k],col=z===18?colors.rust:z===8?colors.teal:"#708d86";
    const width=Math.max(3,step*.64),top=y(ratio?100:start[k]/SEEDS);
    if(z===state.zone){
      c.fillStyle="#16726712";c.fillRect(x-step*.46,4,step*.92,h-7);
    }
    if(start[k]){
      c.fillStyle="#dde6de";c.fillRect(x-width/2,top,width,base-top);
      c.fillStyle=col;c.fillRect(x-width/2,y(n),width,base-y(n));
      if((focus.includes(z)||z===state.zone)&&!mobile()){
        font(c,12,col,"center",true);c.fillText(num(n)+(ratio?"%":""),x,y(n)-8);
      }
    }else{
      font(c,11,colors.muted,"center");c.fillText("—",x,base-9);
    }
    font(c,mobile()?10:13,focus.includes(z)?col:colors.ink,"center",focus.includes(z)||z===state.zone);
    if(!mobile()||z%2===0||z===1||z===state.zone)c.fillText(zid(z),x,base+16);
    if(z===state.zone)drawLine(c,[[x-width/2,h-4],[x+width/2,h-4]],col,2.5);
  }
  el._zone=x=>Math.min(20,Math.max(1,Math.floor((x-left)/step)+1));rankNote();
  $("#rankInfo").textContent=(ratio?"Percentage of each zone’s day-2 group still held. ":"Pale bars show the day-2 starting counts. ")+"Each zone spans 144 m. Select a bar to inspect it.";
}
$("#rankBars").onpointermove=$("#rankBars").onclick=e=>{
  const el=e.target,z=el._zone(e.clientX-el.getBoundingClientRect().left);
  if(state.zone!==z){state.zone=z;bars()}
};
$("#rankBars").onkeydown=e=>{
  if(!["ArrowLeft","ArrowRight"].includes(e.key))return;
  e.preventDefault();state.zone=(state.zone+(e.key==="ArrowLeft"?18:20))%20+1;bars();
};
function render(reset=false){
  if(state.view!=="replay")return;
  $("#crossControls").hidden=!canCompareBeds();
  $("#gateControl").hidden=$("#bedContact").value!=="combined";
  if(canCompareBeds())$("#sedimentNote").textContent={
    combined:$("#gate").value==="100"?"Pebbles and cobbles control entry and scour. Pore access is unmeasured.":$("#gate").value==="0"?"No pore entry. Surface stops and later burial are still possible.":"The assumed chance of entering a pore is "+$("#gate").value+"% of the coarse gravel calculation. Scour is unchanged.",
    fines:"A landing on finer material blocks entry. Pebbles and cobbles still set the depth of scour.",
    mobile:"Finer sediment blocks entry and lowers the grain size used to estimate the depth of scour."
  }[$("#bedContact").value];
  let d=state.day,block=Math.floor((d-1)/35),[date,q,flag]=flow()[(d-1)%35];
  $("#day").value=d;
  $("#stamp").innerHTML="Day "+d+' <span>/ 105</span>';
  $("#period").textContent=calendarRun()?"Window "+(block+1)+" · "+date.slice(0,4):["Gauge series","First replay","Second replay"][block];
  $("#date").textContent=date+(flag?" · Est.":"")+(block&&!calendarRun()?" · repeated":"");
  $("#discharge").innerHTML=q+' <small>m³/s</small>';
  $$(".labels button").forEach((b,i)=>{b.classList.toggle("current",i===block); b.textContent=(calendarRun()?String(1938+i):["Recorded","Replay 1","Replay 2"][i])+" · "+35*(i+1)});
  $("#halfGuide").hidden=!$("#showHalves").checked;
  $("#keyHeld").hidden=!$("#showGrains").checked;
  $("#keyFewer").hidden=!showHistory()||$("#keyHeld").hidden;
  $("#holdLabel").textContent=showHistory()?"Stayed in all five histories":"Stayed put";
  $("#showLost").disabled=!$("#showGrains").checked;
  $("#keyLost").hidden=!$("#showLost").checked||!$("#showGrains").checked;
  for(let el of $$(".key .obs"))el.hidden=!$("#showSurvey").checked;
  $("#keyDepth").hidden=state.layer==="bare";
  if(state.layer!=="bare"){
    $(".swatch").style.background="linear-gradient(90deg,"+waterColors[state.layer].join(",")+")";
    $("#scaleText").textContent=state.layer==="depth"?"0 to ≥0.875 m":"0 to ≥87.5 Pa";
  }
  $("#guide").innerHTML=(calendarRun()?"<b>Three different years.</b> Gaps are skipped with the same bed and particles held in place. ":"")+"<b>Day-2 stops</b> · Dots stay at their original positions. Each restart ends continuous residence, even if the grain returns. Means cover 16 runs. "+
    ($("#method").value==="reach"?"Dots on the centreline represent reach averages. ":"Overlapping dots can hide individual grains. ")+
    (profileRun()?"This test assumes up to 0.30 m of missing depth. ":"Topographic LiDAR cannot confirm underwater depths. ")+
    "The grain paths tab shows simulated motion for 1939.";
  if(showHistory())$("#guide").innerHTML="<b>Shared release in 1938.</b> Headline counts use 1938 → 1939 → 1940. Gold marks parcels held through this order, the reverse order of the last two windows and three tests that repeat one year after 1938. The model skips the gaps with the bed frozen. Select a dot to see its record.";
  hydrograph();for(const z of focus)map(z,reset);bars();
}
function pause(){
  clearInterval(state.playing);state.playing=0;
  $("#play").innerHTML='<span>▶</span> Play';
}
function jump(d){pause();state.day=d;render()}
$("#day").oninput=e=>jump(+e.target.value);
$("#hydrograph").onclick=e=>{
  const r=e.target.getBoundingClientRect();jump(Math.max(2,Math.min(105,Math.round((e.clientX-r.left-7)/(r.width-14)*103)+2)));
};
$$(".labels button").forEach(b=>b.onclick=()=>jump(+b.dataset.day));
$("#play").onclick=()=>{
  if(state.playing){pause();return}
  if(state.day===105){state.day=2;render()}
  $("#play").innerHTML='<span>Ⅱ</span> Pause';
  state.playing=setInterval(()=>{
    if(state.day<105){state.day++;render()}
    if(state.day===105)pause();
  },245);
};
for(const selector of ["#surface","#method","#bedShape","#bedContact","#gate"])$(selector).onchange=()=>render(true);
for(const selector of ["#showSurvey","#showLost","#showGrains","#showHalves"])$(selector).onchange=()=>render();
for(const [group,property] of [["#layers","layer"],["#metric","metric"]]){
  for(const b of $$(group+" button"))b.onclick=()=>{pressed(group,b);state[property]=b.dataset[property];render()};
}


// Play the measured durations of the exported mesh segments, skipping the gaps.
let journey={track:null,now:0,frame:0,previous:0};
const extent=motion.bounds;
const pathD=extent[2]-extent[0],pathH=extent[3]-extent[1];
let channel=G.route.map(p=>[p[0]-extent[0],p[1]-extent[1]]);
const endNames=["Awaiting release","Suspended","Bedload","Deposited","In cover or gravel","Exited the study"];
const ordered=motion.tracks.sort((a,b)=>a.mm-b.mm||a.id-b.id);
for(const a of ordered){
  let xy=decode(a.xy,Float32Array),time=decode(a.time,Float64Array);
  a.mode=decode(a.mode,Uint8Array);a.time=time;
  a.points=[[xy[0],xy[1]]];a.cumul=[0];a.dist=[0];
  for(let i=0;i<a.mode.length;i++){
    const p=4*i,j=2*i;
    a.cumul.push(a.cumul[i]+time[j+1]-time[j]);
    a.dist.push(a.dist[i]+Math.hypot(xy[p+2]-xy[p],xy[p+3]-xy[p+1]));
    a.points.push([xy[p+2],xy[p+3]]);
  }
  a.total=a.cumul.at(-1);
  $("#pathSelect").add(new Option(a.mm+" mm · ID "+a.id+" · "+(a.state===5?"exited":"retained"),a.id));
}
function locationAt(a,now){
  let i=0,right=a.mode.length;
  while(right-i>1){
    const m=Math.floor((i+right)/2);if(a.cumul[m]<=now)i=m;else right=m;
  }
  let t=(now-a.cumul[i])/(a.cumul[i+1]-a.cumul[i]);
  let mix=(p,q)=>p+t*(q-p),point=a.points[i].map((v,k)=>mix(v,a.points[i+1][k]));
  return {point,sec:mix(a.time[i*2],a.time[i*2+1]),dist:mix(a.dist[i],a.dist[i+1]),i};
}
function pathMap(a,loc,overview){
  let {c,w,h}=canvas($(overview?"#overview":"#closeup"));
  const [x,y]=loc.point,scale=overview?Math.min(w/pathD,h/pathH):Math.max(w/314,h/203);
  const clamp=(p,r,l)=>Math.max(r,Math.min(l-r,p));
  let cx=overview?pathD/2:clamp(x,w/(2*scale),pathD);
  let cy=overview?pathH/2:clamp(y,h/(2*scale),pathH);
  const proj=p=>[w/2+(p[0]-cx)*scale,h/2-(p[1]-cy)*scale];
  const corner=proj([0,pathH]);
  c.fillStyle="#e5eadf";c.fillRect(0,0,w,h);
  c.drawImage(back,...corner,pathD*scale,pathH*scale);
  drawLine(c,channel.map(proj),"rgba(249,253,249,.84)",overview?4:7);
  drawLine(c,channel.map(proj),"#186884",overview?2.4:4.3);
  if(overview){
    for(const z of focus){
      const s=G.zones[z].line.map(p=>proj([p[0]-extent[0],p[1]-extent[1]]));
      const [xx,yy]=s[Math.floor(s.length/2)];
      drawLine(c,s,z===8?colors.teal:colors.rust,6);
      pill(c,xx+(z===8?42:46),yy-13,"Zone "+zid(z),z===8?colors.teal:colors.rust);
    }
  }
  let done=a.points.slice(0,loc.i+1).map(proj);done.push(proj(loc.point));
  drawLine(c,done,"#674314",overview?3.7:5.7);drawLine(c,done,colors.gold,overview?2.1:3.4);
  const [xx,yy]=proj(loc.point);
  circle(c,xx,yy,overview?9:13,"#ffb42859","rgba(255,255,255,.8)",1.5);
  circle(c,xx,yy,overview?5:7,colors.gold,"#432a0d",2);
  north(c,w);distanceBar(c,w,h,scale);
}
function updatePosition(){
  const a=journey.track,now=journey.now;
  if(!a||state.view!=="paths")return;
  const loc=locationAt(a,now),day=1+Math.floor(loc.sec/86400);
  const timestamp=new Date(Math.floor(loc.sec)*1000).toISOString().slice(11,19);
  $("#travelTime").textContent="Day "+day+" · "+timestamp;
  $("#travelRead").textContent=num(loc.dist,0)+" / "+num(a.distance,0)+" m · "+num(now/60)+" min moving";
  $("#progress").value=Math.round(10000*now/a.total);
  $("#trackTitle").textContent=now>=a.total?"End of movement":endNames[a.mode[loc.i]];
  $("#trackLabel").textContent=DATA.flow.combined[(day-1)%35][1]+" m³/s";
  $("#pathMeta").innerHTML="<b>"+a.mm+" mm · ID "+a.id+"</b> &nbsp;·&nbsp; First moved on day "+(1+Math.floor(a.time[0]/86400))+
    ". Last moved on day "+(1+Math.floor(a.time.at(-1)/86400))+". Day 105 status · "+endNames[a.state].toLowerCase()+".";
  pathMap(a,loc,true);pathMap(a,loc,false);
}
function stopPath(){
  cancelAnimationFrame(journey.frame);journey.frame=0;
  journey.previous=0;$("#action").innerHTML="<span>▶</span> Follow";
}
function changePath(){
  stopPath();journey.track=ordered.find(a=>a.id===+$("#pathSelect").value);journey.now=0;updatePosition();
}
function advance(time){
  const a=journey.track;
  if(journey.previous)journey.now=Math.min(a.total,journey.now+(time-journey.previous)*.001*Number($("#rate").value));
  journey.previous=time;updatePosition();
  if(journey.now>=a.total){stopPath();return}
  journey.frame=requestAnimationFrame(advance);
}
$("#action").onclick=()=>{
  if(journey.frame){stopPath();return}
  if(journey.now>=journey.track.total)journey.now=0;
  $("#action").innerHTML="<span>Ⅱ</span> Pause";journey.frame=requestAnimationFrame(advance);
};
$("#rewind").onclick=changePath;
$("#pathSelect").onchange=changePath;
$("#pathSelect").value="15";
$("#progress").oninput=e=>{stopPath();journey.now=journey.track.total*(+e.target.value/10000);updatePosition()};
document.addEventListener("visibilitychange",()=>{if(document.hidden){pause();stopPath()}});


const explanations=[
 ["Survey update","2024 LiDAR heights are averaged over each triangle by area. Local gravel contacts are sampled from pebble and cobble fractions. The 1995 field card and six 2021 descriptions supply the proportions. Within each group, grain sizes are assumed equally likely per logarithmic interval. No open rock slot is assumed."],
 ["Earlier model and terrain swaps","The earlier model used heights at cell centres and one representative host size per reach. The old bed-lowering test removes up to 0.30 m near the channel centre. Coarse and fine meshes sample at their centres and have 22,811 and 88,910 triangles. The primary mesh has 45,018."],
 ["Short stops","With one stress value per triangle, 230 uncovered parcels in Zone 08 and 60 in Zone 18 stopped by day 2 of the 1939 reference. Most were close to cell edges. All restarted on day 3, so the temporary stops affect the starting fraction. The continuous-shear result avoids those short pauses in these zones."],
 ["Historical shapes","G and I are historical geological drawings. We symmetrize each trace and scale the depth to a 1995 upstream riffle estimate. No modern sounding confirms the 0.30 m correction. This changes local flow directions as well as shear."],
 ["Gravel descriptions","The 2021-only versions vary the lower pebble limit or replace contact draws by one characteristic size. The alternatives test placement of the historical field card, geographic versus projected sample positions and omission of bar 59503. The last test cannot validate the rest of the bed."],
 ["Pores and scour","The open case permits entry into every geometrically accessible gap. Other cases block entry at mobile gravel, at fine material or everywhere. Scour and refill can bury parcels even if pore entry is disabled. The mobile case also reduces the size used for scour. Fixed susceptibility means no new local scour draw between repeats."],
 ["Temperature","The reference water viscosity is 10⁻⁶ m²/s. The 1995 and 2005 spot values and a 2018 downstream logger record test particle settling under cooler conditions. These measurements are from different dates and locations than the flow record."],
 ["Source and year","The reach-only distributed test spreads releases along the channel. The 35-day years align the highest available daily flows on day 20. The shorter 1938 control starts on 18 May and runs for 28 days. Each starts with different discharges, so year effects include the initial transport conditions."]
];
for(const [title,note] of explanations){
  const el=document.createElement("p");el.innerHTML="<strong>"+title+".</strong> "+note;$("#modelNotes").appendChild(el);
}
function scenarios(){
  const day=+$("#compareWindow").value,method=$("#scenarioMethod").value;
  const order=["combined","original","relief","aligned1938","aligned1940","spring","relief_spring","early","early_original"];
  const index=k=>order.includes(k)?order.indexOf(k):99;
  let cases=DATA.checks.filter(a=>a.method===method&&a.values[day]).sort((a,b)=>index(a.key)-index(b.key));
  let table=$("#caseTable tbody");table.replaceChildren();
  let rev=[],tied=0;
  for(const rec of cases){
    let tr=table.insertRow(),main=rec.key==="combined",row=rec.values[day],a=row[7][0],b=row[17][0];
    if(main)tr.className="ref";
    tr.setAttribute("aria-label",rec.title);
    tr.insertCell().textContent=(main?"Survey update":rec.title)+((day===28&&rec.year===1939)?" · 1939":"");
    for(const zone of focus){
      let [n,start,rank,low,high]=row[zone-1],held=tr.insertCell();
      held.textContent=num(n)+" / "+num(start);held.title="Held in one run · "+low+"–"+high;
      tr.insertCell().textContent=pct(n,start);
      tr.insertCell().textContent=rank?String(rank):"—";
    }
    let winner=tr.insertCell();
    if(a===b){winner.textContent="Tie";tied++}
    else{
      winner.className="focus "+(a>b?"positive":"negative");
      winner.textContent=a>b?"08":"18";
      if(a<b)rev.push(rec);
    }
  }
  $("#insight").innerHTML="<b>"+methodNames[method]+" · day "+day+"</b> &nbsp; "+
    cases.length+" comparisons. Zone 08 held more in "+(cases.length-rev.length-tied)+
    ", Zone 18 in "+rev.length+"."+(tied?" Ties · "+tied+".":"")+
    " These are sensitivity tests with shared inputs. Their frequency has no probability interpretation.";
  $("#tableNote").textContent="Mean held counts per 5,000 parcels across 16 runs. Start is the moving-then-stopped cohort at day 2. Percentages pool the 16 runs. Rank compares counts across 20 zones, with ties sharing the best rank. Hover over a count for its range across seeds. Identical values after rounding may hide small differences.";
}
for(const s of ["#scenarioMethod","#compareWindow"])$(s).onchange=scenarios;
function arrival(){
  if(!DATA.arrival?.length)return;
  $("#arrivalTest").hidden=false;
  let end="d"+$("#arrivalEnd").value,body=$("#arrivalTable tbody");
  body.replaceChildren();
  for(const bed of ["area","relief"])for(const key of ["control","site2","site3"]){
    const row=body.insertRow();
    row.insertCell().textContent=bed==="area"?"LiDAR":"Profile test";
    row.insertCell().textContent={control:"7.99 then 11.00",site2:"3.95  ·  9.5 °C",site3:"4.70  ·  11 °C"}[key];
    for(const z of focus){
      const x=DATA.arrival.find(d=>d.surface===bed&&d.start===key&&d.zone===z);
      const c=row.insertCell();
      c.className="focus "+(z===8?"positive":"negative");
      c.textContent=num(x[end],2)+" / "+num(x.d2,2);
      row.insertCell().textContent=pct(x[end],x.d2);
    }
  }
}
$("#arrivalEnd").onchange=arrival;
arrival();
const descriptions={Scales:["Location sensitivity","Both zones at 5 and 10 metre scales across twelve models with some access to gravel"],Access:["Gravel access","How limits on entry into gravel affect retention and exit under two channel shapes"],Quarters:["Along the creek","Comparison of the upstream and downstream parts of each zone under six bed treatments"],Cover:["Cover needed","Survival over two later windows as a function of modelled initial cover at the same positions"],Banks:["1996 banks","High-water span statistics at 24 sections and the sensitivity of particle comparisons to map positioning"],Beds:["Channel and gravel","Shared locations under six combinations of channel surface and gravel access in the 1938 to 1940 test"],Histories:["Five histories","Common survivors with identical parcel IDs after five different flow sequences"],Evidence:["Field sites","Gravel descriptions and distances from nearby fracture stations and drill collars"],Agreement:["Spatial overlap","Locations of simulated accumulation under the tested water flows and terrain"],Release:["Release timing","How the starting water conditions change later delivery and persistence"],gauging:["1987 field visit","The upstream and downstream measurements and their approximate map positions"],boundary:["Flood boundary","Wider domain test around a side channel and the two target zones"],Grains:["Grain sizes","Arrival, retention and access to gravel openings by gold size"],Water:["Water widths","Published images and simulated spans at low discharge"],Events:["Flow years","Three flow windows with seasonal peaks on day 20"],gravel:["Gravel","Stream sample stations and surface classes"],rock:["Fractures","Positions of geological structures relative to the creek"],Crossing:["Channel","Historical profiles, water widths and the seismic interpretation"],Comparison:["Persistence","Comparison of simulated retention in both zones"]};
function exhibit(name,b){
  pressed("#plates",b);$("#evidencePlate").src=DATA.evidence[name];
  $("#evidencePlate").alt=descriptions[name][1];
}
for(const name of Object.keys(DATA.evidence)){
  let b=document.createElement("button");b.dataset.plate=name;b.textContent=descriptions[name][0];b.onclick=()=>exhibit(name,b);
  $("#plates").appendChild(b);
}
$("#plates button").click();
/*SECTIONS*/
function page(name){
  const target=$$("#plates button").find(b=>"field-"+b.dataset.plate.toLowerCase()===name);
  if(target){target.click();name="field"}
  if(["","sequence","beds","access"].includes(name)&&!DATA.preview){
    $("#gate").value=name==="access"?"25":"100";
    $("#surface").value="chronological";$("#method").value="linear";
    $("#bedShape").value=name==="beds"?"profile":"terrain";
    $("#bedContact").value=name==="beds"?"mobile":"combined";state.day=105;name="replay"
  }
  if(name==="sections"&&!cross)name="field";
  if(!["replay","checks","paths","field","sections"].includes(name))name="replay";
  pause();stopPath();state.view=name;
  $$(".tabs button").forEach(b=>{if(b.dataset.view===name)b.setAttribute("aria-current","page");else b.removeAttribute("aria-current")});
  for(const s of $$("main section"))s.hidden=s.id!==name;
  if(name==="replay")render();
  if(name==="paths")updatePosition();
  if(name==="checks")scenarios();
  if(name==="sections")chooseSlice();
}
for(const b of $$(".tabs button"))b.onclick=()=>{
  // The results website uses an opaque sandbox, where browser history can be unavailable.
  try{history.replaceState(null,"","#"+b.dataset.view)}
  catch(error){if(error.name!=="SecurityError")throw error}
  page(b.dataset.view);window.scrollTo(0,0);
};
window.addEventListener("hashchange",()=>{page(location.hash.slice(1));window.scrollTo(0,0)});
let resize;
window.addEventListener("resize",()=>{
  cancelAnimationFrame(resize);
  resize=requestAnimationFrame(()=>{if(state.view==="replay")render();if(state.view==="paths")updatePosition();if(state.view==="sections")plotSlice()});
});
if(DATA.preview){for(const b of $$("#surface option"))b.disabled=!DATA.flow[b.value];$("#preview").hidden=false}
Promise.all(loaded).then(()=>{
  changePath();page(location.hash.slice(1));window.scrollTo(0,0);
  document.documentElement.dataset.ready="true";
});
