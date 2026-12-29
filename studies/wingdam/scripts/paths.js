'use strict';
(() => {
const $ = id => document.getElementById(id);
const D = JSON.parse($('payload').textContent), F = D.fields, P = D.points;
const fmt = n => n.toLocaleString('en-CA'), clamp = (x,a,b) => Math.max(a, Math.min(b,x));
const stateLabel = ['Unreleased','Suspended','Bedload','Surface rest','Buried','Exited','At rest since day 2','Never moved'];
const mapped = s => s === 6 || s >= 1 && s <= 4;
const resting = s => s === 3 || s === 4 || s === 6;
const ink = '#113539', amber = '#ffca43', coral = '#fc724e';
const mark = s => s === 6 ? amber : resting(s) ? coral : '#fff';
function decode(value,Type=Uint16Array){
  const raw = atob(value), a = new Uint8Array(raw.length);
  for(let k=0;k<a.length;k++) a[k] = raw.charCodeAt(k);
  return new Type(a.buffer);
}
const verts = decode(F.vertices), faces = decode(F.faces), h = decode(F.h), tau = decode(F.tau);
const mobile = decode(F.above,Uint8Array);
const states = decode(P.states,Uint8Array), sizes = decode(P.size,Uint8Array), pos = decode(P.xy);
const band = decode(P.band,Uint8Array), distances = decode(P.distance,Uint32Array), covers = decode(P.cover);
const first = [0], last = D.days.length - 1, line = D.line, length = line.at(-1)[2];
for(let i=0, n=0;i<states.length;i++){
  if(mapped(states[i])) n++;
  if((i+1)%P.n===0) first.push(n);
}
const colors = {
  depth: ['#addde0','#52b5c7','#1e88ac','#225796','#1b254e'],
  shear: ['#123451','#157a8b','#39b8ac','#f5dc71','#f08d44','#b43228','#671638'],
  threshold: ['#193f68','#e59323'],
  mesh: ['#4596a5']
};
function palette(scale){
  return Array.from({length:48},(_,i)=>{
    if(scale.length===1) return scale[0];
    const f=i*(scale.length-1)/47, a=Math.min(Math.floor(f),scale.length-2);
    const channels=[1,3,5].map(k=>{
      const x=parseInt(scale[a].slice(k,k+2),16), y=parseInt(scale[a+1].slice(k,k+2),16);
      return Math.round(x+(y-x)*(f-a));
    });
    return 'rgb('+channels.join(',')+')';
  });
}
const map=$('map'), inset=$('inset'), base=document.createElement('canvas');
const g=map.getContext('2d'), bg=base.getContext('2d'), mi=inset.getContext('2d');
const bounds=D.bounds.map((x,i)=>x-F.origin[i%2]), relief=new Image();
let W,H,dpr,mini,view,day=34,size=-1,journey=false,dots=[],bins=[],focus=-1;
let sample,frame,progress=0,timer=null,running=false,backgroundKey='',savedView,drag;
const xAt = (v,x)=>v.w/2+(x-v.x)*v.k, yAt = (v,y)=>v.h/2-(y-v.y)*v.k;
const world = (v,x,y)=>[v.x+(x-v.w/2)/v.k, v.y-(y-v.h/2)/v.k];
function fit(pt,w,h,pad=1.11){
  let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
  for(const [x,y] of pt){x0=Math.min(x0,x);x1=Math.max(x1,x);y0=Math.min(y0,y);y1=Math.max(y1,y);}
  return {x:(x0+x1)/2,y:(y0+y1)/2,k:Math.min(w/Math.max(24,x1-x0),h/Math.max(24,y1-y0))/pad,w,h};
}
function zoomTo(x,y,span){
  view={x,y,k:Math.min(W,H)/span,w:W,h:H};
}
function terrain(ctx,v){
  ctx.fillStyle='#cad7c8';
  ctx.fillRect(0,0,v.w,v.h);
  if(relief.naturalWidth){
    const [x0,y0,x1,y1]=bounds;
    ctx.drawImage(relief,xAt(v,x0),yAt(v,y1),(x1-x0)*v.k,(y1-y0)*v.k);
  }
}
function backdrop(q){
  const layer=$('layer').value;
  const key=[layer,q,view.x,view.y,view.k,W,H,dpr,relief.naturalWidth].join(',');
  if(key===backgroundKey) return;
  backgroundKey=key;
  terrain(bg,view);
  const offset=F.q.indexOf(q)*F.n, paths=Array.from({length:48},()=>new Path2D());
  const scale=palette(colors[layer]), v=view;
  for(let i=0;i<F.n;i++){
    const j=offset+i;
    if(!h[j]) continue;
    const a=faces[i*3]*2,b=faces[i*3+1]*2,c=faces[i*3+2]*2;
    const x=xAt(v,verts[a]/20), y=yAt(v,verts[a+1]/20);
    const x1=xAt(v,verts[b]/20), y1=yAt(v,verts[b+1]/20);
    const x2=xAt(v,verts[c]/20), y2=yAt(v,verts[c+1]/20);
    if(Math.min(x,x1,x2)>W || Math.max(x,x1,x2)<0 || Math.min(y,y1,y2)>H || Math.max(y,y1,y2)<0) continue;
    const f=layer==='threshold'?((mobile[j>>3]>>(j%8))&1):layer==='shear'?tau[j]/2000:h[j]/1600;
    const p=paths[layer==='mesh'?0:Math.min(47,Math.floor(f*48))];
    p.moveTo(x,y);p.lineTo(x1,y1);p.lineTo(x2,y2);p.closePath();
  }
  for(const [i,p] of paths.entries()){
    bg.fillStyle=scale[i];bg.fill(p);
    bg.strokeStyle=layer==='mesh'?'#173e4c':scale[i];
    bg.lineWidth=layer==='mesh'?clamp(v.k/8,.13,.75):.65;bg.stroke(p);
  }
  if(layer==='threshold'&&v.k>1){
    const [x0,y0]=line[41],[x1,y1]=line[42],len=Math.hypot(x1-x0,y1-y0);
    const dx=16*(y1-y0)/len,dy=-16*(x1-x0)/len;
    bg.save();bg.setLineDash([5,4]);
    for(const [x,y] of [line[41],line[42]]){
      bg.beginPath();bg.moveTo(xAt(v,x-dx),yAt(v,y-dy));bg.lineTo(xAt(v,x+dx),yAt(v,y+dy));
      bg.lineWidth=3;bg.strokeStyle=ink;bg.stroke();bg.lineWidth=1.5;bg.strokeStyle='white';bg.stroke();
    }
    bg.restore();
  }
}
function locator(){
  const m=mini;
  terrain(mi,m);
  mi.save();mi.fillStyle='#ecf2e966';mi.fillRect(0,0,m.w,m.h);
  mi.beginPath();
  for(const [x,y] of line) mi.lineTo(xAt(m,x),yAt(m,y));
  mi.strokeStyle='#146887';mi.lineWidth=2.5;mi.stroke();
  const w=Math.max(W*m.k/view.k,5),h=Math.max(H*m.k/view.k,5);
  const x=xAt(m,view.x)-w/2,y=yAt(m,view.y)-h/2;
  mi.fillStyle='#fff8ce5c';mi.fillRect(x,y,w,h);
  mi.strokeStyle='#fff';mi.lineWidth=3.5;mi.strokeRect(x,y,w,h);
  mi.strokeStyle=ink;mi.lineWidth=1.7;mi.strokeRect(x,y,w,h);
  if(journey){
    mi.fillStyle=amber;mi.beginPath();mi.arc(xAt(m,frame.x),yAt(m,frame.y),3.5,0,Math.PI*2);mi.fill();mi.stroke();
  }
  mi.restore();
}
function scaleBar(){
  const k=view.k, raw=90/k, unit=10**Math.floor(Math.log10(raw));
  const dist=unit*(raw/unit>=5?5:raw/unit>=2?2:1), span=dist*k;
  g.save();g.translate(W-21,H-22);g.font='bold 11px Arial';g.textAlign='center';
  g.fillStyle='#ffffffdc';g.fillRect(-span-8,-21,span+16,30);
  g.fillStyle=ink;g.fillText(Number(dist.toPrecision(2))+' m',-span/2,-7);
  g.strokeStyle=ink;g.lineWidth=1.5;g.beginPath();g.moveTo(-span,-3);g.lineTo(-span,2);
  g.lineTo(0,2);g.lineTo(0,-3);g.stroke();g.restore();
  g.save();g.translate(W-30,29);g.beginPath();g.fillStyle='#ffffffdc';g.arc(0,4,18,0,Math.PI*2);g.fill();
  g.font='bold 11px Arial';g.textAlign='center';g.fillStyle=ink;g.fillText('N',0,0);
  g.beginPath();g.moveTo(0,2);g.lineTo(6,16);g.lineTo(0,13);g.lineTo(-6,16);g.fill();g.restore();
}
function draw(){
  if(!view) return;
  backdrop(D.days[journey?frame.day:day].q_m3_s);
  g.drawImage(base,0,0,W,H);
  if(journey) drawPath();
  else {
    const radius=clamp(1.85+view.k*.66,2,5.5);
    for(const p of dots){
      const x=xAt(view,p.x), y=yAt(view,p.y);
      if(x< -6||x>W+6||y< -6||y>H+6) continue;
      g.beginPath();g.arc(x,y,radius,0,Math.PI*2);
      g.fillStyle=mark(p.state);g.fill();g.lineWidth=.95;g.strokeStyle='#281f10';g.stroke();
    }
  }
  locator();scaleBar();
}
function resize(){
  W=map.clientWidth;H=map.clientHeight;dpr=Math.min(devicePixelRatio,2);
  for(const c of [map,base,inset]){
    c.width=(c===inset?inset.clientWidth:W)*dpr;c.height=(c===inset?inset.clientHeight:H)*dpr;
    c.getContext('2d').setTransform(dpr,0,0,dpr,0,0);
  }
  backgroundKey='';
  mini=fit(line,inset.clientWidth,inset.clientHeight,1.15);
  if(!view) locate();
  else {view.w=W;view.h=H;draw();}
}
function waterLegend(){
  const l=$('layer').value;
  $('waterkey').innerHTML=l==='threshold'?'<i style="background:#193f68;border-radius:1px"></i>≤ '+F.threshold.toFixed(2)+' Pa &nbsp; <i style="background:#e59323;border-radius:1px"></i>Above':
    l==='mesh'?'Connected wet mesh':
    '0<span id="ramp" style="background:linear-gradient(to right,'+colors[l].join(',')+')"></span>'+(l==='depth'?'1.6+ m':'200+ Pa');
  localCounts();
  draw();
}
function localCounts(){
  const el=$('local');
  el.hidden=$('layer').value!=='threshold';
  if(el.hidden) return;
  const [a,b]=D.compare.r41.map(rows=>rows[day]);
  el.innerHTML='<strong>3 mm · Reach 41, 612–627 m.</strong> Dashed lines mark the approximate ends. '+
    'At day’s end, '+fmt(b[0])+' rested on the surface here in 2D and '+fmt(a[0])+' in the primary model. '+
    fmt(b[1])+' and '+fmt(a[1])+' respectively were downstream, including exits. Exceeding the threshold permits motion without guaranteeing passage.';
}
function legend(){
  const swatch=(c,t)=>'<span><i style="background:'+c+'"></i>'+t+'</span>';
  $('key').className='legend';
  $('key').innerHTML=journey?swatch(amber,'Recorded path'):swatch(amber,'At rest since day 2')+swatch(coral,'Other rest')+swatch('#fff','Moving');
  $('helper').textContent=journey?'Drag to pan or scroll to zoom. The inset tracks the parcel.':
    'Drag to pan, scroll to zoom or select the inset. Hover or tap an enlarged dot for details. Symbols overlap.';
  $('locate').textContent=journey?'Centre parcel':'Find parcels';
}
function clock(d){
  const r=D.days[d], date=new Date(r.forcing_date+'T12:00:00Z');
  const label=date.toLocaleDateString('en-GB',{day:'numeric',month:'short',timeZone:'UTC'});
  $('daylabel').textContent='Day '+r.day+' · '+label+(r.block>1?' ↻':'');
  $('flow').textContent=r.q_m3_s+' m³/s'+(r.flag?' *':'');
  $('date').textContent=(r.block===1?'1939 record':'Repeat '+(r.block-1)+' of 1939 record')+' · '+(r.flag?'* Estimated daily flow':'Daily mean')+' · 08KE004';
}
function curve(){
  const x=d=>8+484*d/last,y=d=>68-58*D.days[d].q_m3_s/50;
  const path='M'+D.days.map((r,i)=>x(i)+','+y(i)).join(' L');
  let s='<path d="'+path+' V68 H8 Z" fill="#dfedf2"/><path d="'+path+'" fill="none" stroke="#186388" stroke-width="2"/>';
  for(let i=0;i<3;i++){
    s+='<text x="'+x(i*35+17)+'" y="85" text-anchor="middle">'+['1939','Repeat 1','Repeat 2'][i]+'</text>';
    if(i) s+='<path d="M'+x(i*35-.5)+' 6 V70" stroke="#90a8a7" stroke-dasharray="3 3"/>';
  }
  s+='<path d="M'+x(day)+' 5 V70" stroke="#103837" stroke-width="1.5"/><circle cx="'+x(day)+'" cy="'+y(day)+'" r="5" stroke="#143b3e" stroke-width="1.5" fill="'+amber+'"/>';
  $('curve').setAttribute('viewBox','0 0 500 90');$('curve').innerHTML=s;
}
function metric(n,label){return '<div><b>'+n+'</b><span>'+label+'</span></div>';}
function snapshot(){
  $('tip').hidden=true;
  dots=[];bins=Array(20).fill(0);
  const counts=Array(8).fill(0);
  let j=first[day];
  for(let id=0;id<P.n;id++){
    const state=states[day*P.n+id], k=mapped(state)?j++:-1;
    if(size>=0&&sizes[id]!==size) continue;
    counts[state]++;
    if(k<0) continue;
    if(resting(state)) bins[band[k]]++;
    dots.push({id,state,k,x:pos[k*2]/20,y:pos[k*2+1]/20});
  }
  const rest=counts[3]+counts[4]+counts[6],n=counts.reduce((a,b)=>a+b,0);
  clock(day);curve();
  $('title').textContent=size<0?'Day-end positions':'Day-end · '+P.sizes[size]+' mm';
  $('day').value=day+1;$('dayn').textContent=(day+1)+' / '+(last+1);
  $('prev').disabled=day===0;$('next').disabled=day===last;
  $('metrics').innerHTML=metric(fmt(rest),'At rest')+metric(day?fmt(counts[6]):'—','Since day 2')+metric(fmt(counts[5]),'Exited');
  $('ledger').textContent=fmt(n)+' parcels · '+fmt(counts[1]+counts[2])+' moving · '+fmt(counts[7])+' never moved · '+fmt(counts[0])+' unreleased';
  $('scope').textContent=size===-1?'All sizes':P.sizes[size]+' mm';
  const row=(model,a,b,c)=>'<tr><td>'+model+'</td><td>'+fmt(a)+'</td><td>'+(day?fmt(b):'—')+'</td><td>'+fmt(c)+'</td></tr>';
  $('comparisonRows').innerHTML=row('2D paths',rest,counts[6],counts[5])+row('Primary',...D.compare.primary[size+1][day]);
  localCounts();
  const peak=Math.max(...bins);
  $('max').textContent='Peak '+fmt(peak);
  bins.forEach((n,i)=>{
    const el=$('bins').children[i];
    const title='Band '+(i+1)+' · '+Math.round(i*length/20)+'–'+Math.round((i+1)*length/20)+' m · '+fmt(n)+' at rest';
    el.title=title;el.setAttribute('aria-label',title);
    el.firstChild.style.height=(peak?n/peak*100:0)+'%';
  });
  draw();
}
function selectBand(i){
  const s=(i+.5)*length/20,j=line.findIndex(p=>p[2]>=s),[x0,y0,a]=line[j-1],[x1,y1,b]=line[j];
  const f=(s-a)/(b-a);
  zoomTo(x0+(x1-x0)*f,y0+(y1-y0)*f,205);
  markBand(i);draw();
}
function markBand(i){
  focus=i;
  [...$('bins').children].forEach((btn,j)=>btn.classList.toggle('focus',j===focus));
}
function locate(){
  if(journey){$('follow').checked=true;zoomTo(frame.x,frame.y,140);draw();}
  else if(Math.max(...bins)>0) selectBand(bins.indexOf(Math.max(...bins)));
  else if(dots.length){zoomTo(dots[0].x,dots[0].y,205);markBand(-1);draw();}
  else {view=fit(line,W,H);markBand(-1);draw();}
}
function chooseSize(i,refocus=true){
  size=i;
  [...$('sizes').children].forEach((b,j)=>b.setAttribute('aria-pressed',String(j===i+1)));
  snapshot();if(refocus) locate();
}
function dayStop(){
  clearInterval(timer);timer=null;$('play').textContent='▶ Play';
}
function setDay(d){
  dayStop();day=clamp(d,0,last);snapshot();
}
$('play').onclick=()=>{
  if(timer) return dayStop();
  if(day===last){day=0;snapshot();}
  $('play').textContent='Ⅱ Pause';
  timer=setInterval(()=>{day++;snapshot();if(day===last) dayStop();},220);
};
$('day').oninput=e=>setDay(+e.target.value-1);
$('prev').onclick=()=>setDay(day-1);$('next').onclick=()=>setDay(day+1);
$('crest').onclick=()=>{
  dayStop();day=2;$('layer').value='threshold';
  const [x0,y0]=line[41],[x1,y1]=line[42];
  zoomTo((x0+x1)/2,(y0+y1)/2,72);
  chooseSize(P.sizes.indexOf(3),false);
  markBand(Math.floor(10*(line[41][2]+line[42][2])/length));
  waterLegend();
  if(innerWidth<866) $('map').scrollIntoView({block:'center'});
};
$('curve').onclick=e=>setDay(Math.round(((e.clientX-$('curve').getBoundingClientRect().left)/$('curve').clientWidth*500-8)/484*last));
for(let i=0;i<20;i++){
  const b=document.createElement('button');b.append(document.createElement('i'));b.onclick=()=>selectBand(i);$('bins').append(b);
}
['All',...P.sizes].forEach((x,i)=>{
  const b=document.createElement('button');b.textContent=x;b.onclick=()=>chooseSize(i-1);
  b.setAttribute('aria-pressed',String(i===0));$('sizes').append(b);
});
// The travel clock advances in moving seconds. Only a recorded segment can be interpolated.
function duration(s){
  if(s<60) return s.toFixed(1)+' s';
  if(s<3600) return (s/60).toFixed(1)+' min';
  if(s<86400) return (s/3600).toFixed(1)+' h';
  return (s/86400).toFixed(1)+' d';
}
function loadJourney(){
  pause();
  const path=D.examples[+$('examples').value],xy=decode(path.xy,Float32Array);
  const t=decode(path.time,Float64Array),state=decode(path.state,Uint8Array);
  const motion=[0],dist=[0],points=[];
  for(let i=0;i<state.length;i++){
    const j=i*4;
    motion.push(motion.at(-1)+(t[2*i+1]-t[2*i]));
    dist.push(dist.at(-1)+Math.hypot(xy[j+2]-xy[j],xy[j+3]-xy[j+1]));
    points.push([xy[j],xy[j+1]],[xy[j+2],xy[j+3]]);
  }
  sample={...path,xy,t,state,motion,dist,points,total:motion.at(-1)};
  const startDay=Math.floor(t[0]/86400)+1,endDay=Math.ceil(t.at(-1)/86400);
  $('title').textContent='Parcel #'+path.id;
  $('grain').textContent=path.mm+' mm · '+fmt(path.distance)+' m travelled';
  $('journeyText').textContent='First movement on day '+startDay+'. Last movement on day '+endDay+
    '. Day '+(last+1)+' status · '+stateLabel[states[last*P.n+path.id]].toLowerCase()+'.';
  $('examplesNote').textContent=D.examples.length+' moving examples from the first four parcel IDs of each size. This sample illustrates paths. Use the day-end view for totals.';
  $('follow').checked=true;
  zoomTo(xy[0],xy[1],clamp(path.distance*.44,42,166));
  seek(0);
  pause();
}
function seek(f){
  progress=clamp(f,0,1);
  const a=sample, sec=progress*a.total;
  let lo=0,hi=a.state.length;
  while(lo+1<hi){const mid=(lo+hi)>>1;if(a.motion[mid]<=sec) lo=mid;else hi=mid;}
  const k=lo,j=k*4;
  const u=progress===1?1:(sec-a.motion[k])/(a.motion[k+1]-a.motion[k]);
  const interpolate=(x,y)=>x+(y-x)*u;
  const x=interpolate(a.xy[j],a.xy[j+2]),y=interpolate(a.xy[j+1],a.xy[j+3]);
  const time=interpolate(a.t[k*2],a.t[k*2+1]);
  const d=clamp(Math.ceil((a.t[k*2+1]-1e-7)/86400)-1,0,last);
  if(!frame||frame.day!==d||progress===0) clock(d);
  frame={x,y,k,day:d};
  if($('follow').checked){
    const dx=W*.19/view.k,dy=H*.19/view.k;
    view.x=clamp(view.x,x-dx,x+dx);
    view.y=clamp(view.y,y-dy,y+dy);
  }
  const dayTime=clamp(Math.floor(time-d*86400),0,86400);
  const stamp=[Math.floor(dayTime/3600),Math.floor(dayTime/60)%60,dayTime%60].map(v=>String(v).padStart(2,'0')).join(':');
  $('elapsed').textContent='Day '+(d+1)+' · '+stamp+' simulated';
  $('state').textContent=progress===1?'End of motion':stateLabel[a.state[k]];
  $('journeyStats').innerHTML=metric(fmt(+interpolate(a.dist[k],a.dist[k+1]).toFixed(1)),'Travelled · m')+
    metric(duration(sec),'In motion')+metric(duration(Math.max(0,time-a.t[0]-sec)),'Pauses skipped');
  $('seek').value=Math.round(progress*10000);
  draw();
}
function drawPath(){
  const {xy}=sample,{x,y,k}=frame;
  const sx=xAt(view,x),sy=yAt(view,y);
  g.save();g.lineJoin='round';g.lineCap='round';g.beginPath();
  for(let i=0;i<=k;i++){
    const j=i*4;g.moveTo(xAt(view,xy[j]),yAt(view,xy[j+1]));
    if(i<k) g.lineTo(xAt(view,xy[j+2]),yAt(view,xy[j+3]));
    else g.lineTo(sx,sy);
  }
  g.strokeStyle='#2e2715';g.lineWidth=4.6;g.stroke();
  g.strokeStyle=amber;g.lineWidth=2.5;g.stroke();
  g.beginPath();g.arc(sx,sy,13,0,Math.PI*2);g.strokeStyle='white';g.lineWidth=2;g.stroke();
  g.beginPath();g.arc(sx,sy,7.5,0,Math.PI*2);g.fillStyle=amber;g.fill();g.strokeStyle=ink;g.stroke();g.restore();
}
let raf,previous;
function pause(){
  cancelAnimationFrame(raf);running=false;$('go').textContent=progress===1?'↺ Replay':'▶ Play';
}
function tick(now){
  const dt=clamp((now-previous)/1000,0,.15);previous=now;
  seek(progress+dt*(+$('speed').value)/20);
  if(progress===1) pause();
  else raf=requestAnimationFrame(tick);
}
function play(){
  if(running) return pause();
  if(progress===1) seek(0);
  running=true;$('go').textContent='Ⅱ Pause';previous=performance.now();
  raf=requestAnimationFrame(tick);
}
function switchView(single){
  if(journey===single) return;
  dayStop();pause();
  journey=single;$('tip').hidden=true;
  $('single').setAttribute('aria-pressed',String(single));$('overview').setAttribute('aria-pressed',String(!single));
  for(const id of ['daily','snapshot']) $(id).hidden=single;
  for(const id of ['replay','journey']) $(id).hidden=!single;
  legend();
  if(single){savedView={...view};loadJourney();}
  else {view=savedView;view.w=W;view.h=H;snapshot();}
}
for(const [i,a] of D.examples.entries()){
  const label='#'+a.id+' · '+a.mm+' mm · '+fmt(a.distance)+' m · '+stateLabel[states[last*P.n+a.id]];
  $('examples').add(new Option(label,String(i)));
}
// Open on a trajectory spanning the most distinct days of motion.
const mostDays=Math.max(...D.examples.map(a=>a.motion_days));
$('examples').value=String(D.examples.findIndex(a=>a.motion_days===mostDays));
$('examples').onchange=loadJourney;
$('single').onclick=()=>switchView(true);$('overview').onclick=()=>switchView(false);
$('go').onclick=play;$('reset').onclick=()=>{seek(0);pause();};
$('seek').oninput=e=>{seek(+e.target.value/10000);pause();};
$('pathfit').onclick=()=>{$('follow').checked=false;view=fit(sample.points,W,H,1.25);draw();};
$('follow').onchange=()=>{if($('follow').checked) locate();};
function manual(){
  $('tip').hidden=true;
  if(journey) $('follow').checked=false;
  else markBand(-1);
}
function zoom(f,x=W/2,y=H/2){
  const [a,b]=world(view,x,y);
  view.k=clamp(view.k*f,fit(line,W,H).k*.8,Math.min(W,H)/15);
  view.x=a-(x-W/2)/view.k;view.y=b+(y-H/2)/view.k;
  $('tip').hidden=true;draw();
}
$('plus').onclick=()=>zoom(1.6);$('minus').onclick=()=>zoom(1/1.6);
$('fit').onclick=()=>{manual();view=fit(line,W,H);draw();};
$('locate').onclick=locate;$('layer').onchange=waterLegend;
inset.onclick=e=>{manual();zoomTo(...world(mini,e.offsetX,e.offsetY),250);draw();};
map.onwheel=e=>{e.preventDefault();zoom(Math.exp(clamp(-e.deltaY*.003,-.5,.5)),e.offsetX,e.offsetY);};
map.onkeydown=e=>{
  if(e.key==='+'||e.key==='=') zoom(1.6);
  else if(e.key==='-') zoom(1/1.6);
  else if(e.key.startsWith('Arrow')){
    manual();
    view.x+=(Number(e.key==='ArrowRight')-Number(e.key==='ArrowLeft'))*W/view.k/6;
    view.y+=(Number(e.key==='ArrowUp')-Number(e.key==='ArrowDown'))*H/view.k/6;
    draw();
  } else return;
  e.preventDefault();
};
map.onpointerdown=e=>{
  map.setPointerCapture(e.pointerId);
  drag={x:e.clientX,y:e.clientY,cx:view.x,cy:view.y};
};
map.onpointermove=e=>{
  if(drag){
    manual();
    view.x=drag.cx-(e.clientX-drag.x)/view.k;view.y=drag.cy+(e.clientY-drag.y)/view.k;
    draw();
  } else inspect(e);
};
map.onpointerup=e=>{drag=null;inspect(e);};
map.onpointercancel=()=>{drag=null;};
map.onpointerleave=()=>{$('tip').hidden=true;};
function inspect(e){
  const tip=$('tip');tip.hidden=true;
  if(journey) return;
  let best=100,p;
  for(const a of dots){
    const dx=xAt(view,a.x)-e.offsetX,dy=yAt(view,a.y)-e.offsetY,r=dx*dx+dy*dy;
    if(r<best){p=a;best=r;}
  }
  if(!p) return;
  const near=dots.filter(a=>(a.x-p.x)**2+(a.y-p.y)**2<=1).length;
  const cover=covers[p.k]===65535?'&lt;1':covers[p.k]===0?'0':'≈'+covers[p.k];
  tip.innerHTML='<b>#'+p.id+' · '+P.sizes[sizes[p.id]]+' mm</b><br>'+stateLabel[p.state]+
    '<br>'+fmt(distances[p.k]/10)+' m travelled · '+cover+' mm cover'+
    '<br>'+fmt(near)+' plotted within 1 m';
  tip.hidden=false;
  tip.style.left=clamp(e.offsetX+14,6,W-tip.offsetWidth-6)+'px';
  tip.style.top=clamp(e.offsetY-12,6,H-tip.offsetHeight-6)+'px';
}
legend();snapshot();resize();waterLegend();
relief.onload=draw;relief.src='data:image/jpeg;base64,'+D.relief;
new ResizeObserver(resize).observe(map);
})();
