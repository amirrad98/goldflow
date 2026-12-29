// Model terrain and depth occupy matching cell intervals along each section.
const cross=DATA.sections;
const siteMenu=$("#sliceSite"), waterMenu=$("#sliceFlow"), bedMenu=$("#sliceBed");
let probe=0, scaleX=null;
function sliceLocator(site,span) {
  const {c,w,h}=canvas($("#sliceMap")),g=G.zones[site.zone], [x0,y0,x1,y1]=g.bounds;
  const s=w/(x1-x0);
  const project=([x,y])=>[(x-x0)*s,h-(y-y0)*s];
  c.drawImage(images[site.zone],0,0,w,h);
  drawLine(c,G.route.map(project),"#467884",1.5,[4,3]);
  drawLine(c,g.line.map(project),"#266377",3);
  for(const p of cross.profiles.filter(u=>u.zone===site.zone)) {
    const pair=[-span,span].map(o=>project([p.x_m+o*p.ux,p.y_m+o*p.uy]));
    drawLine(c,pair,"#fffff3",3);
    drawLine(c,pair,"#688078",1.35);
  }
  const point=o=>project([site.x_m+o*site.ux,site.y_m+o*site.uy]);
  const track=[-span,span].map(point);
  drawLine(c,track,"#84391a",4.5);
  drawLine(c,track,"#ffb247",2.5);
  for(const o of [-span,span])circle(c,...point(o),3.7,"#fdfcf3","#874322",1.6);
  circle(c,...point(probe),4.7,colors.ink,"white",1.5);
  north(c,w);distanceBar(c,w,h,s);
  pill(c,9,17,"Zone "+zid(site.zone),colors.ink,"#fffef6","left",12);
  $("#sliceName").textContent="Section "+site.section+"  ·  "+num(site.station_m,0)+" m downstream";
  $("#slicePosition").textContent="The amber line marks this section. The dot follows your reading. Centre at "+num(site.x_m,0)+" E, "+num(site.y_m,0)+" N  ·  EPSG 3157";
}
function plotSlice() {
  if(!cross||state.view!=="sections")return;
  const p=cross.profiles[+siteMenu.value],j=+waterMenu.value,area=bedMenu.value==="area";
  const bed=area?p.area:p.relief, comparison=area?p.relief:p.area;
  const terrainLabel="2024 LiDAR", alternative="Profile test";
  $("#solidBed").textContent=area?terrainLabel:alternative;
  $("#altBed").textContent=area?alternative:terrainLabel;
  const d=p.offset, depths=bed.h[j];
  const {c,w,h}=canvas($("#slicePlot"));
  const x0=w<460?48:56,x1=w-13,y0=68,y1=h-44;
  let span=Math.max(17,Math.abs(p.midpoint_offset_m)+p.bank_span_m/2+2);
  for(const f of [bed,comparison]){
    f.h[j].forEach((value,i)=>{if(value>0)span=Math.max(span,Math.abs(d[i])+3,Math.abs(d[i+1])+3)});
  }
  span=$("#sliceZoom").getAttribute("aria-pressed")==="true"?12:Math.min(70,Math.ceil(span/5)*5);
  const proj=o=>x0+(o+span)*(x1-x0)/(2*span);
  scaleX=x=>Math.max(-span,Math.min(span,2*span*(x-x0)/(x1-x0)-span));
  probe=Math.min(Math.max(probe,-span),span);
  let zmin=Infinity,zmax=-Infinity;
  for(const f of [bed,comparison])f.z.forEach((v,i)=>{
    if(d[i+1]<-span||d[i]>span)return;
    zmin=Math.min(zmin,v);zmax=Math.max(zmax,v+f.h[j][i]);
  });
  const dz=[0.1,0.2,0.25,0.5,1,2,5,10,20].find(a=>a>=(zmax-zmin)/5)||20;
  const low=Math.floor(zmin/dz-.1)*dz,high=Math.ceil(zmax/dz+.1)*dz;
  const y=z=>y1-(z-low)*(y1-y0)/(high-low);
  font(c,11,colors.muted,"left",true);c.fillText("Elev. (m)",2,55);
  font(c,11,colors.muted,"right");
  for(let z=low;z<high+0.0001;z+=dz){
    drawLine(c,[[x0,y(z)],[x1,y(z)]],"#dce6df",1);
    c.fillText(num(z,dz>=1?0:dz===.25?2:1),x0-6,y(z));
  }
  const dx=w<530?span/2:span/4;
  font(c,11,colors.muted,"center");
  for(let o=-span;o<=span;o+=dx)c.fillText(o,proj(o),y1+12);
  c.fillText("Offset from centreline (m)",(x0+x1)/2,h-8);
  function bracket(lo,hi,y,label,ink){
    const a=proj(lo),b=proj(hi);
    font(c,11.5,ink,"center",true);
    c.fillText(label,(x0+x1)/2,y-15);
    c.save();c.beginPath();c.rect(x0,y-10,x1-x0,12);c.clip();
    drawLine(c,[[a,y-6],[a,y],[b,y],[b,y-6]],ink,2.2);c.restore();
  }
  bracket(p.midpoint_offset_m-p.bank_span_m/2,p.midpoint_offset_m+p.bank_span_m/2,24,"1996 high-water span  "+num(p.bank_span_m,1)+" m","#875683");
  if(p.optical_span_m!==null)bracket(p.start_offset_m,p.end_offset_m,53,"Image span  "+num(p.optical_span_m,2)+" m","#08796c");
  else{font(c,11.5,colors.muted,"center");c.fillText("No clear image width here",(x0+x1)/2,44)}
  c.save();c.beginPath();c.rect(x0,y0,x1-x0,y1-y0);c.clip();
  const line=f=>f.z.flatMap((v,i)=>[[proj(d[i]),y(v)],[proj(d[i+1]),y(v)]]);
  const outline=line(bed);
  c.fillStyle="#e4decb";c.beginPath();c.moveTo(proj(d[0]),y1);
  for(const [x,t] of outline)c.lineTo(x,t);
  c.lineTo(proj(d.at(-1)),y1);c.fill();
  depths.forEach((depth,i)=>{
    if(!depth)return;
    const u=proj(d[i]),v=proj(d[i+1]),top=y(depth+bed.z[i]);
    c.fillStyle="#98cedf";c.fillRect(u,top,v-u+.25,y(bed.z[i])-top);
    drawLine(c,[[u,top],[v,top]],"#216a90",2);
  });
  drawLine(c,outline,"#684b32",2);
  drawLine(c,line(comparison),"#b4521d",1.7,[5,4]);
  drawLine(c,[[proj(0),y0],[proj(0),y1]],"#52746a88",1.3,[3,4]);
  drawLine(c,[[proj(probe),y0],[proj(probe),y1]],colors.ink,1.3);
  const i=d.findIndex(o=>o>probe)-1;
  if(i>=0)circle(c,proj(probe),y(bed.z[i]),4.6,colors.ink,"#fff",1.5);
  c.restore();
  const text=i<0?"Outside the model grid":("Bed "+num(bed.z[i],2)+" m  ·  "+(depths[i]?"Depth "+num(depths[i],2)+" m":"No connected water")+"  ·  Cell "+p.cell[i]);
  $("#sliceInfo").textContent="Offset "+num(probe,1)+" m  ·  "+text;
  sliceLocator(p,span);
}
function chooseSlice() {
  probe=0;
  const p=cross.profiles[+siteMenu.value], j=+waterMenu.value, bed=p[bedMenu.value];
  const tile=(name,amount,notes)=>'<div class="panel"><span class="tag">'+name+'</span><b>'+num(amount,2)+' m</b><small>'+notes+'</small></div>';
  $("#sliceData").innerHTML=tile("1996 bank span",p.bank_span_m, p.optical_span_m===null?"No clear image width":"Visible water · "+num(p.optical_span_m,2)+" m")+
    tile("Axis width",bed.continuous[j],"Model · "+num(bed.total[j],2)+" m total")+
    tile("Max depth",bed.max[j],"Model · across section");
  const src=p.zone===8?["39999",171,"undated image in a 2021 map"]:["35196",27,"22 June 2014 image"];
  const imageNote=p.optical_span_m===null?"The available image does not give a clear water width here.":'<a target="_blank" rel="noopener" href="https://apps.nrs.gov.bc.ca/pub/aris/Report/'+src[0]+'.pdf/#page='+src[1]+'">Assessment '+src[0]+'</a> · '+src[2]+'. Changing the colour limits gives visible water widths of '+num(p.strict_m,2)+' to '+num(p.loose_m,2)+' m.';
  $("#sliceSource").innerHTML='<b>Span overlap '+num(bed.overlap[j],0)+'%</b> · This compares all connected model water with the interval between the 1996 <a target="_blank" rel="noopener" href="https://catalogue.data.gov.bc.ca/dataset/trim-water-lines">BC TRIM</a> apparent high-water marks. Neither survey has a known discharge. Bracket heights carry no elevation information. '+imageNote;
  if(bed.h[j][0]>0||bed.h[j].at(-1)>0)$("#sliceSource").insertAdjacentHTML("afterbegin","<strong>Water reaches a section end. The 140 m cut may miss part of the floodplain.</strong> ");
  $("#slicePeak").textContent=cross.flows[j].q===49.3?"Show low flow":"Show 1939 peak";
  plotSlice();
}
if(cross) {
  const k=flow=>cross.flows.findIndex(f=>f.q===flow);
  for(const [i,r] of cross.profiles.entries())siteMenu.add(new Option("Zone "+zid(r.zone)+"  ·  "+num(r.station_m,0)+" m",i));
  for(const [i,f] of cross.flows.entries())waterMenu.add(new Option(num(f.q,f.q<1?3:2)+" m³/s  ·  "+f.label,i));
  siteMenu.value="9";waterMenu.value=k(.51);
  siteMenu.onchange=waterMenu.onchange=bedMenu.onchange=chooseSlice;
  $("#sliceZoom").onclick=e=>{
    const on=e.currentTarget.getAttribute("aria-pressed")!=="true";
    e.currentTarget.setAttribute("aria-pressed",String(on));
    e.currentTarget.textContent=on?"Fit water width":"Zoom to centre";
    probe=0;plotSlice();
  };
  $("#slicePeak").onclick=()=>{waterMenu.value=k(cross.flows[+waterMenu.value].q===49.3 ? .51 : 49.3);chooseSlice()};
  $("#slicePlot").onpointermove=e=>{
    if(!scaleX||e.pointerType==="touch")return;
    probe=scaleX(e.clientX-e.currentTarget.getBoundingClientRect().left);plotSlice();
  };
  $("#slicePlot").onclick=e=>{probe=scaleX(e.clientX-e.currentTarget.getBoundingClientRect().left);plotSlice()};
  $("#slicePlot").onkeydown=e=>{
    if(!["ArrowLeft","ArrowRight","Home"].includes(e.key))return;
    e.preventDefault();
    probe=e.key==="Home"?0:probe+(e.key==="ArrowLeft"?-0.5:0.5);plotSlice();
  };
} else {$('[data-view="sections"]').hidden=true}
