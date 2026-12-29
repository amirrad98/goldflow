// Offline rendering uses the same map projection, decoder, time series and tracks as Survey.html.
() => {
  $("#showHalves").checked=false;
  const board=document.createElement("canvas");
  board.width=1600;board.height=900;
  const c=board.getContext("2d");
  const paper="#faf9f3",ink="#143937",muted="#496461",primary=colors.teal,secondary=colors.rust;
  function label(x,y,s,px=24,color=ink,bold=false,align="left",serif=false){
    c.fillStyle=color;
    c.font=(bold?"650 ":"400 ")+px+"px "+(serif?"Georgia,'Times New Roman',serif":"-apple-system,BlinkMacSystemFont,'Segoe UI',Arial,sans-serif");
    c.textAlign=align;c.textBaseline="middle";c.fillText(s,x,y);
  }
  function box(x,y,w,h,color,r=15){
    c.fillStyle=color;c.beginPath();c.roundRect(x,y,w,h,r);c.fill();
  }
  function header(part,title,sub){
    box(0,0,1600,900,paper,0);
    label(50,47,"GOLDFLOW    /    LIGHTNING CREEK     ·     WINGDAM, BC",21,primary,true);
    label(1550,47,part,21,primary,true,"right");
    label(48,122,title,52,ink,false,"left",true);
    label(50,185,sub,26,muted);
  }
  function footer(text){
    drawLine(c,[[50,818],[1550,818]],"#cad7cc",1.6);
    label(50,858,text,21,muted);
  }
  function mapped(intro){
    for(let i=0;i<2;i++){
      const z=focus[i],x=50+760*i,col=i===0?primary:secondary;
      box(x,227,740,516,"#e3ebe2");
      label(x+19,266,"Zone "+zid(z),31,col,true);
      if(intro){
        label(x+720,266,i===0?"2021 gravel sample on a bar":"2015 seismic profile",23,ink,true,"right");
      }else{
        const n=number(z),base=number(z,2);
        label(x+720,265,num(n/16)+" of "+num(base/16)+" held    ·    "+pct(n,base),26,ink,true,"right");
      }
      let h=740*168/284;
      c.save();c.beginPath();c.roundRect(x,305,740,h,[0,0,14,14]);c.clip();
      c.drawImage(maps[z].canvas,x,305,740,h);c.restore();
    }
  }
  function timeline(day){
    const at=d=>460+1075*((d-2)/103);
    const values=flow();
    const labelText="Day "+day+"   /   "+values[(day-1)%35][1]+" m³/s";
    label(50,780,labelText,26,ink,true);
    label(432,779,(calendarRun()?["1938","1939","1940"]:["1939","Replay 1","Replay 2"])[Math.floor((day-1)/35)],22,primary,true,"right");
    for(let i=0;i<3;i++){
      let line=flow(i).map((a,k)=>[at(i*35+1+k),803-a[1]*1.07]);
      drawLine(c,line,i===Math.floor((day-1)/35)?primary:"#a0b6ab",3.4);
    }
    drawLine(c,[[at(day),753],[at(day),805]],secondary,2);
    circle(c,at(day),803-values[(day-1)%35][1]*1.07,7.5,colors.gold,"#533b09",2);
  }
  function routeScene(t){
    state.view="paths";
    let a=journey.track;
    const loc=locationAt(a,t===1?a.total:t*a.total);
    const day=1+Math.floor(loc.sec/86400);
    header("02    /    TRANSPORT","A 3 mm grain follows the simulated flow",
        "The map follows parcel 15 from one run. Time advances only during motion. Long rests appear as jumps in the clock.");
    const width=[378,1100],x=[50,448];
    for(let i=0;i<2;i++){
      const el=$(i===0?"#overview":"#closeup");
      pathMap(a,loc,i===0);
      c.save();c.beginPath();c.roundRect(x[i],226,width[i],570,13);c.clip();
      c.drawImage(el,x[i],226,width[i],570);c.restore();
    }
    box(x[1]+18,244,376,116,"rgba(255,254,247,.94)",12);
    const time=new Date(Math.floor(loc.sec)*1000).toISOString().slice(11,19);
    label(x[1]+37,280,"Day "+day+"  ·  "+time,27,ink,true);
    label(x[1]+37,327,num(loc.dist,0)+" m   ·   "+(t===1?"Exited":endNames[a.mode[loc.i]]),23,muted);
    footer("Amber shows travel along the modelled current. Blue marks the channel centreline. The path comes from seed 42026.");
  }
  function simulation(d){
    state.view="replay";state.day=d;state.layer="depth";
    $("#showGrains").checked=true;$("#showLost").checked=true;$("#showSurvey").checked=false;
    for(const z of focus)map(z,true);
    const title=d===2?"Which day-2 stops last through three peaks?":
            d===105?"Zone 08 holds more. Zone 18 keeps a higher fraction.":
            d<=35?"First flood sequence    /    1939 gauge record":d<=70?"First replay    /    The same flow returns":"Second replay    /    No new release";
    header("03    /    CONTINUOUS RESIDENCE",title,"Amber dots are still held. Pale dots mark where a grain restarted. Counts are averages over 16 simulations.");
    mapped(false);timeline(d);
    footer("Darker water is deeper. Dots mark day-2 positions and can overlap. Repeated discharge is an experiment on 2024 terrain.");
  }
  function calendar(d,finish){
    state.view="replay";state.layer="depth";state.day=d;
    $("#surface").value="chronological";
    $("#showGrains").checked=true;$("#showLost").checked=!finish;$("#showSurvey").checked=false;
    for(const z of focus)map(z,true);
    const phrase=d<=35?"1938   /   Start a new release":d<=70?"1939   /   A larger flood acts on the same grains":"1940   /   The smaller summer peak follows";
    const headline=finish?"Which grains survived every test?":phrase;
    let sub="Three different 35-day gauge windows. The model holds the bed and grains fixed through the gaps. Supply stops after day 2.";
    if(d===105)sub="Counts show calendar order. Gold marks grains held in all five histories. Pink marks those lost in at least one other history.";
    header(finish?"06    /    FIVE HISTORIES":"05    /    CHANGING FLOWS",headline,sub);
    mapped(false);
    if(!finish){
      timeline(d);
      footer("The years share the same modern terrain. Six 1939 daily means are estimates. This sequence skips the months between windows.");
    }else{
      for(let i=0;i<2;i++){
        const z=focus[i],a=commonToAll(z),b=number(z,2);
        label(58+760*i,779,"All five    /    "+num(a,0)+" of "+num(b,0)+" pooled    ·    "+pct(a,b),26,i?secondary:primary,true);
      }
      footer("After 1938, test 1939 then 1940, the reverse order or two copies of any one year. These are simulated positions, with no grade estimate.");
    }
  }
  function sensitivity(){
    header("07    /    GRAVEL AND SCOUR","The effect of fine sediment changes the answer",
      "Same three years in order. Each pair shows how many day-2 stops lasted to day 105 and what fraction that represents.");
    const titles=["Coarse gravel","Fines block pore entry","Fines also affect scour"];
    label(66,262,"Channel surface",23,ink,true);
    label(355,262,"Assumption",23,ink,true);
    label(1075,262,"Zone 08",23,primary,true,"right");
    label(1524,262,"Zone 18",23,secondary,true,"right");
    for(let j=0;j<6;j++){
      const bed=j<3?"terrain":"profile",texture=["combined","fines","mobile"][j%3];
      $("#surface").value="chronological";$("#method").value="linear";
      $("#bedShape").value=bed;$("#bedContact").value=texture;
      let y=331+64*j+(j>=3?28:0);
      box(50,y-29,1500,58,j%3===2?"#f5e9d9":"#e7efe8",8);
      label(66,y,bed==="terrain"?"2024 LiDAR":"Profile test",25,ink,j%3===0);
      label(355,y,titles[j%3],25,ink);
      for(let i=0;i<2;i++){
        let z=focus[i],n=number(z,105),b=number(z,2);
        label(i===0?1075:1524,y,num(n/SEEDS)+" of "+num(b/SEEDS)+"    ·    "+pct(n,b),25,i===0?primary:secondary,true,"right");
      }
    }
    label(64,763,"Only a field measurement can tell us how fines affect the packing and movement of this gravel.",25,ink,true);
    footer("Counts are means over 16 releases. The profile test assumes up to 0.30 m of missing depth. No bedrock openings were assigned.");
  }
  function breakdown(){
    header("08    /    ALONG THE CREEK","Where did the grains stay?",
      "Each bar splits one zone at its midpoint. Dark colour shows the half that held more grains in all six bed tests.");
    $("#surface").value="chronological";$("#method").value="linear";
    for(let i=0;i<2;i++){
      const z=focus[i],x=50+760*i,col=i===0?primary:secondary,shade=i===0?"#c0d8d2":"#f0d1ba";
      const shares=[];
      for(const shape of ["terrain","profile"]){
        for(const host of ["combined","fines","mobile"]){
          $("#bedShape").value=shape;$("#bedContact").value=host;
          shares.push(100*halfCounts(z,105)[i].held/number(z,105));
        }
      }
      $("#bedShape").value="terrain"; $("#bedContact").value="combined";
      box(x,228,740,493,"#e3ebe2");
      label(x+22,275,"Zone "+zid(z),32,col,true);
      label(x+716,275,"LiDAR and coarse gravel",23,muted,false,"right");
      label(x+22,350,"Upstream",24,ink,true);label(x+716,350,"Downstream",24,ink,true,"right");
      for(const [j,day] of [2,105].entries()){
        const y=427+j*94,all=number(z,day),a=halfCounts(z,day)[0].held;
        const span=544*a/all;
        label(x+22,y,"Day "+day,24,ink,true);
        box(x+151,y-32,span-2,64,i===0?col:shade,7);
        box(x+151+span+2,y-32,542-span,64,i===1?col:shade,7);
        label(x+151+span/2,y,pct(a,all),29,i===0?"white":ink,true,"center");
        label(x+151+(544+span)/2,y,pct(all-a,all),29,i===1?"white":ink,true,"center");
      }
      label(x+22,610,"Day 105 across the six tests",24,muted);
      label(x+22,667,num(Math.min(...shares),1)+"–"+num(Math.max(...shares),1)+"% in the "+(i?"downstream":"upstream")+" half",31,col,true);
    }
    label(52,765,"Much of the difference was present on day 2. Early delivery matters as well as later protection.",25,ink,true);
    footer("Shares divide the grains held on that day. Each zone spans about 144 m. Moving its midpoint by 5 m either way preserved the pattern.");
  }
  function entry(){
    header("09    /    GRAVEL ACCESS","What happens if fewer grains can enter the gravel?",
      "Each test reduces the calculated entry chance at a landing. The charts show day-105 means for the same sequence of flows.");
    $("#surface").value="chronological";$("#method").value="linear";$("#bedContact").value="combined";
    for(let i=0;i<2;i++){
      const x=50+760*i;
      $("#bedShape").value=i?"profile":"terrain";
      box(x,228,740,487,"#e3ebe2");
      label(x+25,276,i?"Profile test":"2024 LiDAR",31,ink,true);
      label(x+487,276,"●  Zone 08",23,primary,true,"right");
      label(x+700,276,"◆  Zone 18",23,secondary,true,"right");
      const y=v=>610-v*3.7;
      for(const h of [0,20,40,60,80]){
        drawLine(c,[[x+82,y(h)],[x+695,y(h)]],"#c2d4c6",1.5);
        label(x+58,y(h),String(h),21,muted,false,"right");
      }
      for(const [j,z] of focus.entries()){
        const points=[], color=j?secondary:primary;
        for(let k=0;k<=4;k++){
          const xx=x+112+k*137;
          $("#gate").value=String(k*25);
          const n=number(z,105)/SEEDS;
          points.push([xx,y(n)]);
          if(!j)label(xx,674,["Closed","25%","50%","75%","Full"][k],23,ink,true,"center");
          if(k)label(xx,y(n)+(j?29:-29),num(n),23,color,true,"center");
        }
        drawLine(c,points,color,4);
        for(const [a,b] of points){
          if(!j)circle(c,a,b,8,primary,"#fff",1.5);
          else{c.save();c.translate(a,b);c.rotate(Math.PI/4);c.fillStyle=secondary;c.fillRect(-6,-6,12,12);c.restore()}
        }
      }
    }
    $("#gate").value="100";
    label(52,762,"Restricting entry can shrink the difference between the zones. With entry closed, neither held a grain.",25,ink,true);
    footer("Nixon described possible silt sealing in 1941. The access levels are assumed. Water seepage cannot tell us how often a gold grain enters a pore.");
  }
  function historical(){
    header("10    /    HISTORICAL BANKS","How well can we locate these simulated stops?",
      "The 1996 span comes from mapped high-water marks. The dots below use the 2024 terrain and coarse gravel in calendar order.");
    for(let i=0;i<2;i++){
      const z=focus[i],x=50+760*i,col=i===0?primary:secondary;
      const row=DATA.banks.find(v=>v.zone===z);
      box(x,228,740,494,"#e3ebe2");
      label(x+22,275,"Zone "+zid(z),32,col,true);
      label(x+716,275,num(row.median_m,2)+" m median span",26,ink,true,"right");
      label(x+22,344,"Fraction of final stops inside the historical span",23,muted);
      const proj=v=>x+38+666*v/100;
      for(let t of [0,25,50,75,100]){
        drawLine(c,[[proj(t),396],[proj(t),543]],"#c5d7cc",1.5);
        label(proj(t),562,t+"%",20,muted,false,"center");
      }
      let y=467;
      drawLine(c,[[proj(row.low_5m_pct),y],[proj(row.high_5m_pct),y]],col,10);
      for(let m of [row.low_5m_pct,row.high_5m_pct]){
        drawLine(c,[[proj(m),y-13],[proj(m),y+13]],col,3);
      }
      circle(c,proj(row.inside_pct),y,12,colors.gold,ink,2);
      label(proj(row.inside_pct),y-46,num(row.inside_pct)+"%",29,ink,true,"center");
      label(x+22,633,"5 m shift in eight directions",24,ink);
      label(x+716,633,num(row.low_5m_pct,0)+"% – "+num(row.high_5m_pct,0)+"%",31,col,true,"right");
      label(x+22,684,"Unshifted    /    "+num(row.inside_n,0)+" of "+num(row.pooled_n,0)+" simulated grains",22,muted);
    }
    label(52,767,"A small shift changes which stops appear inside the banks. The maps cannot locate a natural deposit.",25,ink,true);
    footer("BC TRIM Water Lines   /   24 derived widths across the creek   /   No matched stage, modern soundings or measured gold supply.");
  }
  function intro(){
    state.view="replay";state.day=2;state.layer="bare";
    $("#showGrains").checked=false;$("#showSurvey").checked=true;
    for(const z of focus)map(z,true);
    header("01    /    PUBLIC SURVEYS","Where does simulated gold persist through floods?",
           "Two 144 m sections of Lightning Creek. Public surveys describe the surface gravel and the depth to buried rock.");
    mapped(true);
    label(50,781,"White marks show visible water spans. A field survey of the present underwater bed was unavailable.",24,muted);
    footer("GeoBC topographic LiDAR, June 2024     /     BC ARIS 40787, 39999, 35196 and 36142     /     Maps use EPSG:3157.");
  }
  function end(){
    header("04    /    SENSITIVITY","The starting flow changes which grains arrive",
           "Each experiment uses a separate 35-day gauge record and two repeats. The model releases 5,000 parcels in the first two days.");
    const data=DATA.checks.filter(a=>a.method==="linear");
    const keys=["aligned1938","combined","aligned1940","relief"];
    const labels=["1938  ·  May to June","1939  ·  April to May","1940  ·  June to July","1939  ·  Profile test"];
    label(65,268,"Flow window",24,ink,true);
    label(610,268,"Peak daily flow",24,ink,true,"right");
    label(1065,268,"Zone 08   /   day 105",24,primary,true,"right");
    label(1505,268,"Zone 18   /   day 105",24,secondary,true,"right");
    keys.forEach((k,i)=>{
      let list=data.find(a=>a.key===k)?.values[105],y=342+87*i;
      box(50,y-38,1500,76,k==="combined"?"#dfede5":"#f0f1e9",8);
      label(65,y,labels[i],26,ink,k==="combined");
      if(!list){label(625,y,"Run in progress",24);return}
      label(610,y,num(Math.max(...DATA.flow[k].map(a=>a[1])))+" m³/s",26,ink,false,"right");
      [8,18].forEach((z,j)=>{
        let [n,b]=list[z-1];
        label(j===0?1065:1505,y,num(n)+" of "+num(b)+"   ·   "+pct(n,b),26,j===0?primary:secondary,true,"right");
      });
    });
    label(65,699,"Each row counts only grains already stopped on day 2 that never restarted.",26,ink,true);
    label(65,752,"The profile test assumes up to 0.30 m of missing bed relief. No modern open bedrock slots were verified.",23,muted);
    footer("Water Survey of Canada 08KE004     /     All figures are simulated. They provide no estimate of gold grade or recoverable quantity.");
  }
  const holder=document.createElement("div");
  holder.style="position:absolute;left:-3000px;top:0;width:2000px;height:600px";
  document.body.appendChild(holder);
  for(const [sel,w] of [["#overview",378],["#closeup",1100]]){
    const el=$(sel);holder.appendChild(el);el.style="width:"+w+"px;height:570px";
  }
  return (scene,t,png=false)=>{
    if(scene==="intro")intro();else if(scene==="travel")routeScene(t);else if(scene==="time")simulation(t);else if(scene==="gravel")sensitivity();else if(scene==="halves")breakdown();else if(scene==="access")entry();else if(scene==="banks")historical();else if(scene==="calendar"||scene==="five")calendar(scene==="five"?105:t,scene==="five");else end();
    return board.toDataURL(png?"image/png":"image/jpeg",.94).split(",")[1];
  };
}
