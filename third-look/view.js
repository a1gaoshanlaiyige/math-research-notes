/* Offline controls. All labels and computations stay in this document. */
"use strict";
(() => {
  const el = id => document.getElementById(id);
  const dict = {
    title:["105 阶圆分多面体的极顶点","Polar vertices of the 105th cyclotomic polytope"],
    intro:["从一个分母为 2 的顶点出发，逐个检查它的 1,824 个邻居。每个顶点由三张 5 × 7 的表给出。",
      "Explore one half-integral vertex and all 1,824 of its neighbours. Each vertex is encoded by three 5 × 7 tables."],
    no:["顶点编号","Vertex ID"], prev:["上一张","Previous vertex"], next:["下一张","Next vertex"],
    examples:["跳转示例","Jump to example"],slack:["松弛量 w","Slack w"],change:["与中心之差","Change from centre"],
    increase:["▲ 增大","▲ Increase"],decrease:["▼ 减小","▼ Decrease"],
    legend:["底线标出穿过所选格的三条线。","Lower edges mark the three lines through the selection."],
    auditTitle:["把坐标重排后，哪些顶点属于同一轨道？","Which vertices agree after reordering the axes’ entries?"],
    method:["枚举块和行的 720 种排列，再按列排序。逐张检查分母、线和、顶点秩、邻接和轨道。面的归一化体积取自配套数据。",
      "Check all 720 block and row permutations, then sort columns. Verify denominators, line sums, vertex ranks, adjacency and orbits. Facet volumes come from the data."],
    run:["复核全部 1,825 张表","Check all 1,825 tables"],
    more:["坐标、秩与计数范围","Coordinates, ranks and scope"],
    coord:["中心的编号为 0。其余编号按 CSV 数据行排列。格号为 35i + 7j + k，对应的单位根为 ζ 的 35i + 21j + 15k 次幂。表格显示 w = 1 − f(ζᵐ)。分母 b 是使所有 bw 都为整数的最小正整数。支撑数指从中心的零格中变正的格数。",
      "Vertex 0 is the centre. IDs follow the CSV data rows. Cell 35i + 7j + k represents ζ raised to 35i + 21j + 15k. Slack w = 1 − f(ζᵐ). The denominator b is the least positive integer making every bw integral. Support counts zeros of the centre becoming positive."],
    rank:["在模素数 65,521 下，零格对应的根列张成 48 维，故在有理数上也张成 48 维。两张不同的表若共用秩至少 47 的取等条件，它们位于同一条边上。每张表一共检查 35 + 21 + 15 条线。",
      "The zero-slack columns have rank 48 modulo the prime 65,521 and hence over the rationals. Two distinct vertices sharing tight constraints of rank at least 47 lie on a common edge. Each table has 35 + 21 + 15 lines."],
    counts:["轨道由三个方向分别重排得到，大小为 3,628,800 除以稳定子阶。每个轨道只计一次。整数顶点的权重为零，省略其对偶面的体积。下界是已找到的轨道贡献之和。枚举的完备性和体积公式见论文及 Python 程序。",
      "Orbit size is 3,628,800 divided by the stabilizer order. Each orbit is counted once. Volumes for integral vertices are omitted because their weight is zero. These are lower bounds from known orbits. See the paper and Python code for completeness and volume calculations."],
    credits:["原始表格及计数比较出自 a1gaoshanlaiyige 的研究稿。OpenAI Codex 协助推导邻域和体积、开发复算程序并整理预印本。尚未经外部同行评议。",
      "The central table and counting comparison are from the research notes of a1gaoshanlaiyige. OpenAI Codex assisted with the new neighbourhood and volume calculations, verification software and preprint. No external peer review."],
    paper:["论文 PDF","Paper (PDF)"],code:["证明与程序","Proofs and code"],csv:["数据 CSV","Data (CSV)"],
    centre:["中心","Centre"],den:["分母","Denominator"],big:["非整数邻面最大体积","Max. nonintegral volume"],
    range:["编号应为 0 至 1,824 的整数。","Choose an integer from 0 to 1,824."],
    orbit:["轨道编号","Orbit ID"],size:["轨道大小","Orbit size"],active:["零格数","Zeros"],support:["支撑数","Support"],
    volume:["对偶面体积","Facet volume"],blank:["整数顶点省略体积","Volume omitted for integral vertices"],
    point:["格","Cell"],start:["中心值","Centre"],now:["本格","Selected"],block:["块","Block"],
    i:["沿 i 求和","Along i"],j:["沿 j 求和","Along j"],k:["沿 k 求和","Along k"],
    ok:["条线的和全部正确","line sums verified"],full:["顶点秩","Vertex rank"],shared:["与中心共用的秩","Shared rank"],
    verified:["复核通过","Checks passed"],fail:["数据核验失败","Data check failed"],seen:["已核","Checked"]
  };
  let en = Number(!navigator.language.toLowerCase().startsWith("zh"));
  let id=0, focus=4, changes=false, report=null, busy=false;
  const T = k => dict[k][en];
  const fmt = x => x.toLocaleString("en-US");
  const frac = (x,b,sign=false) => {
    const g=Polar.gcd(x,b);
    return (x<0?"−":(sign&&x>0?"+":""))+Math.abs(x/g)+(b===g?"":"/"+b/g);
  };
  const diff = (r,t) => r.x[t]*2-centre.x[t]*r.b;
  const error = msg => {el("error").hidden=!msg; el("error").textContent=msg;};
  let rows;
  try {rows=Polar.parse(el("data").textContent);}
  catch(e){error(T("fail")+" · "+e.message);return;}
  const centre = rows[0], buttons=[], blocks=[];
  const examples = [0,1,757,1674,1810,800];
  const create = (kind,parent,cl) => {
    const item=document.createElement(kind);
    if(cl) item.className=cl;
    parent.appendChild(item);
    return item;
  };
  for(let i=0;i<3;i++){
    const slice=create("section",el("slices"),"slice");
    const h=create("h2",slice);
    blocks.push(create("b",h));
    create("span",h).textContent="j ↓   k →";
    const grid=create("div",slice,"matrix");
    for(let j=0;j<35;j++){
      const t=35*i+j, btn=create("button",grid,"tile");
      btn.type="button";
      btn.onclick=()=>{focus=t;draw();};
      btn.addEventListener("keydown",e=>{
        const d={ArrowLeft:-1,ArrowRight:1,ArrowUp:-7,ArrowDown:7}[e.key];
        if(d && buttons[t+d]) {
          e.preventDefault();
          focus=t+d;
          buttons[focus].focus();
          draw();
        }
      });
      buttons.push(btn);
    }
  }
  function result(){
    if(!report) return;
    const r=report;
    el("answer").textContent=T("verified")+" · "+(en?
      fmt(r.distinct)+" distinct vertices in "+fmt(r.classes)+" orbits including the centre. Their permutations give "+fmt(r.total)+" vertices, including "+fmt(r.nonintegral)+" nonintegral ones.":
      "含中心共 "+fmt(r.distinct)+" 个不同顶点，分属 "+fmt(r.classes)+" 个轨道。重排后共得到 "+fmt(r.total)+" 个顶点，其中 "+fmt(r.nonintegral)+" 个为非整数顶点。")+
      " 2h′(1) − 48h(1) ≥ "+fmt(r.lower)+(en?".":"。");
  }
  function labels(){
    document.documentElement.lang=en?"en":"zh-Hans";
    document.title=T("title")+" · MRN 03";
    document.querySelectorAll("[data-text]").forEach(a=>a.textContent=T(a.dataset.text));
    el("lang").textContent=en?"中文":"English";
    el("lang").lang=en?"zh-Hans":"en";
    for(const k of ["prev","next","examples"]) el(k).setAttribute("aria-label",T(k));
    el("examples").replaceChildren();
    el("examples").add(new Option(T("examples"),""));
    examples.forEach((n,i)=>el("examples").add(new Option(
      (n===0?T("centre"):i===5?T("big"):T("den")+" "+rows[n].b)+"  ·  #"+n,n)));
    blocks.forEach((b,i)=>b.textContent=T("block")+" i = "+i);
    result();
  }
  function draw(){
    const r=rows[id];
    let tests;
    try {tests=Polar.check(r,centre);}
    catch(e){error(T("fail")+" · "+e.message);return;}
    if(el("index").valueAsNumber!==id) el("index").value=id;
    el("prev").disabled=id===0;
    el("next").disabled=id===rows.length-1;
    el("examples").value=examples.includes(id)?String(id):"";
    el("absolute").setAttribute("aria-pressed",String(!changes));
    el("changes").setAttribute("aria-pressed",String(changes));
    el("stats").replaceChildren();
    for(const [key,val] of [["den",r.b],["orbit",r.orbit],["size",Polar.groupSize/r.stab],
        ["active",r.active],["support",r.support],["volume",r.volume||null]]){
      const wrap=create("div",el("stats"));
      create("dt",wrap).textContent=T(key);
      const dd=create("dd",wrap);
      dd.textContent=val===null?"—":fmt(val);
      if(val===null) dd.setAttribute("aria-label",T("blank"));
    }
    const lines=[0,1,2].map(a=>Polar.axisLine(focus,a));
    const active=new Set(lines.flat());
    buttons.forEach((btn,t)=>{
      const d=diff(r,t), printed=changes?frac(d,2*r.b,true):frac(r.x[t],r.b);
      btn.className="tile "+(d>0?"plus":d<0?"minus":r.x[t]?"":"zero")+(active.has(t)?" line":"");
      btn.setAttribute("aria-pressed",String(t===focus));
      btn.textContent=printed;
      btn.setAttribute("aria-label",T("point")+" "+t+", ("+Polar.cell(t).join(",")+
        "), w "+frac(r.x[t],r.b)+", Δ "+frac(d,2*r.b,true));
    });
    const [i,j,k]=Polar.cell(focus);
    const m=(35*i+21*j+15*k)%105;
    el("scope").textContent=(id?"#"+id:T("centre")+" #0")+" · "+(changes?"Δw":"w");
    el("point").textContent=T("point")+" "+focus+"   ("+[i,j,k].join(", ")+")   ·   ζ";
    create("sup",el("point")).textContent=m;
    el("delta").textContent=T("start")+" "+frac(centre.x[focus],2)+" → "+
      T("now")+" "+frac(r.x[focus],r.b)+"   ·   Δ "+frac(diff(r,focus),2*r.b,true);
    el("axes").replaceChildren();
    lines.forEach((line,a)=>{
      const card=create("div",el("axes"),"axis");
      card.textContent=T("ijk"[a])+(changes?"   Δw":"   w");
      const parts=line.map(t=>changes?diff(r,t):r.x[t]), scale=changes?2*r.b:r.b;
      const exp=parts.map((p,k)=>k?(p<0?"−":"+")+Math.abs(p):String(p)).join("");
      create("div",card).textContent=(scale===1?exp:"("+exp+")/"+scale)+" = "+frac(Polar.sum(parts),scale);
    });
    el("status").textContent="✓  "+tests.good+" "+T("ok")+"   ·   "+T("full")+" "+tests.full+
      (id?"   ·   "+T("shared")+" "+tests.shared:"");
  }
  function go(n){
    if(!Number.isInteger(n)||n<0||n>=rows.length){error(T("range"));el("index").value=id;return;}
    error("");
    id=n;
    draw();
  }
  el("prev").onclick=()=>go(id-1);
  el("next").onclick=()=>go(id+1);
  el("index").onchange=e=>go(e.target.valueAsNumber);
  el("index").onkeydown=e=>{if(e.key==="Enter") e.currentTarget.blur();};
  el("examples").onchange=e=>{if(e.target.value!=="") go(Number(e.target.value));};
  el("absolute").onclick=()=>{changes=false;draw();};
  el("changes").onclick=()=>{changes=true;draw();};
  el("lang").onclick=()=>{en=1-en;labels();draw();};
  el("audit").onclick=()=>{
    if(busy) return;
    busy=true;
    report=null;
    el("audit").disabled=true;
    el("answer").textContent="";
    let n=0;
    const a=Polar.audit(rows);
    function batch(){
      const end=performance.now()+24;
      try {
        do {a.add(rows[n++]);} while(n<rows.length && performance.now()<end);
        if(n<rows.length){
          el("answer").textContent=T("seen")+" "+fmt(n)+" / "+fmt(rows.length);
          setTimeout(batch,0);
          return;
        }
        report=a.finish();
        result();
      } catch(e) {el("answer").textContent=T("fail")+" · "+e.message;}
      busy=false;
      el("audit").disabled=false;
    }
    batch();
  };
  labels();
  draw();
})();
