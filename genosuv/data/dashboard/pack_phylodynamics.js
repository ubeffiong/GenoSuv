/* Pack 'phylodynamics': phylogeography and transmission (workstream D). Layout of the panels the builder computes, plus the renderers specific to this pack
   (prefix pd_). Every number comes from the embedded JSON; nothing here generates data. Colours are the framework's tokens (categories take the pack's fixed
   place order, never their rank in a chart). */
GS.pack({id:'phylodynamics',title:'Phylogeography and transmission',tabs:[
 {id:'overview',panels:[{id:'framing',wide:12},{id:'tree',wide:12},{id:'sampling',wide:6},{id:'onset',wide:6},{id:'pg_sampling_bias',wide:12}]},
 {id:'dating',panels:[{id:'dating_gate',wide:12},{id:'tmrca',wide:7},{id:'timeline',wide:5},{id:'clades',wide:12}]},
 {id:'spatial',panels:[{id:'perm',wide:12},{id:'mantel',wide:12},{id:'within_between',wide:6},{id:'ancestral',wide:6},{id:'pg_introductions',wide:7},{id:'pg_dispersal',wide:12},{id:'pg_route_stability',wide:5}]},
 {id:'direction',panels:[{id:'routes',wide:7},{id:'jumps',wide:5},{id:'transitions',wide:12},{id:'external',wide:6},{id:'beast_card',wide:6}]},
 {id:'demography',panels:[{id:'skygrid',wide:12},{id:'ne_summary',wide:7},{id:'season',wide:5}]},
 {id:'clusters',panels:[{id:'cluster_struct',wide:7},{id:'years',wide:5},{id:'pg_cluster_cards',wide:12},{id:'pg_cluster_trend',wide:12}]},
 {id:'h2h',panels:[{id:'evidence',wide:12},{id:'pairs',wide:6},{id:'transmission',wide:6},{id:'epi_models',wide:12},{id:'pg_onset_sensitivity',wide:12}]},
 {id:'limits',panels:[{id:'missing',wide:6},{id:'cancannot',wide:6}]}
]});
(function(){
const D=GS.draw,H=D.H,S=D.S,esc=D.esc,fmt=D.fmt,hover=D.hover;
const none=(el,t)=>H('div',{class:'empty'},el,t||'Nothing to show.');
const yr=v=>v==null?'':(Math.round(v*10)/10).toFixed(1);
const seg=(el,keys,draw)=>{const row=H('div',{class:'btnrow'},el),box=H('div',null,el);let cur=keys[0];
  const go=()=>{box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));draw(box,cur);};
  if(keys.length>1)keys.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s+' segment');b.onclick=()=>{cur=s;go();};});else row.remove();go();};

/* ---- numeric matrix with a chosen number of decimals (outlined cells = the diagonal or supported routes) ---- */
GS.renderer('pd_matrix',(el,d,c)=>{const nums=[].concat(...d.cells).filter(v=>typeof v==='number');const mx=Math.max(1e-9,...nums);const dec=d.dec==null?2:d.dec;
  D.heat(el,c,d.rows,d.cols,(i,j)=>d.cells[i][j],{domain:[0,mx],diag:d.diag,col_title:d.col_title,row_title:d.row_title,sep:' / ',fmt:v=>v.toFixed(dec),aria:d.title});
  if(d.interpretation)H('div',{class:'note'},el,d.interpretation);if(d.caveat)H('div',{class:'note warn'},el,String(d.caveat).split(' | ')[0]);});

/* ---- plain paragraphs ---- */
GS.renderer('callout',(el,d,c)=>{d.paras.forEach(t=>H('p',{style:'margin:0 0 8px;font-size:13px;line-height:1.55'},el,t));});

/* ---- tree: dated (calendar axis) or undated (substitutions per site); tips by place ---- */
GS.renderer('pd_ptree',(el,d,c)=>{const tr=c.shared.ptrees;seg(el,d.segments,(box,sg)=>{const T=tr[sg],nodes=T.nodes,L=D.layoutTree(nodes);
  const places=d.cats.concat(nodes.some(n=>n[3]&&n[5]==='Other')?['Other']:[]);D.legend(box,places.map(p=>({color:c.catColor(p),label:p})).concat(nodes.some(n=>n[6])?[{color:'var(--c-ref)',label:'reference genome'}]:[]));
  const W=820,rh=Math.max(3,Math.min(13,560/L.nleaf)),Ht=L.nleaf*rh+58,x0=16,x1=W-(rh>=9?130:24);const svg=c.svg(box,W,Ht,'tree of the '+sg+' segment');
  const colorOf=n=>n[6]?'var(--c-ref)':c.catColor(n[5]||'Unknown');
  D.drawTree(svg,nodes,L,x0,x1,10,rh,1,colorOf,{labels:true,catName:'cluster'});
  const ay=L.nleaf*rh+16;const sx=D.linear(0,L.maxd,x0,x1);
  if(T.dated){const dd=T.dates,root=dd[nodes.findIndex(n=>n[0]<0)];let base=root;if(base==null){const td=nodes.map((n,i)=>(!n[3]||n[6]?null:dd[i])).filter(v=>v!=null);base=td.length?Math.max(...td)-L.maxd:0;}
    const tk=D.ticks(base,base+L.maxd,6);const g=S('g',{class:'axis'},svg);S('line',{x1:x0,x2:x1,y1:ay,y2:ay},g);tk.forEach(v=>{const x=sx(v-base);S('line',{x1:x,x2:x,y1:ay,y2:ay+4},g);S('text',{x:x,y:ay+16,'text-anchor':'middle'},g,String(Math.round(v*10)/10));});S('text',{x:(x0+x1)/2,y:ay+32,'text-anchor':'middle',class:'mut'},g,'calendar year (TreeTime dates)');}
  else{const wpx=x1-x0;const sv=[0.0001,0.0005,0.001,0.005,0.01,0.05,0.1].find(v=>v/L.maxd*wpx>=40&&v/L.maxd*wpx<=wpx*0.3)||0.001;S('line',{x1:x0,x2:x0+sv/L.maxd*wpx,y1:ay+8,y2:ay+8,style:'stroke:var(--ink)','stroke-width':2},svg);S('text',{x:x0+2,y:ay+4,class:'mut',style:'font-size:9.5px'},svg,sv+' substitutions per site (not a date)');}
  H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,sg+': '+T.n_tips+' tips · '+(T.dated?'time-scaled tree':'not time-scaled: no dating was run for this segment')+' · places with fewer than k genomes are pooled as Other');});});

/* ---- gate: is a dated analysis justified? ---- */
GS.renderer('pd_gate',(el,d,c)=>{d.segments.forEach(s=>{H('div',{class:'mut',style:'font-weight:700;margin:6px 0 4px'},el,s.segment+' segment');
  const g=H('div',{class:'cards'},el);const card=(l,v,i,f)=>{const k=H('div',{class:'card'},g);H('div',{class:'l'},k,l);const vv=H('div',{class:'v',style:'font-size:16px'},k);H('span',{class:'flag '+f},vv,v);H('div',{class:'i'},k,i);};
  card('Clock-signal test',s.ok?'temporal signal':'not established',s.verdict+(s.p!=null?' · p='+fmt.p(s.p):'')+(s.n?' · '+s.n+' tips':'')+(s.span!=null?' · span '+Number(s.span).toFixed(1)+' y':''),s.ok?'f-ok':'f-warn');
  card('TreeTime cross-check',s.treetime,'consistency check against the in-house regression; not independent',/checked/.test(s.treetime)?'f-ok':/not run|unchecked/.test(s.treetime)?'f-info':'f-warn');
  card('BEAST chain',s.beast,s.beast==='converged'?'ESS at least 200 for the key parameters':s.beast==='not converged'?'do not interpret these numbers':'step not run',s.beast==='converged'?'f-ok':s.beast==='not run'?'f-info':'f-bad');
  H('div',{class:'note'+(s.ok?'':' warn'),style:'margin-top:8px'},el,s.plain);});});

/* ---- tMRCA with intervals, coloured by the depth class setting ---- */
GS.renderer('pd_tmrca',(el,d,c)=>{const rows=d.rows,W=700,lm=190,rm=24,rh=26,Ht=rows.length*rh+54;const svg=c.svg(el,W,Ht,'common-ancestor dates with intervals');
  const vals=[].concat(...rows.map(r=>[r.mean,r.lo,r.hi,d.latest]).map(a=>a.filter(v=>v!=null)));const x=D.linear(Math.min(...vals)-0.3,Math.max(...vals)+0.3,lm,W-rm);
  const cls={deep:'var(--s700)',moderate:'var(--s400)',shallow:'var(--s250)'};
  D.legend(el,[{color:cls.deep,label:'deep: more than '+d.deep+' y before the latest sample'},{color:cls.moderate,label:'moderate'},{color:cls.shallow,label:'shallow: less than '+d.shallow+' y'},{color:'var(--panel)',stroke:1,label:'open marker: temporal signal not established'}]);
  const g=S('g',{class:'grid'},svg);x.ticks(6).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));
  rows.forEach((r,i)=>{const y=i*rh+rh/2;S('text',{x:lm-8,y:y+4,'text-anchor':'end',class:'lbl'},svg,r.label.length>28?r.label.slice(0,27)+'…':r.label);
    if(r.lo!=null&&r.hi!=null)S('line',{x1:x(r.lo),x2:x(r.hi),y1:y,y2:y,style:'stroke:'+(cls[r.cls]||'var(--c-other)'),'stroke-width':3.2,'stroke-linecap':'round'},svg);
    const dot=S('circle',{cx:x(r.mean),cy:y,r:5.5,style:'fill:'+(r.gate?(cls[r.cls]||'var(--c-other)'):'var(--panel)')+';stroke:'+(cls[r.cls]||'var(--c-other)')+';stroke-width:2'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(r.label)+'</b><br>'+yr(r.mean)+(r.lo!=null?' (interval '+yr(r.lo)+' to '+yr(r.hi)+')':' (no interval)')+'<br>'+(r.yb!=null?r.yb+' years before the latest sample · '+esc(r.cls||''):'')+'<br>'+esc(r.source)+(r.gate?'':'<br>temporal signal not established')+(r.n?'<br>'+r.n+' genomes':''));});
  const g2=S('g',{class:'axis'},svg);const ay=rows.length*rh+4;S('line',{x1:lm,x2:W-rm,y1:ay,y2:ay},g2);x.ticks(6).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:ay,y2:ay+4},g2);S('text',{x:x(v),y:ay+16,'text-anchor':'middle'},g2,String(Math.round(v*10)/10));});S('text',{x:(lm+W-rm)/2,y:ay+32,'text-anchor':'middle',class:'mut'},g2,'calendar year');
  if(d.latest!=null){S('line',{x1:x(d.latest),x2:x(d.latest),y1:0,y2:ay,stroke:'var(--c8)','stroke-dasharray':'4 3','stroke-width':1.3},svg);S('text',{x:x(d.latest)-4,y:10,'text-anchor':'end',style:'fill:var(--c8);font-size:10px'},svg,'latest sample');}});

/* ---- introduction timeline: one row per place ---- */
GS.renderer('pd_timeline',(el,d,c)=>{const places=d.places,rows=places.length,W=520,lm=100,rm=20,rh=34,Ht=rows*rh+54;const svg=c.svg(el,W,Ht,'cluster ancestor dates by place');
  const vals=[].concat(...d.points.map(p=>[p.mean,p.lo,p.hi].filter(v=>v!=null)));const x=D.linear(Math.min(...vals)-0.3,Math.max(...vals)+0.3,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows*rh},g));
  places.forEach((p,i)=>{const y=i*rh+rh/2;S('text',{x:lm-8,y:y+4,'text-anchor':'end',class:'lbl'},svg,p);
    d.points.filter(q=>q.place===p).forEach((q,j)=>{const yy=y+((j%3)-1)*7;if(q.lo!=null&&q.hi!=null)S('line',{x1:x(q.lo),x2:x(q.hi),y1:yy,y2:yy,style:'stroke:'+c.catColor(p),'stroke-width':2.2,opacity:.7},svg);
      const dot=S('circle',{cx:x(q.mean),cy:yy,r:5,style:'fill:'+(d.gate_ok?c.catColor(p):'var(--panel)')+';stroke:'+c.catColor(p)+';stroke-width:2'},svg);dot.setAttribute('tabindex','0');hover(dot,()=>'<b>'+esc(p)+' · cluster '+esc(q.cluster)+'</b><br>'+yr(q.mean)+(q.lo!=null?' ('+yr(q.lo)+' to '+yr(q.hi)+')':'')+'<br>'+q.n+' genomes<br>'+esc(q.src));});});
  const ay=rows*rh+4,g2=S('g',{class:'axis'},svg);S('line',{x1:lm,x2:W-rm,y1:ay,y2:ay},g2);x.ticks(5).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:ay,y2:ay+4},g2);S('text',{x:x(v),y:ay+16,'text-anchor':'middle'},g2,String(Math.round(v*10)/10));});S('text',{x:(lm+W-rm)/2,y:ay+32,'text-anchor':'middle',class:'mut'},g2,'calendar year of the cluster\'s common ancestor');});

/* ---- permutation test: observed against what shuffling gives ---- */
GS.renderer('pd_perm',(el,d,c)=>{Object.keys(d.segments).forEach(sg=>{const s=d.segments[sg];H('div',{class:'mut',style:'font-weight:700;margin:6px 0 4px'},el,sg+' segment · '+(s.tips!=null?s.tips+' genomes with a place · ':'')+s.n_states+' places');
  const W=640,Ht=76,lm=20,rm=20;const svg=c.svg(el,W,Ht,'observed place changes against shuffled');const hi=Math.max(s.observed||0,s.null_mean||0)*1.15||1;const x=D.linear(0,hi,lm,W-rm);
  S('rect',{x:x(s.null_p5),y:20,width:Math.max(2,x(s.null_mean)-x(s.null_p5)),height:14,rx:3,style:'fill:var(--c-mixed)'},svg);S('text',{x:x(s.null_p5),y:15,class:'mut',style:'font-size:10px'},svg,'shuffled tips: 5th percentile to mean ('+fmt.n(s.null_p5)+' to '+fmt.n(s.null_mean)+')');
  const dot=S('circle',{cx:x(s.observed),cy:27,r:7,style:'fill:var(--c1);stroke:var(--panel);stroke-width:2'},svg);dot.setAttribute('tabindex','0');hover(dot,()=>'observed place changes: '+fmt.n(s.observed)+'<br>p = '+fmt.p(s.p));
  S('text',{x:x(s.observed),y:52,'text-anchor':'middle',style:'fill:var(--c1);font-weight:700;font-size:11px'},svg,'observed '+fmt.n(s.observed));
  const ax=S('g',{class:'axis'},svg);x.ticks(6).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:38,y2:42},ax);S('text',{x:x(v),y:Ht-1,'text-anchor':'middle',style:'font-size:10px'},ax,fmt.n(v));});
  H('div',{style:'font-size:12.5px;margin:2px 0 4px'},el,'p = '+fmt.p(s.p)+' ('+fmt.n(s.permutations)+' shuffles) · '+(s.interpretation||''));if(s.caveat)H('div',{class:'note warn'},el,s.caveat.split(' | ')[0]);});});

/* ---- ancestral place probabilities ---- */
GS.renderer('pd_probbars',(el,d,c)=>{D.legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const W=620,lm=170,rm=50,rh=28,Ht=d.rows.length*rh+8;const svg=c.svg(el,W,Ht,'posterior probability of each place');
  d.rows.forEach((r,i)=>{const y=i*rh+3,bh=rh-9;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.length>26?r.group.slice(0,25)+'…':r.group);let x=lm;
    d.cats.filter(k=>r.parts[k]).forEach(k=>{const w=(W-lm-rm)*r.parts[k];const rc=S('rect',{x:x,y:y,width:Math.max(0.5,w-1),height:bh,rx:2,style:'fill:'+c.catColor(k)},svg);rc.setAttribute('tabindex','0');hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k].toFixed(2));x+=w;});
    S('text',{x:W-rm+6,y:y+bh/2+4,class:'mut'},svg,(r.parts[r.top]*100).toFixed(0)+'% '+(r.top.length>8?r.top.slice(0,7)+'…':r.top));});});

/* ---- routes: expected jumps with intervals, Bayes factor, supported or not ---- */
GS.renderer('pd_routes',(el,d,c)=>{const rows=d.rows,W=660,lm=210,rm=84,rh=26,Ht=rows.length*rh+40;const svg=c.svg(el,W,Ht,'routes ranked by Bayes factor');
  const mx=Math.max(1e-6,...rows.map(r=>Math.max(r.hi!=null?r.hi:0,r.jumps||0)))*1.1;const x=D.linear(0,mx,lm,W-rm);D.legend(el,[{color:'var(--c1)',label:'supported (Bayes factor at least '+d.min_bf+' and inclusion at least 0.5)'},{color:'var(--c-other)',label:'not supported'}]);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));
  rows.forEach((r,i)=>{const y=i*rh+4,bh=rh-10;const lab=r.from+' → '+r.to;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,lab.length>32?lab.slice(0,31)+'…':lab);
    const col=r.supported==='yes'?'var(--c1)':'var(--c-other)';const b=S('rect',{x:lm,y:y,width:Math.max(1,x(r.jumps||0)-lm),height:bh,rx:3,style:'fill:'+col},svg);b.setAttribute('tabindex','0');
    hover(b,()=>'<b>'+esc(lab)+'</b><br>expected jumps '+fmt.num(r.jumps,2)+(r.lo!=null?' ('+fmt.num(r.lo,2)+' to '+fmt.num(r.hi,2)+')':'')+'<br>inclusion probability '+fmt.num(r.inclusion,2)+'<br>Bayes factor '+(r.bf!=null?fmt.num(r.bf,1):'not computed'));
    if(r.lo!=null&&r.hi!=null)S('line',{x1:x(r.lo),x2:x(r.hi),y1:y+bh/2,y2:y+bh/2,stroke:'var(--ink)','stroke-width':1.3},svg);
    S('text',{x:W-rm+8,y:y+bh/2+4,class:'mut'},svg,'BF '+(r.bf!=null?(r.bf>=1000?'>1000':fmt.num(r.bf,1)):'n/a'));});
  const ax=S('g',{class:'axis'},svg);const ay=rows.length*rh+2;S('line',{x1:lm,x2:W-rm,y1:ay,y2:ay},ax);x.ticks(5).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:ay,y2:ay+4},ax);S('text',{x:x(v),y:ay+16,'text-anchor':'middle'},ax,fmt.n(v));});S('text',{x:(lm+W-rm)/2,y:ay+32,'text-anchor':'middle',class:'mut'},ax,'expected number of jumps (Markov jumps)');});

/* ---- skygrid: log scale, interval band, season shading, cases in a strip (no second axis) ---- */
GS.renderer('pd_skygrid',(el,d,c)=>{seg(el,Object.keys(d.segments),(box,sg)=>{const s=d.segments[sg],E=s.epochs;const casesH=d.cases?84:0,W=c.wide>=12?980:640,Ht=320+casesH,lm=60,rm=16,tm=12,bm=48+casesH;const svg=c.svg(box,W,Ht,'effective population size over time, '+sg);
  const x0=E[0].from,x1=E[E.length-1].to;const x=D.linear(x0,x1,lm,W-rm);const lg=v=>Math.log10(Math.max(v,1e-12));const lo=Math.min(...E.map(e=>lg(e.lo!=null?e.lo:e.median))),hi=Math.max(...E.map(e=>lg(e.hi!=null?e.hi:e.median)));const y=D.linear(Math.floor(lo),Math.ceil(hi),Ht-bm,tm);
  for(let yy=Math.floor(x0);yy<=Math.ceil(x1);yy++){(d.season||[]).forEach(m=>{const a=yy+(m-1)/12,b=yy+m/12;if(b<x0||a>x1)return;S('rect',{x:x(Math.max(a,x0)),y:tm,width:Math.max(0.5,x(Math.min(b,x1))-x(Math.max(a,x0))),height:Ht-bm-tm,style:'fill:var(--c4);opacity:.14'},svg);});}
  const gg=S('g',{class:'grid'},svg);for(let e=Math.floor(lo);e<=Math.ceil(hi);e++)S('line',{x1:lm,x2:W-rm,y1:y(e),y2:y(e)},gg);
  const ay=S('g',{class:'axis'},svg);for(let e=Math.floor(lo);e<=Math.ceil(hi);e++)S('text',{x:lm-6,y:y(e)+4,'text-anchor':'end'},ay,'10^'+e);S('text',{x:14,y:(Ht-bm+tm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(Ht-bm+tm)/2+')'},ay,'Ne × generation time (log scale)');
  const up=[],dn=[];E.forEach(e=>{up.push(x(e.from)+','+y(lg(e.hi!=null?e.hi:e.median)),x(e.to)+','+y(lg(e.hi!=null?e.hi:e.median)));dn.push(x(e.from)+','+y(lg(e.lo!=null?e.lo:e.median)),x(e.to)+','+y(lg(e.lo!=null?e.lo:e.median)));});
  S('polygon',{points:up.concat(dn.reverse()).join(' '),style:'fill:var(--c1);opacity:.18'},svg);
  const pts=[];E.forEach(e=>{pts.push(x(e.from)+','+y(lg(e.median)),x(e.to)+','+y(lg(e.median)));});S('polyline',{points:pts.join(' '),fill:'none',style:'stroke:var(--c1)','stroke-width':2.2},svg);
  const ov=S('rect',{x:lm,y:tm,width:W-lm-rm,height:Ht-bm-tm,fill:'transparent'},svg);ov.addEventListener('mousemove',ev=>{const r=svg.getBoundingClientRect();const px=(ev.clientX-r.left)/r.width*W;const yv=x0+(px-lm)/(W-lm-rm)*(x1-x0);const e=E.find(q=>yv>=q.from&&yv<=q.to)||E[E.length-1];GS.draw.tip.show(ev,'<b>'+yr(e.from)+' to '+yr(e.to)+'</b><br>median '+fmt.n(e.median)+(e.lo!=null?'<br>95% HPD '+fmt.n(e.lo)+' to '+fmt.n(e.hi):''));});ov.addEventListener('mouseleave',GS.draw.tip.hide);
  const gx=S('g',{class:'axis'},svg),by=Ht-bm;S('line',{x1:lm,x2:W-rm,y1:by,y2:by},gx);x.ticks(7).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:by,y2:by+4},gx);S('text',{x:x(v),y:by+16,'text-anchor':'middle'},gx,String(Math.round(v*100)/100));});S('text',{x:(lm+W-rm)/2,y:by+32,'text-anchor':'middle',class:'mut'},gx,'calendar year');
  if(d.cases){const cm=Math.max(...d.cases.map(q=>q[1]),1),top=by+62,hh=casesH-34;const sc=D.linear(0,cm,top+hh,top);d.cases.forEach(q=>{if(q[0]<x0||q[0]>x1)return;S('rect',{x:x(q[0])-1.5,y:sc(q[1]),width:3,height:top+hh-sc(q[1]),style:'fill:var(--c2)'},svg);});S('text',{x:lm,y:top-6,class:'mut',style:'font-size:10px'},svg,'reported cases per month (own scale, maximum '+fmt.n(cm)+')');}
  D.legend(box,[{color:'var(--c1)',label:'median (line) and 95% HPD (band)'},{color:'var(--c4)',label:'assumed season (months '+(d.season||[]).join(', ')+')'}].concat(d.cases?[{color:'var(--c2)',label:'reported cases (separate strip)'}]:[]));
  if(!s.gate_ok)H('div',{class:'note warn'},box,'Temporal signal is not established for this segment: the time axis rests on the dating model.');});});

/* ---- two years: reuse the stacked-share renderer, add the test line ---- */
GS.renderer('pd_years',(el,d,c)=>{GS.renderers.stackpct(el,{cats:d.cats,rows:d.rows,title:d.title},c);D.table(el,d.table,{});H('div',{class:'mut',style:'font-size:12px;margin-top:6px'},el,d.test);});

/* ---- evidence grades ---- */
const GR={'pattern consistent with local chains':'f-info','pattern consistent with repeated independent introductions':'f-warn','mixed':'f-info','insufficient data':'f-bad'};
GS.renderer('pd_grades',(el,d,c)=>{const sc=H('div',{class:'scroll'},el),tb=H('table',{class:'t'},sc),hr=H('tr',null,H('thead',null,tb));d.clusters.columns.forEach(x=>H('th',{scope:'col'},hr,x));const bd=H('tbody',null,tb);
  d.clusters.rows.forEach(r=>{const tr=H('tr',null,bd);r.forEach((v,i)=>{const td=H('td',null,tr);if(i===3){H('span',{class:'flag '+(GR[v]||'f-info')},td,v);}else td.textContent=typeof v==='number'?fmt.n(v):v;});});
  H('div',{class:'mut',style:'font-weight:700;margin:14px 0 4px'},el,'By place');D.table(el,d.places,{});});

/* ---- days between close pairs ---- */
GS.renderer('pd_pairs',(el,d,c)=>{const rows=d.bins,W=560,lm=110,rm=60,rh=26,Ht=rows.length*rh+40;const svg=c.svg(el,W,Ht,'days between genetically close pairs');const mx=Math.max(1,...rows.map(r=>r.n||0))*1.1;const x=D.linear(0,mx,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));
  rows.forEach((r,i)=>{const y=i*rh+4,bh=rh-10;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.label);
    if(r.n==null){S('text',{x:lm+4,y:y+bh/2+4,class:'mut'},svg,'<k (not shown)');return;}
    const b=S('rect',{x:lm,y:y,width:Math.max(1,x(r.n)-lm),height:bh,rx:3,style:'fill:var(--c1)'},svg);b.setAttribute('tabindex','0');hover(b,()=>'<b>'+esc(r.label)+'</b><br>'+r.n+' pairs');S('text',{x:x(r.n)+6,y:y+bh/2+4,class:'mut'},svg,String(r.n));});
  const ax=S('g',{class:'axis'},svg),ay=rows.length*rh+2;S('line',{x1:lm,x2:W-rm,y1:ay,y2:ay},ax);x.ticks(5).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:ay,y2:ay+4},ax);S('text',{x:x(v),y:ay+16,'text-anchor':'middle'},ax,fmt.n(v));});S('text',{x:(lm+W-rm)/2,y:ay+32,'text-anchor':'middle',class:'mut'},ax,'pairs within '+d.snps+' SNPs, by days between dates');});

/* ---- can / cannot ---- */
GS.renderer('pd_cancannot',(el,d,c)=>{const g=H('div',{style:'display:grid;gap:12px;grid-template-columns:repeat(auto-fit,minmax(240px,1fr))'},el);
  [['This analysis can',d.can,'f-ok'],['This analysis cannot',d.cannot,'f-bad']].forEach(([t,list,f])=>{const b=H('div',null,g);H('span',{class:'flag '+f},b,t);const u=H('ul',{style:'margin:8px 0 0;padding-left:18px;font-size:12.5px;line-height:1.55'},b);list.forEach(x=>H('li',null,u,x));});});
})();
(function(){
const D=GS.draw,H=D.H,S=D.S,esc=D.esc,fmt=D.fmt;
/* arrivals per place: genomes sequenced there, beside the fewest changes of place the tree needs */
GS.renderer('pg_intro',(el,d,c)=>{
  const rows=d.rows||[];if(!rows.length)return H('div',{class:'empty'},el,'Nothing to show.');
  D.legend(el,[{color:'var(--bar)',label:'genomes sequenced there'},{color:'var(--c4)',label:'fewest arrivals the tree needs'}]);
  const W=660,lm=140,rm=96,rh=38,Ht=rows.length*rh+16;
  const svg=c.svg(el,W,Ht,'arrivals per place');
  const mx=Math.max(...rows.map(r=>r.genomes));const x=D.linear(0,mx,lm,W-rm);
  rows.forEach((r,i)=>{const y=i*rh+10,g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('text',{x:lm-10,y:y+14,'text-anchor':'end',class:'lbl'},g,r.label+(r.is_root?' ★':''));
    S('rect',{x:lm,y:y,width:Math.max(1,x(r.genomes)-lm),height:11,style:'fill:var(--bar)'},g);
    S('rect',{x:lm,y:y+13,width:Math.max(1,x(r.arrivals)-lm),height:11,style:'fill:var(--c4)'},g);
    S('text',{x:W-rm+8,y:y+16,class:'val'},g,r.arrivals+' arrival'+(r.arrivals===1?'':'s'));
    S('text',{x:W-rm+8,y:y+28,class:'mut'},g,r.per_arrival!=null?(r.per_arrival+' genomes each'):'');
    D.hover(g,()=>'<b>'+esc(r.label)+'</b><br>'+r.genomes+' genome(s) sequenced there<br>'+r.arrivals+' arrival(s) at fewest'
      +(r.per_arrival!=null?'<br>'+r.per_arrival+' genome(s) per arrival':'')+(r.is_root?'<br>the tree starts here':''));});
  H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,'★ marks where the reconstruction puts the start of the tree. Many genomes per arrival is consistent with local spread; about one genome per arrival is consistent with repeated introduction.');
});

/* how often each movement survives when every place is cut to the same number of genomes */
GS.renderer('pg_stability',(el,d,c)=>{
  const rows=d.rows||[];if(!rows.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const W=640,lm=170,rm=74,rh=24,Ht=rows.length*rh+18;
  const svg=c.svg(el,W,Ht,'movements surviving even sampling');
  const x=D.linear(0,100,lm,W-rm);
  [0,25,50,75,100].forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:6,y2:Ht-14,class:'grid'},svg);S('text',{x:x(v),y:Ht-2,'text-anchor':'middle',class:'mut'},svg,v+'%');});
  rows.forEach((r,i)=>{const y=i*rh+8,bh=14,g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},g,r.label);
    S('rect',{x:lm,y:y,width:W-lm-rm,height:bh,style:'fill:var(--track)'},g);
    S('rect',{x:lm,y:y,width:Math.max(1,x(r.value)-lm),height:bh,style:'fill:'+(r.in_full?'var(--bar)':'var(--c-other)')},g);
    S('text',{x:W-rm+8,y:y+bh/2+4,class:'val'},g,r.value.toFixed(0)+'%');
    D.hover(g,()=>'<b>'+esc(r.label)+'</b><br>in '+r.value.toFixed(0)+'% of '+r.n+' balanced repeats'+(r.in_full?'':'<br>not present in the full tree'));});
  if((d.roots||[]).length){H('div',{class:'mut',style:'font-size:11.5px;margin:8px 0 2px;font-weight:700'},el,'Where the tree starts, across the same repeats');
    D.table(el,d.roots_table,{bars:[1],barMax:100,collapsible:false});}
});

/* one evidence card per cluster, with what it is consistent with and what it cannot establish */
GS.renderer('pg_cards',(el,d,c)=>{
  const cards=d.cards||[];if(!cards.length)return H('div',{class:'empty'},el,'No cluster is large enough to show.');
  const grid=H('div',{class:'cards'},el);grid.style.gridTemplateColumns='repeat(auto-fill,minmax(250px,1fr))';
  cards.forEach(card=>{const b=H('div',{class:'card'},grid);
    H('div',{class:'l'},b,'Cluster '+card.cluster);
    H('div',{class:'v'},b,card.n+' genomes');
    H('div',{class:'i'},b,card.places.join(', '));
    const ul=H('ul',{class:'evidence'},b);
    const step=(label,got)=>{const li=H('li',null,ul);H('span',{class:'evidence-mark '+(got?'on':'off')},li,got?'●':'○');H('span',null,li,label);};
    step(card.dated+' with a collection date',card.dated>=card.n);
    step(card.onset_share+'% with an onset date',card.onset_share>=50);
    step(card.span_months!=null?('spans '+card.span_months+' months'):'no date span',card.span_months!=null&&card.span_months<=6);
    step(card.one_clade==null?'clade not checked':(card.one_clade?'one clade in the tree':'several clades in the tree'),card.one_clade===true);
    if(card.arrivals!=null)step(card.arrivals+' arrival(s) into its place',card.arrivals<=1);
    H('div',{class:'i',style:'margin-top:6px'},b,'Consistent with: '+card.reading);
    H('div',{class:'i'},b,'Cannot establish: that one case infected another.');});
});
})();
