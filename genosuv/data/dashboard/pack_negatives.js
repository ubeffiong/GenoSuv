/* Pack 'negatives': PCR-negative cohort (workstream C). Layout of the panels the builder computes, plus the renderers that are specific to this pack.
   Every number comes from the embedded JSON; nothing here generates data. Shared renderers (table) come from core.js. */
(function(){
const D=GS.draw,H=D.H,S=D.S,esc=D.esc,fmt=D.fmt,hover=D.hover;
const none=(el,t)=>H('div',{class:'empty'},el,t||'Nothing to show.');

/* categories of a stacked bar take a fixed colour by first appearance; unknown and pooled groups are always neutral */
const seen=[];
function catCol(c){if(/^(Unknown|Unassigned|No sequencing result)/.test(c))return 'var(--c-none)';if(/^(Other|Pooled|Categories|Tiers|Groups|Organisms below|Strata)/.test(c)||/pooled/i.test(c))return 'var(--c-other)';
  let i=seen.indexOf(c);if(i<0){seen.push(c);i=seen.length-1;}return 'var(--c'+(i%8+1)+')';}
const badge=(el,text,cls)=>H('span',{class:'chip',style:'margin:0 6px 6px 0;background:var(--'+(cls||'warn')+'-bg);color:var(--'+(cls||'warn')+')'},el,text);

/* ---- card: label / value list (cohort definition, thresholds) ---- */
GS.renderer('card',(el,d,c)=>{
  if(d.control===false||d.uncontrolled)badge(el,'Uncontrolled: no negative control, detections cannot be called','warn');
  else if(d.control===true)badge(el,'Control-adjusted','ok');
  const dl=H('dl',{class:'kv',style:'display:grid;grid-template-columns:minmax(200px,38%) 1fr;gap:6px 14px;margin:6px 0;font-size:12.5px'},el);
  d.items.forEach(it=>{H('dt',{style:'color:var(--ink2);font-weight:600'},dl,it[0]);H('dd',{style:'margin:0;overflow-wrap:anywhere'},dl,typeof it[1]==='number'?fmt.n(it[1]):String(it[1]));});
  if(d.hash){const b=H('div',{class:'note'},el);H('b',null,b,'Thresholds hash (SHA-256) ');H('code',{style:'word-break:break-all;font-size:11px'},b,d.hash);
    H('div',{style:'margin-top:4px'},b,'Run time of the verdicts: '+(d.run_time||'not recorded')+' · settings hash (all settings, no secrets): '+String(d.settings_hash||'').slice(0,16)+'…');}
});

/* ---- countbars: [{label,n}] ---- */
GS.renderer('countbars',(el,d,c)=>{if(d.uncontrolled)badge(el,'Uncontrolled candidates','warn');if(!d.rows.length)return none(el);
  const narrow=(c.wide||12)<=5;D.hbars(el,c,d.rows.map(r=>({label:r.label,value:r.n,n:r.n})),{unit:'samples',fmt:v=>String(v),W:narrow?420:640,lm:narrow?170:230,rh:narrow?30:24,aria:d.title});});

/* ---- nstack: stacked counts per group ---- */
function nstack(el,d,c,title){const cats=d.cats;const lg=H('div',{class:'legend'},el);cats.forEach(k=>{const s=H('span',null,lg);H('i',{style:'background:'+catCol(k)},s);s.appendChild(document.createTextNode(k));});
  const W=640,lm=130,rm=60,rh=28,Ht=d.rows.length*rh+10;const svg=c.svg(el,W,Ht,title||d.title||'composition');
  d.rows.forEach((r,i)=>{const y=i*rh+3,bh=rh-8;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.length>20?r.group.slice(0,19)+'…':r.group);
    const tot=Object.values(r.parts).reduce((a,b)=>a+b,0)||1;let x=lm;
    cats.filter(k=>r.parts[k]).forEach(k=>{const w=(W-lm-rm)*r.parts[k]/tot;const rc=S('rect',{x:x,y:y,width:Math.max(0.5,w-1),height:bh,rx:2,style:'fill:'+catCol(k)},svg);rc.setAttribute('tabindex','0');
      hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k]+' of '+r.total+' ('+(100*r.parts[k]/tot).toFixed(0)+'%)');x+=w;});
    S('text',{x:W-rm+6,y:y+bh/2+4,class:'mut'},svg,'n='+r.total);});
  if(d.uncontrolled)badge(el,'Uncontrolled candidates','warn');}
GS.renderer('nstack',(el,d,c)=>{if(!d.rows.length)return none(el);nstack(el,d,c);});
GS.renderer('describe',(el,d,c)=>{d.blocks.forEach(b=>{H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,b.name);const box=H('div',null,el);nstack(box,b,c,b.name);});});

/* ---- dotstrip: LASV-mapping reads per sample on a log scale, coloured by the pipeline's verdict ---- */
const CALLCOL={LIKELY_MISSED_LASV:'var(--c8)',POSSIBLE_LOW_LEVEL_LASV:'var(--c2)',SIGNAL_AT_CONTAMINATION_FLOOR:'var(--c4)',NO_LASV_EVIDENCE:'var(--c-other)',NO_MAPPING_DATA:'var(--c-none)'};
GS.renderer('dotstrip',(el,d,c)=>{const pts=d.points;if(!pts.length)return none(el);if(!d.controlled)badge(el,'Uncontrolled: not adjusted against a negative control','warn');
  const lg=H('div',{class:'legend'},el);Object.keys(d.calls).filter(k=>pts.some(p=>p.call===k)).forEach(k=>{const s=H('span',null,lg);H('i',{style:'background:'+CALLCOL[k]},s);s.appendChild(document.createTextNode(d.calls[k]));});
  const W=700,Ht=300,lm=56,rm=16,tm=12,bm=40;const svg=c.svg(el,W,Ht,'LASV-mapping reads per sample');
  const ys=pts.map(p=>Math.log10((p.reads||0)+1));const top=Math.max(1,Math.ceil(Math.max(...ys)));const y=D.linear(0,top,Ht-bm,tm),x=D.linear(0,Math.max(1,pts.length-1),lm,W-rm);
  const g=S('g',{class:'grid'},svg);for(let e=0;e<=top;e++){S('line',{x1:lm,x2:W-rm,y1:y(e),y2:y(e)},g);S('text',{x:lm-6,y:y(e)+4,'text-anchor':'end'},g,e===0?'0':'10^'+e);}
  S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,'reads mapping to LASV (log scale, +1)');
  S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'samples, ranked by reads ('+pts.length+')');
  pts.forEach((p,i)=>{const dot=S('circle',{cx:x(i),cy:y(Math.log10((p.reads||0)+1)),r:4.2,style:'fill:'+(CALLCOL[p.call]||'var(--c-other)')+';stroke:var(--panel);stroke-width:1'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(p.label)+'</b><br>'+esc(d.calls[p.call]||p.call)+'<br>reads: '+fmt.n(p.reads)+(p.rpm!=null?' · RPM '+fmt.n(p.rpm):'')+'<br>breadth 1x '+fmt.n(p.b1)+' · 10x '+fmt.n(p.b10));});});

/* ---- oligomap: samples x oligos, mismatch positions counted from the oligo's 3' end ---- */
GS.renderer('oligomap',(el,d,c)=>{const ol=d.oligos;if(!d.rows.length)return none(el);
  const lg=H('div',{class:'legend'},el);[['var(--bad-bg)','3\' terminal 5 bases'],['var(--warn-bg)','elsewhere in the oligo'],['var(--panel)','no mismatch']].forEach(a=>{const s=H('span',null,lg);H('i',{style:'background:'+a[0]+';outline:1px solid var(--line)'},s);s.appendChild(document.createTextNode(a[1]));});
  const wrap=H('div',{class:'scroll'},el);const tb=H('table',{class:'t'},wrap);const hr=H('tr',null,H('thead',null,tb));H('th',{scope:'col'},hr,'Sample');
  ol.forEach(o=>H('th',{scope:'col',title:o.assay+' '+o.oligo+' ('+o.role+', '+o.segment+')'},hr,o.assay+' / '+o.oligo));
  const body=H('tbody',null,tb);
  d.rows.forEach(r=>{const tr=H('tr',null,body);H('td',null,tr,r.label);
    ol.forEach((o,j)=>{const ps=r.cells[String(j)]||[];const td=H('td',null,tr);if(!ps.length){td.textContent='·';td.style.color='var(--muted)';return;}
      const term=ps.some(p=>p.term);td.style.background=term?'var(--bad-bg)':'var(--warn-bg)';td.style.fontWeight='600';td.textContent=ps.map(p=>p.p3+(p.term?'*':'')).join(', ');td.title=ps.length+' mismatch(es); positions from the 3\' end, * = 3\' terminal 5';});});});

/* ---- scatter_rule: organism calls in reads x reads-per-million space with the rule's minimums ---- */
GS.renderer('scatter_rule',(el,d,c)=>{const pts=d.points;if(!pts.length)return none(el);if(d.uncontrolled)badge(el,'Uncontrolled: filled points are candidates, not calls','warn');
  const lg=H('div',{class:'legend'},el);d.taxa.forEach((t,i)=>{const s=H('span',null,lg);H('i',{style:'background:var(--c'+(i%8+1)+')'},s);s.appendChild(document.createTextNode(t));});
  const s2=H('span',null,lg);H('i',{style:'background:var(--panel);outline:2px solid var(--ink2)'},s2);s2.appendChild(document.createTextNode('open = not called'));
  const W=700,Ht=320,lm=60,rm=16,tm=14,bm=44;const svg=c.svg(el,W,Ht,'organism reads against reads per million');const L=v=>Math.log10(Math.max(v,0.1));
  const xr=D.extent(pts.map(p=>L(p.rpm)).concat([L(d.rule.min_rpm)]),0.05),yr=D.extent(pts.map(p=>L(p.reads)).concat([L(d.rule.min_reads)]),0.08);
  const x=D.linear(xr[0],xr[1],lm,W-rm),y=D.linear(yr[0],yr[1],Ht-bm,tm);
  const g=S('g',{class:'grid'},svg);for(let e=Math.ceil(yr[0]);e<=yr[1];e++){S('line',{x1:lm,x2:W-rm,y1:y(e),y2:y(e)},g);S('text',{x:lm-6,y:y(e)+4,'text-anchor':'end'},g,'10^'+e);}
  for(let e=Math.ceil(xr[0]);e<=xr[1];e++){S('line',{x1:x(e),x2:x(e),y1:tm,y2:Ht-bm},g);S('text',{x:x(e),y:Ht-bm+16,'text-anchor':'middle'},g,'10^'+e);}
  S('rect',{x:x(L(d.rule.min_rpm)),y:tm,width:Math.max(0,W-rm-x(L(d.rule.min_rpm))),height:Math.max(0,y(L(d.rule.min_reads))-tm),style:'fill:var(--info-bg);opacity:.55'},svg);
  S('text',{x:x(L(d.rule.min_rpm))+6,y:tm+13,class:'mut'},svg,'rule minimums: >= '+d.rule.min_reads+' reads and >= '+d.rule.min_rpm+' RPM, and >= '+d.rule.fold+'x the control');
  S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'reads per million (log)');S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,'reads (log)');
  pts.forEach(p=>{const col='var(--c'+(d.taxa.indexOf(p.taxon)%8+1)+')';const dot=S('circle',{cx:x(L(p.rpm)),cy:y(L(p.reads)),r:5,style:p.detected?'fill:'+col+';stroke:var(--panel);stroke-width:1':'fill:var(--panel);stroke:'+col+';stroke-width:2'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(p.label)+'</b> · '+esc(p.taxon)+'<br>reads '+fmt.n(p.reads)+' · RPM '+fmt.n(p.rpm)+'<br>control max RPM '+fmt.n(p.ntc_rpm)+'<br>'+(p.detected?'meets the rule':'not called'));});});

/* ---- sampmatrix: samples x organisms ---- */
GS.renderer('sampmatrix',(el,d,c)=>{if(!d.rows.length)return none(el);if(d.uncontrolled)badge(el,'Uncontrolled','warn');
  const lg=H('div',{class:'legend'},el);[['var(--s550)','meets the rule'],['var(--s100)','reads present, not called']].forEach(a=>{const s=H('span',null,lg);H('i',{style:'background:'+a[0]},s);s.appendChild(document.createTextNode(a[1]));});
  const cw=Math.max(110,Math.min(150,640/d.cols.length)),rh=22,lm=70,W=lm+cw*d.cols.length+20,Ht=70+rh*d.rows.length;const svg=c.svg(el,Math.max(W,360),Ht,'sample by organism');
  d.cols.forEach((t,j)=>S('text',{x:lm+cw*j+cw/2,y:44,'text-anchor':'middle',class:'lbl'},svg,t.length>20?t.slice(0,19)+'…':t));
  d.rows.forEach((r,i)=>{S('text',{x:lm-8,y:60+rh*i+rh/2+3,'text-anchor':'end',class:'lbl'},svg,r.label);
    r.v.forEach((v,j)=>{const rc=S('rect',{x:lm+cw*j+1,y:60+rh*i+1,width:cw-2,height:rh-2,rx:3,style:'fill:'+(v===2?'var(--s550)':v===1?'var(--s100)':'var(--panel)')+';stroke:var(--line);stroke-width:.6'},svg);rc.setAttribute('tabindex','0');
      hover(rc,()=>'<b>'+esc(r.label)+'</b> × '+esc(d.cols[j])+'<br>'+(v===2?'meets the rule':v===1?'reads present, not called':'no reads'));});});});

/* ---- pairmatrix: organisms found together (counts below k are strings like <5) ---- */
GS.renderer('pairmatrix',(el,d,c)=>{if(d.uncontrolled)badge(el,'Uncontrolled','warn');const nums=[].concat(...d.grid).filter(v=>typeof v==='number');
  D.heat(el,c,d.orgs,d.orgs,(i,j)=>d.grid[i][j],{domain:[0,Math.max(1,...nums)],aria:d.title,sep:' + ',unit:'samples carrying both'});});

/* ---- fraction: share unresolved per stratum with Wilson intervals ---- */
GS.renderer('fraction',(el,d,c)=>{const rows=d.rows;if(!rows.length)return none(el);const W=680,lm=190,rm=120,rh=32,Ht=rows.length*rh+46;const svg=c.svg(el,W,Ht,'unresolved fraction by stratum');const x=D.linear(0,1,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g);S('text',{x:x(v),y:rows.length*rh+16,'text-anchor':'middle'},g,Math.round(v*100)+'%');});
  rows.forEach((r,i)=>{const y=i*rh+6,bh=rh-14;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.label.length>28?r.label.slice(0,27)+'…':r.label);
    const bar=S('rect',{x:lm,y:y,width:Math.max(1,x(r.frac)-lm),height:bh,rx:3,style:'fill:var(--c1)'},svg);bar.setAttribute('tabindex','0');
    if(r.ci){S('line',{x1:x(r.ci[0]),x2:x(r.ci[1]),y1:y+bh/2,y2:y+bh/2,stroke:'var(--ink)','stroke-width':1.6},svg);S('line',{x1:x(r.ci[0]),x2:x(r.ci[0]),y1:y+2,y2:y+bh-2,stroke:'var(--ink)'},svg);S('line',{x1:x(r.ci[1]),x2:x(r.ci[1]),y1:y+2,y2:y+bh-2,stroke:'var(--ink)'},svg);}
    S('text',{x:W-rm+8,y:y+bh/2+4,class:'mut'},svg,r.u+' of '+r.n+' ('+Math.round(100*r.frac)+'%)');
    hover(bar,()=>'<b>'+esc(r.label)+'</b><br>'+r.u+' of '+r.n+' unresolved<br>'+Math.round(100*r.frac)+'% (95% Wilson: '+(r.ci?Math.round(100*r.ci[0])+'% to '+Math.round(100*r.ci[1])+'%':'n/a')+')');});});

/* ---- schematic: static explanatory funnel (not data) ---- */
GS.renderer('schematic',(el,d,c)=>{badge(el,'Schematic, not data','info');const st=d.stages,W=700,rh=56,Ht=st.length*rh+10;const svg=c.svg(el,W,Ht,'where patients are selected before an outcome is recorded');
  st.forEach((s,i)=>{const w=620-i*(300/(st.length-1||1)),x0=(W-w)/2,y=i*rh+4;
    S('rect',{x:x0,y:y,width:w,height:rh-14,rx:8,style:'fill:var(--info-bg);stroke:var(--line)'},svg);
    S('text',{x:W/2,y:y+17,'text-anchor':'middle',style:'font-weight:700;fill:var(--ink)'},svg,s.label);
    S('text',{x:W/2,y:y+33,'text-anchor':'middle',class:'mut'},svg,s.note.length>92?s.note.slice(0,91)+'…':s.note);
    if(i<st.length-1){const by=y+rh-14;S('path',{d:'M'+(W/2-6)+' '+(by+2)+' L'+(W/2+6)+' '+(by+2)+' L'+(W/2)+' '+(by+11)+' Z',style:'fill:var(--ink2)'},svg);}});});

/* ---- scatter_tier: re-prep suitability ---- */
const TIERCOL={'Priority':'var(--c3)','Possible':'var(--c4)','Not suitable':'var(--c8)'};
GS.renderer('scatter_tier',(el,d,c)=>{const pts=d.points;if(!pts.length)return none(el);const lg=H('div',{class:'legend'},el);Object.keys(TIERCOL).forEach(k=>{const s=H('span',null,lg);H('i',{style:'background:'+TIERCOL[k]},s);s.appendChild(document.createTextNode(k));});
  const W=680,Ht=300,lm=60,rm=16,tm=12,bm=44;const svg=c.svg(el,W,Ht,'re-prep suitability');const ys=pts.map(p=>Math.log10((p.reads||0)+1));const top=Math.max(1,Math.ceil(Math.max(...ys))),lo=Math.max(0,Math.floor(Math.min(...ys))-1);
  const y=D.linear(lo,top,Ht-bm,tm),x=D.linear(-0.5,5.5,lm,W-rm);const g=S('g',{class:'grid'},svg);for(let e=lo;e<=top;e++){S('line',{x1:lm,x2:W-rm,y1:y(e),y2:y(e)},g);S('text',{x:lm-6,y:y(e)+4,'text-anchor':'end'},g,e===0?'0':'10^'+e);}
  for(let v=0;v<=5;v++)S('text',{x:x(v),y:Ht-bm+16,'text-anchor':'middle'},g,String(v));
  S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'criteria met (of 5; the rest are missed or undeterminable)');S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,'reads after cleaning (log)');
  const count={};pts.forEach((p,i)=>{const key=p.met;const k=count[key]=(count[key]||0)+1;const dx=((k-1)%7-3)*7;const dot=S('circle',{cx:x(p.met)+dx,cy:y(Math.log10((p.reads||0)+1)),r:5,style:'fill:'+TIERCOL[p.tier]+';stroke:var(--panel);stroke-width:1'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(p.label)+'</b><br>'+esc(p.tier)+'<br>met '+p.met+' · missed '+p.missed+' · undeterminable '+p.und+'<br>reads '+fmt.n(p.reads));});});

/* ---- criteria_table: each criterion met / missed / undeterminable ---- */
GS.renderer('criteria_table',(el,d,c)=>{const t=d.table;if(!t.rows.length)return none(el);const wrap=H('div',{class:'scroll'},el);const tb=H('table',{class:'t'},wrap);const hr=H('tr',null,H('thead',null,tb));t.columns.forEach(x=>H('th',{scope:'col'},hr,x));
  const body=H('tbody',null,tb);const col={met:['var(--ok-bg)','var(--ok)'],missed:['var(--bad-bg)','var(--bad)'],undeterminable:['var(--soft)','var(--muted)']};
  t.rows.forEach(r=>{const tr=H('tr',null,body);r.forEach((v,i)=>{const td=H('td',null,tr,v);if(i===1){td.style.fontWeight='700';td.style.color=TIERCOL[v]||'';}else if(i>1&&col[v]){td.style.background=col[v][0];td.style.color=col[v][1];td.style.fontWeight='600';}});});});

GS.pack({id:'negatives',title:'PCR-negative cohort: sequencing resolution',tabs:[
 {id:'cohort',panels:[{id:'cohort_definition',wide:12},{id:'coh_age',wide:6},{id:'coh_sex',wide:6},{id:'coh_type',wide:6},{id:'coh_time',wide:6},{id:'coh_quality',wide:12}]},
 {id:'recovery',panels:[{id:'rec_thresholds',wide:12},{id:'rec_reads',wide:8},{id:'rec_categories',wide:4},{id:'rec_detail',wide:12}]},
 {id:'drift',panels:[{id:'drift_breakdown',wide:5},{id:'drift_map',wide:7},{id:'drift_calls',wide:6},{id:'drift_detail',wide:6}]},
 {id:'aetiology',panels:[{id:'aet_freq',wide:5},{id:'aet_scatter',wide:7},{id:'aet_matrix',wide:12},{id:'aet_detail',wide:12}]},
 {id:'codetection',panels:[{id:'cod_matrix',wide:6},{id:'cod_batch',wide:6},{id:'cod_samples',wide:12}]},
 {id:'unresolved',panels:[{id:'unr_type',wide:6},{id:'unr_rin',wide:6},{id:'unr_time',wide:6},{id:'unr_lib',wide:6},{id:'unr_table',wide:12}]},
 {id:'outcome',panels:[{id:'out_description',wide:7},{id:'out_organisms',wide:5},{id:'out_schematic',wide:7},{id:'out_table',wide:5}]},
 {id:'reprep',panels:[{id:'rp_scatter',wide:7},{id:'rp_tiers',wide:5},{id:'rp_candidates',wide:12},{id:'rp_alternatives',wide:12}]}
]});
})();
