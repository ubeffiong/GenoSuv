/* Pack 'evolution': intrahost diversity, reassortment, recombination (workstream F). Layout of the panels the builder computes plus the renderers that are
   specific to this pack (prefix ev_). Every number comes from the embedded JSON; nothing here generates data. Colours are the framework's tokens. */
(function(){
const D=GS.draw,H=D.H,S=D.S,esc=D.esc,fmt=D.fmt,hover=D.hover;
const none=(el,t)=>H('div',{class:'empty'},el,t||'Nothing to show.');
const SEGCOL=(segs,s)=>'var(--c'+(Math.max(0,segs.indexOf(s))%3+1)+')';
const grid=(svg,x1,x2,sc,n)=>{const g=S('g',{class:'grid'},svg);sc.ticks(n||5).forEach(v=>S('line',{x1:x1,x2:x2,y1:sc(v),y2:sc(v)},g));return g;};
const logt=v=>Math.log10((v||0)+1);
const LT=[0,10,100,1000,10000,100000];const logticks=m=>LT.filter(v=>logt(v)<=m+1e-9);

GS.renderer('ev_bars',(el,d,c)=>{if(!d.rows.length)return none(el,d.empty_text);D.hbars(el,c,d.rows,{unit:d.unit||'samples',fmt:v=>fmt.n(v),lm:250,aria:d.title});});

/* ---- ev_depth: mean depth of the second segment against the first, log scale, with the depth setting ---- */
GS.renderer('ev_depth',(el,d,c)=>{const pts=d.points;if(!pts.length)return none(el);const segs=d.segs;
  const lg=H('div',{class:'legend'},el);[['var(--c3)','in the analysis (every segment at or above the setting)'],['var(--c-other)','left out']].forEach(a=>{const s=H('span',null,lg);H('i',{style:'background:'+a[0]},s);s.appendChild(document.createTextNode(a[1]));});
  const sx=segs[0],sy=segs.length>1?segs[1]:null;const W=640,Ht=360,lm=62,rm=16,tm=12,bm=46;const svg=c.svg(el,W,Ht,'mean depth per segment, one point per sample');
  const xv=pts.map(p=>logt(p.d[sx])),yv=sy?pts.map(p=>logt(p.d[sy])):pts.map((p,i)=>i);
  const xm=Math.max(logt(d.threshold),...xv)+0.15,ym=sy?Math.max(logt(d.threshold),...yv)+0.15:pts.length;
  const x=D.linear(0,xm,lm,W-rm),y=D.linear(0,ym,Ht-bm,tm);
  if(sy){logticks(ym).forEach(v=>{S('line',{x1:lm,x2:W-rm,y1:y(logt(v)),y2:y(logt(v))},S('g',{class:'grid'},svg));S('text',{x:lm-6,y:y(logt(v))+4,'text-anchor':'end'},svg,fmt.n(v));});}
  logticks(xm).forEach(v=>{S('line',{x1:x(logt(v)),x2:x(logt(v)),y1:tm,y2:Ht-bm},S('g',{class:'grid'},svg));S('text',{x:x(logt(v)),y:Ht-bm+16,'text-anchor':'middle'},svg,fmt.n(v));});
  const t=logt(d.threshold);S('line',{x1:x(t),x2:x(t),y1:tm,y2:Ht-bm,stroke:'var(--warn)','stroke-dasharray':'5 4','stroke-width':1.4},svg);
  if(sy)S('line',{x1:lm,x2:W-rm,y1:y(t),y2:y(t),stroke:'var(--warn)','stroke-dasharray':'5 4','stroke-width':1.4},svg);
  S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'mean depth, '+sx+' segment (log scale; dashed = '+d.threshold+'x)');
  S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,sy?'mean depth, '+sy+' segment':'samples');
  pts.forEach((p,i)=>{const dot=S('circle',{cx:x(xv[i]),cy:y(yv[i]),r:4,style:'fill:'+(p.pass?'var(--c3)':'var(--c-other)')+';stroke:var(--panel);stroke-width:1.5;opacity:.9'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(p.label)+'</b><br>'+segs.map(s=>esc(s)+': '+fmt.n(p.d[s])+'x').join(' · ')+'<br>'+(p.pass?'in the analysis':'left out'));});});

/* ---- ev_spectrum: stacked columns of passing iSNVs per frequency bin, one colour per segment ---- */
GS.renderer('ev_spectrum',(el,d,c)=>{const bins=d.bins,segs=d.segs;const tot=bins.map(b=>segs.reduce((a,s)=>a+(b.n[s]||0),0));if(!Math.max(...tot))return none(el,'Every bin is carried by fewer than k samples.');
  const lg=H('div',{class:'legend'},el);segs.forEach(s=>{const sp=H('span',null,lg);H('i',{style:'background:'+SEGCOL(segs,s)},sp);sp.appendChild(document.createTextNode(s+' segment'));});
  const W=660,Ht=300,lm=56,rm=16,tm=12,bm=52;const svg=c.svg(el,W,Ht,'minor allele frequency spectrum');const ymax=Math.max(...tot);const y=D.linear(0,ymax*1.08,Ht-bm,tm);
  grid(svg,lm,W-rm,y,5);y.ticks(5).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end'},svg,fmt.n(v)));
  const bw=(W-lm-rm)/bins.length;
  bins.forEach((b,i)=>{let base=Ht-bm;segs.forEach(s=>{const v=b.n[s]||0;if(!v)return;const hh=(Ht-bm)-y(v);const rc=S('rect',{x:lm+i*bw+2,y:base-hh,width:Math.max(1,bw-4),height:hh,rx:2,style:'fill:'+SEGCOL(segs,s)+';stroke:var(--panel);stroke-width:1'},svg);rc.setAttribute('tabindex','0');base-=hh;
      hover(rc,()=>'<b>'+(b.lo*100).toFixed(1)+'% to '+(b.hi*100).toFixed(1)+'%</b><br>'+esc(s)+': '+v+' passing calls');});
    if(i%2===0)S('text',{x:lm+i*bw+bw/2,y:Ht-bm+16,'text-anchor':'middle'},svg,(b.lo*100).toFixed(0)+'%');});
  S('text',{x:(lm+W-rm)/2,y:Ht-10,'text-anchor':'middle',class:'mut'},svg,'minor allele frequency within the sample');S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,'passing calls');});

/* ---- ev_density: iSNV count along each segment ---- */
GS.renderer('ev_density',(el,d,c)=>{const segs=Object.keys(d.series);const lg=H('div',{class:'legend'},el);const sp=H('span',null,lg);H('i',{style:'background:var(--c-none);outline:1px solid var(--line)'},sp);sp.appendChild(document.createTextNode('bin carried by fewer than k samples (left empty)'));
  segs.forEach((seg,si)=>{const v=d.series[seg],bins=v.bins;H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,seg+' segment ('+fmt.n(v.length)+' bases)');
    const W=700,Ht=150,lm=52,rm=16,tm=8,bm=30;const svg=c.svg(el,W,Ht,'iSNV density along the '+seg+' segment');const ymax=Math.max(1,...bins.map(b=>b.n));const y=D.linear(0,ymax*1.1,Ht-bm,tm),x=D.linear(0,v.length,lm,W-rm);
    grid(svg,lm,W-rm,y,3);y.ticks(3).forEach(t=>S('text',{x:lm-6,y:y(t)+4,'text-anchor':'end'},svg,fmt.n(t)));
    bins.forEach(b=>{const x0=x(b.x0-1),w=Math.max(1,x(b.x1)-x0-1);if(b.hidden){S('rect',{x:x0,y:Ht-bm-4,width:w,height:4,style:'fill:var(--c-none)'},svg);return;}if(!b.n)return;
      const rc=S('rect',{x:x0,y:y(b.n),width:w,height:Ht-bm-y(b.n),rx:1.5,style:'fill:'+SEGCOL(segs,seg)},svg);rc.setAttribute('tabindex','0');hover(rc,()=>'<b>'+seg+' '+fmt.n(b.x0)+' to '+fmt.n(b.x1)+'</b><br>'+b.n+' passing iSNVs');});
    x.ticks(6).forEach(t=>S('text',{x:x(t),y:Ht-bm+15,'text-anchor':'middle'},svg,fmt.n(t)));});});

/* ---- ev_scatter: passing iSNVs against mean depth, with Spearman rho per segment ---- */
GS.renderer('ev_scatter',(el,d,c)=>{const pts=d.points;if(!pts.length)return none(el);const segs=d.segs;
  const lg=H('div',{class:'legend'},el);segs.forEach(s=>{const sp=H('span',null,lg);H('i',{style:'background:'+SEGCOL(segs,s)},sp);sp.appendChild(document.createTextNode(s+(d.rho[s]!=null?'  (Spearman rho '+d.rho[s]+')':'')));});
  const W=640,Ht=320,lm=60,rm=16,tm=12,bm=46;const svg=c.svg(el,W,Ht,'passing iSNVs against mean depth');const xm=Math.max(...pts.map(p=>logt(p.x)))+0.15,ym=Math.max(1,...pts.map(p=>p.y))*1.1;
  const x=D.linear(0,xm,lm,W-rm),y=D.linear(0,ym,Ht-bm,tm);grid(svg,lm,W-rm,y,5);y.ticks(5).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end'},svg,fmt.n(v)));
  logticks(xm).forEach(v=>S('text',{x:x(logt(v)),y:Ht-bm+16,'text-anchor':'middle'},svg,fmt.n(v)));
  S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'mean depth (log scale)');S('text',{x:14,y:(tm+Ht-bm)/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 14 '+(tm+Ht-bm)/2+')'},svg,'passing iSNVs in the segment');
  pts.forEach(p=>{const dot=S('circle',{cx:x(logt(p.x)),cy:y(p.y),r:3.8,style:'fill:'+SEGCOL(segs,p.seg)+';stroke:var(--panel);stroke-width:1.2;opacity:.85'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(p.label)+'</b> · '+esc(p.seg)+'<br>depth '+fmt.n(p.x)+'x · '+p.y+' passing iSNVs');});});

/* ---- ev_winmap: supported recombination windows along the alignment, per hit ---- */
GS.renderer('ev_winmap',(el,d,c)=>{const rows=d.rows;if(!rows.length)return none(el);
  const lg=H('div',{class:'legend'},el);d.parents.forEach((p,i)=>{const sp=H('span',null,lg);H('i',{style:'background:var(--c'+(i%8+1)+')'},sp);sp.appendChild(document.createTextNode(p));});
  const rh=26,W=700,lm=96,rm=20,Ht=rows.length*rh+30;const svg=c.svg(el,W,Ht,'supported windows per recombination screen hit');const x=D.linear(0,Math.max(...rows.map(r=>r.length)),lm,W-rm);
  rows.forEach((r,i)=>{const y=i*rh+14;S('text',{x:lm-8,y:y+4,'text-anchor':'end',class:'lbl'},svg,r.label);S('line',{x1:x(0),x2:x(r.length),y1:y,y2:y,stroke:'var(--line)','stroke-width':3,'stroke-linecap':'round'},svg);
    r.marks.forEach(m=>{const k=Math.max(0,d.parents.indexOf(m.who));const dot=S('circle',{cx:x(m.pos),cy:y,r:5.5,style:'fill:var(--c'+(k%8+1)+');stroke:var(--panel);stroke-width:2'},svg);dot.setAttribute('tabindex','0');
      hover(dot,()=>'<b>'+esc(r.label)+'</b><br>window starting at '+fmt.n(m.pos)+' picks '+esc(m.who));});});
  x.ticks(6).forEach(t=>S('text',{x:x(t),y:Ht-6,'text-anchor':'middle'},svg,fmt.n(t)));});

/* ---- ev_text: headed lists (how to validate, what can and cannot be said) ---- */
GS.renderer('ev_text',(el,d,c)=>{d.blocks.forEach(b=>{H('div',{style:'font-weight:700;margin:10px 0 3px'},el,b.h);const ul=H('ul',{style:'margin:0 0 4px 18px;padding:0;font-size:13px;line-height:1.5'},el);b.items.forEach(t=>H('li',null,ul,t));});});

/* ---- ev_kv: label and value list ---- */
GS.renderer('ev_kv',(el,d,c)=>{const dl=H('dl',{style:'display:grid;grid-template-columns:minmax(200px,34%) 1fr;gap:6px 14px;margin:6px 0;font-size:12.5px'},el);d.items.forEach(it=>{H('dt',{style:'color:var(--ink2);font-weight:600'},dl,it[0]);H('dd',{style:'margin:0;overflow-wrap:anywhere'},dl,String(it[1]));});});

GS.pack({id:'evolution',title:'Intrahost diversity, reassortment and recombination',tabs:[
 {id:'gate',panels:[{id:'depth_gate',wide:7},{id:'gate_breakdown',wide:5},{id:'gate_bias',wide:12}]},
 {id:'isnv',panels:[{id:'isnv_burden',wide:6},{id:'isnv_spectrum',wide:6},{id:'isnv_cascade',wide:7},{id:'isnv_segments',wide:5},{id:'isnv_density',wide:12},{id:'isnv_capture',wide:12},{id:'isnv_load',wide:12},{id:'isnv_floor',wide:12},{id:'isnv_linkage',wide:12}]},
 {id:'reassort',panels:[{id:'tanglegram',wide:12},{id:'segment_concordance',wide:6},{id:'reassort_flags',wide:6},{id:'reassort_hits',wide:12}]},
 {id:'recomb',panels:[{id:'recomb_flags',wide:6},{id:'recomb_map',wide:6},{id:'recomb_table',wide:12}]},
 {id:'validation',panels:[{id:'val_status',wide:5},{id:'val_detail',wide:7},{id:'val_howto',wide:12}]},
 {id:'clinical',panels:[{id:'clin_outcome',wide:6},{id:'clin_ct',wide:6},{id:'clin_context',wide:12}]},
 {id:'limits',panels:[{id:'loss_accounting',wide:6},{id:'filter_stringency',wide:6},{id:'can_say',wide:6},{id:'followup',wide:6}]}
]});
})();
