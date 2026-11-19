/* Pack 'outcomes' (workstream G): associations with a fatal outcome. Layout of the panels the builder computes, plus the renderers specific to this pack.
   Every number comes from the embedded JSON; nothing here generates data. Shared renderers (table, stackpct, barsn, barspct) come from core.js. */
(function(){
const D=GS.draw,H=D.H,S=D.S,esc=D.esc,fmt=D.fmt,hover=D.hover;
const none=(el,t)=>H('div',{class:'empty'},el,t||'Nothing to show.');

/* ---- orforest: odds ratios with intervals on a log axis; the line at 1 is "no association" ---- */
GS.renderer('orforest',(el,d,c)=>{
  const rows=d.rows.filter(r=>r.or!=null&&r.lo!=null&&r.hi!=null&&r.or>0&&r.lo>0);if(!rows.length)return none(el,'No model produced an interval.');
  const flag=rows.some(r=>r.flag);
  if(flag)H('div',{class:'note warn'},el,'Rows marked "overfitted" have fewer than 5 events per variable: do not interpret them.');
  const W=720,lm=250,rm=40,rh=30,tm=6,Ht=rows.length*rh+tm+46;const svg=c.svg(el,W,Ht,d.title||'odds ratios');
  const lo=Math.min(0,...rows.map(r=>Math.log10(r.lo))),hi=Math.max(0,...rows.map(r=>Math.log10(r.hi)));const pad=(hi-lo)*0.08||0.2;
  const x=D.linear(lo-pad,hi+pad,lm,W-rm);
  const cand=[0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,2,3,4,5,7,10,20,50,100];let ticks=cand.filter(v=>Math.log10(v)>=lo-pad&&Math.log10(v)<=hi+pad);while(ticks.length>8){ticks=ticks.filter((v,i)=>i%2===0||v===1);}
  const g=S('g',{class:'grid'},svg);ticks.forEach(v=>{S('line',{x1:x(Math.log10(v)),x2:x(Math.log10(v)),y1:tm,y2:tm+rows.length*rh},g);S('text',{x:x(Math.log10(v)),y:tm+rows.length*rh+16,'text-anchor':'middle',class:'mut'},svg,String(v));});
  S('line',{x1:x(0),x2:x(0),y1:tm,y2:tm+rows.length*rh,style:'stroke:var(--ink)','stroke-width':1.4},svg);
  S('text',{x:(lm+W-rm)/2,y:Ht-4,'text-anchor':'middle',class:'mut'},svg,d.xlabel||'odds ratio (log scale)');
  rows.forEach((r,i)=>{const y=tm+i*rh+rh/2;const lab=r.label.length>38?r.label.slice(0,37)+'…':r.label;
    S('text',{x:lm-8,y:y+4,'text-anchor':'end',class:'lbl'},svg,lab);
    const col=r.flag?'var(--c-none)':(r.lo>1||r.hi<1?'var(--c1)':'var(--c2)');
    S('line',{x1:x(Math.log10(r.lo)),x2:x(Math.log10(r.hi)),y1:y,y2:y,style:'stroke:'+col,'stroke-width':2.5,'stroke-linecap':'round'},svg);
    const dot=S('circle',{cx:x(Math.log10(r.or)),cy:y,r:5.5,style:'fill:'+col+';stroke:var(--panel);stroke-width:2'},svg);dot.setAttribute('tabindex','0');
    hover(dot,()=>'<b>'+esc(r.label)+'</b><br>OR '+r.or+' (95% '+r.lo+' to '+r.hi+')<br>'+r.n+' cases, '+r.deaths+' deaths · '+r.epv+' events per variable'+(r.p!=null?'<br>likelihood-ratio p '+r.p:'')+(r.flag?'<br><b>'+esc(r.flag)+'</b>':''));});
  const lg=H('div',{class:'legend'},el);[['var(--c1)','interval excludes 1'],['var(--c2)','interval includes 1'],['var(--c-none)','overfitted: do not interpret']].forEach(a=>{const s=H('span',null,lg);H('i',{style:'background:'+a[0]},s);s.appendChild(document.createTextNode(a[1]));});
});

/* ---- sharebars: share who died with a Wilson interval, one block per group of bars ---- */
GS.renderer('sharebars',(el,d,c)=>{
  d.groups.forEach(gr=>{if(gr.title)H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,gr.title);
    if(gr.hidden||!gr.rows||!gr.rows.length){none(el,'Not enough cases for bands of the minimum size.');return;}
    const rows=gr.rows,W=700,lm=270,rm=60,rh=30,Ht=rows.length*rh+38;const svg=c.svg(el,W,Ht,gr.title||d.title||'share who died');
    const x=D.linear(0,100,lm,W-rm);const g=S('g',{class:'grid'},svg);[0,25,50,75,100].forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g);S('text',{x:x(v),y:rows.length*rh+16,'text-anchor':'middle',class:'mut'},svg,v+'%');});
    S('text',{x:(lm+W-rm)/2,y:Ht-3,'text-anchor':'middle',class:'mut'},svg,'share who died (95% interval)');
    rows.forEach((r,i)=>{const y=i*rh+4,bh=rh-12;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.label.length>46?r.label.slice(0,45)+'…':r.label);
      const bar=S('rect',{x:x(0),y:y,width:Math.max(1,x(r.share)-x(0)),height:bh,rx:3,style:'fill:var(--c1);opacity:.85'},svg);bar.setAttribute('tabindex','0');
      S('line',{x1:x(r.lo),x2:x(r.hi),y1:y+bh/2,y2:y+bh/2,style:'stroke:var(--ink)','stroke-width':1.6},svg);S('line',{x1:x(r.lo),x2:x(r.lo),y1:y+2,y2:y+bh-2,style:'stroke:var(--ink)','stroke-width':1.6},svg);S('line',{x1:x(r.hi),x2:x(r.hi),y1:y+2,y2:y+bh-2,style:'stroke:var(--ink)','stroke-width':1.6},svg);
      S('text',{x:W-rm+6,y:y+bh/2+4,class:'mut'},svg,'n='+r.n);
      hover(bar,()=>'<b>'+esc(r.label)+'</b><br>'+r.share+'% died ('+r.deaths+' of '+r.n+')<br>95% '+r.lo+'% to '+r.hi+'%');});});
});

/* ---- oquant: interquartile summary of Ct per outcome group (no individual values) ---- */
GS.renderer('oquant',(el,d,c)=>{
  const targets=[...new Set(d.blocks.map(b=>b.target))];
  const lg=H('div',{class:'legend'},el);['Dead','Alive'].forEach(k=>{const s=H('span',null,lg);H('i',{style:'background:'+c.catColor(k)},s);s.appendChild(document.createTextNode(k));});
  const vals=d.blocks.filter(b=>!b.hidden).flatMap(b=>[b.q1,b.q3]);if(!vals.length)return none(el,'Every group has fewer than k cases.');
  const W=680,lm=120,rm=30,rh=34,Ht=d.blocks.length*rh+targets.length*20+40;const svg=c.svg(el,W,Ht,'Ct by outcome');
  const lo=Math.floor(Math.min(...vals)-3),hi=Math.ceil(Math.max(...vals)+3);const x=D.linear(lo,hi,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(6).forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:0,y2:Ht-34},g);S('text',{x:x(v),y:Ht-18,'text-anchor':'middle',class:'mut'},svg,String(v));});
  S('text',{x:(lm+W-rm)/2,y:Ht-3,'text-anchor':'middle',class:'mut'},svg,'Ct (cycles): lower = more virus; box = middle half of cases, bar = median');
  let y=4;targets.forEach(t=>{S('text',{x:4,y:y+12,style:'font-weight:700',class:'lbl'},svg,t);y+=20;
    d.blocks.filter(b=>b.target===t).forEach(b=>{S('text',{x:lm-8,y:y+14,'text-anchor':'end',class:'lbl'},svg,b.group+(b.hidden?'':' (n='+b.n+')'));
      if(b.hidden){S('text',{x:lm+6,y:y+14,class:'mut'},svg,'fewer than k cases: not shown');}
      else{const bx=S('rect',{x:x(b.q1),y:y+3,width:Math.max(2,x(b.q3)-x(b.q1)),height:20,rx:3,style:'fill:'+c.catColor(b.group)+';opacity:.8'},svg);bx.setAttribute('tabindex','0');
        S('line',{x1:x(b.med),x2:x(b.med),y1:y,y2:y+26,style:'stroke:var(--ink)','stroke-width':2.2},svg);
        hover(bx,()=>'<b>'+esc(b.group)+' · '+esc(t)+'</b><br>median '+b.med+'<br>middle half '+b.q1+' to '+b.q3+'<br>n = '+b.n);}
      y+=rh;});});
});

/* ---- schematic: the selection path as boxes with live counts; labelled as a schematic ---- */
GS.renderer('outcome_schematic',(el,d,c)=>{
  H('div',{class:'badge',style:'display:inline-block;margin-bottom:8px;padding:2px 8px;border:1px dashed var(--line);border-radius:6px;font-size:11px;color:var(--ink2)'},el,'SCHEMATIC: an explanation, not data');
  const row=H('div',{style:'display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:10px'},el);
  d.steps.forEach((s,i)=>{const b=H('div',{style:'border:1px solid var(--line);border-radius:8px;padding:8px 10px;background:var(--panel)'},row);
    H('div',{style:'font-weight:700;font-size:12.5px;margin-bottom:4px'},b,(i+1)+'. '+s.label);H('div',{class:'mut',style:'font-size:12px'},b,s.text);
    if(s.live)H('div',{style:'margin-top:6px;font-weight:700;color:var(--c1);font-size:12.5px'},b,'This run: '+s.live);});
  const dl=H('dl',{style:'display:grid;grid-template-columns:minmax(220px,45%) 1fr;gap:4px 14px;margin:12px 0 0;font-size:12.5px'},el);
  d.live.forEach(it=>{H('dt',{style:'color:var(--ink2);font-weight:600'},dl,it[0]);H('dd',{style:'margin:0'},dl,typeof it[1]==='number'?fmt.n(it[1]):String(it[1]));});
});

/* ---- cards_kv: label / value list ---- */
GS.renderer('cards_kv',(el,d,c)=>{const dl=H('dl',{style:'display:grid;grid-template-columns:minmax(200px,38%) 1fr;gap:6px 14px;margin:6px 0;font-size:12.5px'},el);
  d.items.forEach(it=>{H('dt',{style:'color:var(--ink2);font-weight:600'},dl,it[0]);H('dd',{style:'margin:0;overflow-wrap:anywhere'},dl,typeof it[1]==='number'?fmt.n(it[1]):String(it[1]));});});

/* ---- lists: titled bullet lists ---- */
GS.renderer('lists',(el,d,c)=>{d.lists.forEach(l=>{H('div',{style:'font-weight:700;margin:10px 0 4px'},el,l.title);const ul=H('ul',{style:'margin:0 0 6px 18px;padding:0;font-size:13px;line-height:1.5'},el);l.items.forEach(t=>H('li',null,ul,t));});});

GS.pack({id:'outcomes',title:'Outcome associations',tabs:[
  {id:'cohort',panels:[{id:'o_flow',wide:6},{id:'o_chars',wide:6},{id:'o_age',wide:6},{id:'o_sex',wide:6},{id:'o_state',wide:12}]},
  {id:'ct',panels:[{id:'o_ct_dist',wide:12},{id:'o_ct_share',wide:6},{id:'o_ct_or',wide:6}]},
  {id:'lineage',panels:[{id:'o_lin_tab',wide:6},{id:'o_lin_share',wide:6},{id:'o_lin_or',wide:12}]},
  {id:'variants',panels:[{id:'o_var_tab',wide:12},{id:'o_var_forest',wide:12},{id:'o_var_focus',wide:6}]},
  {id:'models',panels:[{id:'o_models',wide:12},{id:'o_adj_forest',wide:7},{id:'o_vif',wide:5},{id:'o_coef',wide:12}]},
  {id:'bias',panels:[{id:'o_bias',wide:12},{id:'o_survival',wide:12},{id:'o_sens',wide:6},{id:'o_tipping',wide:12},{id:'o_evalue',wide:12},{id:'o_power',wide:6}]},
  {id:'limits',panels:[{id:'o_limits',wide:12}]}]});
})();
