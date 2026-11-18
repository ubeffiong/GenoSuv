/* Pack 'alignment': coverage truth, PCR against sequencing, and relatedness. Layout plus three renderers;
   every number comes from the builder, which computes over positions the genomes actually called. */
GS.pack({id:'alignment',title:'Coverage truth and relatedness',tabs:[
 {id:'coverage',panels:[{id:'al_coverage',wide:12},{id:'al_usable',wide:6},{id:'al_diversity',wide:6},{id:'al_callrisk',wide:12},{id:'al_batch',wide:7},{id:'al_mixed',wide:5}]},
 {id:'pcr',panels:[{id:'al_ct_recovery',wide:7},{id:'al_result_usable',wide:5},{id:'al_discordant',wide:5},{id:'al_segments',wide:7},{id:'al_oligo',wide:12}]},
 {id:'relatedness',panels:[{id:'al_neighbours',wide:6},{id:'al_clusters',wide:6},{id:'al_within_between',wide:7},{id:'al_reference',wide:7},{id:'al_carriers',wide:12},{id:'al_limits',wide:5}]}
]});

(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;

/* coverage track: per stretch of the reference, the share of genomes that called it, stacked with why not */
GS.renderer('covtrack',(el,d,c)=>{
  const charts=d.charts||[];
  if(!charts.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');
  charts.forEach(ch=>{
    const bins=ch.bins||[];if(!bins.length)return;
    const stacked=bins.some(b=>b.masked||b.absent);
    H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,ch.segment+' segment'+(ch.genomes?' · '+ch.genomes+' genomes':''));
    const W=680,lm=46,rm=14,tm=10,bm=30,Ht=stacked?168:120;
    const svg=c.svg(el,W,Ht,'coverage along '+ch.segment);
    const last=bins[bins.length-1].end,x=linear(1,last,lm,W-rm),y=linear(1,0,tm,Ht-bm);
    D.gridY(svg,y,lm,W-rm,4);
    [0,.25,.5,.75,1].forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,Math.round(v*100)+'%'));
    bins.forEach(b=>{const x0=x(b.start),x1=Math.max(x0+0.6,x(b.end));
      const parts=stacked?[['called',b.called,'var(--bar)'],['masked',b.masked,'var(--c4)'],['absent',b.absent,'var(--c-none)']]:[['share',b.called,'var(--bar)']];
      let base=0;const g=S('g',null,svg);g.setAttribute('tabindex','-1');
      parts.forEach(([name,v,col])=>{if(!v)return;const h=Math.max(0.5,y(0)-y(v));S('rect',{x:x0,y:y(base+v),width:x1-x0,height:h,style:'fill:'+col},g);base+=v;});
      hover(g,()=>'<b>'+b.start+'–'+b.end+'</b><br>'+(stacked?('called '+(100*b.called).toFixed(0)+'%<br>masked '+(100*b.masked).toFixed(0)+'%<br>absent '+(100*b.absent).toFixed(0)+'%')
        :('genomes differing '+(100*b.called).toFixed(1)+'%')));
      if(stacked&&b.called<0.5)S('rect',{x:x0,y:tm,width:x1-x0,height:Ht-bm-tm,style:'fill:var(--c4);opacity:.10'},svg);});
    [1,Math.round(last/2),last].forEach(v=>S('text',{x:x(v),y:Ht-10,'text-anchor':'middle',class:'mut'},svg,fmt.n(v)));
    S('text',{x:(lm+W-rm)/2,y:Ht-1,'text-anchor':'middle',class:'mut'},svg,'position on the '+ch.segment+' reference');
  });
  if((d.charts||[]).some(ch=>(ch.bins||[]).some(b=>b.masked||b.absent)))
    D.legend(el,[{color:'var(--bar)',label:'called by the genome'},{color:'var(--c4)',label:'masked (covered, not called)'},{color:'var(--c-none)',label:'absent (the genome stops here)'}]);
});

/* nearest-neighbour distances: how far each genome is from its closest comparable relative */
GS.renderer('nndist',(el,d,c)=>{
  (d.charts||[]).forEach(ch=>{
    const bins=ch.bins||[];if(!bins.length)return;
    H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,ch.segment+' segment · '+ch.n+' genomes compared');
    const W=640,lm=44,rm=16,tm=14,bm=38,Ht=200,bw=Math.min(42,(W-lm-rm)/bins.length-4);
    const svg=c.svg(el,W,Ht,'nearest-neighbour differences for '+ch.segment);
    const mx=Math.max(...bins.map(b=>b.value));const y=linear(mx,0,tm,Ht-bm);
    D.gridY(svg,y,lm,W-rm,4);y.ticks(4).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,fmt.n(Math.round(v))));
    bins.forEach((b,i)=>{const x=lm+(i+0.5)*((W-lm-rm)/bins.length)-bw/2;const g=S('g',null,svg);g.setAttribute('tabindex','0');
      S('rect',{x:x,y:y(b.value),width:bw,height:Math.max(1,y(0)-y(b.value)),style:'fill:'+(b.label==='0'?'var(--c4)':'var(--bar)')},g);
      S('text',{x:x+bw/2,y:Ht-bm+14,'text-anchor':'middle',class:'mut'},svg,b.label);
      hover(g,()=>'<b>'+b.value+' genome(s)</b><br>nearest relative differs at '+b.label+' position(s)');});
    S('text',{x:(lm+W-rm)/2,y:Ht-6,'text-anchor':'middle',class:'mut'},svg,'differences to the nearest comparable genome');
  });
  H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,'Counted only over positions both genomes called. Identical genomes are consistent with a shared source, a chain of infections and chance alike.');
});

/* how the number of groups moves with the threshold, plus a setup panel to open one choice */
GS.renderer('clusterscan',(el,d,c)=>{
  const series=d.series||[];if(!series.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const segs=[...new Set(series.map(s=>s.segment))];
  const st=Object.assign({segment:segs[0],linkage:'single',threshold:2,view:'scan'},d.start||{});
  if(!segs.includes(st.segment))st.segment=segs[0];
  const setup=H('details',{class:'setup',open:''},el);H('summary',null,setup,'Setup');
  const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  const box=H('div',null,el);
  function row(name,key,opts,kind){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,name);const td=H('td',null,tr);
    if(kind==='select'){const sel=H('select',{'aria-label':name},td);opts.forEach(([v,l])=>{const o=H('option',{value:String(v)},sel,l);if(String(st[key])===String(v))o.selected=true;});
      sel.onchange=()=>{st[key]=(typeof st[key]==='number')?Number(sel.value):sel.value;draw();};}
    else{const g=H('div',{class:'tools seg-in',role:'group','aria-label':name},td);
      opts.forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','aria-pressed':String(String(st[key])===String(v))},g,l);
        b.onclick=()=>{st[key]=(typeof st[key]==='number')?Number(v):v;[...g.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();};});}}
  if(segs.length>1)row('Segment','segment',segs.map(s=>[s,s]),'select');
  row('Linkage','linkage',[['single','Could be connected'],['complete','All alike']],'seg');
  row('Threshold','threshold',(d.thresholds||[0,1,2,5,10]).map(t=>[t,t+' difference'+(t===1?'':'s')]),'select');
  row('Show as','view',[['scan','Threshold scan'],['sizes','Group sizes at this threshold']],'seg');
  function current(){return series.find(s=>s.segment===st.segment&&s.linkage===st.linkage);}
  function drawScan(){
    D.legend(box,[{color:'var(--c1)',label:'single linkage (could be connected)'},{color:'var(--c2)',label:'complete linkage (all alike)'}]);
    const rows=series.filter(s=>s.segment===st.segment);
    const W=640,lm=44,rm=20,tm=14,bm=40,Ht=210;
    const svg=c.svg(box,W,Ht,'groups against threshold for '+st.segment);
    const ts=rows[0].points.map(p=>p.threshold);
    const mx=Math.max(1,...rows.flatMap(r=>r.points.map(p=>p.groups)));
    const x=linear(Math.min(...ts),Math.max(...ts),lm,W-rm),y=linear(mx,0,tm,Ht-bm);
    D.gridY(svg,y,lm,W-rm,4);y.ticks(4).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,fmt.n(Math.round(v))));
    ts.forEach(t=>S('text',{x:x(t),y:Ht-bm+16,'text-anchor':'middle',class:'mut'},svg,String(t)));
    S('line',{x1:x(st.threshold),x2:x(st.threshold),y1:tm,y2:Ht-bm,style:'stroke:var(--accent);stroke-dasharray:4 3'},svg);
    rows.forEach(r=>{const col=r.linkage==='single'?'var(--c1)':'var(--c2)';
      S('path',{d:'M'+r.points.map(p=>x(p.threshold).toFixed(1)+' '+y(p.groups).toFixed(1)).join('L'),style:'fill:none;stroke:'+col+';stroke-width:2.2;stroke-linecap:round;opacity:'+(r.linkage===st.linkage?1:0.45)},svg);
      r.points.forEach(p=>{const g=S('g',null,svg);g.setAttribute('tabindex','0');g.style.cursor='pointer';
        S('circle',{cx:x(p.threshold),cy:y(p.groups),r:4,style:'fill:'+col+';stroke:var(--panel);stroke-width:1.2'},g);
        g.onclick=()=>{st.threshold=p.threshold;st.linkage=r.linkage;st.view='sizes';rebuildSetup();draw();};
        D.hover(g,()=>'<b>'+esc(r.linkage)+' linkage, threshold '+p.threshold+'</b><br>'+p.groups+' group(s) of two or more<br>largest '+p.largest+'<br>'+p.singletons+' genome(s) on their own<br><i>click to open this choice</i>');});});
    S('text',{x:(lm+W-rm)/2,y:Ht-6,'text-anchor':'middle',class:'mut'},svg,'threshold: differences allowed inside a group');
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,'A line that climbs steeply means the groups depend on the threshold, so no single threshold should be quoted on its own. Click a point to open it.');}
  function drawSizes(){
    const r=current();const p=r&&r.points.find(x=>x.threshold===st.threshold);
    if(!p)return H('div',{class:'empty'},box,'That combination was not computed.');
    const cards=H('div',{class:'cards'},box);
    const card=(l,v,i)=>{const b=H('div',{class:'card'},cards);H('div',{class:'l'},b,l);H('div',{class:'v'},b,v);if(i)H('div',{class:'i'},b,i);};
    card('Groups of 2 or more',fmt.n(p.groups),st.linkage==='single'?'single linkage':'complete linkage');
    card('Genomes in a group',fmt.n(p.in_groups),'at '+st.threshold+' difference'+(st.threshold===1?'':'s'));
    card('On their own',fmt.n(p.singletons),'no comparable genome within the threshold');
    const sizes=p.sizes||[];
    if(!sizes.length){H('div',{class:'empty'},box,'No group size can be shown at this threshold without a small cell.');}
    else{const W=600,lm=90,rm=60,rh=26,Ht=sizes.length*rh+30;
      const svg=c.svg(box,W,Ht,'group sizes at threshold '+st.threshold);
      const mx=Math.max(...sizes.map(x=>x.groups));const x=linear(0,mx,lm,W-rm);
      sizes.forEach((v,i)=>{const y=i*rh+14,bh=16,g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},g,v.size+' genomes');
        S('rect',{x:lm,y:y,width:Math.max(1,x(v.groups)-lm),height:bh,style:'fill:var(--bar)'},g);
        S('text',{x:x(v.groups)+6,y:y+bh/2+4,class:'val'},g,fmt.n(v.groups));
        D.hover(g,()=>'<b>'+v.groups+' group(s)</b> of '+v.size+' genomes');});}
    if(p.pooled_groups)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,p.pooled_groups+' group size(s) are withheld because too few groups share them.');
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,'Group membership is not shown: these are counts of groups, not lists of genomes.');}
  function rebuildSetup(){[...tbody.querySelectorAll('select')].forEach(sel=>{const name=sel.getAttribute('aria-label');
      if(name==='Threshold')sel.value=String(st.threshold);if(name==='Segment')sel.value=st.segment;});
    [...tbody.querySelectorAll('.tools.seg-in')].forEach(g=>{const name=g.getAttribute('aria-label');
      [...g.children].forEach(b=>{const want=name==='Linkage'?(b.textContent.startsWith('Could')?'single':'complete'):(b.textContent.startsWith('Threshold')?'scan':'sizes');
        b.setAttribute('aria-pressed',String(String(name==='Linkage'?st.linkage:st.view)===want));});});}
  function draw(){box.innerHTML='';(st.view==='sizes'?drawSizes:drawScan)();}
  draw();});
})();
