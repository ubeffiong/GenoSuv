/* Pack 'alignment': coverage truth, PCR against sequencing, and relatedness. Layout plus three renderers;
   every number comes from the builder, which computes over positions the genomes actually called. */
GS.pack({id:'alignment',title:'Coverage truth and relatedness',tabs:[
 {id:'coverage',panels:[{id:'al_coverage',wide:12},{id:'al_usable',wide:6},{id:'al_diversity',wide:6}]},
 {id:'pcr',panels:[{id:'al_ct_recovery',wide:7},{id:'al_result_usable',wide:5}]},
 {id:'relatedness',panels:[{id:'al_neighbours',wide:6},{id:'al_clusters',wide:6},{id:'al_within_between',wide:7},{id:'al_limits',wide:5}]}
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

/* how the number of groups moves with the threshold, for both linkage rules */
GS.renderer('clusterscan',(el,d,c)=>{
  const series=d.series||[];if(!series.length)return H('div',{class:'empty'},el,'Nothing to show.');
  D.legend(el,[{color:'var(--c1)',label:'single linkage (could be connected)'},{color:'var(--c2)',label:'complete linkage (all alike)'}]);
  const segs=[...new Set(series.map(s=>s.segment))];
  segs.forEach(seg=>{
    const rows=series.filter(s=>s.segment===seg);
    H('div',{class:'mut',style:'font-weight:700;margin:8px 0 2px'},el,seg+' segment');
    const W=640,lm=44,rm=20,tm=14,bm=40,Ht=210;
    const svg=c.svg(el,W,Ht,'groups against threshold for '+seg);
    const ts=rows[0].points.map(p=>p.threshold);
    const mx=Math.max(1,...rows.flatMap(r=>r.points.map(p=>p.groups)));
    const x=linear(Math.min(...ts),Math.max(...ts),lm,W-rm),y=linear(mx,0,tm,Ht-bm);
    D.gridY(svg,y,lm,W-rm,4);y.ticks(4).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,fmt.n(Math.round(v))));
    ts.forEach(t=>S('text',{x:x(t),y:Ht-bm+16,'text-anchor':'middle',class:'mut'},svg,String(t)));
    rows.forEach((r,i)=>{const col=i?'var(--c2)':'var(--c1)';
      S('path',{d:'M'+r.points.map(p=>x(p.threshold).toFixed(1)+' '+y(p.groups).toFixed(1)).join('L'),style:'fill:none;stroke:'+col+';stroke-width:2.2;stroke-linecap:round'},svg);
      r.points.forEach(p=>{const g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('circle',{cx:x(p.threshold),cy:y(p.groups),r:4,style:'fill:'+col+';stroke:var(--panel);stroke-width:1.2'},g);
        hover(g,()=>'<b>'+esc(r.linkage)+' linkage, threshold '+p.threshold+'</b><br>'+p.groups+' group(s) of two or more<br>largest '+p.largest+'<br>'+p.singletons+' genome(s) on their own');});});
    S('text',{x:(lm+W-rm)/2,y:Ht-6,'text-anchor':'middle',class:'mut'},svg,'threshold: differences allowed inside a group');
  });
  H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,'A line that climbs steeply means the groups depend on the threshold, so no single threshold should be quoted on its own.');
});
})();
