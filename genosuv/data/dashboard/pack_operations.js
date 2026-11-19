/* Pack 'operations' (INTERNAL): layout and the two run-level renderers. Excluded from the public bundle by the builder's tier. */
GS.pack({id:'operations',title:'INTERNAL · Pipeline operations',tabs:[
 {id:'workflow',panels:[{id:'trace',wide:12},{id:'plan',wide:7},{id:'versions',wide:5}]},
 {id:'sequencing',panels:[{id:'demux',wide:7},{id:'gates',wide:5},{id:'qc_outliers',wide:12},{id:'readqc',wide:12},{id:'idmatch',wide:6}]},
 {id:'across',panels:[{id:'run_history',wide:12},{id:'run_interruptions',wide:5},{id:'run_latency',wide:7},{id:'run_drift',wide:12}]}
]});

(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;

/* demultiplexing: libraries as anonymous positions, sorted, against the even-loading line */
GS.renderer('demux',(el,d,c)=>{
  const s=d.summary||{},rows=d.rows||[];
  const cards=H('div',{class:'cards pipeperf-cards'},el);
  const card=(l,v,i,cls)=>{const b=H('div',{class:'card'+(cls?' '+cls:'')},cards);H('div',{class:'l'},b,l);H('div',{class:'v'},b,v);if(i)H('div',{class:'i'},b,i);};
  card('Libraries',fmt.n(s.libraries||0),'with reads in the report');
  card('Median reads',fmt.n(s.median_reads||0),'per library');
  card('Undetermined',(s.undetermined_pct!=null?s.undetermined_pct+'%':'n/a'),s.undetermined_lo!=null?('95% CI '+s.undetermined_lo+'% to '+s.undetermined_hi+'%'):'matched no index',(s.undetermined_pct>10?'pipeperf-fail':''));
  card('Unevenly loaded',fmt.n((s.under||0)+(s.over||0)),(s.under||0)+' low, '+(s.over||0)+' high',((s.under||0)+(s.over||0))?'pipeperf-fail':'');
  if(!rows.length)return;
  const W=680,lm=30,rm=40,tm=16,bm=34,Ht=250;
  const svg=c.svg(el,W,Ht,'read share per library');
  const mx=Math.max(...rows.map(r=>r.value),s.expected_pct||0)*1.15;
  const y=linear(mx,0,tm,Ht-bm),bw=Math.min(26,(W-lm-rm)/rows.length-2);
  D.gridY(svg,y,lm,W-rm,4);
  y.ticks(4).forEach(v=>S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,v.toFixed(0)+'%'));
  rows.forEach((r,i)=>{const x=lm+(i+0.5)*((W-lm-rm)/rows.length)-bw/2;const flag=s.expected_pct&&(r.value<s.expected_pct*0.3||r.value>s.expected_pct*3);
    const g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('rect',{x:x,y:y(r.value),width:Math.max(1,bw),height:Math.max(1,y(0)-y(r.value)),style:'fill:'+(flag?'var(--c4)':'var(--bar)')},g);
    hover(g,()=>'<b>'+esc(r.label)+'</b><br>'+fmt.n(r.n)+' reads ('+r.value.toFixed(2)+'% of the run)'+(flag?'<br>far from the even-loading share':''));});
  if(s.expected_pct){S('line',{x1:lm,x2:W-rm,y1:y(s.expected_pct),y2:y(s.expected_pct),style:'stroke:var(--muted);stroke-dasharray:4 3'},svg);
    S('text',{x:W-rm,y:y(s.expected_pct)-5,'text-anchor':'end',class:'mut'},svg,'even loading: '+s.expected_pct+'% each');}
  S('text',{x:(lm+W-rm)/2,y:Ht-6,'text-anchor':'middle',class:'mut'},svg,'libraries, largest first (positions, not sample names)');
});

/* read QC: each measure as a box of quartiles with 10th-90th whiskers, then what the filter removed */
GS.renderer('qcdist',(el,d,c)=>{
  const dists=d.dists||[];
  if(!dists.length)return H('div',{class:'empty'},el,'No read-QC report was found.');
  const W=680,lm=170,rm=70,rh=40,Ht=dists.length*rh+16;
  const svg=c.svg(el,W,Ht,'read quality distributions');
  dists.forEach((q,i)=>{const y=i*rh+22;
    const lo=Math.min(q.p10,q.q1),hi=Math.max(q.p90,q.q3),pad=((hi-lo)||Math.abs(hi)||1)*0.25;
    const x=linear(lo-pad,hi+pad,lm,W-rm),g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('text',{x:lm-10,y:y+4,'text-anchor':'end',class:'lbl'},g,q.label);
    S('line',{x1:x(q.p10),x2:x(q.p90),y1:y,y2:y,style:'stroke:var(--bar);stroke-width:2'},g);
    [q.p10,q.p90].forEach(v=>S('line',{x1:x(v),x2:x(v),y1:y-5,y2:y+5,style:'stroke:var(--bar);stroke-width:2'},g));
    S('rect',{x:x(q.q1),y:y-8,width:Math.max(2,x(q.q3)-x(q.q1)),height:16,style:'fill:var(--track);stroke:var(--bar)'},g);
    S('line',{x1:x(q.median),x2:x(q.median),y1:y-9,y2:y+9,style:'stroke:var(--accent);stroke-width:2.5'},g);
    const f=v=>q.unit==='reads'?fmt.n(Math.round(v)):v.toFixed(1)+(q.unit==='%'?'%':' '+q.unit);
    S('text',{x:W-rm+8,y:y+4,class:'mut'},g,'n='+fmt.n(q.n));
    S('text',{x:x(q.median),y:y-13,'text-anchor':'middle',class:'val'},g,f(q.median));
    hover(g,()=>'<b>'+esc(q.label)+'</b><br>median '+f(q.median)+'<br>middle half '+f(q.q1)+' to '+f(q.q3)+'<br>10th-90th '+f(q.p10)+' to '+f(q.p90)+'<br>n = '+fmt.n(q.n));});
  H('div',{class:'mut',style:'font-size:11.5px;margin-top:2px'},el,'Box: the middle half of samples. Line through it: the median. Whiskers: the 10th to 90th percentile. No sample is named.');
  if(d.reasons_table&&d.reasons_table.rows&&d.reasons_table.rows.length){
    H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'What the read filter removed');
    D.table(el,d.reasons_table,{bars:[2],barMax:100});}
});
})();
