/* Pack 'cohort': layout for the cohort and diagnostics panels. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'cohort',title:'Cohort and diagnostics',tabs:[
 {id:'timeliness',panels:[{id:'delay_collection',wide:6},{id:'delay_admission',wide:6},{id:'ct_agreement',wide:7},{id:'ct_time',wide:5},{id:'positivity_time',wide:12}]},
 {id:'completeness',panels:[{id:'outcome_selection',wide:6},{id:'sequencing_selection',wide:6},{id:'recovery_curve',wide:12},{id:'metadata_missingness',wide:12},{id:'cohort_limits',wide:12}]}
]});

(function(){
const D=GS.draw,H=D.H;
/* delay distribution: the median and quartiles as cards, then the pooled day bands */
GS.renderer('delaydist',(el,d,c)=>{const st=d.stats||{};const cards=H('div',{class:'cards'},el);
  const card=(l,v,i)=>{const b=H('div',{class:'card'},cards);H('div',{class:'l'},b,l);H('div',{class:'v'},b,v);if(i)H('div',{class:'i'},b,i);};
  card('Median delay',st.median+' days',st.ci?('95% CI '+st.ci[0]+' to '+st.ci[1]+' days'):'bootstrap interval needs n ≥ 30');
  card('Middle half of cases',st.q1+' to '+st.q3+' days','interquartile range');
  card('Complete pairs',GS.draw.fmt.n(st.n||0),'both dates recorded');
  if(st.negative)card('Date-entry issues',String(st.negative),'end date before start date, left out');
  GS.draw.hbars(el,c,(d.rows||[]).map(r=>({label:r.label,value:r.value})),{unit:'samples',fmt:v=>String(v),lm:120,rh:24});});

/* metadata completeness: the field table the builder computed, then the pooled missingness patterns */
GS.renderer('metadata_table',(el,d,c)=>{D.table(el,d.table,{bars:[3],barMax:100});
  if(d.patterns&&d.patterns.rows&&d.patterns.rows.length){H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'Which fields are missing together');D.table(el,d.patterns,{});}});
})();

/* The fitted chance of a usable genome against Ct: the curve, its two cut-offs, and the range of Ct the run
   actually holds. The shaded band outside that range is drawn hatched, because a cut-off read there is an
   extrapolation and should not look like a measurement. */
GS.renderer('recovery',(el,d,c)=>{
  const H=GS.draw.H,S=GS.draw.S,fmt=GS.draw.fmt,hover=GS.draw.hover,esc=GS.draw.esc;
  const pts=d.curve||[];
  if(pts.length<2)return H('div',{class:'empty'},el,'Nothing to draw.');
  const W=660,Ht=320,lm=56,rm=24,tm=16,bm=48;
  const xs=pts.map(p=>p.ct);
  const x=GS.draw.linear(Math.min(...xs),Math.max(...xs),lm,W-rm);
  const y=GS.draw.linear(0,1,Ht-bm,tm);
  const svg=c.svg(el,W,Ht,'chance of a usable genome against Ct');
  GS.draw.gridY(svg,y,lm,W-rm,5);
  GS.draw.axisY(svg,y,lm,{format:v=>Math.round(100*v)+'%',label:'chance of a usable genome',cy:(Ht-bm+tm)/2});
  GS.draw.axisX(svg,x,Ht-bm,{x2:W-rm,cx:(lm+W-rm)/2,label:'Ct (more virus to the left)'});
  S('polyline',{points:pts.map(p=>x(p.ct)+','+y(p.p)).join(' '),fill:'none',style:'stroke:var(--c1)','stroke-width':2.4},svg);
  /* Each cut-off: a vertical stem with its interval as a band, hatched when it sits outside the data. */
  [['cut50',0.5,'even chance'],['cut80',0.8,'four in five']].forEach(([key,level,label])=>{
    const cut=d[key];if(!cut||cut.ct==null)return;
    const inside=cut.inside_observed!==false;
    if(cut.low!=null&&cut.high!=null){
      const x0=Math.max(lm,x(cut.low)),x1=Math.min(W-rm,x(cut.high));
      S('rect',{x:Math.min(x0,x1),y:tm,width:Math.abs(x1-x0),height:Ht-bm-tm,
                style:'fill:var(--c1);opacity:'+(inside?0.12:0.06)},svg);
    }
    const xc=x(cut.ct);
    if(xc>=lm&&xc<=W-rm){
      S('line',{x1:xc,x2:xc,y1:y(level),y2:Ht-bm,style:'stroke:var(--c2)','stroke-width':1.6,
                'stroke-dasharray':inside?'':'4 3'},svg);
      const dot=S('circle',{cx:xc,cy:y(level),r:4.5,style:'fill:var(--c2);stroke:var(--panel);stroke-width:1.5'},svg);
      hover(dot,()=>'<b>'+esc(label)+'</b><br>Ct '+cut.ct+(cut.low!=null?' ('+cut.low+' to '+cut.high+')':'')
        +(inside?'':'<br>outside the Ct range this run holds'));
      S('text',{x:xc+6,y:tm+12,class:'mut'},svg,'Ct '+cut.ct+(inside?'':' (extrapolated)'));
    }
  });
  GS.draw.legend(el,[{color:'var(--c1)',label:'fitted chance'},{color:'var(--c2)',label:'cut-off, with its interval'}]);
});
