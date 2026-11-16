/* Pack 'cohort': layout for the cohort and diagnostics panels. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'cohort',title:'Cohort and diagnostics',tabs:[
 {id:'timeliness',panels:[{id:'delay_collection',wide:6},{id:'delay_admission',wide:6},{id:'ct_agreement',wide:7},{id:'ct_time',wide:5},{id:'positivity_time',wide:12}]},
 {id:'completeness',panels:[{id:'outcome_selection',wide:6},{id:'sequencing_selection',wide:6},{id:'metadata_missingness',wide:12},{id:'cohort_limits',wide:12}]}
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
