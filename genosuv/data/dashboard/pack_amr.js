/* Pack 'amr': layout for the antiviral target-site panels. Every number comes from the builder; this file only places them. */
GS.pack({id:'amr',title:'Antiviral target-site variation',tabs:[
 {id:'screen',panels:[{id:'amr_funnel',wide:6},{id:'amr_markers',wide:6},{id:'amr_targets',wide:12}]},
 {id:'variation',panels:[{id:'amr_regions',wide:7},{id:'amr_minor',wide:5}]},
 {id:'context',panels:[{id:'amr_catalogue',wide:12},{id:'amr_treatment',wide:6},{id:'amr_bacterial',wide:6},{id:'amr_limits',wide:12}]}
]});

(function(){
const D=GS.draw,H=D.H;
/* the input tables behind the screen: what was screened, which files, and any rejected rows */
GS.renderer('amr_catalogue',(el,d,c)=>{D.table(el,d.table,{collapsible:false});
  if(d.sources&&d.sources.rows&&d.sources.rows.length){H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'Public sources registered in this build');D.table(el,d.sources,{});}});
GS.renderer('amr_inputs',(el,d,c)=>{D.table(el,d.table,{});
  if(d.files&&d.files.rows&&d.files.rows.length){H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'Tables read for this run');D.table(el,d.files,{});}
  if(d.problems&&d.problems.rows&&d.problems.rows.length){H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'Rows that were not used');D.table(el,d.problems,{});}});
})();
