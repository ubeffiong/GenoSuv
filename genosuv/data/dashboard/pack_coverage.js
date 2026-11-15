/* Pack 'coverage': layout (grid spans) for the panels the builder computes. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'coverage',title:'Vaccine and antibody coverage baseline',tabs:[
 {id:'summary',panels:[{id:'cov_mix',wide:5},{id:'cov_identity',wide:7},{id:'cov_contacts',wide:7},{id:'cov_flags_summary',wide:5}]},
 {id:'inserts',panels:[{id:'ins_subs',wide:12},{id:'ins_region',wide:6},{id:'ins_detail',wide:6}]},
 {id:'mabs',panels:[{id:'mab_sites',wide:6},{id:'mab_class',wide:6},{id:'mab_examined',wide:12}]},
 {id:'glycans',panels:[{id:'gly_events',wide:7},{id:'gly_counts',wide:5},{id:'gly_overlap',wide:12}]},
 {id:'tcell',panels:[{id:'tc_groups',wide:5},{id:'tc_conservation',wide:7},{id:'tc_variants',wide:7},{id:'tc_allele',wide:5},{id:'tc_hla',wide:12},{id:'tc_details',wide:12}]},
 {id:'place',panels:[{id:'geo_xtab',wide:7},{id:'geo_flags',wide:5}]},
 {id:'flags',panels:[{id:'flags_table',wide:12},{id:'flags_missing',wide:6},{id:'limits',wide:6}]}
]});

(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc;
GS.renderer('cov_flag_summary',(el,d,c)=>{
  const rows=d.rows||[];if(!rows.length){H('div',{class:'empty'},el,'No rule summary is available.');return;}
  D.legend(el,[{color:'var(--c4)',label:'groups that meet the rule'}]);
  const W=680,rh=34,lm=220,rm=80,Ht=rows.length*rh+48,svg=c.svg(el,W,Ht,'groups flagged by each rule as a share of assessable groups');
  const x=D.linear(0,100,lm,W-rm);D.gridY(svg,x,lm,W-rm,4);[0,25,50,75,100].forEach(v=>S('text',{x:x(v),y:Ht-8,'text-anchor':'middle',class:'mut'},svg,v+'%'));
  rows.forEach((r,i)=>{const y=i*rh+5,bh=22,label=String(r.label);S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,label.length>34?label.slice(0,33)+'…':label);
    S('rect',{x:lm,y:y,width:W-lm-rm,height:bh,rx:4,style:'fill:var(--track)'},svg);
    const pct=r.assessable?100*r.flagged/r.assessable:null;if(pct!=null){const b=S('rect',{x:lm,y:y,width:Math.max(1,(W-lm-rm)*pct/100),height:bh,rx:4,style:'fill:var(--c4)'},svg);b.setAttribute('tabindex','0');b.setAttribute('aria-label',label+': '+r.flagged+' of '+r.assessable+' assessable groups');hover(b,()=>'<b>'+esc(label)+'</b><br>'+r.flagged+' of '+r.assessable+' assessable groups ('+pct.toFixed(1)+'%)');S('text',{x:W-rm+8,y:y+bh/2+4,class:'val'},svg,r.flagged+'/'+r.assessable);}else S('text',{x:W-rm+8,y:y+bh/2+4,class:'mut'},svg,'n/a');
  });
});
})();
