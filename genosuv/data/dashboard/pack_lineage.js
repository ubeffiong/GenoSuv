/* Pack 'lineage': layout (grid spans) for the panels the builder computes. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'lineage',title:'Genomic characterisation and lineage',tabs:[
 {id:'lineage',panels:[{id:'lineage_by_place',wide:6},{id:'tile_map',wide:6},{id:'explore',wide:12},{id:'lineage_drill',wide:5},{id:'temporal',wide:7},{id:'diversity',wide:4},{id:'tree',wide:8},{id:'novelty',wide:6},{id:'candidates',wide:6},{id:'rarefaction',wide:6},{id:'pairdist',wide:6}]},
 {id:'molecular',panels:[{id:'tanglegram',wide:12},{id:'tree_support',wide:12},{id:'placement',wide:12},{id:'recurrent_sites',wide:12},{id:'gpc_sites',wide:6},{id:'gpc_structure',wide:6},{id:'gpc_baseline',wide:6},{id:'epitope_sites',wide:6},{id:'dnds',wide:6},{id:'epitope_burden',wide:6},{id:'selection_tests',wide:12},{id:'segment_concordance',wide:12},{id:'reassortment_strength',wide:12},{id:'mod_epitopes',wide:12}]},
 {id:'quality',panels:[{id:'completeness',wide:12},{id:'ct_scatter',wide:6},{id:'temporal_signal',wide:6},{id:'method_perf',wide:12},{id:'depth_profile',wide:12},{id:'mod_denovo',wide:12}]},
 {id:'spatiotemporal',panels:[{id:'growth',wide:6},{id:'lineage_advantage',wide:6},{id:'forecast_skill',wide:12},{id:'forecast_scores',wide:12},{id:'cases_vs_seq',wide:6},{id:'cases_by_place',wide:12},{id:'seasonal_pattern',wide:12},{id:'case_clusters',wide:12},{id:'place_structure',wide:12},{id:'migration',wide:12},{id:'mantel',wide:12},{id:'mod_beast',wide:12},{id:'mod_transmission',wide:12},{id:'mod_epimodels',wide:12}]},
 {id:'metadata',panels:[{id:'metadata_completeness',wide:6},{id:'quality_tiers',wide:6},{id:'cross_tool',wide:12},{id:'nextclade_rules',wide:6},{id:'pipeline_comparison',wide:12},{id:'qc_fail',wide:6}]},
]});

/* ---------------------------------------------------------------- the gene's backbone, rotatable
   A structure view that works in one offline file: the builder put one point per residue into the page, and
   this draws them. Dragging turns the model about its own centre (it was centred when it was written), the
   depth of a residue sets how large and how pale its dot is, and colour is the share of genomes that carried
   a substitution there. No structure library, no network, no per-sample anything. */
GS.renderer('structure3d',(el,d,c)=>{
  const pts=d.points||[];
  if(pts.length<3)return GS.draw.H('div',{class:'empty'},el,'Nothing to draw.');
  const H=GS.draw.H,S=GS.draw.S,fmt=GS.draw.fmt,hover=GS.draw.hover,esc=GS.draw.esc;
  const W=660,Ht=440,R=Math.min(W,Ht)/2-28;
  const setup=H('details',{class:'setup',open:''},el);H('summary',null,setup,'Setup');
  const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  function row(label,node){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,label);H('td',null,tr).appendChild(node);}
  const style=H('select',{'aria-label':'What to draw'});
  [['trace','Backbone and residues'],['dots','Residues only'],['varied','Varying residues only']].forEach(([v,t])=>H('option',{value:v},style,t));
  const spin=H('input',{type:'range',min:'0',max:'360',value:'20','aria-label':'Turn the model'});
  const tilt=H('input',{type:'range',min:'-90',max:'90',value:'0','aria-label':'Tilt the model'});
  row('Draw',style);row('Turn',spin);row('Tilt',tilt);
  const reset=H('button',{type:'button',class:'btn'},null,'Reset view');row('',reset);
  const box=H('div',null,el);
  /* The address carries the view, so a link opens on the same side of the molecule. */
  const saved=(GS.option&&GS.option('gpc.view')||'').split(',');
  if(saved.length===3){spin.value=saved[0];tilt.value=saved[1];style.value=saved[2]||'trace';}
  let drag=null;
  const maxR=Math.max(1,...pts.map(p=>Math.hypot(p.x,p.y,p.z)));
  const scale=R/maxR;

  function draw(){
    box.innerHTML='';
    const a=(+spin.value)*Math.PI/180,b=(+tilt.value)*Math.PI/180;
    const ca=Math.cos(a),sa=Math.sin(a),cb=Math.cos(b),sb=Math.sin(b);
    const mode=style.value;
    const proj=pts.map((p,i)=>{
      const x1=p.x*ca-p.z*sa, z1=p.x*sa+p.z*ca;          /* turn about the vertical axis */
      const y1=p.y*cb-z1*sb,  z2=p.y*sb+z1*cb;           /* then tilt towards the viewer */
      return {p:p,i:i,sx:W/2+x1*scale,sy:Ht/2-y1*scale,z:z2};
    });
    const zs=proj.map(q=>q.z),zmin=Math.min(...zs),zmax=Math.max(...zs),zr=(zmax-zmin)||1;
    const svg=c.svg(box,W,Ht,'the gene of interest, one point per residue, coloured by how often it varied');
    const g=S('g',null,svg);
    if(mode!=='dots'&&mode!=='varied'){
      for(let i=1;i<proj.length;i++){
        const u=proj[i-1],v=proj[i];
        if(v.p.r-u.p.r>4)continue;                        /* a gap in the chain is a gap, not a bond */
        S('line',{x1:u.sx,y1:u.sy,x2:v.sx,y2:v.sy,style:'stroke:var(--line)','stroke-width':1.4,'stroke-linecap':'round'},g);
      }
    }
    const order=proj.slice().sort((q,r)=>q.z-r.z);        /* far first, so near residues sit on top */
    order.forEach(q=>{
      const p=q.p;
      if(mode==='varied'&&!p.f)return;
      const depth=(q.z-zmin)/zr;                          /* 0 = farthest, 1 = nearest */
      const rad=(p.f?3.4:2.1)*(0.7+0.6*depth);
      const fill=p.f?('color-mix(in srgb, var(--s550) '+Math.round(14+Math.min(1,p.f)*86)+'%, var(--panel))'):'var(--c-none)';
      const dot=S('circle',{cx:q.sx,cy:q.sy,r:rad.toFixed(2),style:'fill:'+fill+';stroke:var(--panel);stroke-width:0.6;opacity:'+(0.45+0.55*depth).toFixed(2)},g);
      hover(dot,()=>'<b>'+esc(p.a||'residue')+' '+p.p+'</b><br>structure residue '+p.r
        +(p.f?('<br>'+(100*p.f).toFixed(1)+'% of genomes'+(p.n!=null?' ('+p.n+')':' (count withheld)')):'<br>no substitution seen here'));
    });
    GS.draw.legend(el.querySelector('.structure-key')||box,[
      {color:'var(--c-none)',label:'no substitution seen',stroke:true},
      {color:'color-mix(in srgb, var(--s550) 40%, var(--panel))',label:'some genomes'},
      {color:'var(--s550)',label:'most genomes'}]);
    if(GS.option)GS.option('gpc.view',spin.value+','+tilt.value+','+style.value);
    svg.style.touchAction='none';
    svg.addEventListener('pointerdown',e=>{drag={x:e.clientX,y:e.clientY,a:+spin.value,b:+tilt.value};svg.setPointerCapture(e.pointerId);});
    svg.addEventListener('pointermove',e=>{if(!drag)return;
      spin.value=String(((drag.a+(e.clientX-drag.x)*0.6)%360+360)%360);
      tilt.value=String(Math.max(-90,Math.min(90,drag.b-(e.clientY-drag.y)*0.6)));draw();});
    svg.addEventListener('pointerup',()=>{drag=null;});
    svg.addEventListener('pointercancel',()=>{drag=null;});
  }
  [style,spin,tilt].forEach(x=>x.oninput=x.onchange=draw);
  reset.onclick=()=>{spin.value='20';tilt.value='0';style.value='trace';draw();};
  draw();
});
