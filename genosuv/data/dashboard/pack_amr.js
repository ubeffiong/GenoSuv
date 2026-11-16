/* Pack 'amr': layout for the antiviral target-site panels. Every number comes from the builder; this file only places them. */
GS.pack({id:'amr',title:'Antiviral target-site variation',tabs:[
 {id:'screen',panels:[{id:'amr_track',wide:12},{id:'amr_funnel',wide:6},{id:'amr_markers',wide:6},{id:'amr_targets',wide:12}]},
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
/* The AMR target map: each drug-target protein drawn to scale with its regions, its markers and how much of
   it could actually be read. Three layers on one residue axis, drawn from the payload the builder computed:

     1. the protein, with annotated region blocks on sub-lanes where they overlap, and a tick per marker
     2. a lollipop per marker: carriers over readable genomes, with its 95% interval; hollow where withheld
     3. the readable fraction per residue, hatched below half, so an unread stretch cannot look conserved

   Clicking a marker pins it and tells the rest of the pack (GS.emit('amr_marker')), which is how the marker
   screen, the novel-variation table and the minority panel follow the same selection. */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;
const KIND={domain:'var(--c1)',active_site:'var(--c3)',interface:'var(--c2)',motif:'var(--c6)',other:'var(--c-other)'};
const EVID=['clinical','in_vitro_phenotype','in_vitro_selection','structural_inference','predicted'];
/* evidence is ordinal, so it gets one hue getting lighter down the scale, never red-to-green */
const EVCOL=['var(--s700)','var(--s550)','var(--s400)','var(--s250)','var(--s100)'];

function hatchPattern(svg,id){
  const defs=S('defs',null,svg),p=S('pattern',{id:id,width:6,height:6,patternUnits:'userSpaceOnUse',patternTransform:'rotate(45)'},defs);
  S('rect',{width:6,height:6,style:'fill:var(--track)'},p);
  S('line',{x1:0,y1:0,x2:0,y2:6,style:'stroke:var(--muted);stroke-width:2;opacity:.55'},p);
  return 'url(#'+id+')';
}

function lanes(regions){                      /* overlapping regions go on their own sub-lane, never on top of each other */
  const out=[];
  regions.forEach(r=>{
    let lane=0;
    while(out.some(x=>x.lane===lane&&!(x.end<r.start||x.start>r.end)))lane++;
    out.push(Object.assign({lane:lane},r));
  });
  return out;
}

GS.renderer('amr_track',(el,d,c)=>{
  const charts=d.charts||[];
  if(!charts.length)return H('div',{class:'empty'},el,d.empty_text||'No target protein could be drawn.');
  const bar=H('div',{class:'heatbar'},el);
  const pinLabel=H('span',{class:'mut'},bar,'');
  let pinned=null;
  const views={};
  charts.forEach((ch,ci)=>{
    const box=H('div',null,el);
    const head=H('div',{class:'mut',style:'font-weight:700;margin:10px 0 2px'},box,
      ch.target_id+(ch.gene?' · '+ch.gene:'')+' · '+fmt.n(ch.length)+' residues'
      +(ch.segment?' · segment '+ch.segment:'')+(ch.accession?' · '+ch.accession:''));
    const zoomRow=H('div',{class:'btnrow'},box);
    const chartBox=H('div',null,box);
    let from=1,to=ch.length;
    function setRange(a,b){from=Math.max(1,Math.round(a));to=Math.min(ch.length,Math.round(b));if(to-from<8)to=Math.min(ch.length,from+8);draw();}
    views[ci]={draw:()=>draw()};

    function draw(){
      chartBox.innerHTML='';
      const W=680,lm=46,rm=22,topH=150,regionH=34,barH=16,trackH=52,Ht=topH+trackH+34;
      const svg=c.svg(chartBox,W,Ht,'markers on '+ch.target_id);
      const hatch=hatchPattern(svg,'amrhatch'+ci);
      const x=linear(from,to,lm,W-rm);
      const inView=v=>v>=from&&v<=to;

      /* layer 1: the protein, with its annotated regions */
      const placed=lanes((ch.regions||[]).filter(r=>r.end>=from&&r.start<=to));
      const laneN=Math.max(1,...placed.map(r=>r.lane+1));
      const proteinY=topH-barH-6;
      placed.forEach(r=>{
        const y=proteinY-(r.lane+1)*(regionH/Math.max(1,laneN))-2,h=Math.max(7,(regionH/Math.max(1,laneN))-3);
        const g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('rect',{x:x(Math.max(from,r.start)),y:y,width:Math.max(2,x(Math.min(to,r.end))-x(Math.max(from,r.start))),height:h,
                  style:'fill:'+(KIND[r.kind]||KIND.other)+';opacity:.85'},g);
        if(x(Math.min(to,r.end))-x(Math.max(from,r.start))>44)
          S('text',{x:x(Math.max(from,r.start))+4,y:y+h-2,style:'font-size:9.5px;fill:#fff'},g,String(r.name).slice(0,22));
        hover(g,()=>'<b>'+esc(r.name)+'</b><br>'+esc(r.kind.replace('_',' '))+'<br>residues '+r.start+'–'+r.end
          +'<br><i>the colour says which kind of region it is, not that it matters</i>');
      });
      S('rect',{x:lm,y:proteinY,width:W-lm-rm,height:barH,style:'fill:var(--track);stroke:var(--line)'},svg);
      S('text',{x:lm,y:proteinY+barH+12,class:'mut'},svg,String(from));
      S('text',{x:W-rm,y:proteinY+barH+12,'text-anchor':'end',class:'mut'},svg,String(to));
      S('text',{x:(lm+W-rm)/2,y:proteinY+barH+12,'text-anchor':'middle',class:'mut'},svg,'residue position ('+ch.numbering+' numbering)');

      /* layer 2: one lollipop per marker, carriers over readable genomes */
      const shares=(ch.markers||[]).filter(m=>m.share!=null).map(m=>m.share);
      const top=Math.max(10,Math.ceil(Math.max.apply(null,shares.concat([10]))/10)*10);
      const y=linear(top,0,8,proteinY-regionH-10);
      [0,top/2,top].forEach(v=>{S('line',{x1:lm,x2:W-rm,y1:y(v),y2:y(v),class:'grid'},svg);
        S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,v+'%');});
      (ch.markers||[]).filter(m=>inView(m.position)).forEach(m=>{
        const px=x(m.position),g=S('g',null,svg);g.setAttribute('tabindex','0');g.style.cursor='pointer';
        const ev=Math.max(0,EVID.indexOf(m.evidence)),col=EVCOL[ev]||'var(--c-other)';
        S('line',{x1:px,x2:px,y1:proteinY,y2:proteinY+barH,style:'stroke:'+col+';stroke-width:2'},g);   /* tick on the protein */
        const val=m.share==null?0:m.share;
        S('line',{x1:px,x2:px,y1:y(0),y2:y(val),style:'stroke:'+(m.masked?'var(--muted)':col)+';stroke-width:'+(pinned===m.marker_id?3:1.8)
          +(m.masked?';stroke-dasharray:3 3':'')},g);
        if(m.lo!=null)S('line',{x1:px,x2:px,y1:y(m.lo),y2:y(m.hi),style:'stroke:'+col+';stroke-width:1;opacity:.6'},g);
        S('circle',{cx:px,cy:y(val),r:pinned===m.marker_id?6:4.5,
          style:(m.masked?'fill:var(--panel);stroke:var(--muted);stroke-width:1.6;stroke-dasharray:2 2'
                         :'fill:'+col+';stroke:var(--panel);stroke-width:1.2')},g);
        S('text',{x:px,y:y(val)-9,'text-anchor':'middle',class:'val',style:'font-size:10px'},g,
          m.masked?('<'+m.k):(m.carriers+'/'+m.callable));
        const pin=()=>{pinned=(pinned===m.marker_id?null:m.marker_id);GS.emit('amr_marker',pinned);redrawAll();};
        g.onclick=pin;g.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pin();}};
        hover(g,()=>'<b>'+esc(m.marker_id)+' at '+m.position+'</b>'
          +(m.drug?'<br>drug: '+esc(m.drug):'')
          +(m.effect?'<br>reported effect: '+esc(m.effect.replace(/_/g,' ')):'')
          +'<br>evidence: '+esc((m.evidence||'').replace(/_/g,' '))
          +'<br>'+(m.masked?('fewer than '+m.k+' carriers: withheld'):(m.carriers+' of '+m.callable+' readable genomes'))
          +(m.lo!=null?'<br>95% interval '+m.lo.toFixed(1)+'% to '+m.hi.toFixed(1)+'%':'')
          +(m.enough?'':'<br>fewer than 10 readable genomes: no interval')
          +(m.sources?'<br>source: '+esc(m.sources):'')
          +'<br><i>click to pin; variation here is not resistance</i>');
      });

      /* layer 3: how much of each residue could be read at all */
      const t0=topH+6;
      S('rect',{x:lm,y:t0,width:W-lm-rm,height:trackH-18,style:'fill:'+hatch},svg);   /* nothing read = hatched ground */
      const read=(ch.readable||[]).filter(r=>inView(r.position));
      if(read.length){
        const step=(W-lm-rm)/Math.max(1,(to-from));
        read.forEach(r=>{
          const h=(trackH-18)*Math.max(0,Math.min(1,r.callable));
          const g=S('g',null,svg);g.setAttribute('tabindex','-1');
          S('rect',{x:x(r.position),y:t0+(trackH-18)-h,width:Math.max(1,step),height:h,
                    style:'fill:'+(r.callable<0.5?'var(--c4)':'var(--bar)')+';opacity:'+(r.callable<0.5?.85:.9)},g);
          hover(g,()=>'<b>residue '+r.position+'</b><br>'+Math.round(100*r.callable)+'% of genomes could read it'
            +(r.variants?'<br>'+r.variants+' differ from the reference':'')
            +(r.callable<0.5?'<br><i>fewer than half readable: do not read this stretch as conserved</i>':''));
        });
      }
      S('text',{x:lm-6,y:t0+10,'text-anchor':'end',class:'mut'},svg,'100%');
      S('text',{x:lm-6,y:t0+trackH-20,'text-anchor':'end',class:'mut'},svg,'0%');
      S('text',{x:lm,y:Ht-6,class:'mut'},svg,'readable fraction per residue (hatched where nothing was read)');
    }
    function redrawAll(){Object.keys(views).forEach(k=>views[k].draw());
      pinLabel.textContent=pinned?('pinned: '+pinned+' — the marker screen and the tables follow it'):'';}
    [['Whole protein',()=>setRange(1,ch.length)],
     ['First half',()=>setRange(1,Math.ceil(ch.length/2))],
     ['Second half',()=>setRange(Math.floor(ch.length/2),ch.length)],
     ['Around the markers',()=>{const ps=(ch.markers||[]).map(m=>m.position);if(ps.length)setRange(Math.min.apply(null,ps)-20,Math.max.apply(null,ps)+20);}]
    ].forEach(([label,fn])=>{const b=H('button',{class:'btn',type:'button'},zoomRow,label);b.onclick=fn;});
    draw();
  });
  D.legend(el,Object.keys(KIND).map(k=>({color:KIND[k],label:k.replace('_',' ')}))
    .concat([{color:'var(--bar)',label:'readable'},{color:'var(--c4)',label:'fewer than half readable'}]));
  H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,
    'Lollipop height is carriers over readable genomes, labelled x/n; a hollow dashed one is a count below k, withheld. Darker lollipops rest on stronger evidence in the supplied table. Variation at a drug-target site is not resistance.');
  GS.on('amr_marker',v=>{pinned=v;});
});

/* When a marker is pinned on the target map, the rest of the pack follows it: rows and cells that name the
   marker are highlighted wherever they are drawn. The selection carries no data of its own, so it can never
   reveal anything the panels did not already show. */
GS.on('amr_marker',id=>{
  const pack=document.querySelector('#main');if(!pack)return;
  pack.querySelectorAll('.amr-pinned').forEach(e=>e.classList.remove('amr-pinned'));
  if(!id)return;
  const needle=String(id);
  pack.querySelectorAll('table.t tbody tr').forEach(tr=>{
    if([...tr.children].some(td=>td.textContent.trim()===needle||td.textContent.includes('('+needle+')')))tr.classList.add('amr-pinned');});
  pack.querySelectorAll('svg text').forEach(t=>{
    if(t.textContent.includes(needle))t.classList.add('amr-pinned');});
});
})();
