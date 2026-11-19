/* Pack 'amr': layout for the antiviral target-site panels. Every number comes from the builder; this file only places them. */
GS.pack({id:'amr',title:'Antiviral target-site variation',tabs:[
 {id:'screen',panels:[{id:'amr_track',wide:12},{id:'amr_funnel',wide:6},{id:'amr_markers',wide:6},{id:'amr_targets',wide:12},{id:'amr_evidence',wide:12}]},
 {id:'variation',panels:[{id:'amr_grid',wide:12},{id:'amr_pooled',wide:12},{id:'amr_cooccur',wide:12},{id:'amr_novel',wide:12},{id:'amr_variant_rank',wide:12},{id:'amr_regions',wide:7},{id:'amr_minor',wide:5},{id:'amr_selection',wide:12}]},
 {id:'context',panels:[{id:'amr_spacetime',wide:12},{id:'amr_spread',wide:12},{id:'amr_signal',wide:12},{id:'amr_catalogue',wide:12},{id:'amr_treatment',wide:6},{id:'amr_bacterial',wide:6},{id:'amr_bacterial_genes',wide:12},{id:'amr_limits',wide:12}]}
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

/* Panel 3's grid: every marker against every group, in the view the reader chooses, with the two largest
   groups compared beside it. Every view is drawn from the same counts, so switching cannot change which
   cells are shown, and a withheld cell looks withheld in all of them. */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc;
const VIEWS=[['value','Share'],['scaled','Rescaled within the marker'],['rank','Rank among the groups']];
GS.renderer('amr_grid',(el,d,c)=>{
  const grids=d.grids||{};const keys=Object.keys(grids);
  if(!keys.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const st={by:(keys.includes(d.start)?d.start:keys[0]),view:'value',pinned:GS.state.amr_marker||null};
  const setup=H('details',{class:'setup',open:''},el);H('summary',null,setup,'Setup');
  const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  const box=H('div',null,el);
  function row(name,opts,get,set){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,name);const td=H('td',null,tr);
    const g=H('div',{class:'tools seg-in',role:'group','aria-label':name},td);
    opts.forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','aria-pressed':String(get()===v)},g,l);
      b.onclick=()=>{set(v);[...g.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();};});}
  row('Group by',keys.map(k=>[k,grids[k].label]),()=>st.by,v=>{st.by=v;});
  row('Show',VIEWS,()=>st.view,v=>{st.view=v;});
  function cellFill(cell){
    if(cell.state==='masked')return 'var(--c-none)';
    if(cell.state!=='ok')return 'var(--track)';
    const v=st.view==='rank'?(cell.rank==null?null:(1-(cell.rank-1)/Math.max(1,(grids[st.by].ranks-1)))*100):cell[st.view];
    if(v==null)return 'var(--track)';
    return 'color-mix(in srgb, var(--s550) '+Math.round(8+Math.max(0,Math.min(100,v))*0.92)+'%, var(--panel))';
  }
  function cellText(cell){
    if(cell.state==='masked')return cell.text;
    if(cell.state!=='ok')return '';
    if(st.view==='value')return cell.text;
    if(st.view==='scaled')return cell.scaled.toFixed(0);
    return '#'+cell.rank;
  }
  function draw(){
    box.innerHTML='';
    const g=grids[st.by],rows=g.rows,cols=g.groups;
    const cw=Math.max(58,Math.min(110,520/Math.max(1,cols.length))),rh=26;
    const lm=Math.max(150,Math.min(260,Math.max.apply(null,rows.map(r=>r.label.length))*6.1+16));
    const W=lm+cw*cols.length+40,Ht=58+rh*rows.length;
    const svg=c.svg(box,Math.max(W,320),Ht,'markers against groups');svg.style.maxWidth=Math.max(W,320)+'px';
    cols.forEach((col,j)=>S('text',{x:lm+cw*j+cw/2,y:40,'text-anchor':'middle',class:'lbl'},svg,col.length>13?col.slice(0,12)+'\u2026':col));
    S('text',{x:lm+cw*cols.length/2,y:16,'text-anchor':'middle',class:'mut'},svg,g.label);
    rows.forEach((r,i)=>{
      const y=50+rh*i,pinned=st.pinned===r.marker_id;
      const label=S('text',{x:lm-8,y:y+rh/2+3,'text-anchor':'end',class:'lbl'+(pinned?' amr-pinned':'')},svg,r.label.length>34?r.label.slice(0,33)+'\u2026':r.label);
      label.style.cursor='pointer';
      label.onclick=()=>{st.pinned=(st.pinned===r.marker_id?null:r.marker_id);GS.emit('amr_marker',st.pinned);draw();};
      r.cells.forEach((cell,j)=>{
        const rect=S('rect',{x:lm+cw*j+1,y:y+1,width:cw-2,height:rh-2,
          style:'fill:'+cellFill(cell)+';stroke:'+(pinned?'var(--accent)':'var(--line)')+';stroke-width:'+(pinned?1.6:0.6)
            +(cell.state==='insufficient'?';stroke-dasharray:3 3':'')},svg);
        rect.setAttribute('tabindex','0');
        const txt=cellText(cell);
        if(txt)S('text',{x:lm+cw*j+cw/2,y:y+rh/2+4,'text-anchor':'middle',
          style:'font-size:10.5px;fill:'+((cell.state==='ok'&&(st.view==='value'?cell.value:st.view==='scaled'?cell.scaled:100-(cell.rank-1)*30)>55)?'#fff':'var(--ink)')},svg,txt);
        hover(rect,()=>'<b>'+esc(r.label)+'</b><br>'+esc(cols[j])+'<br>'
          +(cell.state==='ok'?(cell.text+' readable genomes carried it ('+cell.value.toFixed(1)+'%)'
              +'<br>rescaled within this marker: '+cell.scaled.toFixed(0)+'<br>rank among the groups: '+cell.rank)
            :cell.state==='masked'?('fewer than k carriers or non-carriers: withheld (' + cell.n + ' readable)')
            :('too few readable genomes here to assess ('+cell.n+')'))
          +'<br><i>click the marker name to pin it</i>');
      });
    });
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,
      st.view==='value'?'Cells are carriers over readable genomes. A dashed cell had too few readable genomes to assess; a grey one is withheld because the count is below k.'
      :st.view==='scaled'?'Each row is rescaled to its own largest group, so rows with different denominators can be compared in shape. The counts behind them do not change.'
      :'Rank within the row, 1 being the highest share. Ranks say nothing about how big the differences are.');
    const cmp=(d.compare||{})[st.by];
    if(cmp){
      H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},box,
        'The two largest groups compared: '+cmp.groups[0]+' against '+cmp.groups[1]);
      D.table(box,{columns:['Marker','Evidence',cmp.groups[0],cmp.groups[1],'Fisher p','Holm-adjusted'],
        rows:cmp.rows.map(r=>[r.label,r.evidence,r.a,r.b,r.p,r.holm])},{collapsible:false});
      H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,
        'Exploratory: Fisher\u2019s exact test on two groups, Holm-adjusted across the markers shown. Nothing here adjusts for place, time or anything else, and sampling effort differs between groups.');
    }
  }
  GS.on('amr_marker',v=>{if(v!==st.pinned){st.pinned=v;draw();}});
  draw();
});
})();

/* Panel 4: what varies across the target regions, including substitutions nobody listed.
   The entropy landscape and the readable band share one residue axis; clicking a residue opens what was
   actually seen there, drawn as a logo whose letter heights are the information at that site. A residue
   nobody could read is drawn as unread, never as agreement with the reference. */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;
GS.renderer('amr_novel',(el,d,c)=>{
  const charts=d.charts||[];
  if(!charts.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const st={target:charts[0].target_id,site:null,show:'entropy'};
  const setup=H('details',{class:'setup',open:''},el);H('summary',null,setup,'Setup');
  const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  const box=H('div',null,el);const detail=H('div',null,el);
  function seg(name,opts,get,set){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,name);const td=H('td',null,tr);
    const g=H('div',{class:'tools seg-in',role:'group','aria-label':name},td);
    opts.forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','aria-pressed':String(get()===v)},g,l);
      b.onclick=()=>{set(v);[...g.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();};});}
  if(charts.length>1)seg('Target',charts.map(ch=>[ch.target_id,ch.target_id]),()=>st.target,v=>{st.target=v;st.site=null;});
  seg('Show',[['entropy','How varied each residue is'],['conservation','How often the reference residue is seen']],()=>st.show,v=>{st.show=v;});

  function current(){return charts.find(ch=>ch.target_id===st.target)||charts[0];}

  function drawLogo(host,site,ch){
    /* letter heights are the information at the site: how much the residues seen there depart from no
       preference at all. A residue carried by fewer than k genomes was pooled in Python and shows as 'other'. */
    const parts=(site.composition||[]).filter(p=>p.n>0);
    const total=parts.reduce((a,p)=>a+p.n,0);
    if(!total)return H('div',{class:'empty'},host,'Nothing was readable at this residue.');
    const H2=-parts.reduce((a,p)=>{const q=p.n/total;return a+q*Math.log2(q);},0);
    const info=Math.max(0,Math.log2(20)-H2);
    const W=280,Ht=190,base=Ht-34,maxH=base-18;
    const svg=c.svg(host,W,Ht,'residues seen at position '+site.position);
    svg.style.maxWidth=W+'px';
    S('line',{x1:50,x2:W-20,y1:base,y2:base,style:'stroke:var(--line)'},svg);
    S('text',{x:44,y:base+4,'text-anchor':'end',class:'mut'},svg,'0');
    S('text',{x:44,y:base-maxH+8,'text-anchor':'end',class:'mut'},svg,Math.log2(20).toFixed(1));
    S('text',{x:8,y:base-maxH/2,'text-anchor':'middle',class:'mut',transform:'rotate(-90 8 '+(base-maxH/2)+')'},svg,'information (bits)');
    let y=base;
    parts.slice().sort((a,b)=>a.n-b.n).forEach(p=>{
      const share=p.n/total,h=maxH*(info/Math.log2(20))*share;
      if(h<=0.4)return;
      const g=S('g',null,svg);g.setAttribute('tabindex','0');
      const t=S('text',{x:(50+W-20)/2,y:y,'text-anchor':'middle',
        style:'font:700 '+Math.max(8,h*1.32).toFixed(1)+'px var(--sans);fill:'+(p.reference?'var(--muted)':p.pooled?'var(--c-other)':'var(--accent)')
          +';transform-box:fill-box;transform-origin:center bottom;transform:scaleY('+(h/Math.max(8,h*1.32)*1.32).toFixed(3)+')'},g,p.residue);
      hover(g,()=>'<b>'+esc(p.residue)+'</b><br>'+p.n+' of '+total+' readable genomes ('+(100*share).toFixed(1)+'%)'
        +(p.reference?'<br>the reference residue':p.pooled?'<br>residues each carried by fewer than k genomes, pooled':''));
      y-=h;
    });
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:2px'},host,
      'Letter height is how much this residue is pinned down: a tall single letter means every readable genome agreed. '+site.callable+' genome(s) could read it.');
  }

  function drawDetail(){
    detail.innerHTML='';
    const ch=current();
    const site=st.site==null?null:ch.sites.find(x=>x.position===st.site);
    if(!site){H('div',{class:'mut',style:'font-size:11.5px'},detail,'Click a residue above to see what was seen there.');return;}
    const grid=H('div',{class:'drillgrid'},detail);
    const left=H('div',{class:'drill-l'},grid),right=H('div',{class:'drill-r'},grid);
    H('div',{class:'sub-h'},left,'Residue '+site.position+(site.region?' \u00b7 '+site.region:'')
      +(site.known_marker?' \u00b7 in the marker table':''));
    drawLogo(left,site,ch);
    H('div',{class:'sub-h'},right,'What was seen at residue '+site.position);
    D.table(right,{columns:['Residue','Genomes','Share of readable','Note'],
      rows:(site.composition||[]).map(p=>[p.residue,p.n,(100*p.n/Math.max(1,site.callable)).toFixed(1)+'%',
        p.reference?'the reference residue':p.pooled?'pooled: each below k':'differs from the reference'])},{collapsible:false});
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},right,
      site.assessed?('Readable in '+site.callable+' of '+ch.genomes+' genome(s); entropy '+site.entropy.toFixed(2)+' bits.'
        +(site.known_marker?'':' This residue is not in the marker table, so nobody has asked about it here yet.'))
      :'Too few genomes could read this residue to describe it; it is drawn as unread rather than as conserved.');
  }

  function draw(){
    box.innerHTML='';
    const ch=current();
    const sites=ch.sites||[];
    if(!sites.length)return H('div',{class:'empty'},box,'No residue of this target could be read.');
    const W=680,lm=46,rm=20,tm=14,bodyH=120,bandH=26,Ht=tm+bodyH+bandH+30;
    const svg=c.svg(box,W,Ht,'variation across '+ch.target_id);
    const from=sites[0].position,to=sites[sites.length-1].position;
    const x=linear(from,to,lm,W-rm);
    const step=Math.max(1.2,(W-lm-rm)/Math.max(1,sites.length));
    const maxE=Math.max(0.5,...sites.map(s=>s.entropy));
    const y=st.show==='entropy'?linear(maxE,0,tm,tm+bodyH):linear(1,0,tm,tm+bodyH);
    [0,0.5,1].forEach(f=>{const v=st.show==='entropy'?maxE*f:f;
      S('line',{x1:lm,x2:W-rm,y1:y(v),y2:y(v),class:'grid'},svg);
      S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,st.show==='entropy'?v.toFixed(1):(v*100).toFixed(0)+'%');});
    sites.forEach(s=>{
      const px=x(s.position),g=S('g',null,svg);g.setAttribute('tabindex','0');g.style.cursor='pointer';
      const unread=!s.assessed;
      const v=st.show==='entropy'?s.entropy:(s.conservation==null?0:s.conservation);
      if(unread){
        S('rect',{x:px,y:tm,width:step,height:bodyH,style:'fill:var(--c-none);opacity:.5'},g);
      }else{
        S('rect',{x:px,y:y(v),width:step,height:Math.max(0.6,y(0)-y(v)),
          style:'fill:'+(s.known_marker?'var(--c4)':s.variants?'var(--accent)':'var(--bar)')+';opacity:'+(s.variants?0.95:0.5)},g);
      }
      if(st.site===s.position)S('rect',{x:px-0.5,y:tm,width:step+1,height:bodyH,style:'fill:none;stroke:var(--accent);stroke-width:1.5'},g);
      /* the readable band underneath: this is what stops an unread stretch reading as conserved */
      S('rect',{x:px,y:tm+bodyH+6,width:step,height:bandH-8,
        style:'fill:'+(s.readable<0.5?'var(--c4)':'var(--bar)')+';opacity:'+(0.25+0.75*s.readable)},g);
      g.onclick=()=>{st.site=(st.site===s.position?null:s.position);draw();};
      g.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();g.onclick();}};
      hover(g,()=>'<b>residue '+s.position+'</b> ('+esc(s.ref_aa)+')'
        +(s.assessed?('<br>entropy '+s.entropy.toFixed(2)+' bits<br>'+s.variants+' of '+s.callable+' readable genomes differ'
            +(s.conservation!=null?'<br>reference residue in '+(100*s.conservation).toFixed(0)+'%':''))
          :'<br>too few genomes could read it to describe it')
        +'<br>readable in '+Math.round(100*s.readable)+'% of genomes'
        +(s.region?'<br>region: '+esc(s.region):'')+(s.known_marker?'<br>in the marker table':'')
        +'<br><i>click to open this residue</i>');
    });
    [from,Math.round((from+to)/2),to].forEach(v=>S('text',{x:x(v),y:Ht-14,'text-anchor':'middle',class:'mut'},svg,String(v)));
    S('text',{x:(lm+W-rm)/2,y:Ht-2,'text-anchor':'middle',class:'mut'},svg,
      'residue position ('+ch.numbering+' numbering); the band is how many genomes could read each one');
    D.legend(box,[{color:'var(--bar)',label:'no difference seen'},{color:'var(--accent)',label:'differs in some genomes'},
      {color:'var(--c4)',label:'in the marker table'},{color:'var(--c-none)',label:'too few genomes to assess'}]);
    drawDetail();
  }
  draw();
  if(d.regions_table&&d.regions_table.rows&&d.regions_table.rows.length){
    H('div',{class:'mut',style:'font-size:11.5px;margin:12px 0 2px;font-weight:700'},el,'Each region summarised');
    D.table(el,d.regions_table,{collapsible:false});
  }
});
})();

/* Panel 5: what was seen below the consensus, and how much of the run could be looked at at all.
   Frequencies are aggregate bins, never one point per sample. The detection curves use no sample data: they
   are what a given depth could have found, which is the honest answer to "we saw nothing". */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;
const FREQCOL=['var(--s100)','var(--s250)','var(--s400)','var(--s550)','var(--s700)','var(--c4)'];
GS.renderer('amr_minor',(el,d,c)=>{
  const ctx=d.context||{};
  /* B: who could be looked at at all - drawn first, because it decides how to read everything else */
  const cov=d.coverage||[];
  if(cov.length){
    const total=cov.reduce((a,x)=>a+x.n,0)||1;
    H('div',{class:'mut',style:'font-weight:700;margin:2px 0 4px'},el,'How many samples could be looked at');
    const W=640,lm=240,rm=60,rh=26,Ht=cov.length*rh+8;
    const svg=c.svg(el,W,Ht,'samples by whether a minority variant could be assessed');
    const x=linear(0,total,lm,W-rm);
    cov.forEach((row,i)=>{const y=i*rh+4,bh=16,g=S('g',null,svg);g.setAttribute('tabindex','0');
      S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},g,row.label);
      S('rect',{x:lm,y:y,width:W-lm-rm,height:bh,style:'fill:var(--track)'},g);
      S('rect',{x:lm,y:y,width:Math.max(1,x(row.n)-lm),height:bh,
        style:'fill:'+(/Deep enough/.test(row.label)?'var(--bar)':/Below the depth/.test(row.label)?'var(--c4)':'var(--c-none)')},g);
      S('text',{x:x(row.n)+6,y:y+bh/2+4,class:'val'},g,fmt.n(row.n));
      hover(g,()=>'<b>'+esc(row.label)+'</b><br>'+row.n+' of '+total+' sample(s)'
        +(/Below the depth/.test(row.label)?'<br>not assessable, which is not the same as nothing being there':''));});
  }
  /* A: the frequency distribution per marker, in bins */
  const dist=d.distribution||[];
  if(dist.length){
    H('div',{class:'mut',style:'font-weight:700;margin:12px 0 2px'},el,'How often each frequency band was seen, per marker');
    D.legend(el,(d.bin_labels||[]).map((l,i)=>({color:FREQCOL[i%FREQCOL.length],label:l})));
    const W=660,lm=170,rm=60,rh=30,Ht=dist.length*rh+30;
    const svg=c.svg(el,W,Ht,'minority allele frequency bands per marker');
    const maxN=Math.max(1,...dist.map(m=>m.bins.reduce((a,b)=>a+(b.n||0),0)));
    const x=linear(0,maxN,lm,W-rm);
    dist.forEach((m,i)=>{const y=i*rh+8,bh=18;let cursor=lm;
      S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,m.marker_id);
      m.bins.forEach((b,j)=>{
        if(b.masked){const g=S('g',null,svg);g.setAttribute('tabindex','0');
          S('rect',{x:cursor,y:y,width:12,height:bh,style:'fill:var(--c-none);stroke:var(--panel)'},g);
          hover(g,()=>'<b>'+esc(b.label)+'</b><br>fewer than k readings: withheld');cursor+=12;return;}
        if(!b.n)return;
        const w=Math.max(2,x(b.n)-lm);const g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('rect',{x:cursor,y:y,width:w,height:bh,style:'fill:'+FREQCOL[j%FREQCOL.length]+';stroke:var(--panel)'},g);
        hover(g,()=>'<b>'+esc(m.marker_id)+'</b><br>'+esc(b.label)+': '+b.n+' reading(s)<br>'+m.assessable_samples+' sample(s) were deep enough at this marker');
        cursor+=w;});
      S('text',{x:W-rm+6,y:y+bh/2+4,class:'mut'},svg,'n='+m.assessable_samples);});
    S('text',{x:(lm+W-rm)/2,y:Ht-4,'text-anchor':'middle',class:'mut'},svg,'readings that cleared the gates, by frequency band');
  }
  /* C: depth against frequency, as counts */
  if((d.grid||[]).length){
    H('div',{class:'mut',style:'font-weight:700;margin:12px 0 2px'},el,'Depth against frequency');
    D.table(el,{columns:['Depth'].concat(d.bin_labels||[]),
      rows:(d.grid||[]).map(r=>[r.label].concat(r.cells.map(x=>x.text)))},{collapsible:false});
  }
  /* The curves: what a given depth could have found at all. No sample data goes into them. */
  const power=d.power||[];
  if(power.length){
    H('div',{class:'mut',style:'font-weight:700;margin:12px 0 2px'},el,'What a given depth could have found');
    const W=640,lm=52,rm=90,tm=14,bm=38,Ht=200;
    const svg=c.svg(el,W,Ht,'chance of seeing a minority allele at a given depth');
    const depths=power[0].points.map(p=>p.depth);
    const x=linear(Math.log10(depths[0]),Math.log10(depths[depths.length-1]),lm,W-rm),y=linear(1,0,tm,Ht-bm);
    [0,0.25,0.5,0.75,1].forEach(v=>{S('line',{x1:lm,x2:W-rm,y1:y(v),y2:y(v),class:'grid'},svg);
      S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,(v*100).toFixed(0)+'%');});
    depths.forEach(dp=>S('text',{x:x(Math.log10(dp)),y:Ht-bm+16,'text-anchor':'middle',class:'mut'},svg,String(dp)));
    power.forEach((row,i)=>{const col='var(--c'+((i%7)+1)+')';
      S('path',{d:'M'+row.points.map(p=>x(Math.log10(p.depth)).toFixed(1)+' '+y(p.power).toFixed(1)).join('L'),
        style:'fill:none;stroke:'+col+';stroke-width:2.2;stroke-linecap:round'},svg);
      const last=row.points[row.points.length-1];
      S('text',{x:W-rm+6,y:y(last.power)+4,class:'mut',style:'fill:'+col},svg,(row.freq*100)+'% allele');
      row.points.forEach(p=>{const g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('circle',{cx:x(Math.log10(p.depth)),cy:y(p.power),r:3,style:'fill:'+col},g);
        hover(g,()=>'<b>'+(row.freq*100)+'% allele at depth '+p.depth+'</b><br>seen at all in '+(100*p.power).toFixed(0)+'% of samples like this<br><i>arithmetic only: no sample data</i>');});});
    if(ctx.gate_depth){S('line',{x1:x(Math.log10(ctx.gate_depth)),x2:x(Math.log10(ctx.gate_depth)),y1:tm,y2:Ht-bm,
      style:'stroke:var(--accent);stroke-dasharray:4 3'},svg);
      S('text',{x:x(Math.log10(ctx.gate_depth)),y:tm-2,'text-anchor':'middle',class:'mut'},svg,'depth gate '+ctx.gate_depth);}
    S('text',{x:(lm+W-rm)/2,y:Ht-4,'text-anchor':'middle',class:'mut'},svg,'sequencing depth at the site (log scale)');
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:2px'},el,
      'The chance of seeing at least three supporting reads. It uses no sample data, so it answers "we saw nothing" with what nothing is worth at that depth.');
  }
  if(d.gates&&d.gates.rows&&d.gates.rows.length){
    H('div',{class:'mut',style:'font-weight:700;margin:12px 0 2px'},el,'Which gate each reading met');
    D.table(el,d.gates,{collapsible:false});
  }
  H('div',{class:'note warn',style:'margin-top:10px'},el,
    'Capture and amplification distort within-host frequencies; the consensus caller rarely reports alleles in the lowest few percent; and a site below the depth gate cannot be assessed at all. Absence here is not evidence of absence, and nothing on this panel infers drug exposure from sequence.');
});
})();

/* Panel 6: how the variation sits across lineages, and how many separate origins the tree needs.
   The dumbbell puts carriers and origins on one line per marker, because the gap between them is the whole
   point: many carriers from few origins is one change spreading, as many origins as carriers is the change
   arising again and again. Neither is a transmission claim, and the panel says so. */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;
GS.renderer('amr_spread',(el,d,c)=>{
  const rows=d.rows||[],dumb=d.dumbbell||[];
  if(rows.length){
    H('div',{class:'mut',style:'font-weight:700;margin:2px 0 4px'},el,'Carriers in each lineage');
    D.dotwhisker(el,c,rows.map(r=>({label:r.label,value:r.value,lo:r.lo,hi:r.hi,n:r.n})),
      {unit:'% of readable genomes in that lineage',aria:'carriers by lineage'});
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:2px'},el,
      'Each row is one marker in one lineage, with its 95% interval; a lineage appears only where carriers and non-carriers both reach k.');
  }
  if(dumb.length){
    H('div',{class:'mut',style:'font-weight:700;margin:12px 0 4px'},el,'Carriers against the fewest origins the tree needs');
    D.legend(el,[{color:'var(--bar)',label:'carriers on the tree'},{color:'var(--c4)',label:'fewest separate origins'}]);
    const W=660,lm=170,rm=150,rh=34,Ht=dumb.length*rh+28;
    const svg=c.svg(el,W,Ht,'carriers against origins per marker');
    const mx=Math.max(2,...dumb.map(x=>x.carriers));
    const x=linear(0,mx,lm,W-rm);
    [0,Math.round(mx/2),mx].forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:6,y2:Ht-20,class:'grid'},svg);
      S('text',{x:x(v),y:Ht-6,'text-anchor':'middle',class:'mut'},svg,String(v));});
    dumb.forEach((m,i)=>{const y=i*rh+20,g=S('g',null,svg);g.setAttribute('tabindex','0');g.style.cursor='pointer';
      S('text',{x:lm-10,y:y+4,'text-anchor':'end',class:'lbl'},g,m.marker_id);
      S('line',{x1:x(Math.min(m.origins,m.carriers)),x2:x(Math.max(m.origins,m.carriers)),y1:y,y2:y,
        style:'stroke:var(--line);stroke-width:3'},g);
      S('circle',{cx:x(m.origins),cy:y,r:5,style:'fill:var(--c4);stroke:var(--panel);stroke-width:1.2'},g);
      S('circle',{cx:x(m.carriers),cy:y,r:5,style:'fill:var(--bar);stroke:var(--panel);stroke-width:1.2'},g);
      S('text',{x:W-rm+8,y:y+4,class:'mut'},g,m.carriers+' from '+m.origins+(m.ratio!=null?' ('+m.ratio+' each)':''));
      g.onclick=()=>GS.emit('amr_marker',GS.state.amr_marker===m.marker_id?null:m.marker_id);
      hover(g,()=>'<b>'+esc(m.marker_id)+'</b><br>'+m.carriers+' carrier(s) among '+m.tips+' readable tip(s)'
        +'<br>fewest separate origins: '+m.origins
        +(m.ratio!=null?'<br>'+m.ratio+' carrier(s) per origin':'')
        +'<br>'+esc(m.reading)
        +'<br><i>an origin is a change along a branch of one tree, not a transmission event</i>');});
    if(d.origins_table&&d.origins_table.rows&&d.origins_table.rows.length)D.table(el,d.origins_table,{});
  }
  if(d.waiting&&d.waiting.rows&&d.waiting.rows.length){
    H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},el,'Markers with no origin count');
    D.table(el,d.waiting,{collapsible:false});
  }
  if(!rows.length&&!dumb.length)H('div',{class:'empty'},el,'Nothing can be shown without lineages or a tree.');
});
})();

/* Panel 7: when and where one marker was seen. The map, the ranking and the trend all move together with the
   marker selector, and a place or quarter without enough readable genomes is drawn as not shown rather than
   as zero, because those are different statements. */
(function(){
const D=GS.draw,H=D.H,S=D.S,fmt=D.fmt,hover=D.hover,esc=D.esc,linear=D.linear;
function shareFill(v){return v==null?'var(--c-none)':'color-mix(in srgb, var(--s550) '+Math.round(8+Math.max(0,Math.min(100,v))*0.92)+'%, var(--panel))';}
GS.renderer('amr_spacetime',(el,d,c)=>{
  const markers=d.markers||[];
  if(!markers.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const st={marker:(markers.includes(GS.state.amr_marker)?GS.state.amr_marker:(d.start||markers[0]))};
  const setup=H('details',{class:'setup',open:''},el);H('summary',null,setup,'Setup');
  const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,'Marker');
  const sel=H('select',{'aria-label':'Marker'},H('td',null,tr));
  markers.forEach(m=>{const o=H('option',{value:m},sel,m);if(m===st.marker)o.selected=true;});
  sel.onchange=()=>{st.marker=sel.value;GS.emit('amr_marker',st.marker);draw();};
  const box=H('div',null,el);

  function drawMap(host,points){
    const polys=d.boundaries||[];
    if(!polys.length)return;
    let x0=180,x1=-180,y0=90,y1=-90;
    const each=(poly,fn)=>{(poly.type==='Polygon'?[poly.coordinates]:poly.coordinates).forEach(multi=>multi.forEach(ring=>fn(ring)));};
    polys.forEach(p0=>each(p0,ring=>ring.forEach(pt=>{x0=Math.min(x0,pt[0]);x1=Math.max(x1,pt[0]);y0=Math.min(y0,pt[1]);y1=Math.max(y1,pt[1]);})));
    const W=330,pad=10,k=(W-2*pad)/Math.max(0.001,(x1-x0)),Ht=Math.max(150,Math.round((y1-y0)*k)+2*pad);
    const X=v=>pad+(v-x0)*k,Y=v=>pad+(y1-v)*k;
    const svg=c.svg(host,W,Ht,'carrier share by place');svg.style.maxWidth=W+'px';
    const byName={};(points||[]).forEach(p0=>byName[p0.group]=p0);
    polys.forEach(poly=>{
      const pt=byName[poly.name];
      const path=[];each(poly,ring=>path.push('M'+ring.map(p0=>X(p0[0]).toFixed(1)+' '+Y(p0[1]).toFixed(1)).join('L')+'Z'));
      const g=S('g',null,svg);g.setAttribute('tabindex','0');
      S('path',{d:path.join(''),style:'fill:'+(pt?shareFill(pt.value):'var(--track)')+';stroke:var(--panel);stroke-width:1'},g);
      hover(g,()=>'<b>'+esc(poly.name)+'</b><br>'+(!pt?'no readable genome here'
        :pt.state==='ok'?(pt.carriers+' of '+pt.n+' readable genomes ('+pt.value.toFixed(1)+'%)')
        :(esc(pt.label||'not shown')+' \u2014 '+pt.n+' readable genome(s)')));
    });
    H('div',{class:'mut',style:'font-size:11.5px;margin-top:2px'},host,'Shaded by carrier share. Grey means not shown: too few readable genomes, or a count below k.');
  }

  function drawRanking(host,points){
    const shown=(points||[]).filter(p0=>p0.state==='ok').sort((a,b)=>b.value-a.value);
    const hidden=(points||[]).filter(p0=>p0.state!=='ok');
    if(shown.length){
      const W=330,lm=100,rm=56,rh=24,Ht=shown.length*rh+12;
      const svg=c.svg(host,W,Ht,'places ranked by carrier share');svg.style.maxWidth=W+'px';
      const x=linear(0,Math.max(1,...shown.map(p0=>p0.hi)),lm,W-rm);
      shown.forEach((p0,i)=>{const y=i*rh+8,bh=13,g=S('g',null,svg);g.setAttribute('tabindex','0');
        S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},g,p0.group);
        S('line',{x1:x(p0.lo),x2:x(p0.hi),y1:y+bh/2,y2:y+bh/2,style:'stroke:var(--line);stroke-width:2'},g);
        S('rect',{x:lm,y:y,width:Math.max(1,x(p0.value)-lm),height:bh,style:'fill:var(--bar)'},g);
        S('text',{x:x(p0.hi)+6,y:y+bh/2+4,class:'mut'},g,p0.carriers+'/'+p0.n);
        hover(g,()=>'<b>'+esc(p0.group)+'</b><br>'+p0.carriers+' of '+p0.n+' readable genomes ('+p0.value.toFixed(1)+'%)<br>95% interval '+p0.lo.toFixed(1)+'% to '+p0.hi.toFixed(1)+'%');});
    }
    if(hidden.length)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},host,
      'Not shown: '+hidden.map(p0=>esc(p0.group)+' ('+p0.n+' readable)').join(', ')+'.');
  }

  function drawTrend(host,points){
    if(!d.enough_quarters){H('div',{class:'mut',style:'font-size:11.5px'},host,
      'Fewer than four quarters hold enough readable genomes, so the change over time is not drawn.');return;}
    const shown=(points||[]);
    const W=660,lm=48,rm=24,tm=14,bm=40,Ht=200;
    const svg=c.svg(host,W,Ht,'carrier share by quarter');
    const top=Math.max(10,...shown.filter(p0=>p0.state==='ok').map(p0=>p0.hi));
    const x=linear(0,Math.max(1,shown.length-1),lm,W-rm),y=linear(top,0,tm,Ht-bm);
    [0,top/2,top].forEach(v=>{S('line',{x1:lm,x2:W-rm,y1:y(v),y2:y(v),class:'grid'},svg);
      S('text',{x:lm-6,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,v.toFixed(0)+'%');});
    const ok=shown.map((p0,i)=>({p:p0,i:i})).filter(z=>z.p.state==='ok');
    if(ok.length>1)S('path',{d:'M'+ok.map(z=>x(z.i).toFixed(1)+' '+y(z.p.value).toFixed(1)).join('L'),
      style:'fill:none;stroke:var(--bar);stroke-width:2.2;stroke-linecap:round'},svg);
    shown.forEach((p0,i)=>{const g=S('g',null,svg);g.setAttribute('tabindex','0');
      S('text',{x:x(i),y:Ht-bm+16,'text-anchor':'middle',class:'mut'},svg,p0.group);
      if(p0.state!=='ok'){S('text',{x:x(i),y:y(0)-6,'text-anchor':'middle',class:'mut',style:'font-size:10px'},g,'not shown');
        hover(g,()=>'<b>'+esc(p0.group)+'</b><br>'+esc(p0.label||'not shown')+' \u2014 '+p0.n+' readable genome(s)');return;}
      S('line',{x1:x(i),x2:x(i),y1:y(p0.lo),y2:y(p0.hi),style:'stroke:var(--bar);stroke-width:2;opacity:.6'},g);
      S('circle',{cx:x(i),cy:y(p0.value),r:4.5,style:'fill:var(--accent);stroke:var(--panel);stroke-width:1.2'},g);
      hover(g,()=>'<b>'+esc(p0.group)+'</b><br>'+p0.carriers+' of '+p0.n+' readable genomes ('+p0.value.toFixed(1)+'%)<br>95% interval '+p0.lo.toFixed(1)+'% to '+p0.hi.toFixed(1)+'%');});
    S('text',{x:(lm+W-rm)/2,y:Ht-4,'text-anchor':'middle',class:'mut'},svg,'collection quarter (no trend test is reported)');
  }

  function draw(){
    box.innerHTML='';
    const place=(d.by_place||{})[st.marker]||[],time=(d.by_quarter||{})[st.marker]||[];
    const grid=H('div',{class:'drillgrid'},box);
    const left=H('div',{class:'drill-l'},grid),right=H('div',{class:'drill-r'},grid);
    H('div',{class:'sub-h'},left,'Where '+st.marker+' was seen');
    drawMap(left,place);
    H('div',{class:'sub-h'},right,'Places ranked');
    drawRanking(right,place);
    H('div',{class:'sub-h',style:'margin-top:10px'},box,'When '+st.marker+' was seen');
    drawTrend(box,time);
    const rows=(d.matrix||{})[st.marker]||[];
    if(rows.length&&(d.quarters||[]).length){
      H('div',{class:'mut',style:'font-size:11.5px;margin:10px 0 2px;font-weight:700'},box,'Place against quarter');
      D.table(box,{columns:['Place'].concat(d.quarters),
        rows:rows.map(r=>[r.place].concat(r.cells.map(x=>x.text||'not shown')))},{collapsible:false});
      const anyShown=rows.some(r=>r.cells.some(x=>x.value!=null));
      if(!anyShown)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,
        'Every cell is not shown: splitting this run by both place and quarter leaves too few readable genomes in each. The map and the trend above each use one split at a time, which is why they can be drawn.');
    }
  }
  GS.on('amr_marker',v=>{if(v&&markers.includes(v)&&v!==st.marker){st.marker=v;sel.value=v;draw();}});
  draw();
});
})();
