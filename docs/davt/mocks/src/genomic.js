/* ================================================================ genomic chart parts: trees, clock, coverage, networks, lollipop. SYNTHETIC. */
function h32(a,b){let h=Math.imul(a^0x9e3779b9,0x85ebca6b)^Math.imul(b+0x7f4a7c15,0xc2b2ae35);h^=h>>>13;h=Math.imul(h,0x27d4eb2f);return(h^h>>>15)>>>0;}
const LB={'II':62,'III':98,'IV':150,'V':122,'VI':78,'I':172,'VII':44,'VII.2':52};
const code=r=>'C-'+String(r.id).padStart(5,'0');
function anchor(r){if(!r.cl)return r;if(!WORLD._cm){WORLD._cm={};WORLD.clusters.forEach(c=>WORLD._cm[c.id]=c.mem[0]);}return WORLD._cm[r.cl]||r;}
function gx(r){if(r._d==null){const a=anchor(r),off=h32(r.s,3)%8,nz=((h32(r.id,7)%1000)/1000-.5)*(r.cl?2.4:6);r._d=Math.round((LB[r.lin]+.5*a.m+off+nz)*10)/10;}return r._d;}
function tipDet(r){DET['tip-'+r.id]=()=>({title:'Genome '+code(r),html:tblHtml([{Item:'Lineage',Value:r.lin},{Item:'State',Value:r.state},{Item:'Collection month',Value:MONTHS[r.m]},{Item:'SNPs from root',Value:gx(r)},{Item:'Ct (GPC)',Value:r.ct},{Item:'QC',Value:r.qc},{Item:'Cluster',Value:r.cl||'none'},{Item:'GPC changes',Value:r.mut.join(', ')||'none'}])+'<p class="note">Case code only. Month level date. No name, no exact date. This is the restricted tier.</p>'});}
/* ---------- tree build: nest by lineage > state > cluster or half-year ; depth is SNPs from the root */
const TREE_LV=[{gap:16,key:r=>r.lin,name:r=>r.lin},{gap:7,key:r=>r.state,name:r=>r.lin+' '+r.state},{gap:3,key:r=>r.cl||('m'+Math.floor(r.m/6)),name:r=>r.cl||''}];
function mkNode(list,lv,pd,o){
  if(list.length===1){const r=list[0];tipDet(r);return{depth:Math.max(gx(r),pd+.3),r:r,kids:[],n:1};}
  const mn=Math.min(...list.map(gx)),mx=Math.max(...list.map(gx)),d=lv<0?0:Math.min(mn-.1,Math.max(pd+.3,mn-TREE_LV[lv].gap));
  if(o.collapse===lv)return{depth:d,kids:[],n:list.length,label:TREE_LV[lv].name(list[0]),color:lcol(list[0].lin),tri:{lo:mn,hi:mx},hh:Math.min(22,6+1.7*Math.sqrt(list.length)),lin:list[0].lin};
  const n={depth:d,kids:[],n:list.length,lv:lv,label:lv>=0?TREE_LV[lv].name(list[0]):'',lin:list[0].lin};
  if(lv+1<TREE_LV.length){const g={};list.forEach(r=>{const k=TREE_LV[lv+1].key(r);(g[k]=g[k]||[]).push(r);});
    Object.keys(g).sort().forEach(k=>{const kid=mkNode(g[k],lv+1,d,o);n.kids.push(kid);});}
  else list.forEach(r=>{tipDet(r);n.kids.push({depth:Math.max(gx(r),d+.3),r:r,kids:[],n:1});});
  return n.kids.length===1&&lv>=0?n.kids[0]:n;}
function buildTree(tips,o){o=o||{};let skipped=0,list=tips;
  if(o.collapse!=null){const g={};tips.forEach(r=>{const k=r.lin+'|'+r.state;(g[k]=g[k]||[]).push(r);});list=[];Object.keys(g).forEach(k=>{if(g[k].length>=S.k)list=list.concat(g[k]);else skipped+=g[k].length;});}
  if(!list.length)return{root:null,skipped:skipped};
  const root=mkNode(list,-1,0,o);return{root:root,skipped:skipped};}
function layoutTree(n,st,rowH){if(!n.kids.length){const h=n.hh||rowH;n.y=st.y+h/2;st.y+=h;return;}n.kids.forEach(k=>layoutTree(k,st,rowH));n.y=(n.kids[0].y+n.kids[n.kids.length-1].y)/2;}
function paintNode(n,f){if(n.r)n.color=f(n.r);else if(n.tri){}else{n.kids.forEach(k=>paintNode(k,f));const c=[...new Set(n.kids.map(k=>k.color))];n.color=c.length===1?c[0]:'#8d9db1';}}
function drawTree(root,o){
  const rowH=o.rowH||5,st={y:0};layoutTree(root,st,rowH);if(o.color)paintNode(root,o.color);
  const strips=o.strips||[],W=o.W||680,l=10,sw=strips.length*9+(strips.length?6:0),rb=o.labelW||70,H=st.y+44;let mx=0;(function f(n){mx=Math.max(mx,n.tri?n.tri.hi:n.depth);n.kids.forEach(f);})(root);mx=Math.ceil(mx/20)*20;
  const X=d=>l+(W-l-rb-sw)*d/mx;let g='';
  for(let t=0;t<=mx;t+=20)g+='<line x1="'+X(t)+'" x2="'+X(t)+'"  y1="0" y2="'+(H-34)+'" stroke="#eef1f5"/><text x="'+X(t)+'" y="'+(H-22)+'" font-size="10" text-anchor="middle" fill="#5d6b7a">'+t+'</text>';
  g+='<text x="'+(l+(W-l-rb-sw)/2)+'" y="'+(H-6)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">SNPs from the root</text>';
  (function f(n){const c=n.color||'#8d9db1';
    if(n.kids.length){const y0=n.kids[0].y,y1=n.kids[n.kids.length-1].y;g+='<path d="M'+X(n.depth)+' '+y0+'V'+y1+'" stroke="'+c+'" fill="none"/>';
      n.kids.forEach(k=>{g+='<path d="M'+X(n.depth)+' '+k.y+'H'+X(k.depth)+'" stroke="'+(k.color||c)+'" stroke-width="'+(k.tri?1.4:1)+'" fill="none"/>';f(k);});}
    if(n.tri){g+='<polygon points="'+X(n.depth)+','+n.y+' '+X(n.tri.hi)+','+(n.y-n.hh/2+1)+' '+X(n.tri.hi)+','+(n.y+n.hh/2-1)+'" fill="'+n.color+'" fill-opacity=".55" stroke="'+n.color+'" class="click" data-dim="lin" data-val="'+n.lin+'" data-tip="'+esc(n.label+': '+n.n+' genomes, '+Math.round(n.tri.lo)+' to '+Math.round(n.tri.hi)+' SNPs from root')+'"/><text x="'+(X(n.tri.hi)+4)+'" y="'+(n.y+3)+'" font-size="10.5" fill="#33475b">'+esc(n.label)+' ('+n.n+')</text>';}
    else if(n.r){const r=n.r;g+='<circle cx="'+X(n.depth)+'" cy="'+n.y+'" r="'+(rowH>6?3:2.2)+'" fill="'+(n.color||'#333')+'" class="click" data-det="tip-'+r.id+'" data-tip="'+esc(code(r)+' '+r.lin+' '+r.state+' '+MONTHS[r.m])+'"/>';
      strips.forEach((s,i)=>{g+='<rect x="'+(W-rb-sw+4+i*9)+'" y="'+(n.y-rowH/2)+'" width="8" height="'+Math.max(2,rowH-.6)+'" fill="'+s.f(r)+'"/>';});}
    else if(n.lv===0&&n.label)g+='<text x="'+(X(n.depth)+3)+'" y="'+(n.y-4)+'" font-size="11" font-weight="700" fill="'+n.color+'" pointer-events="none">'+esc(n.label)+'</text>';
  })(root);
  strips.forEach((s,i)=>{g+='<text transform="translate('+(W-rb-sw+11+i*9)+',8) rotate(-60)" font-size="9" fill="#5d6b7a">'+esc(s.name)+'</text>';});
  return '<svg viewBox="0 -14 '+W+' '+(H+14)+'" width="100%" style="max-width:820px;display:block;margin:0 auto" role="img" aria-label="'+esc(o.aria||'phylogenetic tree')+'">'+g+'</svg>';}
function sampleTips(a,n){if(a.length<=n)return a.slice();const s=a.slice().sort((x,y)=>x.id-y.id),out=[],step=s.length/n;for(let i=0;i<n;i++)out.push(s[Math.floor(i*step)]);return out;}
/* ---------- root to tip: SNPs from the root against collection month; slope is the clock rate */
function rootToTip(tips,o){o=o||{};const W=620,H=o.h||290,l=44,r=14,t=10,b=34,xm=P,ym=Math.max(1,...tips.map(gx))*1.05,X=m=>l+(W-l-r)*m/xm,Y=v=>t+(H-t-b)*(1-v/ym);let g='';
  for(let k=0;k<=4;k++){g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(ym*k/4)+'" y2="'+Y(ym*k/4)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(ym*k/4)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+Math.round(ym*k/4)+'</text>';}
  for(let m=0;m<P;m+=6)g+='<text x="'+X(m)+'" y="'+(H-16)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+MONTHS[m].slice(2)+'</text>';
  const by={};tips.forEach(r=>{(by[r.lin]=by[r.lin]||[]).push(r);});const fits=[];
  Object.keys(by).forEach(l2=>{const a=by[l2];a.forEach(r=>{g+='<circle cx="'+X(r.m)+'" cy="'+Y(gx(r))+'" r="2.6" fill="'+lcol(l2)+'" fill-opacity=".6" data-tip="'+esc(r.lin+' '+MONTHS[r.m]+': '+gx(r)+' SNPs')+'"/>';});
    if(a.length>=Math.max(S.k,8)){const n=a.length,mx=sum(a.map(r=>r.m))/n,my=sum(a.map(gx))/n;let sxy=0,sxx=0,syy=0;a.forEach(r=>{sxy+=(r.m-mx)*(gx(r)-my);sxx+=(r.m-mx)**2;syy+=(gx(r)-my)**2;});
      if(sxx>0){const b1=sxy/sxx,a1=my-b1*mx,r2=syy?sxy*sxy/(sxx*syy):0,m0=Math.min(...a.map(r=>r.m)),m1=Math.max(...a.map(r=>r.m));g+='<line x1="'+X(m0)+'" y1="'+Y(a1+b1*m0)+'" x2="'+X(m1)+'" y2="'+Y(a1+b1*m1)+'" stroke="'+lcol(l2)+'" stroke-width="2"/>';fits.push({lin:l2,n:n,rate:b1*12,r2:r2,x0:-a1/b1});}}});
  g+='<text x="'+(l+(W-l-r)/2)+'" y="'+(H-2)+'" font-size="11" text-anchor="middle" fill="#33475b">Collection month</text><text transform="rotate(-90)" x="'+(-(t+(H-t-b)/2))+'" y="11" font-size="11" text-anchor="middle" fill="#33475b">SNPs from the root</text>';
  return{svg:'<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Root to tip regression">'+g+'</svg>',fits:fits};}
/* ---------- line with an interval band */
function bandChart(o){const W=680,H=o.h||230,l=44,r=10,t=10,b=24,n=o.labels.length,mx=Math.max(1e-9,...o.series.map(s=>Math.max(...s.hi.filter(v=>v!=null))))*1.05,X=i=>l+(W-l-r)*(n>1?i/(n-1):.5),Y=v=>t+(H-t-b)*(1-v/mx);let g='';
  for(let k=0;k<=4;k++)g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(mx*k/4)+'" y2="'+Y(mx*k/4)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(mx*k/4)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+(o.yf?o.yf(mx*k/4):Math.round(mx*k/4))+'</text>';
  for(let i=0;i<n;i+=Math.ceil(n/8))g+='<text x="'+X(i)+'" y="'+(H-7)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+o.labels[i]+'</text>';
  const pv=o.prov||0;if(pv&&n>pv)g+='<rect x="'+X(n-pv-.5)+'" y="'+t+'" width="'+(W-r-X(n-pv-.5))+'" height="'+(H-t-b)+'" fill="#b86e0018"/>';
  o.series.forEach(s=>{const pts=s.m.map((v,i)=>v==null?null:[X(i),Y(v)]).filter(Boolean),up=s.hi.map((v,i)=>v==null?null:[X(i),Y(v)]).filter(Boolean),lo=s.lo.map((v,i)=>v==null?null:[X(i),Y(v)]).filter(Boolean);
    if(pts.length>1){g+='<path d="M'+up.map(q=>q.join(' ')).join('L')+'L'+lo.slice().reverse().map(q=>q.join(' ')).join('L')+'Z" fill="'+s.color+'" fill-opacity=".18"/><path d="M'+pts.map(q=>q.join(' ')).join('L')+'" fill="none" stroke="'+s.color+'" stroke-width="2"/>';}
    s.m.forEach((v,i)=>{if(v!=null)g+='<circle cx="'+X(i)+'" cy="'+Y(v)+'" r="6" fill="transparent" data-tip="'+esc(s.name+' '+o.labels[i]+': '+(o.yf?o.yf(v):Math.round(v*10)/10)+' ('+(o.yf?o.yf(s.lo[i]):Math.round(s.lo[i]*10)/10)+' to '+(o.yf?o.yf(s.hi[i]):Math.round(s.hi[i]*10)/10)+')')+'"/>';});});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'line with interval')+'">'+g+'</svg>'+legend(o.series);}
/* ---------- arc diagram: nodes on a line, arcs above (left to right) and below (right to left) */
function arcDiagram(nodes,links,o){o=o||{};const W=640,H=300,mid=150,xs=nodes.map((_,i)=>40+i*(W-80)/Math.max(1,nodes.length-1)),mxn=Math.max(1,...links.map(x=>x.n));let g='';
  links.forEach(k=>{const i=nodes.indexOf(k.from),j=nodes.indexOf(k.to),up=i<j,x0=xs[i],x1=xs[j],rr=Math.abs(x1-x0)/2,ry=Math.min(130,rr*.9),w=1+8*k.n/mxn;
    g+='<path d="M'+x0+' '+mid+'A'+rr+' '+ry+' 0 0 '+(up?1:0)+' '+x1+' '+mid+'" fill="none" stroke="'+(up?'var(--c1)':'var(--c4)')+'" stroke-opacity=".55" stroke-width="'+w+'" data-tip="'+esc(k.from+' to '+k.to+': '+k.n+' moves')+'"/>';});
  nodes.forEach((nd,i)=>{g+='<circle cx="'+xs[i]+'" cy="'+mid+'" r="6" fill="#33475b"/><text transform="translate('+xs[i]+','+(mid+(i%2?24:16))+')" font-size="10.5" text-anchor="middle" fill="#33475b">'+esc(nd)+'</text>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Arc diagram of movement between zones">'+g+'</svg><div class="legend"><span><i style="background:var(--c1)"></i>arcs above: left to right</span><span><i style="background:var(--c4)"></i>arcs below: right to left</span></div>';}
/* ---------- ridgeline: one filled series per row, offset vertically */
function ridgeline(rows,labels,o){o=o||{};const W=680,rh=o.rh||34,l=110,r=10,t=8,H=t+rows.length*rh+26,n=labels.length,X=i=>l+(W-l-r)*i/(n-1);let g='';
  for(let i=0;i<n;i+=Math.ceil(n/8))g+='<text x="'+X(i)+'" y="'+(H-8)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+labels[i]+'</text>';
  rows.forEach((rw,ri)=>{const base=t+(ri+1)*rh,mx=Math.max(1,...rw.vals.filter(v=>v!=null)),pts=rw.vals.map((v,i)=>[X(i),base-(v==null?0:(rh*1.5)*v/mx)]);
    g+='<text x="'+(l-8)+'" y="'+(base-3)+'" font-size="11" text-anchor="end" fill="#33475b">'+esc(rw.name)+'</text><path d="M'+X(0)+' '+base+'L'+pts.map(q=>q.join(' ')).join('L')+'L'+X(n-1)+' '+base+'Z" fill="'+(rw.color||'var(--c1)')+'" fill-opacity=".5" stroke="'+(rw.color||'var(--c1)')+'"/>';
    rw.vals.forEach((v,i)=>{g+='<circle cx="'+X(i)+'" cy="'+(base-6)+'" r="5" fill="transparent" data-tip="'+esc(rw.name+' '+labels[i]+': '+(v==null?'withheld':v))+'"/>';});});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'ridgeline')+'">'+g+'</svg>';}
/* ---------- genome coverage track on a log scale; segments S and L, windows of 100 nt */
const SEG={S:{len:3402,drop:[9,22,29]},L:{len:7279,drop:[11,12,38,55,61]}};
function covProfile(seg,base,w){const d=SEG[seg].drop,n=Math.ceil(SEG[seg].len/100);return Array.from({length:n},(_,i)=>{let v=base*(.75+.25*Math.sin(i/5+(seg==='L'?1:0)));d.forEach(k=>{if(Math.abs(i-k)<=1)v*=Math.abs(i-k)===0?.03:.25;});if(i<2||i>n-3)v*=.4;return Math.max(1,v*(1+((h32(i,seg.length)%100)/100-.5)*.2));});}
function coverageTrack(groups,o){o=o||{};const W=700,H=230,l=44,r=10,t=10,b=26,tot=SEG.S.len+SEG.L.len+400,gap=400,ymax=3.3,Y=v=>t+(H-t-b)*(1-Math.log10(Math.max(1,v))/ymax),XS=nt=>l+(W-l-r)*nt/tot,XL=nt=>l+(W-l-r)*(SEG.S.len+gap+nt)/tot;let g='';
  [0,1,2,3].forEach(k=>{g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(Math.pow(10,k))+'" y2="'+Y(Math.pow(10,k))+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(Math.pow(10,k))+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+Math.pow(10,k)+'x</text>';});
  g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(20)+'" y2="'+Y(20)+'" stroke="#b3261e" stroke-dasharray="5 3"/><text x="'+(W-r)+'" y="'+(Y(20)-3)+'" font-size="10" text-anchor="end" fill="#b3261e">20x call threshold</text>';
  groups.forEach(gr=>{['S','L'].forEach(seg=>{const pr=covProfile(seg,gr.base,0),X=seg==='S'?XS:XL;g+='<path d="M'+pr.map((v,i)=>X(i*100+50).toFixed(1)+' '+Y(v).toFixed(1)).join('L')+'" fill="none" stroke="'+gr.color+'" stroke-width="2"/>';});});
  g+='<text x="'+XS(SEG.S.len/2)+'" y="'+(H-8)+'" font-size="11" text-anchor="middle" fill="#33475b">S segment (3.4 kb)</text><text x="'+XL(SEG.L.len/2)+'" y="'+(H-8)+'" font-size="11" text-anchor="middle" fill="#33475b">L segment (7.3 kb)</text>';
  [['S',9],['S',22],['L',11],['L',38],['L',55]].forEach(d=>{const x=(d[0]==='S'?XS:XL)(d[1]*100+50);g+='<rect x="'+(x-5)+'" y="'+t+'" width="10" height="'+(H-t-b)+'" fill="#b86e0022" data-tip="Amplicon dropout window near '+(d[1]*100)+' nt on '+d[0]+'"/>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Genome coverage track">'+g+'</svg>'+legend(groups.map(x=>({name:x.name,color:x.color})))+'<p class="note">Shaded strips are primer pools that drop out in more than one run.</p>';}
/* ---------- SNP distance matrix inside one cluster */
function distMatrix(mem,dist){const n=mem.length,c=30,l=70,t=60,W=l+n*c+10,H=t+n*c+10;let g='';
  mem.forEach((a,i)=>{g+='<text x="'+(l-6)+'" y="'+(t+i*c+19)+'" font-size="10.5" text-anchor="end" fill="#33475b">'+code(a)+'</text><text transform="translate('+(l+i*c+17)+','+(t-6)+') rotate(-55)" font-size="10" fill="#33475b">'+code(a)+'</text>';
    mem.forEach((b,j)=>{const d=i===j?0:dist(a,b),al=Math.max(.08,1-d/10);g+='<rect x="'+(l+j*c)+'" y="'+(t+i*c)+'" width="'+(c-1)+'" height="'+(c-1)+'" fill="'+(i===j?'#eef1f5':d<=S.snp?'rgba(10,107,92,'+al+')':'rgba(141,157,177,'+al*.6+')')+'" data-tip="'+esc(code(a)+' to '+code(b)+': '+d+' SNP')+'"/><text x="'+(l+j*c+c/2-.5)+'" y="'+(t+i*c+19)+'" font-size="10.5" text-anchor="middle" fill="'+(i!==j&&d<=S.snp&&al>.55?'#fff':'#1c2733')+'" pointer-events="none">'+(i===j?'':d)+'</text>';});});
  return '<div class="scroll" style="max-height:420px"><svg viewBox="0 0 '+W+' '+H+'" width="'+Math.min(W,520)+'" role="img" aria-label="SNP distance matrix">'+g+'</svg></div><div class="legend"><span><i style="background:rgba(10,107,92,.8)"></i>at most '+S.snp+' SNP (close)</span><span><i style="background:rgba(141,157,177,.5)"></i>further apart</span></div>';}
/* ---------- minimum spanning haplotype network, simple spring layout */
function springLayout(nodes,edges,W,H,iters){nodes.forEach((n,i)=>{const a=2*Math.PI*i/nodes.length;n.x=W/2+Math.cos(a)*W*.3;n.y=H/2+Math.sin(a)*H*.3;});
  for(let it=0;it<(iters||160);it++){const f=nodes.map(()=>[0,0]);for(let i=0;i<nodes.length;i++)for(let j=i+1;j<nodes.length;j++){let dx=nodes[i].x-nodes[j].x,dy=nodes[i].y-nodes[j].y,d=Math.sqrt(dx*dx+dy*dy)||.1,rep=(Math.min(W,H)*.9)**2/nodes.length/d/ d*(nodes.length>40?.35:1)*60;dx/=d;dy/=d;f[i][0]+=dx*rep;f[i][1]+=dy*rep;f[j][0]-=dx*rep;f[j][1]-=dy*rep;}
    edges.forEach(e=>{const a=nodes[e.a],b=nodes[e.b];let dx=b.x-a.x,dy=b.y-a.y,d=Math.sqrt(dx*dx+dy*dy)||.1,want=(e.len||1)*26+14,s=(d-want)*.06;dx/=d;dy/=d;f[e.a][0]+=dx*s*d;f[e.a][1]+=dy*s*d;f[e.b][0]-=dx*s*d;f[e.b][1]-=dy*s*d;});
    nodes.forEach((n,i)=>{n.x+=Math.max(-8,Math.min(8,f[i][0]*.02));n.y+=Math.max(-8,Math.min(8,f[i][1]*.02));n.x=Math.min(W-14,Math.max(14,n.x));n.y=Math.min(H-14,Math.max(14,n.y));});}}
function mstEdges(n,dist){const inT=[0],edges=[];while(inT.length<n){let best=null;inT.forEach(a=>{for(let b=0;b<n;b++){if(inT.includes(b))continue;const d=dist(a,b);if(!best||d<best.d)best={a:a,b:b,d:d};}});inT.push(best.b);edges.push({a:best.a,b:best.b,len:best.d});}return edges;}
function hapNetwork(mem,dist){const nodes=mem.map(r=>({r:r})),ed=mstEdges(nodes.length,(a,b)=>dist(mem[a],mem[b])),W=520,H=340;springLayout(nodes,ed,W,H,200);let g='';
  ed.forEach(e=>{const a=nodes[e.a],b=nodes[e.b];g+='<line x1="'+a.x+'" y1="'+a.y+'" x2="'+b.x+'" y2="'+b.y+'" stroke="#8d9db1" stroke-width="1.6"/><text x="'+((a.x+b.x)/2)+'" y="'+((a.y+b.y)/2-3)+'" font-size="10" text-anchor="middle" fill="#b86e00">'+e.len+'</text>';});
  const m0=Math.min(...mem.map(r=>r.m)),m1=Math.max(...mem.map(r=>r.m))||1;
  nodes.forEach(n=>{const a=(n.r.m-m0)/Math.max(1,m1-m0);g+='<circle cx="'+n.x+'" cy="'+n.y+'" r="9" fill="'+lcol(n.r.lin)+'" fill-opacity="'+(.35+.6*a)+'" stroke="#fff" stroke-width="2" class="click" data-det="tip-'+n.r.id+'" data-tip="'+esc(code(n.r)+' '+MONTHS[n.r.m])+'"/><text x="'+n.x+'" y="'+(n.y+22)+'" font-size="9.5" text-anchor="middle" fill="#33475b" pointer-events="none">'+code(n.r)+'</text>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Minimum spanning network">'+g+'</svg><p class="note">Numbers on lines are SNP differences. Darker nodes were collected later. A minimum spanning tree shows the smallest set of links, not who infected whom.</p>';}
/* ---------- transmission-style network among close pairs */
function pairNetwork(pairs,o){o=o||{};const ids={},nodes=[],W=640,H=360;pairs.forEach(p=>[p.a,p.b].forEach(r=>{if(!(r.id in ids)){ids[r.id]=nodes.length;nodes.push({r:r});}}));
  const ed=pairs.map(p=>({a:ids[p.a.id],b:ids[p.b.id],len:p.snp,p:p}));springLayout(nodes,ed,W,H,120);let g='';
  ed.forEach(e=>{const a=nodes[e.a],b=nodes[e.b];g+='<line x1="'+a.x+'" y1="'+a.y+'" x2="'+b.x+'" y2="'+b.y+'" stroke="'+(e.p.contact?'#0a6b5c':'#8d9db1')+'" stroke-width="'+(1+2.2/(1+e.len))+'"'+(e.p.contact?'':' stroke-dasharray="4 3"')+' data-tip="'+esc(code(e.p.a)+' to '+code(e.p.b)+': '+e.p.snp+' SNP, '+e.p.days+' days')+'"/>';});
  nodes.forEach(n=>{g+='<circle cx="'+n.x+'" cy="'+n.y+'" r="5.5" fill="'+lcol(n.r.lin)+'" stroke="#fff" stroke-width="1.5" class="click" data-det="tip-'+n.r.id+'" data-tip="'+esc(code(n.r)+' '+n.r.lin+' '+n.r.state)+'"/>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Network of close genome pairs">'+g+'</svg><div class="legend"><span><i style="background:#0a6b5c"></i>solid: also a recorded contact</span><span><i style="background:#8d9db1"></i>dashed: genomic link only</span></div>';}
/* ---------- close-pair rule plot: SNPs against days apart, rule region shaded */
function ruleScatter(pairs){const W=620,H=300,l=44,r=14,t=12,b=34,xm=S.pairDays,ym=S.pairSnp,X=v=>l+(W-l-r)*v/xm,Y=v=>t+(H-t-b)*(1-v/ym);let g='<rect x="'+X(0)+'" y="'+Y(S.snp)+'" width="'+(X(S.days)-X(0))+'" height="'+(Y(0)-Y(S.snp))+'" fill="#0a6b5c" fill-opacity=".14" stroke="#0a6b5c" stroke-dasharray="4 3"/><text x="'+(X(0)+6)+'" y="'+(Y(S.snp)-4)+'" font-size="10.5" fill="#07493f">close: at most '+S.snp+' SNP and '+S.days+' days</text>';
  for(let k=0;k<=ym;k+=Math.max(1,Math.round(ym/5)))g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(k)+'" y2="'+Y(k)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(k)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+k+'</text>';
  for(let k=0;k<=xm;k+=Math.round(xm/6))g+='<text x="'+X(k)+'" y="'+(H-16)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+k+'</text>';
  pairs.slice(0,1500).forEach(p=>{const jx=((h32(p.a.id,p.b.id)%100)/100-.5)*3,jy=((h32(p.b.id,p.a.id)%100)/100-.5)*.5;g+='<circle cx="'+(X(p.days)+jx)+'" cy="'+(Y(p.snp)+jy*8)+'" r="3" fill="'+(p.contact?'#0a6b5c':'#8d9db1')+'" fill-opacity=".6"/>';});
  g+='<text x="'+(l+(W-l-r)/2)+'" y="'+(H-2)+'" font-size="11" text-anchor="middle" fill="#33475b">Days apart</text><text transform="rotate(-90)" x="'+(-(t+(H-t-b)/2))+'" y="11" font-size="11" text-anchor="middle" fill="#33475b">SNP distance</text>';
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="SNP distance against days apart">'+g+'</svg>';}
/* ---------- GPC lollipop: change position on the protein, height is share of usable genomes */
function lollipop(items,o){o=o||{};const W=700,H=250,l=30,r=14,L=491,X=p=>l+(W-l-r)*p/L,base=H-62;let g='';
  [[1,58,'Signal peptide','#b9c2cd'],[59,259,'GP1','#9db6c9'],[260,491,'GP2','#7fa89e']].forEach(d=>{g+='<rect x="'+X(d[0])+'" y="'+base+'" width="'+(X(d[1])-X(d[0]))+'" height="20" fill="'+d[3]+'" stroke="#fff"/><text x="'+((X(d[0])+X(d[1]))/2)+'" y="'+(base+14)+'" font-size="11" text-anchor="middle" fill="#1c2733">'+d[2]+'</text>';});
  for(let p=0;p<=L;p+=100)g+='<text x="'+X(p)+'" y="'+(base+36)+'" font-size="10" text-anchor="middle" fill="#5d6b7a">'+p+'</text>';
  const mx=Math.max(1e-9,...items.map(i=>i.v));items.forEach(it=>{const x=X(it.pos),y=base-8-(base-30)*it.v/mx;g+='<line x1="'+x+'" x2="'+x+'" y1="'+base+'" y2="'+y+'" stroke="#8d9db1"/><circle cx="'+x+'" cy="'+y+'" r="6" fill="'+it.color+'" stroke="#fff" class="click" '+(it.det?'data-det="'+it.det+'" ':'')+'data-tip="'+esc(it.name+': '+it.text)+'"/><text x="'+x+'" y="'+(y-9)+'" font-size="10" text-anchor="middle" fill="#33475b" pointer-events="none">'+it.name+'</text>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="GPC change lollipop plot">'+g+'</svg><p class="note">Position along the 491 amino acid GPC. Height is the share of usable genomes carrying the change.</p>';}
/* ---------- assay map: oligo positions on S and L with mismatch ticks */
function assayMap(oligos){const W=700,H=210,l=40,r=14,gap=60,tot=SEG.S.len+SEG.L.len+gap,X=(seg,nt)=>l+(W-l-r)*((seg==='S'?0:SEG.S.len+gap)+nt)/tot;let g='';
  [['S',60],['L',140]].forEach(s=>{g+='<rect x="'+X(s[0],0)+'" y="'+s[1]+'" width="'+(X(s[0],SEG[s[0]].len)-X(s[0],0))+'" height="12" fill="#c6d0db"/><text x="'+X(s[0],0)+'" y="'+(s[1]-26)+'" font-size="11" fill="#33475b">'+(s[0]==='S'?'S segment':'L segment')+'</text>';});
  oligos.forEach(o=>{const y=o.seg==='S'?60:140,x=X(o.seg,o.pos),mx=Math.max(1,...oligos.map(q=>q.v||0));g+='<rect x="'+(x-4)+'" y="'+(y-10)+'" width="8" height="32" fill="'+(o.kind==='P'?'#E69F00':'#0072B2')+'" data-tip="'+esc(o.name+' at '+o.pos+' nt: '+o.text)+'"/><text x="'+x+'" y="'+(y+38)+'" font-size="10" text-anchor="middle" fill="#33475b">'+o.name+'</text>';
    if(o.v)g+='<line x1="'+x+'" x2="'+x+'" y1="'+(y-12)+'" y2="'+(y-12-22*o.v/mx)+'" stroke="#b3261e" stroke-width="3"/>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Assay oligo map">'+g+'</svg><div class="legend"><span><i style="background:#0072B2"></i>primer</span><span><i style="background:#E69F00"></i>probe</span><span><i style="background:#b3261e"></i>red bar: share of genomes with a mismatch</span></div>';}
/* ---------- mutation highlighter: one row per genome (tree order), one column per change */
function highlighter(tips,cols){const rh=7,l=70,W=l+cols.length*34+10,H=tips.length*rh+36;let g='';
  cols.forEach((c,j)=>{g+='<text transform="translate('+(l+j*34+14)+',28) rotate(-55)" font-size="10" fill="#33475b">'+c+'</text>';});
  tips.forEach((r,i)=>{g+='<text x="'+(l-6)+'" y="'+(36+i*rh+6)+'" font-size="7.5" text-anchor="end" fill="'+lcol(r.lin)+'">'+r.lin+'</text>';cols.forEach((c,j)=>{g+='<rect x="'+(l+j*34)+'" y="'+(36+i*rh)+'" width="31" height="'+(rh-1)+'" fill="'+(r.mut.includes(c)?lcol(r.lin):'#eef1f5')+'"'+(r.mut.includes(c)?' data-tip="'+esc(code(r)+' carries '+c)+'"':'')+'/>';});});
  return '<div class="scroll"><svg viewBox="0 0 '+W+' '+H+'" width="'+Math.min(W,520)+'" role="img" aria-label="Mutation highlighter">'+g+'</svg></div>';}
/* ---------- strip plot: points by group, with a median bar */
function stripPlot(groups,o){o=o||{};const W=620,H=270,l=44,r=10,t=10,b=44,ymax=Math.max(1,...groups.flatMap(g=>g.pts))*1.05,ymin=Math.min(...groups.flatMap(g=>g.pts))*.95,bw=(W-l-r)/groups.length,Y=v=>t+(H-t-b)*(1-(v-ymin)/(ymax-ymin||1));let g='';
  for(let k=0;k<=4;k++){const v=ymin+(ymax-ymin)*k/4;g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(v)+'" y2="'+Y(v)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(v)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+Math.round(v*10)/10+'</text>';}
  groups.forEach((gr,i)=>{const cx=l+bw*(i+.5);if(gr.sup){g+='<text x="'+cx+'" y="'+(H/2)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">withheld</text>';}else{gr.pts.forEach((v,j)=>{g+='<circle cx="'+(cx+((h32(j,i)%100)/100-.5)*bw*.6)+'" cy="'+Y(v)+'" r="2.4" fill="'+gr.color+'" fill-opacity=".5"/>';});const m=median(gr.pts);g+='<line x1="'+(cx-bw*.3)+'" x2="'+(cx+bw*.3)+'" y1="'+Y(m)+'" y2="'+Y(m)+'" stroke="#1c2733" stroke-width="2.4" data-tip="'+esc(gr.label+' median '+Math.round(m*10)/10+' ('+gr.pts.length+')')+'"/>';}
    g+='<text x="'+cx+'" y="'+(H-26)+'" font-size="10.5" text-anchor="middle" fill="#33475b">'+esc(gr.label)+'</text>';});
  g+='<text transform="rotate(-90)" x="'+(-(t+(H-t-b)/2))+'" y="11" font-size="11" text-anchor="middle" fill="#33475b">'+esc(o.yl||'')+'</text>';
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'strip plot')+'">'+g+'</svg><p class="note">Each dot is one genome; the bar is the median. Groups with fewer than '+S.k+' genomes are withheld.</p>';}
function boxplots(items,o){o=o||{};const W=680,H=250,l=46,r=10,t=10,b=52,ymax=Math.max(1,...items.map(i=>i.q?i.q[4]:0))*1.05,bw=(W-l-r)/items.length,Y=v=>t+(H-t-b)*(1-v/ymax);let g='';
  for(let k=0;k<=4;k++)g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(ymax*k/4)+'" y2="'+Y(ymax*k/4)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(ymax*k/4)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+Math.round(ymax*k/4)+'</text>';
  items.forEach((it,i)=>{const cx=l+bw*(i+.5),q=it.q;if(q){g+='<line x1="'+cx+'" x2="'+cx+'" y1="'+Y(q[0])+'" y2="'+Y(q[4])+'" stroke="#5d6b7a"/><rect x="'+(cx-bw*.28)+'" y="'+Y(q[3])+'" width="'+bw*.56+'" height="'+Math.max(1,Y(q[1])-Y(q[3]))+'" fill="'+(it.color||'var(--c1)')+'" fill-opacity=".6" stroke="#33475b" data-tip="'+esc(it.label+': median '+q[2]+', n '+it.n)+'"/><line x1="'+(cx-bw*.28)+'" x2="'+(cx+bw*.28)+'" y1="'+Y(q[2])+'" y2="'+Y(q[2])+'" stroke="#1c2733" stroke-width="2"/>';}
    g+='<text transform="translate('+cx+','+(H-4)+') rotate(-40)" font-size="9.5" text-anchor="end" fill="#33475b">'+esc(it.label)+'</text>';});
  g+='<text transform="rotate(-90)" x="'+(-(t+(H-t-b)/2))+'" y="11" font-size="11" text-anchor="middle" fill="#33475b">'+esc(o.yl||'')+'</text>';
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'box plots')+'">'+g+'</svg>';}
function quant(a){if(!a.length)return null;const s=a.slice().sort((x,y)=>x-y),q=p=>s[Math.min(s.length-1,Math.floor(p*(s.length-1)+.5))];return[s[0],q(.25),q(.5),q(.75),s[s.length-1]];}
/* ---------- UPGMA dendrogram of the reference lineages */
function lineageDist(a,b){if(a===b)return 0;const i=LIN.indexOf(a),j=LIN.indexOf(b);return Math.round(Math.abs(LB[a]-LB[b])*1.4+60+h32(Math.min(i,j),Math.max(i,j))%12);}
function upgma(labels,dist){let cl=labels.map(l=>({label:l,depth:0,kids:[],n:1,leaf:true,set:[l]}));while(cl.length>1){let b=null;for(let i=0;i<cl.length;i++)for(let j=i+1;j<cl.length;j++){let d=0;cl[i].set.forEach(x=>cl[j].set.forEach(y=>{d+=dist(x,y);}));d/=cl[i].set.length*cl[j].set.length;if(!b||d<b.d)b={i:i,j:j,d:d};}
    const A=cl[b.i],B=cl[b.j],node={label:'',depth:b.d/2,kids:[A,B],n:A.n+B.n,set:A.set.concat(B.set)};cl=cl.filter((_,k)=>k!==b.i&&k!==b.j);cl.push(node);}
  return cl[0];}
function dendro(root,o){const rowH=26,st={y:0};(function f(n){if(!n.kids.length){n.y=st.y+rowH/2;st.y+=rowH;return;}n.kids.forEach(f);n.y=(n.kids[0].y+n.kids[1].y)/2;})(root);
  const W=620,l=10,rb=70,H=st.y+30,mx=root.depth,X=d=>l+(W-l-rb)*(1-d/mx);let g='';
  (function f(n){if(n.kids.length){g+='<path d="M'+X(n.depth)+' '+n.kids[0].y+'V'+n.kids[1].y+'" stroke="#5d6b7a" fill="none"/>';n.kids.forEach(k=>{g+='<path d="M'+X(n.depth)+' '+k.y+'H'+X(k.depth)+'" stroke="#5d6b7a" fill="none"/>';f(k);});g+='<text x="'+(X(n.depth)-3)+'" y="'+(n.y-3)+'" font-size="9.5" text-anchor="end" fill="#5d6b7a">'+Math.round(n.depth*2)+'</text>';}
    else g+='<circle cx="'+X(0)+'" cy="'+n.y+'" r="4" fill="'+lcol(n.label)+'"/><text x="'+(X(0)+8)+'" y="'+(n.y+4)+'" font-size="12" font-weight="650" fill="#1c2733">'+n.label+'</text>';})(root);
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="Lineage dendrogram">'+g+'</svg><p class="note">Numbers at the joins are SNP differences between lineage consensus genomes (UPGMA).</p>';}
