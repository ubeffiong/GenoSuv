/* ================================================================ shared shell, disclosure helpers and chart parts. SYNTHETIC DATA ONLY. */
const PAGES=[];const DET={};const PAN={};
const $=(s,r)=>(r||document).querySelector(s),$$=(s,r)=>Array.from((r||document).querySelectorAll(s));
const esc=s=>String(s==null?'':s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const sum=a=>a.reduce((x,y)=>x+y,0);
const LC=i=>'var(--c'+(i%9+1)+')';
const lcol=l=>LC(Math.max(0,LIN.indexOf(l)));
const DEF={k:5,from:0,to:P-1,seed:20261210,cb:0,dense:0,geo:'state',prov:2,linkTarget:90,snp:3,days:42,pairSnp:10,pairDays:180,wCov:50,wCases:30,wDelay:20,minShare:5,growthMin:15,sel:{}};
let S=Object.assign({},DEF,{sel:{}}),WORLD=null,PAGE=null,LOADED=null;
function loadState(){try{const h=location.hash.match(/s=([^&]+)/);let j=null;if(h)j=JSON.parse(decodeURIComponent(escape(atob(h[1]))));else if(window.localStorage)j=JSON.parse(localStorage.getItem('davt-mock-set')||'null');if(j)S=Object.assign({},DEF,j,{sel:j.sel||{}});}catch(e){}}
function saveState(){try{localStorage.setItem('davt-mock-set',JSON.stringify(S));}catch(e){}}
/* ---------------- disclosure rule (same as the real builders: k-anonymity, pooled, withheld, never zero) */
const cellOk=(n,nc)=>n>=S.k&&(nc==0||nc>=S.k)&&(n-nc==0||n-nc>=S.k);
function pool(entries){ /* entries [{key,n}] -> {shown,pooled,withheld,hidden} ; small cells are pooled; a pool still below k is withheld */
  const shown=entries.filter(e=>e.n>=S.k),small=entries.filter(e=>e.n>0&&e.n<S.k),pn=sum(small.map(e=>e.n));
  return{shown:shown,pooled:small.length&&pn>=S.k?{keys:small.map(e=>e.key),n:pn}:null,withheld:small.length&&pn<S.k?small.length:0,hidden:small.length};}
/* ---------------- window and cross filter */
const inWin=r=>r.m>=S.from&&r.m<=S.to;
function sel(){return S.sel;}
function recs(o){o=o||{};return WORLD.recs.filter(r=>inWin(r)&&(o.ignore!=='state'&&S.sel.state?r.state===S.sel.state:1)&&(o.ignore!=='lin'&&S.sel.lin?r.lin===S.sel.lin:1)&&(o.ignore!=='lab'&&S.sel.lab?r.lab===S.sel.lab:1));}
function seqs(o){return recs(o).filter(r=>r.seq);}
function good(a){return a.filter(r=>r.qc!=='FAIL');}
function monthly(a,f){const o=new Array(P).fill(0);a.forEach(r=>{o[r.m]+=f?f(r):1;});return o;}
function countBy(a,f){const m={};a.forEach(r=>{const k=f(r);m[k]=(m[k]||0)+1;});return m;}
function median(a){if(!a.length)return null;const s=a.slice().sort((x,y)=>x-y),h=s.length>>1;return s.length%2?s[h]:(s[h-1]+s[h])/2;}
function pct(a,b){return b?Math.round(1000*a/b)/10:null;}
const fmtN=n=>n==null?'withheld':n.toLocaleString('en');
const fmtP=p=>p==null?'n/a':p.toFixed(1)+'%';
/* ---------------- tooltip + generic clicks */
function tipOn(e){const t=e.target.closest('[data-tip]');const el=$('#tip');if(!t){el.style.display='none';return;}el.textContent=t.getAttribute('data-tip');el.style.display='block';el.style.left=Math.min(innerWidth-290,e.clientX+12)+'px';el.style.top=(e.clientY+14)+'px';}
function onClick(e){
  const b=e.target.closest('[data-act]');
  if(b){const a=b.dataset.act;
    if(a==='rows')showRows(b.dataset.p);else if(a==='csv')dlCsv(b.dataset.p);else if(a==='info')showInfo(b.dataset.p);
    else if(a==='setup')openDrawer('setup');else if(a==='close')closeDrawers();else if(a==='clear'){S.sel={};render();}
    else if(a==='unsel'){delete S.sel[b.dataset.dim];render();}else if(a==='reset'){S=Object.assign({},DEF,{sel:{}});saveState();location.hash='';location.reload();}
    else if(a==='link'){location.hash='s='+btoa(unescape(encodeURIComponent(JSON.stringify(S))));b.textContent='Link in address bar';}
    else if(a==='cb'){S.cb=S.cb?0:1;saveState();render();}else if(a==='dense'){S.dense=S.dense?0:1;saveState();render();}
    return;}
  const d=e.target.closest('[data-dim]');
  if(d){const dim=d.dataset.dim,v=d.dataset.val;if(S.sel[dim]===v)delete S.sel[dim];else S.sel[dim]=v;render();return;}
  const t=e.target.closest('[data-det]');if(t){const f=DET[t.dataset.det];if(f){const r=f();openDetail(r.title,r.html);}}
}
/* ---------------- drawers */
function openDrawer(w){closeDrawers();$('#drawer-'+w).classList.add('open');if(w==='setup')fillSetup();}
function closeDrawers(){$$('.drawer').forEach(d=>d.classList.remove('open'));}
function openDetail(title,html){$('#detail-title').textContent=title;$('#detail-body').innerHTML=html;openDrawer('detail');}
document.addEventListener('keydown',e=>{if(e.key==='Escape')closeDrawers();});
/* ---------------- panels: toolbar (Rows, CSV, Info) */
function panel(id,title,cap,body,rows,info,note){
  PAN[id]={title:title,rows:rows||[],info:info||{}};
  return '<section class="sec" id="p-'+id+'"><h2>'+esc(title)+'<span class="tb"><button class="btn sm" data-act="rows" data-p="'+id+'">Rows</button><button class="btn sm" data-act="csv" data-p="'+id+'">CSV</button><button class="btn sm" data-act="info" data-p="'+id+'">Info</button></span></h2>'
   +(cap?'<p class="cap">'+cap+'</p>':'')+body+(note?'<p class="note">'+note+'</p>':'')+'</section>';}
function tblHtml(rows,cols,max){if(!rows.length)return '<p class="hint">No rows in the current window and filters.</p>';cols=cols||Object.keys(rows[0]);
  return '<div class="scroll"><table class="t"><thead><tr>'+cols.map(c=>'<th>'+esc(c)+'</th>').join('')+'</tr></thead><tbody>'+rows.slice(0,max||400).map(r=>'<tr>'+cols.map(c=>'<td class="'+(typeof r[c]==='number'?'n':'')+'">'+(r[c]==null?'<i>withheld</i>':esc(r[c]))+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'+(rows.length>(max||400)?'<p class="note">Showing the first '+(max||400)+' of '+rows.length+' rows; use CSV for all.</p>':'');}
function showRows(id){const p=PAN[id];openDetail(p.title+': rows',tblHtml(p.rows)+'<p class="note">These rows are what the chart draws. A blank-looking <i>withheld</i> cell means the real contract row would have Suppressed = true and a null count.</p>');}
function dlCsv(id){const p=PAN[id],rows=p.rows;if(!rows.length)return;const cols=Object.keys(rows[0]);const q=v=>v==null?'':'"'+String(v).replace(/"/g,'""')+'"';
  const txt=cols.join(',')+String.fromCharCode(10)+rows.map(r=>cols.map(c=>q(r[c])).join(',')).join(String.fromCharCode(10));
  const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([txt],{type:'text/csv'}));a.download=id+'_mock.csv';a.click();}
function showInfo(id){const p=PAN[id],i=p.info;
  openDetail(p.title+': about this chart','<table class="t"><tbody>'+Object.keys(i).map(k=>'<tr><th>'+esc(k)+'</th><td>'+i[k]+'</td></tr>').join('')+'</tbody></table><p class="note">The numbers on this page are synthetic. The contract table names and the wording rules are real.</p>');}
/* ---------------- chart parts */
function kpi(label,val,sub,cls,det){return '<button class="kpi '+(cls||'')+'"'+(det?' data-det="'+det+'"':'')+'><div class="l">'+esc(label)+'</div><div class="v">'+val+'</div><div class="s">'+(sub||'')+'</div></button>';}
function xlab(i){return MONTHS[i].slice(2);}
/* line chart: series [{name,color,vals,dash}] ; vals may hold null for withheld ; the last prov months are hatched/dashed */
function lineChart(o){const W=680,H=o.h||220,l=42,r=10,t=10,b=24,n=o.labels.length,max=o.max||Math.max(1e-9,...o.series.map(s=>Math.max(...s.vals.filter(v=>v!=null),0)))*1.08,min=o.min||0;
  const X=i=>l+(W-l-r)*(n>1?i/(n-1):.5),Y=v=>t+(H-t-b)*(1-(v-min)/(max-min||1));let g='';
  for(let k=0;k<=4;k++){const v=min+(max-min)*k/4;g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(v)+'" y2="'+Y(v)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(v)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+(o.yf?o.yf(v):Math.round(v*10)/10)+'</text>';}
  for(let i=0;i<n;i+=Math.ceil(n/8))g+='<text x="'+X(i)+'" y="'+(H-7)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+o.labels[i]+'</text>';
  const pv=o.prov||0;if(pv&&n>pv)g+='<rect x="'+X(n-pv-.5)+'" y="'+t+'" width="'+(W-r-X(n-pv-.5))+'" height="'+(H-t-b)+'" fill="#b86e0018"/><text x="'+(W-r-3)+'" y="'+(t+11)+'" font-size="10" text-anchor="end" fill="#b86e00">provisional</text>';
  o.series.forEach((s,si)=>{if(s.off)return;let seg=[],paths=[];s.vals.forEach((v,i)=>{if(v==null){if(seg.length)paths.push(seg);seg=[];}else seg.push([X(i),Y(v)]);});if(seg.length)paths.push(seg);
    paths.forEach(p=>{g+='<path d="'+p.map((q,i)=>(i?'L':'M')+q[0].toFixed(1)+' '+q[1].toFixed(1)).join('')+'" fill="none" stroke="'+s.color+'" stroke-width="2"'+(s.dash?' stroke-dasharray="5 3"':'')+'/>';});
    s.vals.forEach((v,i)=>{if(v!=null)g+='<circle class="'+(o.click?'click':'')+'" cx="'+X(i)+'" cy="'+Y(v)+'" r="'+(o.click?3.6:2.4)+'" fill="'+s.color+'" data-tip="'+esc(s.name+' '+o.labels[i]+': '+(o.yf?o.yf(v):v))+'"'+(o.click?' data-det="'+o.click+'-'+i+'"':'')+'/>';});});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'line chart')+'">'+g+'</svg>'+legend(o.series,o.legendKey);}
function legend(series,key){return '<div class="legend">'+series.map((s,i)=>'<span style="display:inline-flex;gap:4px;align-items:center"><i style="background:'+s.color+'"></i>'+esc(s.name)+'</span>').join('')+'</div>';}
/* stacked bars over time, share (normalised) or count */
function stackChart(o){const W=680,H=o.h||230,l=40,r=10,t=8,b=24,n=o.labels.length,bw=(W-l-r)/n;let g='';
  const tot=o.labels.map((_,i)=>sum(o.series.map(s=>s.vals[i]||0))),max=o.norm?1:Math.max(1,...tot)*1.05;
  for(let k=0;k<=4;k++){const v=max*k/4,y=t+(H-t-b)*(1-v/max);g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+y+'" y2="'+y+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(y+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+(o.norm?Math.round(v*100)+'%':Math.round(v))+'</text>';}
  o.labels.forEach((lab,i)=>{let y=H-b;const T=tot[i]||1;o.series.forEach(s=>{const v=s.vals[i]||0;if(!v)return;const hh=(H-t-b)*(o.norm?v/T:v/max);y-=hh;
    g+='<rect x="'+(l+i*bw+1)+'" y="'+y+'" width="'+Math.max(1,bw-2)+'" height="'+hh+'" fill="'+s.color+'" class="'+(o.dim?'click':'')+'"'+(o.dim?' data-dim="'+o.dim+'" data-val="'+esc(s.name)+'"':'')+' data-tip="'+esc(s.name+' '+lab+': '+v+' of '+tot[i])+'"/>';});
    if(i%Math.ceil(n/8)==0)g+='<text x="'+(l+i*bw+bw/2)+'" y="'+(H-7)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+lab+'</text>';});
  const pv=o.prov||0;if(pv&&n>pv)g+='<rect x="'+(l+(n-pv)*bw)+'" y="'+t+'" width="'+(pv*bw)+'" height="'+(H-t-b)+'" fill="url(#hatch)" opacity=".5"/>';
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'stacked bars')+'"><defs><pattern id="hatch" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="3" height="6" fill="#b86e00"/></pattern></defs>'+g+'</svg>'+legend(o.series);}
/* horizontal bars: items [{label,v,text,color,dim,val,sup}] */
function hbars(items,o){o=o||{};const mx=o.max||Math.max(1e-9,...items.filter(i=>!i.sup).map(i=>i.v));
  return items.map(i=>'<div class="bar"><span title="'+esc(i.label)+'" style="overflow:hidden;text-overflow:ellipsis;white-space:nowrap">'+(i.dim?'<a href="#" class="'+(S.sel[i.dim]===i.val?'on':'')+'" data-dim="'+i.dim+'" data-val="'+esc(i.val)+'" onclick="return false" style="color:inherit;'+(S.sel[i.dim]===i.val?'font-weight:700;text-decoration:underline':'')+'">'+esc(i.label)+'</a>':esc(i.label))+'</span><span class="tr">'
   +(i.sup?'<i style="width:100%;background:repeating-linear-gradient(45deg,#cfd6df,#cfd6df 4px,#eef1f5 4px,#eef1f5 8px)" data-tip="Withheld: fewer than '+S.k+' (pooled or hidden by the disclosure rule)"></i>':'<i style="width:'+Math.max(1,100*i.v/mx)+'%;background:'+(i.color||'var(--c1)')+'" data-tip="'+esc(i.label+': '+(i.text||i.v))+'"'+(i.det?' data-det="'+i.det+'" class="click"':'')+'></i>')+'</span><span>'+(i.sup?'withheld':esc(i.text!=null?i.text:i.v))+'</span></div>').join('');}
/* dot and whisker */
function forest(items,o){o=o||{};const W=620,rh=26,H=items.length*rh+34,l=150,r=20,lo=o.lo||0.25,hi=o.hi||4,X=v=>l+(W-l-r)*(Math.log(Math.min(hi,Math.max(lo,v)))-Math.log(lo))/(Math.log(hi)-Math.log(lo));let g='';
  [0.25,0.5,1,2,4].forEach(v=>{if(v<lo||v>hi)return;g+='<line x1="'+X(v)+'" x2="'+X(v)+'" y1="14" y2="'+(H-20)+'" stroke="'+(v===1?'#5d6b7a':'#e4e9ef')+'"'+(v===1?' stroke-dasharray="4 3"':'')+'/><text x="'+X(v)+'" y="'+(H-6)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+v+'</text>';});
  items.forEach((it,i)=>{const y=22+i*rh;g+='<text x="'+(l-8)+'" y="'+(y+4)+'" font-size="11.5" text-anchor="end">'+esc(it.label)+'</text>';
    if(it.sup)g+='<text x="'+(l+8)+'" y="'+(y+4)+'" font-size="11" fill="#5d6b7a">withheld (cell below k)</text>';
    else g+='<line x1="'+X(it.lo)+'" x2="'+X(it.hi)+'" y1="'+y+'" y2="'+y+'" stroke="'+(it.color||'#33475b')+'" stroke-width="2"/><circle cx="'+X(it.est)+'" cy="'+y+'" r="5" fill="'+(it.color||'#33475b')+'" data-tip="'+esc(it.label+': '+it.est.toFixed(2)+' ('+it.lo.toFixed(2)+' to '+it.hi.toFixed(2)+')')+'"'+(it.det?' data-det="'+it.det+'" class="click"':'')+'/>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'odds ratio plot')+'">'+g+'</svg>';}
/* heat table: rows, cols, get(r,c)->{v,text,sup} */
function heat(rows,cols,get,o){o=o||{};let mx=0;const cells=rows.map(r=>cols.map(c=>{const x=get(r,c);if(x&&!x.sup&&x.v>mx)mx=x.v;return x;}));
  return '<div class="scroll" style="max-height:'+(o.h||360)+'px"><table class="t"><thead><tr><th>'+esc(o.corner||'')+'</th>'+cols.map(c=>'<th class="n" style="font-size:11px">'+esc(c)+'</th>').join('')+'</tr></thead><tbody>'+rows.map((r,ri)=>'<tr><th style="position:static;background:#fff">'+(o.rowDim?'<a href="#" data-dim="'+o.rowDim+'" data-val="'+esc(r)+'" onclick="return false" style="color:inherit">'+esc(r)+'</a>':esc(r))+'</th>'+cells[ri].map((x,ci)=>{
    if(!x)return '<td></td>';if(x.sup)return '<td class="n" style="background:repeating-linear-gradient(45deg,#d9dee5,#d9dee5 3px,#f1f3f6 3px,#f1f3f6 6px);color:#5d6b7a" data-tip="Withheld: below k">w</td>';
    const a=mx?x.v/mx:0;return '<td class="n" style="background:rgba(10,107,92,'+(.08+.7*a).toFixed(2)+');color:'+(a>.55?'#fff':'#1c2733')+'" data-tip="'+esc(rows[ri]+' / '+cols[ci]+': '+(x.text!=null?x.text:x.v))+'"'+(o.det?' data-det="'+o.det(rows[ri],cols[ci])+'"':'')+'>'+(x.text!=null?esc(x.text):x.v)+'</td>';}).join('')+'</tr>').join('')+'</tbody></table></div>';}
/* bubble map of states (schematic lon/lat, not a boundary map) */
function bubbleMap(vals,o){o=o||{};const W=420,H=330,X=lo=>20+(lo-2.6)*(W-40)/(14.8-2.6),Y=la=>H-20-(la-4)*(H-40)/(13.8-4),mx=Math.max(1,...Object.values(vals).map(v=>v&&v.v||0));let g='';
  STATES.forEach(s=>{const v=vals[s[0]];if(!v)return;const x=X(s[2]),y=Y(s[1]),on=S.sel.state===s[0];
    if(v.sup)g+='<circle cx="'+x+'" cy="'+y+'" r="7" fill="url(#hatch2)" stroke="#8d9db1" class="click" data-dim="state" data-val="'+s[0]+'" data-tip="'+s[0]+': withheld"/>';
    else g+='<circle cx="'+x+'" cy="'+y+'" r="'+(6+22*Math.sqrt(v.v/mx))+'" fill="'+(v.color||'var(--c1)')+'" fill-opacity=".55" stroke="'+(on?'#000':'#fff')+'" stroke-width="'+(on?3:1.5)+'" class="click" data-dim="state" data-val="'+s[0]+'" data-tip="'+esc(s[0]+': '+(v.text!=null?v.text:v.v))+'"/>';
    g+='<text x="'+x+'" y="'+(y+3)+'" font-size="9.5" text-anchor="middle" pointer-events="none">'+s[0]+'</text>';});
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'bubble map of states')+'"><defs><pattern id="hatch2" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><rect width="2.5" height="5" fill="#b7c0cb"/></pattern></defs><rect width="'+W+'" height="'+H+'" fill="#f3f7fb" stroke="#d6dde6" rx="8"/>'+g+'</svg><p class="note">Schematic placement of state centres. Not a boundary map. Click a bubble to filter every panel.</p>';}
function scatter(pts,o){o=o||{};const W=620,H=o.h||300,l=46,r=14,t=12,b=34,xm=o.xmax||Math.max(1e-9,...pts.map(p=>p.x))*1.08,ym=o.ymax||Math.max(1e-9,...pts.map(p=>p.y))*1.08;const X=v=>l+(W-l-r)*v/xm,Y=v=>t+(H-t-b)*(1-v/ym);let g='';
  for(let k=0;k<=4;k++){g+='<line x1="'+l+'" x2="'+(W-r)+'" y1="'+Y(ym*k/4)+'" y2="'+Y(ym*k/4)+'" stroke="#e4e9ef"/><text x="'+(l-5)+'" y="'+(Y(ym*k/4)+4)+'" font-size="10.5" text-anchor="end" fill="#5d6b7a">'+Math.round(ym*k/4*10)/10+'</text><text x="'+X(xm*k/4)+'" y="'+(H-16)+'" font-size="10.5" text-anchor="middle" fill="#5d6b7a">'+Math.round(xm*k/4*10)/10+'</text>';}
  if(o.diag)g+='<line x1="'+X(0)+'" y1="'+Y(0)+'" x2="'+X(Math.min(xm,ym))+'" y2="'+Y(Math.min(xm,ym))+'" stroke="#8d9db1" stroke-dasharray="4 3"/>';
  pts.forEach(p=>{g+='<circle cx="'+X(p.x)+'" cy="'+Y(p.y)+'" r="'+(p.r||5)+'" fill="'+(p.color||'var(--c1)')+'" fill-opacity=".65" stroke="#fff" class="click" '+(p.dim?'data-dim="'+p.dim+'" data-val="'+esc(p.val)+'" ':'')+'data-tip="'+esc(p.tip||p.label)+'"/>'+(p.label&&o.labels?'<text x="'+(X(p.x)+7)+'" y="'+(Y(p.y)+3)+'" font-size="9.5" fill="#33475b" pointer-events="none">'+esc(p.label)+'</text>':'');});
  g+='<text x="'+(l+(W-l-r)/2)+'" y="'+(H-2)+'" font-size="11" text-anchor="middle" fill="#33475b">'+esc(o.xl||'')+'</text><text transform="rotate(-90)" x="'+(-(t+(H-t-b)/2))+'" y="11" font-size="11" text-anchor="middle" fill="#33475b">'+esc(o.yl||'')+'</text>';
  return '<svg viewBox="0 0 '+W+' '+H+'" width="100%" role="img" aria-label="'+esc(o.aria||'scatter')+'">'+g+'</svg>';}
function funnel(steps){const mx=Math.max(1,steps[0].n);return steps.map((s,i)=>'<div class="bar" style="grid-template-columns:170px 1fr 110px"><span>'+esc(s.label)+'</span><span class="tr"><i style="width:'+Math.max(1,100*s.n/mx)+'%;background:var(--c1)" data-tip="'+esc(s.label+': '+s.n)+'"></i></span><span>'+fmtN(s.n)+(i?' <small class="hint">('+fmtP(pct(s.n,steps[i-1].n))+')</small>':'')+'</span></div>').join('');}
const st=(txt,cls)=>'<span class="st '+(cls||'')+'">'+esc(txt)+'</span>';
const mapTable=(rows)=>'<details class="map" open><summary>How this maps to DAVT</summary><div class="scroll"><table class="t"><thead><tr><th>Panel</th><th>Contract table(s)</th><th>Status</th><th>What DAVT joins or adds</th></tr></thead><tbody>'+rows.map(r=>'<tr><td>'+esc(r[0])+'</td><td>'+r[1].split(' + ').map(x=>'<code>'+esc(x)+'</code>').join(' + ')+'</td><td>'+tableStatus(r[1])+'</td><td>'+esc(r[2])+'</td></tr>').join('')+'</tbody></table></div></details>';
function tableStatus(names){const out=[];names.split(' + ').forEach(n=>{if(PLANNED.includes(n))out.push(st('planned','warn'));else if(CONTRACT[n])out.push(st(CONTRACT[n].tier==='RestrictedCaseLevel'?'restricted':'public','ok'));else if(n.indexOf('SORMAS')===0||n==='SORMAS')out.push(st('DAVT-side','' ));else out.push(st('not in contract','bad'));});return out.join(' ');}
/* ---------------- shell */
function shell(){
  const nav=PAGE_LIST.map(p=>'<a href="'+p[0]+'.html" class="'+(p[0]===PAGE.id?'cur':'')+'">'+esc(p[1])+'</a>').join('')+'<a href="../banyan_mock.html">Banyan overview</a>';
  const mo=MONTHS.map((m,i)=>'<option value="'+i+'">'+m+'</option>').join('');
  document.body.className=(S.cb?'cb ':'')+(S.dense?'dense':'');
  document.body.innerHTML='<div class="mock"><b>MOCK, synthetic data.</b> Nothing here is a real count, lineage call, outcome, EPID number or distance. It shows layout, interaction and the DAVT disclosure rules (k = '+S.k+'). Table names are the real contract; "planned" ones are not yet in the contract.</div>'
   +(PAGE.restricted?'<div class="secure"><b>Restricted view.</b> This page reads the RestrictedCaseLevel tier (separate token, approval reference, 365 day retention). Per-person rows are shown as codes only, never names. Never publish it.</div>':'')
   +'<header class="top"><div class="brand">DAVT mock<small>Genomic surveillance, '+esc(PAGE.title)+'</small></div><nav class="pages">'+nav+'</nav><div class="tools"><button class="btn" data-act="setup">Setup</button></div></header>'
   +'<div class="range"><label>From <select id="from">'+mo+'</select></label><label>To <select id="to">'+mo+'</select></label><span class="hint">collection month window</span>'+(PAGE.noFilter?'':'<span class="hint" style="margin-left:auto">Click a state, lineage or laboratory anywhere to filter every panel.</span>')+'</div>'
   +'<div class="chips" id="chips"></div><main id="main"></main><div id="map-slot"></div>'
   +'<aside class="drawer" id="drawer-setup" aria-label="Setup"><header><h3>Setup</h3><button class="btn sm" data-act="close">Close</button></header><div class="body" id="setup-body"></div></aside>'
   +'<aside class="drawer" id="drawer-detail" aria-label="Detail"><header><h3 id="detail-title"></h3><button class="btn sm" data-act="close">Close</button></header><div class="body" id="detail-body"></div></aside><div id="tip"></div>';
  $('#from').value=S.from;$('#to').value=S.to;
  $('#from').onchange=e=>{S.from=+e.target.value;if(S.from>S.to)S.to=S.from;$('#to').value=S.to;saveState();render();};
  $('#to').onchange=e=>{S.to=+e.target.value;if(S.to<S.from)S.from=S.to;$('#from').value=S.from;saveState();render();};}
function fld(k,label,type,o,h){o=o||{};const v=S[k];let inp;
  if(type==='sel')inp='<select data-k="'+k+'">'+o.opts.map(x=>'<option value="'+x[0]+'"'+(String(v)===String(x[0])?' selected':'')+'>'+esc(x[1])+'</option>').join('')+'</select>';
  else if(type==='range')inp='<input type="range" data-k="'+k+'" min="'+o.min+'" max="'+o.max+'" step="'+(o.step||1)+'" value="'+v+'"><span style="display:none"></span>';
  else inp='<input type="number" data-k="'+k+'" min="'+(o.min||0)+'" max="'+(o.max||9999999)+'" value="'+v+'">';
  return '<div class="field"><label>'+esc(label)+' <b id="v-'+k+'">'+(type==='range'?v:'')+'</b></label>'+inp+(h?'<div class="h">'+h+'</div>':'')+'</div>';}
function fillSetup(){
  const need=(PAGE.needs||[]).map(n=>'<tr><td>'+esc(n)+'</td><td>'+tableStatus(n)+'</td><td>'+(LOADED&&LOADED[n]!=null?LOADED[n]+' rows in loaded payload':LOADED?'<span class="st warn">not in loaded payload</span>':'')+'</td></tr>').join('');
  $('#setup-body').innerHTML='<h4>Disclosure</h4>'+fld('k','k-anonymity threshold','range',{min:2,max:15},'Cells below k are pooled, then withheld if the pool is still below k. DAVT default is 5. Lower it to see how much more the page shows, higher to see how much disappears.')
   +'<h4>Data</h4>'+fld('seed','Synthetic world seed','num',{min:1},'Changes every number on every page together. Reloads the page.')+fld('prov','Provisional months','range',{min:0,max:4},'Newest months are hatched because lab and sequencing data arrive late.')
   +'<h4>Display</h4><div class="field"><label>Colour-blind palette</label><button class="btn" data-act="cb" aria-pressed="'+!!S.cb+'">'+(S.cb?'On':'Off')+'</button></div><div class="field"><label>Dense layout</label><button class="btn" data-act="dense" aria-pressed="'+!!S.dense+'">'+(S.dense?'On':'Off')+'</button></div>'
   +(PAGE.setup?'<h4>This page</h4>'+PAGE.setup():'')
   +'<h4>Contract readiness for this page</h4><table class="t ready"><thead><tr><th>Table</th><th>Status</th><th>Loaded payload</th></tr></thead><tbody>'+need+'</tbody></table>'
   +'<h4>Check a real payload</h4><p class="hint">Choose a GenoSuv payload JSON file (from genosuv davt-export). It is read in this browser only and not sent anywhere. The mock lists which tables it carries and their row counts. Charts keep drawing the synthetic world.</p><input type="file" id="pl" accept=".json,application/json"><div id="pl-out"></div>'
   +'<h4>Share and reset</h4><div class="field"><button class="btn" data-act="link">Copy settings into address bar</button><button class="btn" data-act="reset">Reset all</button></div>';
  $$('#setup-body [data-k]').forEach(el=>{el.oninput=el.onchange=()=>{let v=el.type==='range'||el.type==='number'?+el.value:el.value;S[el.dataset.k]=v;const o=$('#v-'+el.dataset.k);if(o&&el.type==='range')o.textContent=v;saveState();
      if(el.dataset.k==='seed'){return;}render(true);};});
  $('#setup-body [data-k=seed]').onchange=()=>{location.reload();};
  $('#pl').onchange=e=>{const f=e.target.files[0];if(!f)return;const rd=new FileReader();rd.onload=()=>{try{const j=JSON.parse(rd.result);LOADED={};const T=j.Tables||j.tables||{};Object.keys(T).forEach(k=>{LOADED[k]=(T[k].Rows||T[k].rows||T[k]||[]).length;});
    $('#pl-out').innerHTML='<div class="okbox">Read '+Object.keys(LOADED).length+' tables, tier '+esc(j.Tier||j.tier||'unknown')+', schema '+esc(j.SchemaVersion||j.schemaVersion||'unknown')+'.</div>'+Object.keys(LOADED).map(k=>'<div>'+esc(k)+': '+LOADED[k]+' rows '+(CONTRACT[k]?'':st('not in contract','bad'))+'</div>').join('');fillSetupNeeds();}catch(x){$('#pl-out').innerHTML='<div class="badbox">Not valid JSON: '+esc(x.message)+'</div>';}};rd.readAsText(f);};}
function fillSetupNeeds(){const tb=$('#setup-body .ready tbody');if(!tb)return;tb.innerHTML=(PAGE.needs||[]).map(n=>'<tr><td>'+esc(n)+'</td><td>'+tableStatus(n)+'</td><td>'+(LOADED&&LOADED[n]!=null?LOADED[n]+' rows':'<span class="st warn">not in payload</span>')+'</td></tr>').join('');}
function chips(){const k=Object.keys(S.sel);$('#chips').innerHTML=k.length?k.map(d=>'<span class="chip">'+({state:'State',lin:'Lineage',lab:'Laboratory'}[d]||d)+': <b>'+esc(S.sel[d])+'</b><button data-act="unsel" data-dim="'+d+'" aria-label="Remove filter">x</button></span>').join('')+'<button class="btn sm" data-act="clear">Clear all</button>':'<span class="hint">No filters. Window '+MONTHS[S.from]+' to '+MONTHS[S.to]+', k = '+S.k+'.</span>';}
function render(keepDrawer){try{document.body.className=(S.cb?'cb ':'')+(S.dense?'dense':'');chips();for(const k in PAN)delete PAN[k];$('#main').innerHTML=PAGE.render();if(PAGE.after)PAGE.after();$('#map-slot').innerHTML=PAGE.map?mapTable(PAGE.map):'';document.documentElement.dataset.ready='1';}catch(e){document.documentElement.dataset.err=String(e&&e.stack||e);$('#main').innerHTML='<div class="badbox">This page failed to draw: '+esc(e.message)+'</div>';}}
function boot(id){PAGE=PAGES.find(p=>p.id===id);loadState();WORLD=buildWorld(S.seed);shell();document.addEventListener('click',onClick);document.addEventListener('mousemove',tipOn);render();}
window.addEventListener('error',e=>{document.documentElement.dataset.err=(e.message||'')+' '+(e.filename||'')+':'+(e.lineno||'');});
