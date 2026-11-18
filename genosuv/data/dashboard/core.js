'use strict';
/* GenoSuv dashboard framework. No network, no random data: every panel draws numbers the builder computed.
   Public API (for packs): GS.pack({id,title,tabs:[{id,title,panels:[{id,wide,render?}]}]}), GS.renderer(type, fn(el,data,ctx)), and the helpers on ctx
   (see docs/dashboard_framework.md). A panel whose status is not 'ok' is never drawn: the framework shows a 'not assessed' card instead. */
(function(){
const NS='http://www.w3.org/2000/svg';
const GS=window.GS={packs:{},renderers:{},data:null,state:{},listeners:{}};
const $=(s,r)=>(r||document).querySelector(s);
const esc=s=>String(s==null?'':s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
function H(tag,attrs,parent,text){const e=document.createElement(tag);if(attrs)for(const k in attrs){if(k==='class')e.className=attrs[k];else if(k==='html')e.innerHTML=attrs[k];else e.setAttribute(k,attrs[k]);}if(text!==undefined)e.textContent=text;if(parent)parent.appendChild(e);return e;}
function S(tag,attrs,parent,text){const e=document.createElementNS(NS,tag);if(attrs)for(const k in attrs)e.setAttribute(k,attrs[k]);if(text!==undefined)e.textContent=text;if(parent)parent.appendChild(e);return e;}
/* A chart control that redraws without saying so leaves a screen-reader user with a page that silently
   changed. One polite live region carries those announcements; the controls the framework owns call it, so a
   pack gets this without doing anything. Announcements are short and describe the result, not the control. */
GS.announce=msg=>{if(!msg||typeof document==='undefined'||!document.getElementById)return;
  const el=document.getElementById('live');if(!el)return;
  /* The same text twice is not re-announced by most readers, so a marker is appended and removed. */
  el.textContent='';setTimeout(()=>{el.textContent=String(msg);},30);};
GS.pack=def=>{GS.packs[def.id]=def;};
/* A panel's own choices, carried in the address. `GS.option('amr.marker','SYN-1')` records one; reading it
   back with one argument restores it after a reload. Values are small strings, never data. */
GS.options={};
GS.option=(key,value)=>{if(value===undefined)return GS.options[key];
  if(value===null||value==='')delete GS.options[key];else GS.options[key]=String(value);
  if(GS.hashSet)GS.hashSet();return value;};
GS.renderer=(type,fn)=>{GS.renderers[type]=fn;};
GS.on=(ev,fn)=>{(GS.listeners[ev]=GS.listeners[ev]||[]).push(fn);};
/* Choices on the bus that belong in the address: pinning a marker or drilling into a group changes what
   the whole page shows, so a link should bring that view back. Transient chatter stays out of it. */
GS.carry={amr_marker:1,drill:1};
GS.emit=(ev,v)=>{GS.state[ev]=v;if(GS.carry[ev]&&GS.option)GS.option(ev,v==null?null:v);
  if(GS.carry[ev]&&GS.announce)GS.announce(v==null?('Selection cleared; every '+ev.replace(/_/g,' ')+' shown again'):('Showing '+v+'; linked panels updated'));
  (GS.listeners[ev]||[]).forEach(f=>f(v));};

/* ---------- formatting and scales ---------- */
const fmt={
  n:v=>v==null||v===''?'':(typeof v==='number'?(Math.abs(v)>=1000?v.toLocaleString('en-GB'):String(Math.round(v*1000)/1000)):String(v)),
  pct:(v,d)=>v==null?'':(100*v).toFixed(d==null?0:d)+'%',
  p:v=>v==null?'':(v<0.001?'<0.001':v.toFixed(3)),
  num:(v,d)=>v==null||isNaN(v)?'':Number(v).toFixed(d==null?2:d)
};
function ticks(a,b,n){n=n||5;if(a===b)return[a];const span=b-a,step0=span/n,mag=Math.pow(10,Math.floor(Math.log10(step0))),err=step0/mag;const step=(err>=7.5?10:err>=3.5?5:err>=1.5?2:1)*mag;const out=[];for(let v=Math.ceil(a/step)*step;v<=b+step*1e-9;v+=step)out.push(Math.round(v/step)*step);return out;}
function linear(d0,d1,r0,r1){const f=v=>r0+(v-d0)/((d1-d0)||1)*(r1-r0);f.domain=[d0,d1];f.ticks=n=>ticks(d0,d1,n);return f;}
function band(labels,r0,r1,pad){pad=pad==null?0.25:pad;const step=(r1-r0)/Math.max(labels.length,1);const f=l=>r0+labels.indexOf(l)*step+step*pad/2;f.bw=step*(1-pad);f.step=step;return f;}
function extent(a,pad){let lo=Infinity,hi=-Infinity;a.forEach(v=>{if(v!=null&&isFinite(v)){if(v<lo)lo=v;if(v>hi)hi=v;}});if(lo===Infinity)return[0,1];if(lo===hi){lo-=1;hi+=1;}const p=(hi-lo)*(pad||0);return[lo-p,hi+p];}

/* ---------- colour: categories take the pack's fixed order, never their rank in a chart ---------- */
function catColor(pack,c){const i=(pack.cats||[]).indexOf(c);if(i>=0&&i<8)return 'var(--c'+(i+1)+')';
  if(c==='mixed')return 'var(--c-mixed)';if(c==='Unassigned'||c==='Unknown')return 'var(--c-none)';if(/^Other/.test(c||''))return 'var(--c-other)';return 'var(--c-other)';}

/* ---------- tooltip ---------- */
const tipEl=()=>$('#tip');
const tip={show(ev,html){const t=tipEl();t.innerHTML=html;t.style.display='block';const w=t.offsetWidth,h=t.offsetHeight;let x=ev.clientX+14,y=ev.clientY+14;if(x+w>innerWidth-6)x=ev.clientX-w-12;if(y+h>innerHeight-6)y=ev.clientY-h-12;t.style.left=Math.max(4,x)+'px';t.style.top=Math.max(4,y)+'px';},hide(){tipEl().style.display='none';}};
function hover(node,html){node.addEventListener('mousemove',e=>tip.show(e,typeof html==='function'?html():html));node.addEventListener('mouseleave',tip.hide);node.addEventListener('focus',()=>{const r=node.getBoundingClientRect();tip.show({clientX:r.left+r.width/2,clientY:r.top},typeof html==='function'?html():html);});node.addEventListener('blur',tip.hide);}

/* ---------- download helpers ---------- */
function csvText(t){const q=v=>{v=v==null?'':String(v);return /[",\n\r]/.test(v)?'"'+v.replace(/"/g,'""')+'"':v;};return [t.columns.map(q).join(',')].concat(t.rows.map(r=>r.map(q).join(','))).join('\r\n')+'\r\n';}
function saveBlob(blob,name){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();setTimeout(()=>{URL.revokeObjectURL(a.href);a.remove();},500);}
function csvDownload(t,name){saveBlob(new Blob(['﻿'+csvText(t)],{type:'text/csv;charset=utf-8'}),name+'.csv');}
/* Every pooled table on one page, in one file. Each block is headed by the panel it came from, so a reader
   who opens it in a spreadsheet can tell the tables apart; the numbers are the same ones the page shows. */
function csvBundle(pack){const parts=[];const def=GS.packs[pack.id]||{tabs:[]};const EOL=String.fromCharCode(13,10);
  (def.tabs||[]).forEach(tab=>(tab.panels||[]).forEach(pd=>{const data=(pack.panels||{})[pd.id];
    if(!data||!data.table||!data.table.rows||!data.table.rows.length)return;
    parts.push('# '+(pack.title||pack.id)+' · '+(tab.title||tab.id)+' · '+(data.title||pd.id));
    if(data.question)parts.push('# '+String(data.question).split(/[\r\n]+/).join(' '));
    let body=csvText(data.table);if(body.slice(-2)===EOL)body=body.slice(0,-2);
    parts.push(body);parts.push('');}));
  if(!parts.length)return null;
  parts.unshift('# '+(GS.data.meta&&GS.data.meta.generated?'generated '+GS.data.meta.generated:''),'');
  return parts.join(EOL)+EOL;}
function inlineSvg(svg){const c=svg.cloneNode(true);const cs=getComputedStyle(document.documentElement);const res=s=>s.replace(/var\((--[\w-]+)\)/g,(m,n)=>cs.getPropertyValue(n).trim()||m);
  c.setAttribute('xmlns',NS);c.querySelectorAll('*').forEach(e=>{['style','fill','stroke'].forEach(a=>{const v=e.getAttribute(a);if(v&&v.includes('var('))e.setAttribute(a,res(v));});});
  const ink=cs.getPropertyValue('--ink2').trim();c.querySelectorAll('text').forEach(t=>{if(!t.getAttribute('fill')&&!(t.getAttribute('style')||'').includes('fill'))t.setAttribute('fill',ink);});
  const vb=(svg.getAttribute('viewBox')||'0 0 600 300').split(/\s+/);c.setAttribute('width',vb[2]);c.setAttribute('height',vb[3]);
  const bg=S('rect',{x:vb[0],y:vb[1],width:vb[2],height:vb[3],fill:cs.getPropertyValue('--panel').trim()||'#fff'});c.insertBefore(bg,c.firstChild);return new XMLSerializer().serializeToString(c);}
function svgDownload(svg,name){saveBlob(new Blob([inlineSvg(svg)],{type:'image/svg+xml'}),name+'.svg');}
function pngDownload(svg,name){const s=inlineSvg(svg);const vb=(svg.getAttribute('viewBox')||'0 0 600 300').split(/\s+/);const w=+vb[2],h=+vb[3];const img=new Image();
  img.onload=()=>{const c=document.createElement('canvas');c.width=w*2;c.height=h*2;const g=c.getContext('2d');g.scale(2,2);g.drawImage(img,0,0,w,h);c.toBlob(b=>saveBlob(b,name+'.png'));};
  img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(s);}

/* ---------- tables ---------- */
function table(el,t,opts){opts=opts||{};if(!t||!t.rows||!t.rows.length){H('div',{class:'empty'},el,opts.empty||'No rows.');return;}
  let host=el;if(opts.collapsible!==false){const details=H('details',{class:'table-details'},el);H('summary',null,details,'Show table · '+fmt.n(t.rows.length)+' rows');host=details;}
  const bars=new Set(opts.bars||[]),statusCols=new Set(opts.statusColumns||[]);
  const big=t.rows.length>=8&&opts.search!==false;      /* a long table gets a filter box and sortable headings */
  let rows=t.rows.slice(),sortCol=null,sortDir=1,query='';
  let count=null;
  if(big){const bar=H('div',{class:'tablebar'},host);const lab=H('label',{class:'chk'},bar);H('span',null,lab,'Filter');
    const inp=H('input',{type:'search',placeholder:'type to narrow the rows','aria-label':'Filter the table'},lab);
    count=H('span',{class:'mut'},bar,'');
    inp.oninput=()=>{query=inp.value.toLowerCase();draw();if(GS.announce&&count)GS.announce(count.textContent);};}
  const wrap=H('div',{class:'scroll'},host);const tb=H('table',{class:'t'},wrap);const hr=H('tr',null,H('thead',null,tb));
  const heads=t.columns.map((c,i)=>{const th=H('th',{scope:'col'},hr,c);
    if(big){th.classList.add('sortable');th.tabIndex=0;th.setAttribute('role','columnheader');th.setAttribute('aria-sort','none');
      const go=()=>{if(sortCol===i)sortDir=-sortDir;else{sortCol=i;sortDir=1;}draw();if(GS.announce)GS.announce('Sorted by '+c+', '+(sortDir>0?'ascending':'descending'));};
      th.onclick=go;th.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();go();}};}
    return th;});
  const body=H('tbody',null,tb);
  /* A long table is drawn one page at a time. The whole table is still in the file, and the CSV button still
     writes every row: paging is about what the browser has to lay out, not about what the reader may see. */
  const PAGE=opts.pageSize||60;let page=0,pager=null,pageInfo=null,prevBtn=null,nextBtn=null,pages=1;
  if(big){pager=H('div',{class:'pager',hidden:true},host);
    prevBtn=H('button',{type:'button','aria-label':'Previous page of rows'},pager,'\u2039 Previous');
    pageInfo=H('span',{class:'mut','aria-live':'polite'},pager,'');
    nextBtn=H('button',{type:'button','aria-label':'Next page of rows'},pager,'Next \u203a');
    prevBtn.onclick=()=>{if(page>0){page--;draw(true);if(GS.announce)GS.announce(pageInfo.textContent);}};
    nextBtn.onclick=()=>{if(page<pages-1){page++;draw(true);if(GS.announce)GS.announce(pageInfo.textContent);}};}
  let printing=false;
  if(big&&typeof addEventListener==='function'){
    addEventListener('beforeprint',()=>{printing=true;draw(true);});
    addEventListener('afterprint',()=>{printing=false;draw(true);});}
  function cell(tr,v,i){const td=H('td',null,tr);
    if(bars.has(i)&&v!==''&&v!=null&&typeof v==='number'){td.className='bar';H('i',{style:'width:'+Math.max(0,Math.min(100,100*v/(opts.barMax||100)))+'%'},td);H('span',null,td,fmt.n(v));}
    else if(statusCols.has(i)&&/^(no genome|no_genome|not sequenced|not assessed|region only|region_only|partial|pass|fail|yes|no|run|auto|off|skipped|unavailable|agree|labels differ)(?=\s|$)/i.test(String(v))){
      td.className='status-cell';const m=/^(no genome|no_genome|not sequenced|not assessed|region only|region_only|partial|pass|fail|yes|no|run|auto|off|skipped|unavailable|agree|labels differ)(.*)$/i.exec(String(v)),state=m[1].toLowerCase(),
      kind=/^(no|pass|run|agree)$/.test(state)?'ok':state==='auto'?'info':/^(yes|partial|region only|region_only|skipped|labels differ)$/.test(state)?'warn':/^(fail|no genome|no_genome)$/.test(state)?'bad':'na';
      H('span',{class:'status-tag status-'+kind,'aria-label':m[1]},td,m[1]);td.appendChild(document.createTextNode(m[2]));}
    else td.textContent=typeof v==='number'?fmt.n(v):v;}
  function draw(keepPage){body.innerHTML='';
    if(!keepPage)page=0;
    let view=rows;
    if(query)view=view.filter(r=>r.some(v=>String(v==null?'':v).toLowerCase().includes(query)));
    if(sortCol!=null){const i=sortCol;view=view.slice().sort((a,b)=>{const x=a[i],y=b[i];
      const nx=typeof x==='number',ny=typeof y==='number';
      if(nx&&ny)return (x-y)*sortDir;
      if(nx)return -1*sortDir;if(ny)return 1*sortDir;
      return String(x==null?'':x).localeCompare(String(y==null?'':y),undefined,{numeric:true})*sortDir;});}
    heads.forEach((th,i)=>{if(th.classList.contains('sortable'))th.setAttribute('aria-sort',sortCol===i?(sortDir>0?'ascending':'descending'):'none');});
    pages=printing?1:Math.max(1,Math.ceil(view.length/PAGE));
    if(page>pages-1)page=pages-1;
    const shown=pages>1?view.slice(page*PAGE,(page+1)*PAGE):view;
    shown.forEach(r=>{const tr=H('tr',null,body);r.forEach((v,i)=>cell(tr,v,i));});
    if(pager){pager.hidden=pages<2;
      if(pages>1){pageInfo.textContent='Rows '+fmt.n(page*PAGE+1)+'\u2013'+fmt.n(page*PAGE+shown.length)+' of '+fmt.n(view.length);
        prevBtn.disabled=page===0;nextBtn.disabled=page===pages-1;}}
    if(count)count.textContent=view.length===rows.length?(fmt.n(rows.length)+' rows'):(fmt.n(view.length)+' of '+fmt.n(rows.length)+' rows');
    if(!view.length)H('td',{colspan:String(t.columns.length),class:'mut'},H('tr',null,body),'No row matches that filter.');}
  draw();}

/* ---------- svg scaffolding ---------- */
function svgBox(el,w,h,label){const s=S('svg',{viewBox:'0 0 '+w+' '+h,role:'img','aria-label':label||'chart'},el);s.style.maxWidth=w+'px';return s;}
function axisX(svg,sc,y,o){o=o||{};const g=S('g',{class:'axis'},svg);S('line',{x1:sc.range?sc.range[0]:0,x2:o.x2,y1:y,y2:y},g);(o.ticks||sc.ticks(o.n||6)).forEach(v=>{const x=sc(v);S('line',{x1:x,x2:x,y1:y,y2:y+4},g);S('text',{x:x,y:y+16,'text-anchor':'middle'},g,(o.format||fmt.n)(v));});if(o.label)S('text',{x:o.cx,y:y+32,'text-anchor':'middle',class:'mut'},g,o.label);}
function gridY(svg,sc,x1,x2,n){const g=S('g',{class:'grid'},svg);sc.ticks(n||5).forEach(v=>S('line',{x1:x1,x2:x2,y1:sc(v),y2:sc(v)},g));}
function axisY(svg,sc,x,o){o=o||{};const g=S('g',{class:'axis'},svg);(o.ticks||sc.ticks(o.n||5)).forEach(v=>{const y=sc(v);S('text',{x:x-6,y:y+4,'text-anchor':'end'},g,(o.format||fmt.n)(v));});if(o.label){const t=S('text',{x:x-(o.pad||38),y:o.cy,'text-anchor':'middle',class:'mut',transform:'rotate(-90 '+(x-(o.pad||38))+' '+o.cy+')'},g,o.label);}}
function legend(el,items){const l=H('div',{class:'legend'},el);items.forEach(it=>{const s=H('span',null,l);H('i',{style:'background:'+it.color+(it.stroke?';outline:1px solid var(--line)':'')},s);s.appendChild(document.createTextNode(it.label));});return l;}
function notAssessed(el,p){const d=H('div',{class:'na',role:'status'},el);H('div',{class:'ic','aria-hidden':'true'},d,p.status==='insufficient'?'~':'i');const b=H('div',null,d);
  H('div',{html:'<b>'+(p.status==='insufficient'?'Too few to say anything':'Not assessed')+'</b>'},b);H('div',null,b,p.need||'');if(p.status==='insufficient'&&p.n!=null)H('div',{class:'mut'},b,'Available: '+p.n+' · needed: '+p.minimum);if(p.setting)H('span',{class:'chip'},b,p.setting);}

/* ---------- panel frame ---------- */
function makeCtx(pack,p){return{H,S,esc,fmt,linear,band,ticks,extent,svg:svgBox,axisX,axisY,gridY,legend,table,tip,hover,catColor:c=>catColor(pack,c),cats:pack.cats||[],pack,meta:GS.data.meta,shared:pack.shared||{},panel:p,notAssessed,csvDownload,svgDownload,pngDownload,bus:GS,
  kpi:(el,items)=>{items.forEach(k=>{const d=H('div',{class:'kpi',role:'listitem'},el);H('div',{class:'l'},d,k.l);H('div',{class:'v'},d,String(k.v));if(k.n)H('div',{class:'n'},d,k.n);});}};}
function renderPanel(pack,def,parent){const data=pack.panels[def.id];if(!data)return;const wide=def.wide||12;
  const sec=H('section',{class:'panel c'+wide,id:'p-'+pack.id+'-'+def.id,'aria-labelledby':'h-'+pack.id+'-'+def.id},parent);
  sec._gs={pack:pack,data:data};const tools=H('div',{class:'tools'},sec);const hd=H('div',{class:'phd'},sec);const h=H('h2',{id:'h-'+pack.id+'-'+def.id},hd,data.title||def.title||def.id);
  if(data.interp)hd.appendChild(interpBtn(data.title||def.title||def.id,b=>openHelp(interpContent(pack,data),b)));
  if(data.question)H('p',{class:'panel-q'},sec,data.question);
  if(data.caption)H('p',{class:'cap'},sec,data.caption);if(data.interp&&data.status==='ok'&&data.interp.reading&&data.interp.reading.length)H('p',{class:'live'},sec,data.interp.reading[0]);
  const tableOnly=data.type==='table',chart=H('div',{class:'chart'},sec);chart.hidden=tableOnly;const tab=H('div',{class:'tabular',hidden:''},sec);
  if(data.status!=='ok'){notAssessed(chart,data);return;}
  const ctx=makeCtx(pack,data);ctx.wide=wide;const rfn=def.render||GS.renderers[data.type];
  if(!tableOnly)try{if(!rfn)throw new Error('no renderer for '+data.type);rfn(chart,data,ctx);}catch(e){chart.innerHTML='';notAssessed(chart,{status:'not_assessed',need:'this panel could not be drawn ('+e.message+')'});console.error(def.id,e);}
  if(data.note)H('div',{class:'note'},sec,data.note);
  if(data.table){table(tab,data.table,{collapsible:false,statusColumns:data.table_status_cols});
    const bt=H('button',{type:'button','aria-pressed':'false','aria-expanded':'false','aria-controls':'t-'+def.id},tools,tableOnly?'Show table':'Table');tab.id='t-'+def.id;
    bt.onclick=()=>{const open=bt.getAttribute('aria-expanded')==='true',next=!open;bt.setAttribute('aria-expanded',String(next));bt.setAttribute('aria-pressed',String(next));tab.hidden=!next;chart.hidden=tableOnly||next;bt.textContent=tableOnly?(next?'Hide table':'Show table'):(next?'Chart':'Table');};
    const name=(pack.id+'_'+def.id);H('button',{type:'button','aria-label':'Download '+(data.title||def.id)+' as CSV'},tools,'CSV').onclick=()=>csvDownload(data.table,name);
    if(!tableOnly){const sv=()=>chart.querySelector('svg');H('button',{type:'button','aria-label':'Download chart as SVG'},tools,'SVG').onclick=()=>{const s=sv();if(s)svgDownload(s,name);};
      H('button',{type:'button','aria-label':'Download chart as PNG'},tools,'PNG').onclick=()=>{const s=sv();if(s)pngDownload(s,name);};}}
}

/* ---------- shared renderers ---------- */
/* horizontal bars: rows [{label,value,se?,n?}] */
function hbars(el,ctx,rows,o){o=o||{};const W=o.W||640,lm=o.lm||170,rm=60,rh=o.rh||26,H0=rows.length*rh+34;const svg=ctx.svg(el,W,H0,o.aria||'bar chart');
  const max=o.max||Math.max(...rows.map(r=>(r.value!=null?r.value:0)+(r.se||0)),o.ref||0,1e-9)*1.08,min=o.min!=null?o.min:0;const x=linear(min,max,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));
  rows.forEach((r,i)=>{const bh=Math.max(8,Math.round(rh*0.42)),y=i*rh+(rh-bh)/2-2;S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,(()=>{const m=Math.floor((lm-10)/6);return r.label.length>m?r.label.slice(0,m-1)+'…':r.label;})());
    S('rect',{x:x(min),y:y,width:Math.max(0,W-rm-x(min)),height:bh,style:'fill:var(--track)'},svg);
    if(r.value==null)return;const x0=x(Math.max(min,0)),x1=x(r.value);const col=o.color?o.color(r):'var(--bar)';
    const bar=S('rect',{x:Math.min(x0,x1),y:y,width:Math.max(1,Math.abs(x1-x0)),height:bh,style:'fill:'+col},svg);bar.setAttribute('tabindex','0');
    hover(bar,()=>'<b>'+esc(r.label)+'</b><br>'+(o.unit?esc(o.unit)+': ':'')+fmt.n(r.value)+(r.se!=null?' ± '+fmt.n(r.se)+' (SE)':'')+(r.n!=null?'<br>n = '+fmt.n(r.n):''));
    if(r.se){const ex0=x(r.value-r.se),ex1=x(r.value+r.se),cy=y+bh/2;S('line',{x1:ex0,x2:ex1,y1:cy,y2:cy,stroke:'var(--ink)','stroke-width':1.4},svg);[ex0,ex1].forEach(xx=>S('line',{x1:xx,x2:xx,y1:cy-4,y2:cy+4,stroke:'var(--ink)','stroke-width':1.4},svg));}
    S('text',{x:Math.max(x1,r.se?x(r.value+r.se):x1)+7,y:y+bh/2+4,class:'val'},svg,(o.fmt||fmt.n)(r.value));});
  if(o.ref!=null){const xr=x(o.ref);S('line',{x1:xr,x2:xr,y1:-2,y2:rows.length*rh,stroke:'var(--c8)','stroke-dasharray':'4 3','stroke-width':1.3},svg);S('text',{x:xr+4,y:rows.length*rh+12,style:'fill:var(--c8)'},svg,o.refLabel||('= '+o.ref));}
  if(o.threshold!=null){const xr=x(o.threshold);S('line',{x1:xr,x2:xr,y1:-2,y2:rows.length*rh,stroke:'var(--warn)','stroke-dasharray':'4 3','stroke-width':1.3},svg);S('text',{x:xr,y:-6,'text-anchor':'middle',style:'fill:var(--warn);font-size:10px;font-weight:700'},svg,'threshold '+o.threshold+(o.max===100?'%':''));}
  axisX(svg,x,rows.length*rh+2,{x2:W-rm,format:o.axisFmt,cx:(lm+W-rm)/2,label:o.unit});return svg;}

GS.renderer('bars',(el,d,c)=>hbars(el,c,d.rows.map(r=>({label:r.label,value:r.mean,se:r.se,n:r.n})),{unit:d.unit,ref:d.ref,aria:d.title}));
GS.renderer('barspct',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');legend(el,[{color:'var(--bar)',label:'at or above '+d.threshold+'%'},{color:'var(--c4)',label:'below '+d.threshold+'% (flagged)'}]);hbars(el,c,d.rows.map(r=>({label:r.label,value:r.value,n:r.n})),{max:100,unit:'% of records',threshold:d.threshold,fmt:v=>v.toFixed(1)+'%',color:r=>r.value<(d.threshold||0)?'var(--c4)':'var(--bar)'});});
GS.renderer('barsn',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');hbars(el,c,d.rows,{unit:'genomes',fmt:v=>String(v),lm:260});});
GS.renderer('barsgrid',(el,d,c)=>{const g=H('div',{class:'grid'},el);d.charts.forEach(ch=>{const cell=H('div',{class:'c4',style:'grid-column:span 4'},g);H('div',{class:'mut',style:'font-size:11.5px;font-weight:700;margin-bottom:2px'},cell,ch.title);hbars(cell,c,ch.rows.map(r=>({label:r.label,value:r.mean,se:r.se,n:r.n})),{W:420,lm:110,max:100,unit:d.unit,fmt:v=>v.toFixed(0)+'%',rh:26});});});
GS.renderer('pipeperf',(el,d,c)=>{const s=d.summary||{},cards=H('div',{class:'cards pipeperf-cards'},el);[['Tasks',s.tasks==null?'—':fmt.n(s.tasks),'in trace'],['Completed + cached',s.tasks==null?'—':fmt.n((s.completed||0)+(s.cached||0)),s.tasks==null?'':'completed and reused results'],['Failed',s.failed==null?'—':fmt.n(s.failed),'tasks'],['Other status',s.other==null?'—':fmt.n(s.other),'e.g. aborted or unknown'],['Tasks retried',s.retries==null?'—':fmt.n(s.retries),s.retry_recorded?'attempt > 1 recorded':'not recorded in trace'],['Summed task time',s.task_hours==null?'—':s.task_hours+' h','parallel work; not wall time']].forEach((x,i)=>{const q=H('div',{class:'card'+(i===2&&s.failed?' pipeperf-fail':'' )},cards);H('div',{class:'l'},q,x[0]);H('div',{class:'v'},q,x[1]);H('div',{class:'i'},q,x[2]);});
  const plan=d.stage_counts||{},stages=[['run','Selected'],['auto','Added as a dependency'],['off','Switched off'],['skipped','Skipped'],['unavailable','Unavailable']].map(([id,label])=>({id,label,n:plan[id]||0})).filter(x=>x.n>0);if(d.stage_total){const sec=H('section',{class:'workflow-plan'},el);H('h3',null,sec,'Planned analysis stages');H('p',{class:'mut'},sec,'The stage plan records what this run was configured to do; task results below show what Nextflow actually executed.');const bar=H('div',{class:'workflow-plan-bar','aria-label':'Planned stage status'},sec);stages.forEach(x=>H('i',{class:'plan-'+x.id,style:'flex:'+x.n,'aria-label':x.label+': '+x.n,title:x.label+': '+x.n},bar));const key=H('div',{class:'workflow-plan-key'},sec);stages.forEach(x=>{const a=H('span',null,key);H('i',{class:'plan-'+x.id},a);a.appendChild(document.createTextNode(x.label+' · '+fmt.n(x.n)));});const det=H('details',{class:'workflow-plan-details'},sec);H('summary',null,det,'Show stage plan and reasons');const tb=H('div',{class:'tabular'},det);table(tb,d.stage_table,{statusColumns:[1],collapsible:false});}
  const rows=(d.processes||[]).filter(x=>x.p90_sec!=null);if(!rows.length){H('div',{class:'empty'},el,'The trace has no readable task durations.');return;}const W=Math.max(660,Math.min(1040,el.clientWidth||820)),lm=190,rm=80,top=14,rh=28,bottom=34,Ht=top+rows.length*rh+bottom,max=Math.max(1,...rows.map(x=>x.p90_sec)),svg=c.svg(el,W,Ht,'90th percentile task duration by workflow process');const x=linear(0,max,lm,W-rm);gridY(svg,x, lm,W-rm,5);axisX(svg,x,Ht-bottom,{x2:W-rm,n:5,cx:(lm+W-rm)/2,label:'P90 task duration',format:v=>v>=3600?(v/3600).toFixed(1)+' h':v>=60?(v/60).toFixed(1)+' min':v.toFixed(0)+' s'});
  rows.forEach((r,i)=>{const y=top+i*rh;const label=r.process.length>28?r.process.slice(0,27)+'…':r.process;S('text',{x:lm-9,y:y+15,'text-anchor':'end',class:'lbl'},svg,label);const bar=S('rect',{x:lm,y:y+4,width:Math.max(1,(W-rm-lm)*r.p90_sec/max),height:18,rx:4,style:'fill:'+(r.failed?'var(--bad)':'var(--bar)')},svg);hover(bar,()=>'<b>'+esc(r.process)+'</b><br>P90 task duration: '+esc(fmt.n(r.p90_sec))+' s<br>Median: '+esc(fmt.n(r.median_sec))+' s<br>Tasks: '+fmt.n(r.tasks)+' · failed: '+fmt.n(r.failed)+' · retried: '+fmt.n(r.retries)+(r.median_cpu_pct!=null?'<br>Median CPU: '+fmt.n(r.median_cpu_pct)+'%':'')+(r.max_rss_mib!=null?'<br>Peak RSS: '+fmt.n(r.max_rss_mib)+' MiB':''));S('text',{x:Math.min(W-rm+8,lm+(W-rm-lm)*r.p90_sec/max+7),y:y+17,class:'mut'},svg,fmt.n(r.p90_sec)+' s');});
  const lg=H('div',{class:'legend'},el);[["var(--bar)","No failed task in process"],["var(--bad)","At least one failed task"]].forEach(([color,label])=>{const a=H('span',null,lg);H('i',{style:'background:'+color},a);a.appendChild(document.createTextNode(label));});});

/* heat map / matrix. rows,cols labels; vals: heat -> rows[{label,vals}], matrix -> cells[][] numbers or '<k' strings */
function heat(el,c,rowsL,cols,cell,o){const cw=Math.max(38,Math.min(90,520/cols.length)),rh=24,lm=Math.max(90,Math.min(210,Math.max(...rowsL.map(r=>r.length))*6.2+14)),W=lm+cw*cols.length+30,Ht=60+rh*rowsL.length+(o.legend?36:0);
  const svg=c.svg(el,Math.max(W,320),Ht,o.aria||'heat map');svg.style.maxWidth=Math.max(W,320)+'px';const dom=o.domain;
  cols.forEach((cl,j)=>S('text',{x:lm+cw*j+cw/2,y:36,'text-anchor':'middle',class:'lbl'},svg,cl.length>12?cl.slice(0,11)+'…':cl));
  if(o.col_title)S('text',{x:lm+cw*cols.length/2,y:14,'text-anchor':'middle',class:'mut'},svg,o.col_title);
  rowsL.forEach((rl,i)=>{S('text',{x:lm-8,y:50+rh*i+rh/2+3,'text-anchor':'end',class:'lbl'},svg,rl.length>30?rl.slice(0,29)+'…':rl);
    cols.forEach((cl,j)=>{const v=cell(i,j);const num=typeof v==='number';const t=num&&dom?Math.max(0,Math.min(1,(v-dom[0])/((dom[1]-dom[0])||1))):0;
      const fill=!num?'var(--c-none)':(v===0&&!o.zero?'var(--panel)':'color-mix(in srgb, var(--s550) '+Math.round(8+t*92)+'%, var(--panel))');
      const r=S('rect',{x:lm+cw*j+1,y:50+rh*i+1,width:cw-2,height:rh-2,rx:2,style:'fill:'+fill+';stroke:'+((o.diag&&o.diag[i]&&o.diag[i][j])?'var(--ink)':'var(--line)')+';stroke-width:'+((o.diag&&o.diag[i]&&o.diag[i][j])?1.6:0.6)},svg);r.setAttribute('tabindex','0');
      const txt=num?(v===0&&!o.zero?'':(o.fmt?o.fmt(v):fmt.n(v))):(v||'');if(txt!=='')S('text',{x:lm+cw*j+cw/2,y:50+rh*i+rh/2+4,'text-anchor':'middle',style:'fill:'+(num&&t>0.55?'#fff':'var(--ink)')+';font-size:10.5px'},svg,String(txt));
      hover(r,()=>'<b>'+esc(rl)+(o.sep||' × ')+esc(cl)+'</b><br>'+(num?(o.fmt?o.fmt(v):fmt.n(v)):esc(v||''))+(o.unit&&num?'<br>'+esc(o.unit):''));});});
  if(o.row_title)S('text',{x:4,y:44,class:'mut'},svg,o.row_title);return svg;}
/* average-linkage (UPGMA) leaf order for the rows of a numeric matrix (null = missing, skipped in the distance) */
function clusterOrder(M){const n=M.length;if(n<3)return M.map((_,i)=>i);const dist=(a,b)=>{let s=0,k=0;for(let j=0;j<a.length;j++)if(a[j]!=null&&b[j]!=null){s+=(a[j]-b[j])**2;k++;}return k?Math.sqrt(s/k):1e9;};
  let cl=M.map((r,i)=>({ids:[i]}));const D=M.map(a=>M.map(b=>dist(a,b)));const dd=(A,B)=>{let s=0;A.ids.forEach(i=>B.ids.forEach(j=>{s+=D[i][j];}));return s/(A.ids.length*B.ids.length);};
  while(cl.length>1){let bi=0,bj=1,bv=Infinity;for(let i=0;i<cl.length;i++)for(let j=i+1;j<cl.length;j++){const v=dd(cl[i],cl[j]);if(v<bv){bv=v;bi=i;bj=j;}}const m={ids:cl[bi].ids.concat(cl[bj].ids)};cl=cl.filter((_,k)=>k!==bi&&k!==bj);cl.push(m);}return cl[0].ids;}
/* per-column transforms used by the heat-map views */
function heatView(V,mode){const nr=V.length,nc=nr?V[0].length:0,num=v=>typeof v==='number'&&isFinite(v);const out=V.map(r=>r.slice());
  for(let j=0;j<nc;j++){const col=V.map(r=>r[j]).filter(num);if(!col.length)continue;const lo=Math.min(...col),hi=Math.max(...col),mu=col.reduce((a,b)=>a+b,0)/col.length,sd=Math.sqrt(col.reduce((a,b)=>a+(b-mu)**2,0)/Math.max(1,col.length-1));
    for(let i=0;i<nr;i++){const v=V[i][j];if(!num(v))continue;out[i][j]=mode==='score'?(hi>lo?100*(v-lo)/(hi-lo):100):mode==='rank'?1+col.filter(x=>x>v).length:mode==='z'?(sd>0?(v-mu)/sd:0):v;}}return out;}
GS.renderer('heat',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');const st={mode:'raw',cr:false,cc:false,best:false};
  const bar=H('div',{class:'heatbar'},el),box=H('div',null,el);const g=H('div',{class:'tools seg-in',role:'group','aria-label':'Values shown'},bar);
  [['raw','Raw value'],['score','Score 0-100'],['rank','Rank'],['z','Z-score']].forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','aria-pressed':String(v==='raw')},g,l);b.onclick=()=>{st.mode=v;[...g.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();};});
  const chk=(key,l)=>{const lb=H('label',{class:'chk'},bar);const i=H('input',{type:'checkbox'},lb);H('span',null,lb,l);i.onchange=()=>{st[key]=i.checked;draw();};};
  if(d.rows.length>2)chk('cr','Cluster rows');if(d.cols.length>2)chk('cc','Cluster columns');chk('best','Mark highest (and tied)');
  const note=H('div',{class:'mut heatnote'},el);
  function draw(){box.innerHTML='';const raw=d.rows.map(r=>r.vals.map(v=>typeof v==='number'?v:null));const V=heatView(raw,st.mode);
    let ri=d.rows.map((_,i)=>i),ci=d.cols.map((_,j)=>j);const Z=heatView(raw,'z');if(st.cr)ri=clusterOrder(Z);if(st.cc)ci=clusterOrder(d.cols.map((_,j)=>Z.map(r=>r[j])));
    const nr=d.rows.length,dom=st.mode==='raw'?d.domain:st.mode==='score'?[0,100]:st.mode==='rank'?[nr,1]:[-2.5,2.5];
    const best=st.best?raw.map((r,i)=>r.map((v,j)=>{if(v==null)return false;const mx=Math.max(...raw.map(x=>x[j]).filter(x=>x!=null));return v===mx;})):null;
    const f=st.mode==='raw'?(v=>v.toFixed(2)):st.mode==='score'?(v=>v.toFixed(0)):st.mode==='rank'?(v=>String(v)):(v=>(v>0?'+':'')+v.toFixed(1));
    heat(box,c,ri.map(i=>d.rows[i].label),ci.map(j=>d.cols[j]),(i,j)=>{const v=V[ri[i]][ci[j]];return v==null?d.rows[ri[i]].vals[ci[j]]:(st.mode==='raw'?d.rows[ri[i]].vals[ci[j]]:v);},
      {domain:dom,unit:st.mode==='raw'?d.unit:{score:'score 0-100 within the column (lowest 0, highest 100)',rank:'rank within the column (1 = highest)',z:'z-score within the column'}[st.mode],fmt:f,zero:st.mode!=='raw',aria:d.title,col_title:null,diag:best?ri.map(i=>ci.map(j=>best[i][j])):null});
    note.textContent=(st.mode==='raw'?'Raw values'+(d.unit?' ('+d.unit+')':'')+'.':st.mode==='score'?'Each column rescaled: lowest 0, highest 100.':st.mode==='rank'?'Rank within each column; 1 = highest, ties share a rank.':'Z-score within each column: (value − column mean) / column SD.')
      +(st.cr||st.cc?' Order from average-linkage clustering of column z-scores.':'')+(st.best?' Outlined: highest value in the column (ties outlined together); highest is not necessarily better.':'');}
  draw();});
GS.renderer('matrix',(el,d,c)=>{const nums=[].concat(...d.cells).filter(v=>typeof v==='number');const mx=Math.max(1,...nums);
  if(d.concordant)H('div',{class:'mut',style:'margin-bottom:6px'},el,'Concordant (diagonal): '+d.concordant);
  heat(el,c,d.rows,d.cols,(i,j)=>d.cells[i][j],{domain:[0,mx],diag:d.diag,col_title:d.col_title,row_title:d.row_title,sep:' / ',fmt:d.numeric?(v=>v.toFixed(1)):null,aria:d.title});
  if(d.interpretation)H('div',{class:'note'},el,d.interpretation);if(d.caveat)H('div',{class:'note warn'},el,d.caveat);});

/* stacked proportions */
/* one stacked row: square segments split by a hairline, the share printed inside a segment wide enough to hold it */
function stackRow(svg,c,r,cats,x0,x1,y,bh,onclick,pointer){const tot=Object.values(r.parts).reduce((a,b)=>a+b,0)||1;let x=x0;S('rect',{x:x0,y:y,width:x1-x0,height:bh,style:'fill:var(--track)'},svg);
  cats.filter(k=>r.parts[k]).forEach(k=>{const w=(x1-x0)*r.parts[k]/tot;const rc=S('rect',{x:x,y:y,width:Math.max(0.5,w),height:bh,style:'fill:'+c.catColor(k)+';stroke:var(--panel);stroke-width:1'},svg);rc.setAttribute('tabindex','0');
    hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k]+' of '+r.total+' ('+(100*r.parts[k]/tot).toFixed(0)+'%)');
    if(onclick)rc.addEventListener('click',onclick);if(pointer)rc.style.cursor='pointer';
    if(w>=34&&bh>=14){const lt=['mixed','Unassigned','Unknown'].indexOf(k)>=0||/^Other/.test(k);S('text',{x:x+w/2,y:y+bh/2+3.5,'text-anchor':'middle',class:'seg',style:'fill:'+(lt?'var(--ink)':'#fff')},svg,Math.round(100*r.parts[k]/tot)+'%');}
    x+=w;});}
function stackBars(el,d,c){legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const W=640,lm=130,rm=60,rh=30,Ht=d.rows.length*rh+6;const svg=c.svg(el,W,Ht,d.title||'composition');
  d.rows.forEach((r,i)=>{const bh=20,y=i*rh+(rh-bh)/2;S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.length>18?r.group.slice(0,17)+'…':r.group);
    stackRow(svg,c,r,d.cats,lm,W-rm,y,bh,()=>GS.emit('drill',r.group),!!d.drill);
    S('text',{x:W-rm+8,y:y+bh/2+4,class:'mut'},svg,'n='+r.total);});}
function stackRings(el,d,c){legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const g=H('div',{class:'ringgrid'},el);
  d.rows.forEach(r=>{const cell=H(d.drill?'button':'div',d.drill?{class:'ringcell',type:'button','aria-label':'Open '+r.group}:{class:'ringcell'},g);const svg=c.svg(cell,112,112,'composition of '+r.group);svg.style.maxWidth='112px';
    ring(svg,c,56,56,50,r.parts,d.cats,{hole:0.58,label:'n='+r.total,fs:12,hoverSeg:true,title:r.group});H('div',{class:'ringlbl'},cell,r.group);if(d.drill)cell.onclick=()=>GS.emit('drill',r.group);});}
GS.renderer('stackpct',(el,d,c)=>{if(d.rows.length<2)return stackBars(el,d,c);const row=H('div',{class:'btnrow'},el),box=H('div',null,el);let cur='bars';
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.v===cur)));(cur==='bars'?stackBars:stackRings)(box,d,c);}
  [['bars','Stacked bars'],['rings','Rings']].forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','data-v':v,'aria-pressed':'false'},row,l);b.onclick=()=>{cur=v;draw();};});draw();});
GS.renderer('stackperiod',(el,d,c)=>{legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const n=d.periods.length,W=Math.max(640,n*34+90),Ht=310,lm=44,tm=22,bm=56;const svg=c.svg(el,W,Ht,d.title||'composition over time');
  const sc=linear(0,1,Ht-bm,tm);gridY(svg,sc,lm,W-10,4);axisY(svg,sc,lm,{format:v=>Math.round(v*100)+'%',ticks:[0,.25,.5,.75,1],cy:(Ht-bm+tm)/2});
  const bw=(W-lm-10)/n;const defs=S('defs',null,svg);const pt=S('pattern',{id:'hatch',width:6,height:6,patternUnits:'userSpaceOnUse',patternTransform:'rotate(45)'},defs);S('rect',{width:6,height:6,fill:'var(--panel)'},pt);S('line',{x1:0,y1:0,x2:0,y2:6,stroke:'var(--c-other)','stroke-width':2},pt);
  d.periods.forEach((p,i)=>{const x=lm+i*bw+2;if(p.hidden){const r=S('rect',{x:x,y:tm,width:bw-4,height:Ht-bm-tm,class:'hatch',style:'opacity:.7'},svg);r.setAttribute('tabindex','0');hover(r,()=>'<b>'+esc(p.label)+'</b><br>fewer than k genomes: not shown');}
    else{const tot=Object.values(p.parts).reduce((a,b)=>a+b,0);let y=Ht-bm;const bw4=Math.min(bw-4,46),xo=x+(bw-4-bw4)/2;d.cats.filter(k=>p.parts[k]).forEach(k=>{const h=(Ht-bm-tm)*p.parts[k]/tot;const r=S('rect',{x:xo,y:y-h,width:bw4,height:Math.max(0.5,h),style:'fill:'+c.catColor(k)+';stroke:var(--panel);stroke-width:1'},svg);r.setAttribute('tabindex','0');hover(r,()=>'<b>'+esc(p.label)+'</b><br>'+esc(k)+': '+p.parts[k]+' of '+p.total+' ('+Math.round(100*p.parts[k]/tot)+'%)');y-=h;});
      S('text',{x:x+(bw-4)/2,y:tm-7,'text-anchor':'middle',class:'mut',style:'font-size:9.5px'},svg,'n='+p.total);}
    if(n<=24||i%Math.ceil(n/18)===0)S('text',{x:x+(bw-4)/2,y:Ht-bm+14,'text-anchor':'end',transform:'rotate(-40 '+(x+(bw-4)/2)+' '+(Ht-bm+14)+')',class:'mut'},svg,p.label);});});

/* tiles (state tile map) */
/* ring (donut) of a composition {cat:n}; segments in category order, 'Other' last. Returns the group. */
function ringOrder(parts,cats){const ks=cats.filter(k=>parts[k]).concat(Object.keys(parts).filter(k=>!cats.includes(k)&&parts[k]));return ks;}
function ring(svg,c,cx,cy,r1,parts,cats,o){o=o||{};const r0=o.hole!=null?r1*o.hole:r1*0.56,g=S('g',null,svg),ks=ringOrder(parts,cats),tot=ks.reduce((a,k)=>a+parts[k],0);if(!tot)return g;let a0=-Math.PI/2;
  const pt=(r,a)=>(cx+r*Math.cos(a)).toFixed(2)+' '+(cy+r*Math.sin(a)).toFixed(2);
  ks.forEach(k=>{const f=parts[k]/tot,a1=a0+f*2*Math.PI;let dpath;if(f>=0.9999){dpath='M'+pt(r1,a0)+'A'+r1+' '+r1+' 0 1 1 '+pt(r1,a0+Math.PI)+'A'+r1+' '+r1+' 0 1 1 '+pt(r1,a0)+'M'+pt(r0,a0)+'A'+r0+' '+r0+' 0 1 0 '+pt(r0,a0+Math.PI)+'A'+r0+' '+r0+' 0 1 0 '+pt(r0,a0)+'Z';}
    else{const lg=f>0.5?1:0;dpath='M'+pt(r1,a0)+'A'+r1+' '+r1+' 0 '+lg+' 1 '+pt(r1,a1)+'L'+pt(r0,a1)+'A'+r0+' '+r0+' 0 '+lg+' 0 '+pt(r0,a0)+'Z';}
    const seg=S('path',{d:dpath,'fill-rule':'evenodd',class:'seg',style:'fill:'+c.catColor(k)+';stroke:var(--panel);stroke-width:'+(o.sw!=null?o.sw:1)},g);
    if(o.hoverSeg)hover(seg,()=>'<b>'+esc(o.title||'')+'</b><br>'+esc(k)+': '+parts[k]+' ('+(100*f).toFixed(1)+'%)');a0=a1;});
  if(o.label!=null)S('text',{x:cx,y:cy+4,'text-anchor':'middle',style:'font-weight:700;font-size:'+(o.fs||11)+'px;fill:var(--ink)'},g,String(o.label));return g;}

function drawTiles(el,d,c){legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})).concat([{color:'var(--c-mixed)',label:'no category above half'},{color:'var(--c-none)',label:'fewer than k (not shown)',stroke:1}]));
  const T=58,G=5,per=Math.max(...d.zones.map(z=>z.tiles.length)),cols=Math.min(per,8),W=Math.max(420,cols*(T+G)+130);let Y=6;const rowsN=d.zones.reduce((a,z)=>a+Math.ceil(z.tiles.length/cols),0);const Ht=rowsN*(T+G)+d.zones.length*6+12;const svg=c.svg(el,W,Ht,d.title||'tile map');
  d.zones.forEach(z=>{S('text',{x:0,y:Y+13,class:'lbl',style:'font-weight:700;font-size:11px'},svg,z.zone);const nr=Math.ceil(z.tiles.length/cols);
    z.tiles.forEach((t,i)=>{const x=122+(i%cols)*(T+G),y=Y+Math.floor(i/cols)*(T+G);const fill=t.state==='data'?c.catColor(t.dom):t.state==='pooled'?'var(--c-none)':'transparent';const g=S('g',null,svg);
      const r=S('rect',{x:x,y:y,width:T,height:T,rx:4,style:'fill:'+fill+';stroke:'+(t.state==='none'?'var(--line)':'var(--panel)')+';stroke-dasharray:'+(t.state==='none'?'3 3':'0')},g);g.setAttribute('tabindex','0');
      S('text',{x:x+T/2,y:y+T/2-1,'text-anchor':'middle',style:'font-weight:700;font-size:12px;fill:'+(t.state==='data'&&t.dom!=='mixed'?'#fff':'var(--ink)')},g,t.abbr);
      if(t.state==='data')S('text',{x:x+T/2,y:y+T/2+13,'text-anchor':'middle',style:'font-size:10.5px;fill:'+(t.dom!=='mixed'?'#fff':'var(--ink2)')},g,'n='+t.n);if(t.state==='pooled')S('text',{x:x+T/2,y:y+T/2+13,'text-anchor':'middle',style:'font-size:10.5px'},g,'<k');
      hover(g,()=>'<b>'+esc(t.name)+'</b>'+(t.state==='data'?'<br>'+t.n+' genomes<br>'+Object.entries(t.parts).map(([k,v])=>esc(k)+': '+v).join('<br>'):t.state==='pooled'?'<br>fewer than k genomes (pooled, not shown)':'<br>no genomes'));});
    Y+=nr*(T+G)+6;});}
function polygonSets(b){return b.type==='MultiPolygon'?b.coordinates:[b.coordinates];}
function boundaryRings(b){return polygonSets(b).flatMap(p=>p);}
function boundaryPoints(bs){return bs.flatMap(b=>boundaryRings(b).flatMap(r=>r));}
function polygonPath(b,X,Y){return boundaryRings(b).map(r=>'M'+r.map(p=>X(p[0]).toFixed(1)+' '+Y(p[1]).toFixed(1)).join('L')+'Z').join('');}
function drawGeoMap(el,d,c){
  const ts=[].concat(...d.zones.map(z=>z.tiles)),byState=new Map(ts.map(t=>[t.name.toLowerCase(),t])),bounds=d.boundaries||[];
  const legendItems=d.cats.map(k=>({color:c.catColor(k),label:k})).concat([{color:'var(--c-mixed)',label:'mixed category'},{color:'var(--c-none)',label:'fewer than k / not shown',stroke:1}]);legend(el,legendItems);
  const source=H('div',{class:'map-source'},el,d.boundary_source||'');
  const stage=H('div',{class:'map-stage'},el),mapHost=H('div',{class:'map-canvas'},stage),side=H('aside',{class:'map-detail',hidden:''},stage);
  let selected=null;
  function extent(bs){const ps=boundaryPoints(bs);if(!ps.length)return[2.69,14.68,4.27,13.89];return[Math.min(...ps.map(p=>p[0])),Math.max(...ps.map(p=>p[0])),Math.min(...ps.map(p=>p[1])),Math.max(...ps.map(p=>p[1]))];}
  function makeScale(bs){const e=extent(bs),pad=12,W=700,lat=Math.PI*((e[2]+e[3])/2)/180,cos=Math.max(.8,Math.cos(lat));const xr=(e[1]-e[0])*cos,yr=e[3]-e[2],k=Math.min((W-pad*2)/xr,540/yr),Ht=Math.max(250,Math.ceil(yr*k+pad*2));return{W,Ht,X:lon=>pad+((lon-e[0])*cos)*k,Y:lat=>pad+(e[3]-lat)*k};}
  function dominant(t){if(!t||t.state!=='data')return t&&t.state==='pooled'?'var(--c-none)':'var(--panel)';return t.dom==='mixed'?'var(--c-mixed)':c.catColor(t.dom);}
  function drawCountry(){mapHost.innerHTML='';side.hidden=true;const sc=makeScale(bounds);const svg=c.svg(mapHost,sc.W,sc.Ht,'Nigeria state boundaries and genomic surveillance by state');svg.style.maxWidth=sc.W+'px';
    bounds.forEach(b=>{const t=byState.get(b.name.toLowerCase()),g=S('g',{class:'map-state'},svg),p=S('path',{d:polygonPath(b,sc.X,sc.Y),'fill-rule':'evenodd',style:'fill:'+dominant(t)+';fill-opacity:'+(t&&t.state==='data'?'.13':'.5')+';stroke:var(--muted);stroke-width:.85;stroke-linejoin:round'},g);p.setAttribute('tabindex','0');p.setAttribute('role','button');p.setAttribute('aria-label','Open '+b.name+' state map');
      const html='<b>'+esc(b.name)+'</b><br>'+(t&&t.state==='data'?t.n+' genomes · click to inspect LGAs':t&&t.state==='pooled'?'fewer than k genomes (pooled) · click to inspect LGAs':'no state-level records · click to inspect LGAs');hover(p,html);g.style.cursor='pointer';g.onclick=()=>openState(b.name);g.onkeydown=e=>{if(e.target===p&&(e.key==='Enter'||e.key===' ')){e.preventDefault();openState(b.name);}};
      const pt=t&&t.lat!=null?[t.lon,t.lat]:null;if(!pt)return;const x=sc.X(pt[0]),y=sc.Y(pt[1]);
      if(t.state==='data'){const mx=Math.max(1,...ts.filter(v=>v.state==='data').map(v=>v.n||0)),r=7+14*Math.sqrt(t.n/mx);const rg=ring(g,c,x,y,r,t.parts,d.cats,{hole:.48,sw:1.4,label:t.n,fs:r>15?10:8});
        S('text',{x:x,y:y+r+10,'text-anchor':'middle',style:'font-size:9.5px;font-weight:700;fill:var(--ink);paint-order:stroke;stroke:var(--panel);stroke-width:3px'},g,b.name);
        hover(rg,()=>'<b>'+esc(b.name)+'</b><br>'+t.n+' genomes<br>'+ringOrder(t.parts,d.cats).map(k=>esc(k)+': '+t.parts[k]+' ('+(100*t.parts[k]/t.n).toFixed(0)+'%)').join('<br>'));}
      else if(t.state==='pooled'){S('circle',{cx:x,cy:y,r:7,style:'fill:var(--c-none);stroke:var(--panel);stroke-width:1.5'},g);S('text',{x:x,y:y+17,'text-anchor':'middle',style:'font-size:9px;fill:var(--ink2)'},g,'<k');}
      else S('text',{x:x,y:y+3,'text-anchor':'middle',style:'font-size:8px;fill:var(--muted);paint-order:stroke;stroke:var(--panel);stroke-width:2px'},g,t.abbr);
    });
    const off=ts.filter(t=>!Cstate(t.name)&&t.state!=='none');if(off.length)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},mapHost,'Not matched to a mapped state: '+off.map(t=>t.name+(t.n?' ('+t.n+')':'')).join(', '));
  }
  function Cstate(n){return bounds.some(b=>b.name.toLowerCase()===String(n||'').toLowerCase());}
  function openState(state){selected=state;drawState();}
  function drawState(){const features=(d.lga_boundaries||[]).filter(b=>b.state.toLowerCase()===selected.toLowerCase()),stateBoundary=bounds.find(b=>b.name.toLowerCase()===selected.toLowerCase());if(!features.length)return;mapHost.innerHTML='';side.hidden=false;side.innerHTML='';
    const bar=H('div',{class:'map-detail-hd'},side);const back=H('button',{class:'btn',type:'button'},bar,'← Nigeria map');back.onclick=()=>{selected=null;drawCountry();};H('h3',null,bar,selected+' · local government areas');
    const counts=(d.lga_data&&d.lga_data[selected])||[],byLga=new Map(counts.map(r=>[String(r.group).toLowerCase().replace(/[^a-z0-9]/g,''),r]));
    const shown=features.filter(f=>byLga.has(f.name.toLowerCase().replace(/[^a-z0-9]/g,''))).length;
    H('p',{class:'map-detail-note'},side,(d.lga_enabled?shown+' of '+features.length+' LGA boundaries have separately reportable counts. Small groups are pooled and left uncoloured.':'LGA boundaries are shown for context. LGA counts are off for this dashboard; generate with geographic detail set to LGA to show values.')+(stateBoundary?' The bold outline marks the selected state.':''));
    const mapFeatures=stateBoundary?features.concat([stateBoundary]):features,sc=makeScale(mapFeatures),svg=c.svg(mapHost,sc.W,sc.Ht,selected+' state and local government area boundaries');svg.style.maxWidth=sc.W+'px';
    features.forEach(b=>{const key=b.name.toLowerCase().replace(/[^a-z0-9]/g,''),r=byLga.get(key),g=S('g',{class:'map-lga'},svg),p=S('path',{d:polygonPath(b,sc.X,sc.Y),'fill-rule':'evenodd',style:'fill:'+(r&&r.parts?c.catColor(Object.keys(r.parts).sort((a,b)=>r.parts[b]-r.parts[a])[0]):'var(--c-none)')+';fill-opacity:'+(r?'.48':'.2')+';stroke:var(--muted);stroke-width:.75;stroke-linejoin:round;vector-effect:non-scaling-stroke'},g);p.setAttribute('tabindex','0');p.setAttribute('aria-label',b.name+(r?', '+r.total+' genomes':', values not shown'));
      hover(p,r?'<b>'+esc(b.name)+'</b><br>'+r.total+' genomes<br>'+Object.entries(r.parts).map(([k,v])=>esc(k)+': '+v).join('<br>'):'<b>'+esc(b.name)+'</b><br>fewer than k, pooled, or no reportable records');
      if(r||features.length<=25){const mid=boundaryPoints([b]);const cx=mid.reduce((a,p)=>a+p[0],0)/mid.length,cy=mid.reduce((a,p)=>a+p[1],0)/mid.length;if(polygonPath(b,sc.X,sc.Y).length&&mid.length){const px=sc.X(cx),py=sc.Y(cy);S('text',{x:px,y:py,'text-anchor':'middle',style:'font-size:9px;font-weight:700;fill:var(--ink);paint-order:stroke;stroke:var(--panel);stroke-width:2.5px'},g,b.name);}}
    });if(stateBoundary)S('path',{d:polygonPath(stateBoundary,sc.X,sc.Y),'fill-rule':'evenodd',style:'fill:none;stroke:var(--accent);stroke-width:2.4;stroke-linejoin:round;vector-effect:non-scaling-stroke;pointer-events:none'},svg);
  }
  drawCountry();
}
GS.renderer('tiles',(el,d,c)=>{if(!d.boundaries||!d.boundaries.length)return drawTiles(el,d,c);const row=H('div',{class:'btnrow'},el),box=H('div',null,el);let cur='map';
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.v===cur)));(cur==='map'?drawGeoMap:drawTiles)(box,d,c);}
  [['map','State map · click a state to drill down'],['tiles','Tiles by zone']].forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','data-v':v,'aria-pressed':'false'},row,l);b.onclick=()=>{cur=v;draw();};});draw();});
GS.renderer('drill',(el,d,c)=>{const states=Object.keys(d.states);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=GS.state.drill&&d.states[GS.state.drill]?GS.state.drill:states[0];
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));legend(box,d.cats.map(k=>({color:c.catColor(k),label:k})));const rows=d.states[cur];const W=620,lm=120,rh=28;const svg=c.svg(box,W,rows.length*rh+6,'composition in '+cur);
    rows.forEach((r,i)=>{const bh=18,y=i*rh+(rh-bh)/2;S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.slice(0,18));stackRow(svg,c,r,d.cats,lm,W-50,y,bh);S('text',{x:W-42,y:y+bh/2+4,class:'mut'},svg,'n='+r.total);});}
  states.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;GS.emit('drill',s);draw();};});draw();GS.on('drill',s=>{if(d.states[s]&&s!==cur){cur=s;draw();}});});

/* explorer: setup table -> overview (stacked bars, rings or table) -> click a group -> ring + split by a third dimension. Data are pooled in Python. */
GS.renderer('explore',(el,d,c)=>{const st=Object.assign({view:'bars',val:'pct',sort:'size',open:null},d.start);const lab=id=>(d.dims.find(x=>x.id===id)||{}).label||id;
  const colOf=dim=>v=>{if(dim==='cat')return c.catColor(v);if(v==='Unknown'||v==='Unassigned')return 'var(--c-none)';if(/^Other/.test(v))return 'var(--c-other)';const i=(d.order[dim]||[]).indexOf(v);return i>=0&&i<7?'var(--c'+(i+1)+')':'var(--c-other)';};
  const keysOf=(rows,dim)=>{const seen=new Set();rows.forEach(r=>Object.keys(r.parts).forEach(k=>seen.add(k)));const o=(d.order[dim]||[]).filter(k=>seen.has(k));return o.concat([...seen].filter(k=>!o.includes(k)).sort());};
  const layout=H('div',{class:'explore-layout'},el),setup=H('details',{class:'setup',open:''},layout);H('summary',null,setup,'Setup');const tb=H('table',{class:'setup-t'},setup),tbody=H('tbody',null,tb);
  const visual=H('div',{class:'explore-visual'},layout),crumb=H('div',{class:'crumb'},visual),box=H('div',null,visual);
  function selRow(name,key,opts){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,name);const td=H('td',null,tr);const sel=H('select',{'aria-label':name},td);opts().forEach(([v,l])=>{const o=H('option',{value:v==null?'':v},sel,l);if((st[key]||'')===(v||''))o.selected=true;});sel.onchange=()=>{st[key]=sel.value||null;if(key!=='split')st.open=null;fix();draw();};return sel;}
  function segRow(name,key,opts){const tr=H('tr',null,tbody);H('th',{scope:'row'},tr,name);const td=H('td',null,tr);const g=H('div',{class:'tools seg-in',role:'group','aria-label':name},td);
    opts.forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','aria-pressed':String(st[key]===v)},g,l);b.onclick=()=>{st[key]=v;[...g.children].forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();};});}
  const dimOpts=()=>d.dims.map(x=>[x.id,x.label]);
  function fix(){if(st.color===st.group)st.color=d.dims.find(x=>x.id!==st.group).id;if(st.split===st.group||st.split===st.color)st.split=(d.dims.find(x=>x.id!==st.group&&x.id!==st.color)||{}).id||null;}
  selRow('Group by','group',dimOpts);selRow('Colour by','color',dimOpts);if(d.dims.length>2)selRow('Open a group, split by','split',dimOpts);
  segRow('Show as','view',[['bars','Stacked bars'],['rings','Rings'],['table','Table']]);segRow('Values','val',[['pct','Percent'],['n','Count']]);segRow('Sort','sort',[['size','Largest first'],['name','Name']]);
  function sorted(rows,dim){const r=rows.slice();if(st.sort==='name'){const o=d.order[dim]||[];r.sort((a,b)=>(a.pooled-b.pooled)||((o.indexOf(a.group)+1||999)-(o.indexOf(b.group)+1||999))||String(a.group).localeCompare(b.group));}else r.sort((a,b)=>(a.pooled-b.pooled)||(b.total-a.total));return r;}
  function bars(host,rows,cdim,click){const keys=keysOf(rows,cdim),col=colOf(cdim);legend(host,keys.map(k=>({color:col(k),label:k})));const W=680,lm=150,rm=64,rh=30,bh=20,Ht=rows.length*rh+8;const svg=c.svg(host,W,Ht,'composition');const mx=Math.max(...rows.map(r=>r.total));
    rows.forEach((r,i)=>{const y=i*rh+(rh-bh)/2,len=(W-lm-rm)*(st.val==='n'?r.total/mx:1);const g=S('g',null,svg);if(click&&!r.pooled){g.style.cursor='pointer';g.setAttribute('tabindex','0');g.setAttribute('role','button');g.onclick=()=>click(r);g.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();click(r);}};}
      S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl',style:click&&!r.pooled?'text-decoration:underline;text-decoration-color:var(--line)':''},g,String(r.group).slice(0,22));S('rect',{x:lm,y:y,width:W-lm-rm,height:bh,style:'fill:var(--track)'},g);
      let x=lm;keys.filter(k=>r.parts[k]).forEach(k=>{const w=len*r.parts[k]/r.total,rc=S('rect',{x:x,y:y,width:Math.max(.5,w),height:bh,class:'seg',style:'fill:'+col(k)+';stroke:var(--panel);stroke-width:1'},g);
        hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k]+' of '+r.total+' ('+(100*r.parts[k]/r.total).toFixed(1)+'%)'+(click&&!r.pooled?'<br><i>click to open</i>':''));
        const txt=st.val==='n'?String(r.parts[k]):Math.round(100*r.parts[k]/r.total)+'%';if(w>=30)S('text',{x:x+w/2,y:y+bh/2+4,'text-anchor':'middle',style:'font-size:10.5px;font-weight:700;pointer-events:none;fill:'+(/^(Other|Unknown|Unassigned)/.test(k)?'var(--ink)':'#fff')},g,txt);x+=w;});
      S('text',{x:lm+len+6,y:y+bh/2+4,class:'mut'},g,'n='+r.total);});}
  function rings(host,rows,cdim,click){const keys=keysOf(rows,cdim),col=colOf(cdim);legend(host,keys.map(k=>({color:col(k),label:k})));const g=H('div',{class:'ringgrid'},host);
    rows.forEach(r=>{const btn=click&&!r.pooled,cell=H(btn?'button':'div',btn?{class:'ringcell',type:'button','aria-label':'Open '+r.group}:{class:'ringcell'},g);const svg=c.svg(cell,120,120,'composition of '+r.group);svg.style.maxWidth='120px';
      const cc={catColor:col};ring(svg,cc,60,60,54,r.parts,keys,{hole:0.58,label:st.val==='n'?r.total:'n='+r.total,fs:13,hoverSeg:true,title:r.group});H('div',{class:'ringlbl'},cell,r.group);if(click&&!r.pooled)cell.onclick=()=>click(r);});}
  function tab(host,rows,cdim){const keys=keysOf(rows,cdim);table(host,{columns:[lab(st.group),'Genomes'].concat(keys),rows:rows.map(r=>[r.group,r.total].concat(keys.map(k=>r.parts[k]?(st.val==='n'?r.parts[k]:(100*r.parts[k]/r.total).toFixed(1)+'%'):'')))},{});}
  function view(host,rows,cdim,click){(st.view==='rings'?rings:st.view==='table'?tab:bars)(host,rows,cdim,click);}
  function draw(){box.innerHTML='';crumb.innerHTML='';const all=H('button',Object.assign({class:'crumb-b',type:'button'},st.open?{}:{'aria-current':'true'}),crumb,'All genomes · by '+lab(st.group).toLowerCase());all.onclick=()=>{st.open=null;draw();};
    const rows=sorted(d.pairs[st.group+'|'+st.color]||[],st.group);
    if(!st.open){if(!rows.length){H('div',{class:'empty'},box,'Nothing to show for this choice.');return;}view(box,rows,st.color,r=>{st.open=r.group;draw();});H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},box,'Click a group to open it.');return;}
    H('span',{class:'crumb-sep','aria-hidden':'true'},crumb,'›');H('span',{class:'crumb-cur'},crumb,st.open);const r=rows.find(x=>x.group===st.open);if(!r){st.open=null;return draw();}
    const grid=H('div',{class:'drillgrid'},box),left=H('div',{class:'drill-l'},grid),right=H('div',{class:'drill-r'},grid);const keys=keysOf([r],st.color),col=colOf(st.color);
    H('div',{class:'sub-h'},left,st.open+' · '+r.total+' genomes');const svg=c.svg(left,220,220,'composition of '+st.open);svg.style.maxWidth='220px';ring(svg,{catColor:col},110,110,100,r.parts,keys,{hole:0.6,label:r.total,fs:20,hoverSeg:true,title:st.open});
    table(left,{columns:[lab(st.color),'Genomes','Share (%)'],rows:keys.map(k=>[k,r.parts[k],Number((100*r.parts[k]/r.total).toFixed(1))])},{bars:[2]});
    if(st.split){const inn=sorted(d.inner[st.group+'='+st.open+'|'+st.split+'|'+st.color]||[],st.split);H('div',{class:'sub-h'},right,st.open+': '+lab(st.color).toLowerCase()+' by '+lab(st.split).toLowerCase());
      if(inn.length)view(right,inn,st.color,null);else H('div',{class:'empty'},right,'Too few genomes in this group to split it without showing counts below k.');}}
  fix();draw();});

/* shared: vertical grid + ticks for a horizontal value axis */
function gridX(svg,x,y1,y2,n){const g=S('g',{class:'grid'},svg);(x.ticks(n||4)).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:y1,y2:y2},g));}
/* shared: dot-and-whisker. rows [{label,value,lo,hi,n}]; o: unit, ref, invert (smaller value to the right), fmt */
function dotwhisker(el,c,rows,o){o=o||{};if(!rows.length)return H('div',{class:'empty'},el,o.empty||'Nothing to show.');
  const f=o.fmt||(v=>Math.abs(v)>=100?v.toFixed(0):v.toFixed(1));
  const W=660,lm=Math.min(250,Math.max(140,...rows.map(r=>String(r.label).length*6.4+18))),rm=80,rh=28,Ht=rows.length*rh+46;
  let lo=Math.min(...rows.map(r=>r.lo!=null?r.lo:r.value)),hi=Math.max(...rows.map(r=>r.hi!=null?r.hi:r.value));
  if(o.ref!=null){lo=Math.min(lo,o.ref);hi=Math.max(hi,o.ref);}
  const pad=((hi-lo)||Math.abs(hi)||1)*0.12;lo-=pad;hi+=pad;
  const x=o.invert?linear(hi,lo,lm,W-rm):linear(lo,hi,lm,W-rm);
  const svg=c.svg(el,W,Ht,o.aria||'estimates with intervals');gridX(svg,x,4,Ht-30,4);
  x.ticks(4).forEach(v=>S('text',{x:x(v),y:Ht-16,'text-anchor':'middle',class:'mut'},svg,f(v)));
  if(o.ref!=null){S('line',{x1:x(o.ref),x2:x(o.ref),y1:4,y2:Ht-30,style:'stroke:var(--muted);stroke-dasharray:4 3'},svg);}
  rows.forEach((r,i)=>{const y=i*rh+20,g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('text',{x:lm-10,y:y+4,'text-anchor':'end',class:'lbl'},g,String(r.label).slice(0,36));
    if(r.lo!=null&&r.hi!=null){S('line',{x1:x(r.lo),x2:x(r.hi),y1:y,y2:y,style:'stroke:var(--bar);stroke-width:2'},g);
      [r.lo,r.hi].forEach(v=>S('line',{x1:x(v),x2:x(v),y1:y-4,y2:y+4,style:'stroke:var(--bar);stroke-width:2'},g));}
    S('circle',{cx:x(r.value),cy:y,r:4.5,style:'fill:var(--accent);stroke:var(--panel);stroke-width:1.2'},g);
    if(r.n!=null)S('text',{x:W-rm+8,y:y+4,class:'mut'},g,'n='+fmt.n(r.n));
    hover(g,()=>'<b>'+esc(String(r.label))+'</b><br>'+f(r.value)+(o.unit?' '+esc(o.unit):'')+(r.lo!=null?'<br>95% interval '+f(r.lo)+' to '+f(r.hi):'')+(r.n!=null?'<br>n = '+fmt.n(r.n):''));});
  if(o.unit)S('text',{x:(lm+W-rm)/2,y:Ht-2,'text-anchor':'middle',class:'mut'},svg,o.unit+(o.invert?' (lower to the right)':''));return svg;}
GS.renderer('dotwhisker',(el,d,c)=>{dotwhisker(el,c,d.rows||[],{unit:d.unit,ref:d.ref,invert:d.invert,aria:d.title,empty:d.empty_text});
  if(d.ref!=null)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,'Dashed line: '+fmt.n(d.ref)+(d.unit?' '+d.unit:'')+' overall.');});

/* shared: funnel. steps [{label,n,note}] - each bar is a share of the first step, with the drop named */
function funnel(el,c,steps,o){o=o||{};if(!steps.length)return H('div',{class:'empty'},el,'Nothing to show.');
  const W=660,lm=Math.min(260,Math.max(150,...steps.map(s=>String(s.label).length*6.4+18))),rm=100,rh=34,Ht=steps.length*rh+10,top=steps[0].n||0;
  const svg=c.svg(el,W,Ht,o.aria||'funnel');
  steps.forEach((st,i)=>{const y=i*rh+4,bh=24,w=top?(W-lm-rm)*Math.max(0,Math.min(1,(st.n||0)/top)):0;const g=S('g',null,svg);g.setAttribute('tabindex','0');
    S('text',{x:lm-10,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},g,String(st.label).slice(0,40));
    S('rect',{x:lm,y:y,width:W-lm-rm,height:bh,style:'fill:var(--track)'},g);
    S('rect',{x:lm,y:y,width:Math.max(1,w),height:bh,style:'fill:'+(st.color||'var(--bar)')},g);
    if(w>42)S('text',{x:lm+7,y:y+bh/2+4,style:'font-size:11px;font-weight:700;fill:#fff'},g,fmt.n(st.n||0));
    S('text',{x:W-rm+8,y:y+bh/2+4,class:'mut'},g,(w>42?'':fmt.n(st.n||0)+'  ')+(top?(100*(st.n||0)/top).toFixed(0)+'%':''));
    const lost=i?(steps[i-1].n||0)-(st.n||0):0;
    hover(g,()=>'<b>'+esc(String(st.label))+'</b><br>'+fmt.n(st.n||0)+' of '+fmt.n(top)+(i?'<br>lost at this step: '+fmt.n(lost):'')+(st.note?'<br>'+esc(st.note):''));});
  return svg;}
GS.renderer('funnel',(el,d,c)=>{funnel(el,c,d.steps||[],{aria:d.title});
  if(d.reasons&&d.reasons.length)H('div',{class:'mut',style:'font-size:11.5px;margin-top:6px'},el,'Where records are lost: '+d.reasons.map(r=>esc(r.label)+' ('+fmt.n(r.n)+')').join(' · '));});

/* Ct agreement: the statistics as cards, then the limits-of-agreement strip */
GS.renderer('ctsummary',(el,d,c)=>{const st=d.stats||{},num=v=>v==null?null:Number(v);
  const cards=H('div',{class:'cards'},el);
  const card=(l,v,i)=>{const b=H('div',{class:'card'},cards);H('div',{class:'l'},b,l);H('div',{class:'v'},b,v);if(i)H('div',{class:'i'},b,i);};
  card('Paired samples',fmt.n(st.n||0),'both targets measured');
  card('Mean difference',(st.mean_diff>=0?'+':'')+num(st.mean_diff).toFixed(2),'L minus GPC, in cycles');
  card('95% limits of agreement',num(st.loa_low).toFixed(2)+' to '+num(st.loa_high).toFixed(2),'where most differences fall');
  if(st.rho!=null)card('Spearman rho',num(st.rho).toFixed(3),st.rho_ci?'95% CI '+st.rho_ci.map(v=>num(v).toFixed(2)).join(' to '):'agreement in ranking');
  if(st.slope!=null)card('Deming slope',num(st.slope).toFixed(3),'1.00 = the same scale');
  const W=660,Ht=112,lm=24,rm=24,svg=c.svg(el,W,Ht,'limits of agreement');
  const span=Math.max(Math.abs(st.loa_low||0),Math.abs(st.loa_high||0),Math.abs(st.mean_diff||0),0.5)*1.3;
  const x=linear(-span,span,lm,W-rm);gridX(svg,x,26,70,4);
  x.ticks(4).forEach(v=>S('text',{x:x(v),y:84,'text-anchor':'middle',class:'mut'},svg,v.toFixed(1)));
  S('rect',{x:x(st.loa_low),y:34,width:Math.max(1,x(st.loa_high)-x(st.loa_low)),height:26,style:'fill:var(--track)'},svg);
  S('line',{x1:x(0),x2:x(0),y1:26,y2:70,style:'stroke:var(--muted);stroke-dasharray:4 3'},svg);
  [st.loa_low,st.loa_high].forEach(v=>S('line',{x1:x(v),x2:x(v),y1:32,y2:62,style:'stroke:var(--bar);stroke-width:2'},svg));
  S('line',{x1:x(st.mean_diff),x2:x(st.mean_diff),y1:28,y2:66,style:'stroke:var(--accent);stroke-width:2.5'},svg);
  S('text',{x:x(st.mean_diff),y:22,'text-anchor':'middle',class:'val'},svg,'mean '+(st.mean_diff>=0?'+':'')+num(st.mean_diff).toFixed(2));
  S('text',{x:(lm+W-rm)/2,y:Ht-6,'text-anchor':'middle',class:'mut'},svg,'difference in cycles (L minus GPC); 0 = the two targets agree');});

/* pipeline performance: run totals as cards, then the slowest processes */
GS.renderer('pipeperf',(el,d,c)=>{const s=d.summary||{};const cards=H('div',{class:'cards pipeperf-cards'},el);
  const card=(l,v,i,cls)=>{const b=H('div',{class:'card'+(cls?' '+cls:'')},cards);H('div',{class:'l'},b,l);H('div',{class:'v'},b,v);if(i)H('div',{class:'i'},b,i);};
  card('Tasks',fmt.n(s.tasks||0),'recorded in the trace');
  card('Completed',fmt.n(s.completed||0),s.cached?fmt.n(s.cached)+' cached':'');
  card('Failed',fmt.n(s.failed||0),s.other?fmt.n(s.other)+' other':'',s.failed?'pipeperf-fail':'');
  if(s.task_hours!=null)card('Summed task time',Number(s.task_hours).toFixed(2)+' h','parallel work, not wall clock');
  if(s.retry_recorded)card('Retries',fmt.n(s.retries||0),'attempts beyond the first');
  const t=d.table||{},rows=t.rows||[];if(!rows.length)return;
  const cols=t.columns||[],iD=cols.indexOf('P90 duration (s)'),iN=cols.indexOf('Tasks');
  const top=rows.filter(r=>typeof r[iD]==='number').sort((a,b)=>b[iD]-a[iD]).slice(0,12);
  if(top.length){H('div',{class:'mut',style:'font-size:11.5px;margin:8px 0 2px'},el,'Slowest processes by 90th-percentile task duration');
    dotwhisker(el,c,top.map(r=>({label:r[0],value:r[iD],n:r[iN]})),{unit:'seconds per task',aria:'slowest processes',fmt:v=>v>=100?v.toFixed(0):v.toFixed(1)});}});

/* selected / skipped analysis stages */
GS.renderer('plan',(el,d,c)=>{const sum=d.summary||{},order=['Selected / completed','Selected','Auto-added','Skipped','Switched off','Unavailable'];
  const cls={'Selected / completed':'plan-run','Selected':'plan-run','Auto-added':'plan-auto','Skipped':'plan-skipped','Switched off':'plan-off','Unavailable':'plan-unavailable'};
  const keys=order.filter(k=>sum[k]).concat(Object.keys(sum).filter(k=>!order.includes(k)));
  const total=keys.reduce((a,k)=>a+sum[k],0);
  if(total){const box=H('div',{class:'workflow-plan'},el);H('h3',null,box,'Stages in this run');
    const bar=H('div',{class:'workflow-plan-bar'},box);
    keys.forEach(k=>{const i=H('i',{class:cls[k]||'plan-unavailable',style:'width:'+(100*sum[k]/total).toFixed(1)+'%'},bar);i.title=k+': '+sum[k];});
    const key=H('div',{class:'workflow-plan-key'},box);
    keys.forEach(k=>{const sp=H('span',null,key);H('i',{class:cls[k]||'plan-unavailable'},sp);H('span',null,sp,k+' ('+sum[k]+')');});}
  table(el,d.table,{});});

/* categorical table with optional inline bars */
GS.renderer('table',(el,d,c)=>{if(!d.table.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');table(el,d.table,{bars:d.bars,barMax:d.bar_max});});

/* line + band plots (rarefaction, profile) */
function lineBand(el,c,o){const W=o.W||(c.wide>=12?980:640),Ht=o.h||280,lm=48,rm=14,tm=12,bm=40;const svg=c.svg(el,W,Ht,o.aria||'line chart');const xs=o.x;const x=linear(Math.min(...xs),Math.max(...xs),lm,W-rm);const ys=[].concat(...o.series.map(s=>(s.hi||s.y)));const y=linear(o.ymin!=null?o.ymin:0,o.ymax!=null?o.ymax:Math.max(...ys)*1.08,Ht-bm,tm);
  gridY(svg,y,lm,W-rm,5);axisY(svg,y,lm,{label:o.ylabel,cy:(Ht-bm+tm)/2,format:o.yfmt});axisX(svg,x,Ht-bm,{x2:W-rm,label:o.xlabel,cx:(lm+W-rm)/2,format:o.xfmt});
  o.series.forEach(s=>{if(s.lo){const up=xs.map((v,i)=>x(v)+','+y(s.hi[i])),dn=xs.map((v,i)=>x(v)+','+y(s.lo[i])).reverse();S('polygon',{points:up.concat(dn).join(' '),style:'fill:'+s.color+';opacity:.14'},svg);}
    const pl=S('polyline',{points:xs.map((v,i)=>x(v)+','+y(s.y[i])).join(' '),fill:'none',style:'stroke:'+s.color,'stroke-width':2.2,'stroke-linejoin':'round','stroke-linecap':'round'},svg);const li=xs.length-1;S('circle',{cx:x(xs[li]),cy:y(s.y[li]),r:3.5,style:'fill:'+s.color+';stroke:var(--panel);stroke-width:1.5'},svg);});
  const ov=S('rect',{x:lm,y:tm,width:W-lm-rm,height:Ht-bm-tm,fill:'transparent'},svg);ov.addEventListener('mousemove',e=>{const r=svg.getBoundingClientRect();const px=(e.clientX-r.left)/r.width*W;let bi=0,bd=1e9;xs.forEach((v,i)=>{const dd=Math.abs(x(v)-px);if(dd<bd){bd=dd;bi=i;}});tip.show(e,'<b>'+(o.xname||'x')+' '+fmt.n(xs[bi])+'</b><br>'+o.series.map(s=>esc(s.label)+': '+fmt.n(s.y[bi])+(s.lo?' ('+fmt.n(s.lo[bi])+' to '+fmt.n(s.hi[bi])+')':'')).join('<br>'));});ov.addEventListener('mouseleave',tip.hide);
  legend(el,o.series.map(s=>({color:s.color,label:s.label})));return svg;}
GS.renderer('rarefaction',(el,d,c)=>{const r=d.data,ser=[{label:d.cat_name.split(' (')[0]+' categories',color:'var(--c1)',y:r.lin.mid,lo:r.lin.lo,hi:r.lin.hi}];if(r.hap)ser.push({label:'Distinct sequences ('+r.hap.segment+')',color:'var(--c2)',y:r.hap.mid,lo:r.hap.lo,hi:r.hap.hi});
  lineBand(el,c,{x:r.x,series:ser,xlabel:'genomes sampled (random order)',ylabel:'distinct types',xname:'Genomes',aria:'rarefaction curves'});});
GS.renderer('profile',(el,d,c)=>{const segs=Object.keys(d.segments);let cur=segs[0];const row=H('div',{class:'btnrow seg-switch','aria-label':'Genome segment'},el),box=H('div',null,el);
  if(segs.length>1)segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-seg':s,'aria-pressed':'false'},row,s+' segment');b.onclick=()=>{cur=s;draw();};});else row.remove();
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.seg===cur)));const p=d.segments[cur];
    const summary=H('div',{class:'profile-meta'},box);H('b',null,summary,cur+' segment');summary.appendChild(document.createTextNode(' · '+fmt.n(p.n)+' consensus genomes · median with middle 50% range'));
    const W=c.wide>=12?980:680,Ht=330,lm=62,rm=20,tm=18,bm=54;const svg=c.svg(box,W,Ht,'called consensus positions along the '+cur+' segment');const x=linear(0,100,lm,W-rm),y=linear(0,1,Ht-bm,tm);
    const gg=S('g',{class:'grid'},svg);[0,.25,.5,.75,1].forEach(v=>{S('line',{x1:lm,x2:W-rm,y1:y(v),y2:y(v)},gg);S('text',{x:lm-9,y:y(v)+4,'text-anchor':'end',class:'mut'},svg,Math.round(v*100)+'%');});
    const band=p.hi.map((v,i)=>x((i+.5)*100/p.mid.length)+','+y(v)).concat(p.lo.map((v,i)=>x((p.lo.length-i-.5)*100/p.mid.length)+','+y(p.lo[p.lo.length-i-1])));
    S('polygon',{points:band.join(' '),style:'fill:var(--c1);opacity:.18'},svg);
    const threshold=d.pass_frac==null?null:Number(d.pass_frac);if(threshold!=null){S('line',{x1:lm,x2:W-rm,y1:y(threshold),y2:y(threshold),style:'stroke:var(--warn);stroke-width:1.5;stroke-dasharray:5 4'},svg);}
    S('polyline',{points:p.mid.map((v,i)=>x((i+.5)*100/p.mid.length)+','+y(v)).join(' '),fill:'none',style:'stroke:var(--c1);stroke-width:2.6;stroke-linejoin:round;stroke-linecap:round'},svg);
    p.mid.forEach((v,i)=>{const x0=x(i*100/p.mid.length),x1=x((i+1)*100/p.mid.length);const hit=S('rect',{x:x0,y:tm,width:Math.max(1,x1-x0),height:Ht-bm-tm,fill:'transparent'},svg);hit.setAttribute('tabindex','0');hit.setAttribute('aria-label',cur+' segment, positions '+Math.round(i*100/p.mid.length)+' to '+Math.round((i+1)*100/p.mid.length)+' percent, median '+Math.round(v*100)+' percent called');
      hover(hit,()=>'<b>'+esc(cur)+' segment · bin '+(i+1)+' of '+p.mid.length+'</b><br>Position: '+Math.round(i*100/p.mid.length)+'–'+Math.round((i+1)*100/p.mid.length)+'% of segment length<br>Median called: '+fmt.pct(v)+'<br>Middle 50%: '+fmt.pct(p.lo[i])+'–'+fmt.pct(p.hi[i]));});
    [0,25,50,75,100].forEach(v=>{S('line',{x1:x(v),x2:x(v),y1:Ht-bm,y2:Ht-bm+4,style:'stroke:var(--line)'},svg);S('text',{x:x(v),y:Ht-bm+17,'text-anchor':'middle',class:'mut'},svg,v+'%');});
    S('text',{x:(lm+W-rm)/2,y:Ht-8,'text-anchor':'middle',class:'mut'},svg,'relative position along segment (5′ to 3′)');
    const lg=H('div',{class:'legend'},box);[["var(--c1)",'Median called positions'],['var(--c1)','Middle 50% of genomes'],['var(--warn)','Profile completeness threshold']].forEach((it,i)=>{if(i===2&&threshold==null)return;const sp=H('span',null,lg);H('i',{class:i===2?'lg-line':'lg-band',style:'--legend-color:'+it[0]},sp);sp.appendChild(document.createTextNode(it[1]));});
  }
  draw();});

/* histogram per segment */
GS.renderer('hist',(el,d,c)=>{const segs=Object.keys(d.data);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=segs[0];const cols={};segs.forEach((s,i)=>cols[s]='var(--c'+(i%3+1)+')');
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));const h=d.data[cur],st=d.stats[cur];const W=640,Ht=270,lm=48,rm=14,tm=12,bm=40;const svg=c.svg(box,W,Ht,'distribution of pairwise distance, '+cur);
    const x=linear(h.edges[0],h.edges[h.edges.length-1],lm,W-rm),y=linear(0,Math.max(...h.counts)*1.08,Ht-bm,tm);gridY(svg,y,lm,W-rm,4);axisY(svg,y,lm,{label:'pairs',cy:(Ht-bm+tm)/2});axisX(svg,x,Ht-bm,{x2:W-rm,label:'p-distance (differences per site compared)',cx:(lm+W-rm)/2,format:v=>v.toFixed(3)});
    h.counts.forEach((n,i)=>{const r=S('rect',{x:x(h.edges[i])+0.5,y:y(n),width:Math.max(1,x(h.edges[i+1])-x(h.edges[i])-1),height:Ht-bm-y(n),style:'fill:'+cols[cur]},svg);hover(r,()=>'<b>'+h.edges[i].toFixed(4)+' to '+h.edges[i+1].toFixed(4)+'</b><br>'+fmt.n(n)+' pairs');});
    H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,cur+': '+fmt.n(st.n_genomes)+' genomes, '+fmt.n(st.pairs)+' pairs · median '+st.median+' · 95th percentile '+st.p95+' · maximum '+st.max);}
  segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;draw();};});draw();});

/* forest: estimate with interval */
GS.renderer('forest',(el,d,c)=>{const rows=d.rows,W=640,lm=150,rm=30,rh=30,Ht=rows.length*rh+44;const svg=c.svg(el,W,Ht,'growth rate by category');const lo=Math.min(0,...rows.map(r=>r.lo)),hi=Math.max(0,...rows.map(r=>r.hi));const x=linear(lo*1.1,hi*1.1,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(6).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));S('line',{x1:x(0),x2:x(0),y1:0,y2:rows.length*rh,stroke:'var(--ink)','stroke-width':1.2},svg);
  rows.forEach((r,i)=>{const y=i*rh+rh/2;S('text',{x:lm-8,y:y+4,'text-anchor':'end',class:'lbl'},svg,r.label+'  (n='+r.n+')');S('line',{x1:x(r.lo),x2:x(r.hi),y1:y,y2:y,style:'stroke:'+c.catColor(r.label),'stroke-width':2.5},svg);
    const dot=S('circle',{cx:x(r.slope),cy:y,r:5.5,style:'fill:'+c.catColor(r.label)+';stroke:var(--panel);stroke-width:2'},svg);dot.setAttribute('tabindex','0');hover(dot,()=>'<b>'+esc(r.label)+'</b><br>slope '+r.slope+' (95% '+r.lo+' to '+r.hi+')<br>'+(r.lo>0?'share rising':r.hi<0?'share falling':'interval includes 0')+'<br>n = '+r.n);});
  axisX(svg,x,rows.length*rh+4,{x2:W-rm,label:d.unit,cx:(lm+W-rm)/2});});

/* scatter */
function scatter(el,c,pts,o){const W=o.W||(c.wide>=12?980:640),Ht=o.h||300,lm=52,rm=16,tm=12,bm=42;const svg=c.svg(el,W,Ht,o.aria||'scatter plot');const xe=o.xdom||extent(pts.map(p=>p[0]),0.05),ye=o.ydom||extent(pts.map(p=>p[1]),0.08);const x=linear(xe[0],xe[1],lm,W-rm),y=linear(ye[0],ye[1],Ht-bm,tm);
  gridY(svg,y,lm,W-rm,5);axisY(svg,y,lm,{label:o.ylabel,cy:(Ht-bm+tm)/2,format:o.yfmt});axisX(svg,x,Ht-bm,{x2:W-rm,label:o.xlabel,cx:(lm+W-rm)/2,format:o.xfmt});
  if(o.line){S('line',{x1:x(o.line[0][0]),y1:y(o.line[0][1]),x2:x(o.line[1][0]),y2:y(o.line[1][1]),style:'stroke:var(--ink)','stroke-width':1.5,'stroke-dasharray':'5 3'},svg);}
  pts.forEach(p=>{const r=S('circle',{cx:x(p[0]),cy:y(p[1]),r:3.6,style:'fill:'+(o.color?o.color(p):'var(--c1)')+';stroke:var(--panel);stroke-width:1;opacity:.85'},svg);hover(r,()=>(o.tip?o.tip(p):fmt.n(p[0])+', '+fmt.n(p[1])));});return svg;}
GS.renderer('scatter',(el,d,c)=>{const segs=Object.keys(d.segments);const row=H('div',{class:'btnrow'},el);const tools=H('div',{class:'tools seg-in',role:'group','aria-label':'Colour by'},el);const box=H('div',null,el);
  let cur=segs[0],by=(d.batches&&d.batches.length)?'batch':'status';
  const stCol={PASS:'var(--c3)',PARTIAL:'var(--c4)'};
  const batchCol=v=>{const i=(d.batches||[]).indexOf(v);return v==='Other'?'var(--c-other)':(i>=0&&i<8?'var(--c'+(i+1)+')':'var(--c-other)');};
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));
    [...tools.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.v===by)));
    const s=d.segments[cur];
    if(by==='batch')legend(box,(d.batches||[]).map(b=>({color:batchCol(b),label:b})));
    else legend(box,[{color:'var(--c3)',label:'PASS'},{color:'var(--c4)',label:'PARTIAL'},{color:'var(--c8)',label:'other'}]);
    scatter(box,c,s.points,{xlabel:'Ct ('+s.ct_col+')',ylabel:cur+' completeness',ydom:[0,1.02],yfmt:v=>Math.round(v*100)+'%',
      color:p=>by==='batch'?batchCol(p[3]):(stCol[p[2]]||'var(--c8)'),
      tip:p=>'Ct '+p[0]+'<br>'+Math.round(p[1]*100)+'% complete · '+(p[2]||'')+(p[3]?'<br>batch: '+esc(String(p[3])):'')});
    H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,cur+': n='+s.n+(s.rho!=null?' · Spearman rho '+s.rho.toFixed(2):''));}
  segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;draw();};});
  if(d.batches&&d.batches.length)[['batch','Colour by batch'],['status','Colour by QC status']].forEach(([v,l])=>{const b=H('button',{class:'btn',type:'button','data-v':v,'aria-pressed':'false'},tools,l);b.onclick=()=>{by=v;draw();};});
  else tools.remove();
  draw();});
GS.renderer('clock',(el,d,c)=>{const segs=Object.keys(d.segments);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=segs[0];
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));const s=d.segments[cur];const good=s.verdict==='TEMPORAL_SIGNAL';
    H('div',{class:'flag '+(good?'f-ok':'f-warn'),style:'display:inline-block;margin-bottom:6px'},box,good?'Temporal signal':'No temporal signal established');
    H('div',{style:'font-size:12.5px;margin:4px 0 8px'},box,s.plain);
    let line=null;if(s.points.length>2){const xs=s.points.map(p=>p[0]),ys=s.points.map(p=>p[1]),mx=xs.reduce((a,b)=>a+b)/xs.length,my=ys.reduce((a,b)=>a+b)/ys.length;let sxx=0,sxy=0;xs.forEach((v,i)=>{sxx+=(v-mx)*(v-mx);sxy+=(v-mx)*(ys[i]-my);});if(sxx>0){const b=sxy/sxx,a=my-b*mx,x0=Math.min(...xs),x1=Math.max(...xs);line=[[x0,a+b*x0],[x1,a+b*x1]];}}
    scatter(box,c,s.points,{xlabel:'sampling date (decimal year; shown to the month)',ylabel:'root-to-tip distance',line:line,xfmt:v=>v.toFixed(1),yfmt:v=>v.toPrecision(2),tip:p=>'year '+p[0].toFixed(2)+'<br>distance '+p[1]});
    H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,cur+': '+s.n+' tips · r='+fmt.num(s.r,2)+' · R²='+fmt.num(s.r2,2)+' · randomisation p='+fmt.p(s.p)+' · span '+fmt.num(s.span_years,2)+' years · rough rate '+(s.rate!=null?s.rate.toExponential(2):'n/a')+' subs/site/yr');
    if(s.caveat)H('div',{class:'note warn'},box,s.caveat);}
  segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;draw();};});draw();});

/* generic cards, novelty, tiers, mantel, cases, module */
GS.renderer('cards_div',(el,d,c)=>{d.segments.forEach(s=>{H('div',{class:'mut',style:'font-weight:700;margin:6px 0 4px'},el,s.seg+' segment · '+(s.n!=null?s.n+' genomes':''));const g=H('div',{class:'cards'},el);
  [['Nucleotide diversity (pi per site)',s.pi!=null?s.pi.toFixed(5):'n/a','average pairwise difference per site'],['Tajima\'s D',s.tajima_d!=null?s.tajima_d.toFixed(2):'n/a','sampling-dependent: see the note'],['Segregating sites',s.segregating!=null?fmt.n(s.segregating):'n/a','among sites present in every genome']].forEach(x=>{const k=H('div',{class:'card'},g);H('div',{class:'l'},k,x[0]);H('div',{class:'v'},k,x[1]);H('div',{class:'i'},k,x[2]);});
  if(s.groups.length)table(el,{columns:['Group','Genomes','pi per site',"Tajima's D"],rows:s.groups.map(g=>[g.group,g.n,g.pi!=null?+g.pi.toFixed(5):'',g.tajima_d!=null?g.tajima_d:''])});});});
GS.renderer('novelty',(el,d,c)=>{table(el,{columns:['Class'].concat(d.segments),rows:d.rows.map(r=>[r.label].concat(d.segments.map(s=>r.counts[s])))},{});if(d.joint&&d.joint.length){H('div',{class:'mut',style:'margin:10px 0 4px;font-weight:700'},el,'Both views together: k-mer screen against Nextclade QC');table(el,{columns:['Screen class'].concat(d.joint_cols||[]),rows:d.joint.map(r=>[r.label].concat(r.counts))},{});if(d.joint_note)H('div',{class:'mut',style:'font-size:11.5px;margin-top:4px'},el,d.joint_note);}else if(d.nextclade){H('div',{class:'mut',style:'margin:10px 0 4px;font-weight:700'},el,'Nextclade QC status');table(el,{columns:['Status','Genomes'],rows:Object.entries(d.nextclade)});}});
GS.renderer('tiers',(el,d,c)=>{const segs=d.segments,W=640,lm=70,rh=34,Ht=segs.length*rh+60;const svg=c.svg(el,W,Ht,'quality tiers');const tc=['var(--s700)','var(--s550)','var(--s250)','var(--s100)'];legend(el,d.labels.map((l,i)=>({color:tc[i],label:l,stroke:1})));
  segs.forEach((s,i)=>{const y=i*rh+8,bh=rh-10;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,s);const tot=d.counts[s].reduce((a,b)=>a+b,0)||1;let x=lm;d.counts[s].forEach((n,j)=>{const w=(W-lm-20)*n/tot;if(!n)return;const r=S('rect',{x:x,y:y,width:Math.max(.5,w-2),height:bh,style:'fill:'+tc[j]+';stroke:var(--panel);stroke-width:1'},svg);hover(r,()=>'<b>'+s+' · '+d.labels[j]+'</b><br>'+n+' of '+tot+' ('+(100*n/tot).toFixed(0)+'%)');if(w>26)S('text',{x:x+w/2-1,y:y+bh/2+4,'text-anchor':'middle',style:'font-size:10.5px;fill:'+(j<2?'#fff':'var(--ink)')},svg,String(n));x+=w;});});});
GS.renderer('sampleqc',(el,d,c)=>{const brief=H('section',{class:'sampleqc-brief'},el);H('div',{class:'sampleqc-question-label'},brief,'Research question');H('h3',null,brief,d.question);H('p',{class:'sampleqc-answer'},brief,d.answer);const info=H('div',{class:'sampleqc-guidance'},brief);const ib=H('div',null,info);H('b',null,ib,'What this can inform');H('p',null,ib,d.informs);const lb=H('div',null,info);H('b',null,lb,'Interpret with care');H('p',null,lb,d.limitation);
  const counts=d.summary.counts||{},calls=d.summary.call_agreement||{},summary=H('div',{class:'sampleqc-summary'},el),items=[['Samples',d.summary.total,'in this run',''],['Pass',counts.pass||0,'all reported segment checks passed','status-ok'],['Partial',counts.partial||0,'one or more segments below threshold','status-warn'],['Fail / no genome',counts.fail||0,'review QC status','status-bad'],['Not assessed',counts['not assessed']||0,'missing overall status','status-na'],['Exact call agreement',calls.agree||0,'of '+fmt.n(calls.assessed||0)+' with both calls','']];items.forEach(([label,value,note,cls])=>{const card=H('div',{class:'sampleqc-kpi '+cls},summary);H('span',null,card,label);H('strong',null,card,fmt.n(value));H('small',null,card,note);});d.segments.forEach(seg=>{const card=H('div',{class:'sampleqc-kpi status-ok'},summary);H('span',null,card,seg+' pass');H('strong',null,card,fmt.n(d.summary.segment_pass[seg]||0));H('small',null,card,'of '+fmt.n(d.summary.total)+' meet completeness and depth');});
  const key=H('div',{class:'sampleqc-key'},el);[['status-ok','Pass'],['status-warn','Partial'],['status-bad','Fail / no genome'],['status-na','Not assessed']].forEach(([cls,label])=>{const item=H('span',{class:'sampleqc-key-item'},key);H('i',{class:cls},item);H('span',null,item,label);});H('span',{class:'sampleqc-key-note'},key,'Segment pass requires '+d.threshold+'% completeness at ≥'+d.min_depth+'× depth.');H('span',{class:'sampleqc-key-note'},key,'Call key: green = exact label match · amber = labels differ · grey = not assessed.');
  const controls=H('div',{class:'sampleqc-controls'},el),search=H('input',{type:'search',placeholder:'Find anonymous sample label…','aria-label':'Find sample label'},controls),status=H('select',{'aria-label':'Filter by overall QC status'},controls);[['all','All samples'],['pass','Pass'],['partial','Partial'],['fail','Fail / no genome'],['not assessed','Not assessed']].forEach(([v,l])=>H('option',{value:v},status,l));const sort=H('select',{'aria-label':'Sort samples'},controls);[['weak','Lowest completeness first'],['high','Highest completeness first'],['name','Sample label']].forEach(([v,l])=>H('option',{value:v},sort,l));
  const stage=H('div',{class:'sampleqc-stage'},el),list=H('div',{class:'sampleqc-list'},stage),aside=H('aside',{class:'sampleqc-detail'},stage),tableWrap=H('div',{class:'sampleqc-table-wrap'},list),tb=H('table',{class:'sampleqc-table'},tableWrap),thead=H('thead',null,tb),tr=H('tr',null,thead);['Sample','Overall QC','Genome group','Nextclade call','Call agreement'].concat(d.segments.map(s=>s+' segment')).concat(['Reads','Mapped']).forEach(t=>H('th',{scope:'col'},tr,t));const tbody=H('tbody',null,tb),paging=H('div',{class:'sampleqc-paging'},list),prev=H('button',{class:'btn',type:'button'},paging,'Previous'),pageText=H('span',{class:'mut'},paging,''),next=H('button',{class:'btn',type:'button'},paging,'Next');let page=0,selected='';
  function badge(parent,key,label){const cls=({pass:'ok',partial:'warn',fail:'bad','not assessed':'na'}[key]||key);return H('span',{class:'status-tag status-'+cls},parent,label||'not assessed');}
  function drawDetail(x){aside.innerHTML='';if(!x){H('h3',null,aside,'Sample detail');H('p',{class:'mut'},aside,'Select a sample row to inspect its sequencing metrics.');return;}H('h3',null,aside,x.label);badge(aside,x.status_key,x.status);const dl=H('dl',{class:'sampleqc-meta'},aside),agreement=x.call_agreement==null?'Not assessed':x.call_agreement?'Exact label match':'Labels differ';[['Reads',x.reads==null?'Not available':fmt.n(x.reads)],['Mapped reads',x.mapped_pct==null?'Not available':x.mapped_pct+'%'],['Genome group',x.group_call||'Not available'],['Nextclade call',x.nextclade_call||'Not available'],['Call agreement',agreement]].forEach(([k,v])=>{H('dt',null,dl,k);H('dd',null,dl,v);});H('p',{class:'mut'},aside,'Call agreement is an exact label comparison; differing naming systems can produce apparent disagreements.');H('h4',null,aside,'Per-segment checks');d.segments.forEach(seg=>{const xseg=x.segments[seg],card=H('div',{class:'sampleqc-segment'},aside);const hd=H('div',{class:'sampleqc-segment-head'},card);H('b',null,hd,seg);badge(hd,xseg.status==='pass'?'ok':xseg.status==='partial'?'warn':'na',xseg.status);const val=xseg.completeness==null?'Not available':xseg.completeness+'%';H('div',{class:'sampleqc-segment-value'},card,'Completeness: '+val);const bar=H('div',{class:'sampleqc-progress',style:'--threshold:'+d.threshold+'%'},card);H('i',{class:xseg.status==='pass'?'qc-pass':xseg.status==='partial'?'qc-partial':'qc-none',style:'width:'+Math.max(0,Math.min(100,xseg.completeness||0))+'%'},bar);H('div',{class:'sampleqc-segment-value'},card,'Mean depth: '+(xseg.mean_depth==null?'Not available':fmt.n(xseg.mean_depth)+'×')+' · minimum '+d.min_depth+'×');});const jump=H('button',{class:'btn',type:'button'},aside,'Inspect in phylogeny');jump.onclick=()=>{GS.emit('tree-sample-select',x.label);const tab=document.getElementById('tb-lineage');if(tab)tab.click();setTimeout(()=>document.getElementById('p-lineage-tree')?.scrollIntoView({behavior:'smooth',block:'start'}),60);};const concord=H('button',{class:'btn',type:'button'},aside,'Open cross-tool comparison');concord.onclick=()=>{const tab=document.getElementById('tb-metadata');if(tab)tab.click();setTimeout(()=>document.getElementById('p-lineage-cross_tool')?.scrollIntoView({behavior:'smooth',block:'start'}),60);};}
  function drawRows(){const q=search.value.trim().toLowerCase(),f=status.value;let rows=d.samples.filter(x=>(!q||x.label.toLowerCase().includes(q)||String(x.group_call||'').toLowerCase().includes(q)||String(x.nextclade_call||'').toLowerCase().includes(q))&&(f==='all'||x.status_key===f));rows.sort((a,b)=>sort.value==='name'?a.label.localeCompare(b.label):sort.value==='high'?b.weakest-a.weakest:a.weakest-b.weakest);const pages=Math.max(1,Math.ceil(rows.length/40));page=Math.max(0,Math.min(page,pages-1));tbody.innerHTML='';rows.slice(page*40,(page+1)*40).forEach(x=>{const r=H('tr',{class:x.label===selected?'selected':''},tbody);const name=H('td',null,r),pick=H('button',{class:'sampleqc-pick',type:'button'},name,x.label);pick.onclick=()=>{selected=x.label;drawRows();};badge(H('td',null,r),x.status_key,x.status);H('td',null,r,x.group_call||'—');H('td',null,r,x.nextclade_call||'—');badge(H('td',null,r),x.call_agreement==null?'not assessed':x.call_agreement?'ok':'warn',x.call_agreement==null?'not assessed':x.call_agreement?'agree':'labels differ');d.segments.forEach(seg=>{const s=x.segments[seg],td=H('td',null,r),cell=H('div',{class:'sampleqc-cell'},td),bar=H('div',{class:'sampleqc-progress',style:'--threshold:'+d.threshold+'%'},cell);H('i',{class:s.status==='pass'?'qc-pass':s.status==='partial'?'qc-partial':'qc-none',style:'width:'+Math.max(0,Math.min(100,s.completeness||0))+'%'},bar);const txt=H('div',{class:'sampleqc-cell-label'},cell);H('strong',null,txt,s.completeness==null?'n/a':s.completeness+'%');H('small',null,txt,s.mean_depth==null?'depth n/a':'depth '+fmt.n(s.mean_depth)+'×');});H('td',null,r,x.reads==null?'—':fmt.n(x.reads));H('td',null,r,x.mapped_pct==null?'—':x.mapped_pct+'%');r.onclick=e=>{if(e.target.closest('button'))return;selected=x.label;drawRows();};r.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();selected=x.label;drawRows();}};r.tabIndex=0;});pageText.textContent='Page '+(page+1)+' of '+pages+' · '+fmt.n(rows.length)+' matching samples';prev.disabled=page===0;next.disabled=page>=pages-1;prev.onclick=()=>{page--;drawRows();};next.onclick=()=>{page++;drawRows();};const current=rows.find(x=>x.label===selected);if(!current&&rows.length)selected=rows[0].label;drawDetail(rows.find(x=>x.label===selected));}
  [search,status,sort].forEach(x=>x.oninput=x.onchange=()=>{page=0;drawRows();});GS.on('sampleqc-select',label=>{if(!d.samples.some(x=>x.label===label))return;search.value=label;status.value='all';sort.value='name';page=0;drawRows();});drawRows();});
GS.renderer('mantel',(el,d,c)=>{Object.keys(d.segments).forEach(seg=>{const s=d.segments[seg];H('div',{class:'mut',style:'font-weight:700;margin:6px 0 4px'},el,seg+' segment');const g=H('div',{class:'cards'},el);
  [['Mantel r',s.r!=null?s.r.toFixed(3):'n/a',(s.method||'')+' · '+(s.kind||'')],['One-sided p',fmt.p(s.p_one),'permutation test'],['Genomes / pairs',fmt.n(s.n)+' / '+fmt.n(s.pairs),''],['Mean distance, same place',s.within!=null?s.within.toFixed(4):'n/a','between genomes from one state'],['Mean distance, different place',s.between!=null?s.between.toFixed(4):'n/a','between states']].forEach(x=>{const k=H('div',{class:'card'},g);H('div',{class:'l'},k,x[0]);H('div',{class:'v'},k,x[1]);H('div',{class:'i'},k,x[2]);});
  if(s.caveat)H('div',{class:'note warn'},el,s.caveat);});});
GS.renderer('casesseq',(el,d,c)=>{const n=d.rows.length,W=Math.max(640,n*40+100),Ht=300,lm=52,rm=52,tm=12,bm=54;const svg=c.svg(el,W,Ht,'genomes sequenced against reported cases');const ym=Math.max(1,...d.rows.map(r=>r.seq||0)),cm=Math.max(1,...d.rows.map(r=>r.cases||0));
  const y=linear(0,ym*1.1,Ht-bm,tm),y2=linear(0,cm*1.1,Ht-bm,tm);gridY(svg,y,lm,W-rm,4);axisY(svg,y,lm,{label:'genomes',cy:(Ht-bm+tm)/2});const bw=(W-lm-rm)/n;
  d.rows.forEach((r,i)=>{const x=lm+i*bw+3;if(r.seq!=null){const rc=S('rect',{x:x,y:y(r.seq),width:bw-6,height:Ht-bm-y(r.seq),style:'fill:var(--bar)'},svg);hover(rc,()=>'<b>'+esc(r.label)+'</b><br>'+r.seq+' genomes'+(r.cases!=null?'<br>'+r.cases+' cases':'')+(r.frac!=null?'<br>'+(100*r.frac).toFixed(1)+'% sequenced'+(r.lo!=null&&r.hi!=null?' (95% CI '+(100*r.lo).toFixed(1)+'-'+(100*r.hi).toFixed(1)+')':''):''));}
    if(n<=20||i%Math.ceil(n/14)===0)S('text',{x:x+(bw-6)/2,y:Ht-bm+14,'text-anchor':'end',transform:'rotate(-40 '+(x+(bw-6)/2)+' '+(Ht-bm+14)+')',class:'mut'},svg,r.label);});
  const pts=d.rows.map((r,i)=>r.cases!=null?[lm+i*bw+bw/2,y2(r.cases)]:null).filter(Boolean);S('polyline',{points:pts.map(p=>p.join(',')).join(' '),fill:'none',style:'stroke:var(--c2)','stroke-width':2.2},svg);pts.forEach(p=>S('circle',{cx:p[0],cy:p[1],r:3.4,style:'fill:var(--c2);stroke:var(--panel);stroke-width:1.5'},svg));
  S('text',{x:W-rm+8,y:tm+8,class:'mut'},svg,'cases (max '+fmt.n(cm)+')');legend(el,[{color:'var(--bar)',label:'genomes sequenced (left axis)'},{color:'var(--c2)',label:'reported cases (right scale, own axis)'}]);});
GS.renderer('module',(el,d,c)=>{const w=H('div',{class:'mod'},el);(d.caveats||[]).forEach(cv=>{H('h3',null,w,cv.name);H('pre',null,w,cv.text);});(d.files||[]).forEach(f=>{H('h3',null,w,f.name+(f.n_rows>f.rows.length?' (first '+f.rows.length+' of '+f.n_rows+' rows)':''));table(w,{columns:f.columns,rows:f.rows});});});

/* trees */
function layoutTree(nodes){const ch=nodes.map(()=>[]);nodes.forEach((n,i)=>{if(n[0]>=0)ch[n[0]].push(i);});const order=[];const depth=new Array(nodes.length).fill(0);const st=[0];const pre=[];while(st.length){const i=st.pop();pre.push(i);for(let j=ch[i].length-1;j>=0;j--){depth[ch[i][j]]=depth[i]+nodes[ch[i][j]][1];st.push(ch[i][j]);}}
  const y=new Array(nodes.length).fill(0);let leaf=0;const post=pre.slice().reverse();post.forEach(i=>{if(!ch[i].length){y[i]=leaf++;order.push(i);}else y[i]=ch[i].reduce((a,j)=>a+y[j],0)/ch[i].length;});return{ch,depth,y,leaves:order,nleaf:leaf,maxd:Math.max(...depth,1e-12)};}
function drawTree(svg,nodes,L,x0,x1,y0,rh,dir,colorOf,opt){opt=opt||{};const sx=v=>dir>0?x0+(v/L.maxd)*(x1-x0):x0-(v/L.maxd)*(x0-x1);const yy=i=>y0+L.y[i]*rh+rh/2;
  nodes.forEach((n,i)=>{const p=n[0];if(p<0)return;S('line',{x1:sx(L.depth[p]),x2:sx(L.depth[i]),y1:yy(i),y2:yy(i),style:'stroke:var(--ink2)','stroke-width':0.9},svg);});
  L.ch.forEach((cs,i)=>{if(cs.length>1){const ys=cs.map(yy);S('line',{x1:sx(L.depth[i]),x2:sx(L.depth[i]),y1:Math.min(...ys),y2:Math.max(...ys),style:'stroke:var(--ink2)','stroke-width':0.9},svg);
      if(nodes[i][2]!=null&&opt.support){const t=S('circle',{cx:sx(L.depth[i]),cy:(Math.min(...ys)+Math.max(...ys))/2,r:2.2,style:'fill:var(--muted)',opacity:nodes[i][2]>=90?0.9:0.35},svg);hover(t,()=>'support '+nodes[i][2]);}}});
  L.leaves.forEach(i=>{const n=nodes[i];const col=colorOf(n);const r=S('circle',{cx:sx(L.depth[i]),cy:yy(i),r:Math.max(1.6,Math.min(4,rh*0.42)),style:'fill:'+col+';stroke:var(--panel);stroke-width:.6;opacity:'+(opt.dim&&!opt.dim(n,i)?0.13:1)},svg);r.setAttribute('tabindex','0');r.setAttribute('role','button');r.setAttribute('aria-label','Open details for '+n[3]);hover(r,()=>'<b>'+esc(n[3])+'</b>'+(n[6]?' (reference)':'')+'<br>'+esc(opt.catName||'category')+': '+esc(n[4]||'')+'<br>state: '+esc(n[5]||''));
    if(opt.labels&&rh>=9){const t=S('text',{x:sx(L.depth[i])+(dir>0?6:-6),y:yy(i)+3,'text-anchor':dir>0?'start':'end',style:'font-size:'+Math.min(9,rh-1)+'px'},svg,n[3]);if(opt.onTip)t.style.cursor='pointer';}if(opt.onTip){r.onclick=()=>opt.onTip(n,i);r.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();opt.onTip(n,i);}};}});}
function treeDistances(nodes,L){const leaves=L.leaves.map(i=>({i,n:nodes[i],d:L.depth[i],anc:(()=>{const a=new Map();let x=i;while(x>=0){a.set(x,L.depth[x]);x=nodes[x][0];}return a;})()}));const pairs=[];for(let a=0;a<leaves.length;a++)for(let b=a+1;b<leaves.length;b++){let x=leaves[b].i,common=0;while(x>=0&&!leaves[a].anc.has(x))x=nodes[x][0];if(x>=0)common=L.depth[x];const dist=Math.max(0,leaves[a].d+leaves[b].d-2*common);pairs.push({a,b,dist});}pairs.sort((x,y)=>x.dist-y.dist);return{leaves,pairs};}
function treeZoom(svg,W,Ht){let x=0,y=0,w=W,h=Ht;const apply=()=>svg.setAttribute('viewBox',[x,y,w,h].join(' '));const zoom=f=>{const nw=Math.max(W*.22,Math.min(W*3,w*f)),nh=Math.max(Ht*.22,Math.min(Ht*3,h*f));x+=(w-nw)/2;y+=(h-nh)/2;w=nw;h=nh;apply();};let drag=null;svg.style.cursor='grab';svg.addEventListener('wheel',e=>{e.preventDefault();zoom(e.deltaY<0?.88:1.14);},{passive:false});svg.addEventListener('pointerdown',e=>{if(e.target.closest&&e.target.closest('circle'))return;drag={x:e.clientX,y:e.clientY,ox:x,oy:y};svg.setPointerCapture(e.pointerId);svg.style.cursor='grabbing';});svg.addEventListener('pointermove',e=>{if(!drag)return;const r=svg.getBoundingClientRect();x=drag.ox-(e.clientX-drag.x)*w/r.width;y=drag.oy-(e.clientY-drag.y)*h/r.height;apply();});svg.addEventListener('pointerup',()=>{drag=null;svg.style.cursor='grab';});return{in:()=>zoom(.8),out:()=>zoom(1.25),reset:()=>{x=0;y=0;w=W;h=Ht;apply();}};}
function drawTree3d(svg,nodes,L,colorOf,opt){
  const W=820,Ht=510,pos=nodes.map(()=>({x:0,y:0,z:0})),R=178,leafIds=L.leaves,active=new Array(nodes.length).fill(false),edges=[],dots=[],labels=[];
  leafIds.forEach((idx,k)=>{const a=2*Math.PI*k/Math.max(1,leafIds.length);pos[idx]={x:L.depth[idx]/L.maxd*550,y:Math.cos(a)*R,z:Math.sin(a)*R};active[idx]=opt.shown.has(idx)&&(!opt.isolated||opt.groupOf(nodes[idx])===opt.isolated);});
  for(let i=nodes.length-1;i>=0;i--)if(L.ch[i].length){const kids=L.ch[i];pos[i]={x:L.depth[i]/L.maxd*550,y:kids.reduce((s,j)=>s+pos[j].y,0)/kids.length,z:kids.reduce((s,j)=>s+pos[j].z,0)/kids.length};active[i]=kids.some(j=>active[j]);}
  const project=p=>{const cy=Math.cos(opt.yaw),sy=Math.sin(opt.yaw),cp=Math.cos(opt.pitch),sp=Math.sin(opt.pitch),x=p.x*cy-p.z*sy,z1=p.x*sy+p.z*cy,y=p.y*cp-z1*sp,z=p.y*sp+z1*cp,k=1050/(1050+z);return{x:410+(x*k-275)*opt.zoom,y:Ht/2-y*k*opt.zoom,z};};
  const reproject=()=>{const xy=pos.map(project);edges.forEach(o=>{o.el.setAttribute('x1',xy[o.p].x);o.el.setAttribute('y1',xy[o.p].y);o.el.setAttribute('x2',xy[o.q].x);o.el.setAttribute('y2',xy[o.q].y);});dots.forEach(o=>{o.el.setAttribute('cx',xy[o.i].x);o.el.setAttribute('cy',xy[o.i].y);});labels.forEach(o=>{o.el.setAttribute('x',xy[o.i].x+6);o.el.setAttribute('y',xy[o.i].y+3);});};
  nodes.forEach((n,i)=>{if(n[0]<0)return;const support=n[2],confidence=support==null||support>=opt.supportMin,visible=active[i],opacity=visible&&confidence?.78:.1,line=S('line',{style:'stroke:'+(opt.selected===i?'var(--accent)':'var(--ink2)')+';stroke-width:'+(opt.selected===i?2.5:1.05)+';opacity:'+opacity},svg);edges.push({el:line,p:n[0],q:i});hover(line,()=>'<b>Branch</b><br>Length: '+Number(n[1]||0).toPrecision(4)+' substitutions/site'+(n[9]?'<br>IQ-TREE node label: '+esc(n[9]):support!=null?'<br>Support: '+support+'%':'<br>Support: not recorded'));if(n[2]!=null){const dot=S('circle',{r:2.8,style:'fill:var(--panel);stroke:var(--accent);stroke-width:1;opacity:'+(visible&&confidence?.95:.15)+';cursor:pointer'},svg);dots.push({el:dot,i});hover(dot,()=>'<b>IQ-TREE node label</b><br>'+esc(n[9]||n[2]+'%'));dot.onclick=()=>opt.onTip(i);dot.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();opt.onTip(i);}};dot.setAttribute('tabindex','0');dot.setAttribute('role','button');}});
  leafIds.forEach(i=>{const n=nodes[i],visible=active[i],dot=S('circle',{r:opt.selected===i?6:4,style:'fill:'+colorOf(n)+';stroke:var(--panel);stroke-width:1.2;opacity:'+(visible?1:.12)+';cursor:pointer'},svg);dots.push({el:dot,i});dot.setAttribute('tabindex','0');dot.setAttribute('role','button');dot.setAttribute('aria-label','Open details for '+n[3]);hover(dot,()=>'<b>'+esc(n[3])+'</b><br>'+esc(opt.catName)+': '+esc(n[4]||'')+'<br>State: '+esc(n[5]||'')+'<br>Root distance: '+L.depth[i].toPrecision(4)+' substitutions/site');dot.onclick=()=>opt.onTip(i);dot.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();opt.onTip(i);}};if(opt.labels&&visible)labels.push({el:S('text',{class:'mut',style:'font-size:9.5px;pointer-events:none'},svg,n[3]),i});});
  S('text',{x:28,y:24,class:'lbl',style:'font-weight:700'},svg,'Root');S('text',{x:W-22,y:Ht-14,'text-anchor':'end',class:'mut'},svg,'Tree depth →');reproject();
  let drag=null;svg.style.cursor='grab';svg.style.touchAction='none';svg.addEventListener('pointerdown',e=>{if(e.target.closest&&e.target.closest('circle'))return;drag={x:e.clientX,y:e.clientY,yaw:opt.yaw,pitch:opt.pitch};svg.setPointerCapture(e.pointerId);svg.style.cursor='grabbing';});svg.addEventListener('pointermove',e=>{if(!drag)return;opt.yaw=drag.yaw+(e.clientX-drag.x)*.009;opt.pitch=Math.max(-1.3,Math.min(1.3,drag.pitch+(e.clientY-drag.y)*.008));reproject();opt.onRotate(opt.yaw,opt.pitch,opt.zoom);});svg.addEventListener('pointerup',()=>{drag=null;svg.style.cursor='grab';});svg.addEventListener('pointercancel',()=>{drag=null;svg.style.cursor='grab';});svg.addEventListener('wheel',e=>{e.preventDefault();opt.zoom=Math.max(.6,Math.min(2.4,opt.zoom*(e.deltaY<0?1.08:.92)));reproject();opt.onRotate(opt.yaw,opt.pitch,opt.zoom);},{passive:false});
}
GS.renderer('tree',(el,d,c)=>{const segs=d.segments,tr=c.shared.trees,distanceCache={};let seg=segs[0],by='cat',mode='3d',selected=null,query='',labels=false,refs=true,cutPct=35,linkColors=false,isolated='',supportMin=0,view3d={yaw:0,pitch:.18,zoom:1};const summary=H('div',{class:'tree-stats'},el),head=H('div',{class:'tree-controls'},el),stage=H('div',{class:'tree-stage'},el),visual=H('div',{class:'tree-visual'},stage),detail=H('aside',{class:'tree-detail'},stage),status=H('div',{class:'tree-status mut'},el),lg=H('div',{class:'tree-legend'},el);const search=H('input',{type:'search',placeholder:'Find a sample label…','aria-label':'Find a sample label'},head);search.oninput=()=>{query=search.value.trim().toLowerCase();draw();};
  const segSel=H('select',{'aria-label':'Tree segment'},head);segs.forEach(s=>{const o=H('option',{value:s},segSel,s+' segment');if(s===seg)o.selected=true;});segSel.onchange=()=>{seg=segSel.value;selected=null;isolated='';draw();};const colorSel=H('select',{'aria-label':'Colour tips by'},head);[['cat',d.cat_name||'Lineage'],['place','State']].forEach(([v,t])=>{const o=H('option',{value:v},colorSel,'Colour by '+t);if(v===by)o.selected=true;});colorSel.onchange=()=>{by=colorSel.value;draw();};const modeSel=H('select',{'aria-label':'Visualisation'},head);[['3d','3D phylogeny'],['tree','2D phylogeny'],['network','Relatedness graph']].forEach(([v,t])=>{const o=H('option',{value:v},modeSel,t);if(v===mode)o.selected=true;});modeSel.onchange=()=>{mode=modeSel.value;draw();};const supLabel=H('label',{class:'tree-support-control'},head,'Minimum support '),supInput=H('input',{type:'range',min:'0',max:'100',value:'0','aria-label':'Minimum branch support'},supLabel),supOut=H('output',null,supLabel,'0%');supInput.oninput=()=>{supportMin=Number(supInput.value);supOut.textContent=supportMin+'%';draw();};const yawLabel=H('label',{class:'tree-support-control tree-rotation'},head,'Rotate '),yawInput=H('input',{type:'range',min:'0',max:'360',value:'0','aria-label':'Rotate 3D tree'},yawLabel);yawInput.oninput=()=>{view3d.yaw=Number(yawInput.value)*Math.PI/180;draw();};const tiltLabel=H('label',{class:'tree-support-control tree-rotation'},head,'Tilt '),tiltInput=H('input',{type:'range',min:'-75',max:'75',value:'10','aria-label':'Tilt 3D tree'},tiltLabel);tiltInput.oninput=()=>{view3d.pitch=Number(tiltInput.value)*Math.PI/180;draw();};
  const check=(label,key,initial,change)=>{const wrap=H('label',{class:'tree-check'},head);const i=H('input',{type:'checkbox'},wrap);i.checked=initial;H('span',null,wrap,label);i.onchange=()=>change(i.checked);};check('Show labels','labels',false,v=>{labels=v;draw();});check('Show references','refs',true,v=>{refs=v;draw();});check('Cross-colour links','links',false,v=>{linkColors=v;draw();});const clear=H('button',{class:'btn',type:'button'},head,'Clear selection');clear.onclick=()=>{selected=null;isolated='';draw();};
  function drawDetail(nodes,L,leafIndex){detail.innerHTML='';if(leafIndex==null){H('h3',null,detail,'Branch and sample details');H('p',{class:'mut'},detail,'Select a sample tip or an internal branch node.');H('p',{class:'tree-caveat'},detail,'The tree summarizes the supplied alignment. Similarity alone does not identify direct transmission.');return;}const n=nodes[leafIndex],isTip=n[3]!=null;H('h3',null,detail,isTip?(n[3]||'Unlabelled sample'):'Internal branch node');const descendants=new Array(nodes.length).fill(0);for(let i=nodes.length-1;i>=0;i--)descendants[i]=L.ch[i].length?L.ch[i].reduce((a,j)=>a+descendants[j],0):1;const rows=[['Tree segment',seg],['Node type',isTip?(n[6]?'Reference genome':'Study sample'):'Internal node'],['Branch length',Number(n[1]||0).toPrecision(4)+' substitutions/site'],['Root distance',(L.depth[leafIndex]||0).toPrecision(4)+' substitutions/site']];if(!isTip){rows.push(['Descendant tips',fmt.n(descendants[leafIndex])],['IQ-TREE node label',n[9]|| (n[2]==null?'Not recorded':n[2]+'%')]);}else{if(n[0]>=0){const parent=nodes[n[0]];rows.push(['Parent clade IQ-TREE support',parent[2]==null?'Not recorded':fmt.n(parent[2])+'%']);if(parent[9])rows.push(['Parent clade label',parent[9]]);}rows.push([d.cat_name||'Lineage / group',n[4]||'Unknown'],['Nextclade call',n[10]||'Not available'],['Call agreement',n[11]==null?'Not assessed':n[11]?'Exact label match':'Labels differ'],['State',n[5]||'Not recorded'],['Consensus completeness',n[7]==null?'Not available':fmt.pct(n[7],1)],['Mean sequencing depth',n[8]==null?'Not available':fmt.n(n[8])+'×']);}const dl=H('dl',{class:'tree-meta'},detail);rows.forEach(([k,v])=>{H('dt',null,dl,k);H('dd',null,dl,String(v));});if(isTip&&!n[6]){const qc=H('button',{class:'btn',type:'button'},detail,'Open sample QC details');qc.onclick=()=>{GS.emit('sampleqc-select',n[3]);const tab=document.getElementById('tb-quality');if(tab)tab.click();setTimeout(()=>document.getElementById('p-lineage-completeness')?.scrollIntoView({behavior:'smooth',block:'start'}),60);};}H('p',{class:'tree-caveat'},detail,'Tip-level QC is linked by anonymous sample label. IQ-TREE support describes the parent branch; tree placement and call agreement do not establish direct transmission.');}
  function draw(){const stats=(d.stats||{})[seg]||{};visual.innerHTML='';lg.innerHTML='';summary.innerHTML='';yawLabel.hidden=tiltLabel.hidden=mode!=='3d';supLabel.hidden=mode!=='3d'||!stats.internal_nodes;yawInput.value=String(Math.round(view3d.yaw*180/Math.PI));tiltInput.value=String(Math.round(view3d.pitch*180/Math.PI));const nodes=tr[seg].nodes,L=layoutTree(nodes),placeCats=[...new Set(nodes.filter(n=>n[3]!==null&&n[5]).map(n=>n[5]))].sort();const colorOf=n=>n[6]?'var(--c-ref)':by==='cat'?c.catColor(n[4]):(n[5]==='Other'||n[5]==='Unknown')?'var(--c-other)':'var(--c'+(Math.min(Math.max(0,placeCats.indexOf(n[5])),6)+1)+')',groupOf=n=>n[6]?'Reference genome':by==='cat'?n[4]:n[5];[['IQ-TREE model',stats.model||'Not recorded'],['Log likelihood',stats.log_likelihood||'Not recorded'],['BIC',stats.bic||'Not recorded'],['AIC',stats.aic||'Not recorded'],['Informative sites',stats.informative_sites||'Not recorded'],['Mean node label',stats.support_mean==null?'Not recorded':stats.support_mean+'%'],['Alignment',stats.alignment_sites?fmt.n(stats.alignment_sites)+' sites · '+fmt.n(stats.alignment_tips)+' tips':'Not recorded'],['Internal branches',fmt.n(stats.internal_nodes||0)],['Node labels ≥95',stats.support_ge_95==null?'Not recorded':fmt.n(stats.support_ge_95)+' / '+fmt.n(stats.internal_nodes)],['Tree length',stats.total_tree_length==null?'Not recorded':fmt.n(stats.total_tree_length)+' substitutions/site']].forEach(([k,v])=>{const card=H('div',{class:'tree-stat'},summary);H('span',null,card,k);H('strong',null,card,String(v));});const leaves=L.leaves.filter(i=>refs||!nodes[i][6]);const matching=leaves.filter(i=>!query||String(nodes[i][3]||'').toLowerCase().includes(query));const shown=new Set(matching);if(selected!=null&&!shown.has(selected)&&leaves.includes(selected))shown.add(selected);const groups=by==='cat'?c.cats.concat(nodes.some(n=>n[3]&&!n[6]&&!c.cats.includes(n[4]))?['Other']:[]):placeCats.slice(0,7);const entries=groups.map((g,i)=>({label:g,color:by==='cat'?c.catColor(g):(g==='Other'||g==='Unknown')?'var(--c-other)':'var(--c'+(i+1)+')'}));if(nodes.some(n=>n[6]))entries.push({label:'Reference genome',color:'var(--c-ref)'});entries.forEach(e=>{const b=H('button',{type:'button',class:'tree-legend-item'+(isolated===e.label?' active':'')},lg);H('i',{style:'--swatch:'+e.color},b);H('span',null,b,e.label);b.onclick=()=>{isolated=isolated===e.label?'':e.label;draw();};});
    const W=mode==='tree'?780:820,rh=Math.max(3,Math.min(14,560/Math.max(1,L.nleaf))),Ht=mode==='3d'?510:Math.max(220,L.nleaf*rh+40),svg=c.svg(visual,W,Ht,mode==='tree'?'2D phylogenetic tree of '+seg:mode==='3d'?'3D phylogenetic tree of '+seg:'local phylogenetic relatedness graph for '+seg);const zoom=mode==='3d'?null:treeZoom(svg,W,Ht);if(mode==='3d'){drawTree3d(svg,nodes,L,n=>colorOf(n),{yaw:view3d.yaw,pitch:view3d.pitch,zoom:view3d.zoom||1,labels,shown,isolated,groupOf,selected,supportMin,catName:d.cat_name,onRotate:(yaw,pitch,zoom)=>{view3d={yaw,pitch,zoom};yawInput.value=String(Math.round(yaw*180/Math.PI));tiltInput.value=String(Math.round(pitch*180/Math.PI));},onTip:i=>{selected=i;isolated='';draw();}});const z=H('div',{class:'tree-graph-tools'},visual);visual.insertBefore(z,svg);[['Rotate left',()=>{view3d.yaw-=.35;draw();}],['Rotate right',()=>{view3d.yaw+=.35;draw();}],['Top view',()=>{view3d.pitch=1.25;draw();}],['Zoom in',()=>{view3d.zoom=Math.min(2.4,(view3d.zoom||1)*1.2);draw();}],['Zoom out',()=>{view3d.zoom=Math.max(.6,(view3d.zoom||1)/1.2);draw();}],['Reset 3D',()=>{view3d={yaw:0,pitch:.18,zoom:1};draw();}]].forEach(([t,fn])=>{const b=H('button',{class:'btn',type:'button'},z,t);b.onclick=fn;});status.textContent=tr[seg].n_tips+' tips · drag the tree to rotate, use the wheel to zoom, and click a tip or support node for detail';}else if(mode==='tree'){drawTree(svg,nodes,L,16,W-(rh>=9?150:20),14,rh,1,n=>colorOf(n),{labels:labels,catName:d.cat_name,support:true,dim:(n,i)=>shown.has(i)&&(!isolated||groupOf(n)===isolated),onTip:(n,i)=>{selected=i;isolated='';draw();}});const z=H('div',{class:'tree-graph-tools'},visual);['Zoom in','Zoom out','Reset view'].forEach((t,i)=>{const b=H('button',{class:'btn',type:'button'},z,t);b.onclick=()=>i===0?zoom.in():i===1?zoom.out():zoom.reset();});status.textContent=tr[seg].n_tips+' tips · click any tip for details · '+(query?matching.length+' search matches':'search labels to focus');}
    else{const td=distanceCache[seg]||(distanceCache[seg]=treeDistances(nodes,L)),max=td.pairs.length?td.pairs[td.pairs.length-1].dist:0,cut=max*cutPct/100,coords=td.leaves.map((_,i)=>({x:W/2+Math.cos(2*Math.PI*i/Math.max(1,td.leaves.length))*Math.min(W,Ht)*.39,y:Ht/2+Math.sin(2*Math.PI*i/Math.max(1,td.leaves.length))*Math.min(W,Ht)*.39})),nearest=Array.from({length:td.leaves.length},()=>[]);td.pairs.forEach(p=>{nearest[p.a].push(p);nearest[p.b].push(p);});const edgeMap=new Map();nearest.forEach(arr=>arr.sort((a,b)=>a.dist-b.dist).slice(0,3).forEach(p=>{if(p.dist<=cut){const key=p.a+':'+p.b;edgeMap.set(key,p);}}));const links=[...edgeMap.values()];for(let step=0;step<28;step++){const fx=new Float32Array(coords.length),fy=new Float32Array(coords.length),t=1-step/28;for(let a=0;a<coords.length;a++)for(let b=a+1;b<coords.length;b++){const dx=coords[a].x-coords[b].x,dy=coords[a].y-coords[b].y,d2=Math.max(25,dx*dx+dy*dy);if(d2<10000){const f=1200/d2;fx[a]+=dx*f;fy[a]+=dy*f;fx[b]-=dx*f;fy[b]-=dy*f;}}links.forEach(p=>{const a=coords[p.a],b=coords[p.b],dx=b.x-a.x,dy=b.y-a.y,dist=Math.max(1,Math.hypot(dx,dy)),target=30+Math.min(90,cut?70*p.dist/cut:0),f=(dist-target)*.012;fx[p.a]+=dx/dist*f;fy[p.a]+=dy/dist*f;fx[p.b]-=dx/dist*f;fy[p.b]-=dy/dist*f;});coords.forEach((p,i)=>{p.x=Math.max(20,Math.min(W-20,p.x+Math.max(-8,Math.min(8,fx[i]*t))));p.y=Math.max(20,Math.min(Ht-20,p.y+Math.max(-8,Math.min(8,fy[i]*t))));});}const g=H('div',{class:'tree-graph-tools'},visual);visual.insertBefore(g,svg);const lbl=H('label',null,g,'Maximum tree distance ');const slider=H('input',{type:'range',min:'1',max:'100',value:String(cutPct),'aria-label':'Maximum tree distance'},lbl);H('output',null,lbl,(cut||0).toPrecision(3)+' substitutions/site');slider.oninput=()=>{cutPct=Number(slider.value);draw();};['Zoom in','Zoom out','Reset view'].forEach((t,i)=>{const b=H('button',{class:'btn',type:'button'},g,t);b.onclick=()=>i===0?zoom.in():i===1?zoom.out():zoom.reset();});let edges=0;edgeMap.forEach(p=>{const a=td.leaves[p.a],b=td.leaves[p.b];if(!shown.has(a.i)||!shown.has(b.i)||isolated&&(groupOf(a.n)!==isolated||groupOf(b.n)!==isolated))return;const ca=coords[p.a],cb=coords[p.b],same=colorOf(a.n)===colorOf(b.n);S('line',{x1:ca.x,y1:ca.y,x2:cb.x,y2:cb.y,style:'stroke:'+(linkColors&& !same?'var(--c8)':'var(--line)'),'stroke-width':Math.max(.5,1.8-p.dist/Math.max(cut,1e-12))},svg);edges++;});td.leaves.forEach((x,i)=>{if(!shown.has(x.i)||isolated&&groupOf(x.n)!==isolated)return;const p=coords[i],r=S('circle',{cx:p.x,cy:p.y,r:selected===x.i?6:4,style:'fill:'+colorOf(x.n)+';stroke:var(--panel);stroke-width:1.2;cursor:pointer'},svg);r.setAttribute('tabindex','0');r.setAttribute('role','button');r.setAttribute('aria-label','Open details for '+x.n[3]);hover(r,()=>'<b>'+esc(x.n[3])+'</b><br>'+esc(d.cat_name||'Lineage')+': '+esc(x.n[4]||'')+'<br>state: '+esc(x.n[5]||''));r.onclick=()=>{selected=x.i;draw();};r.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();r.click();}};});status.textContent=td.leaves.length+' tips · '+edges+' nearest-neighbour links · '+matching.length+' visible'+(query?' search matches':'')+' · links use patristic distance';}
    if(selected==null||!nodes[selected])drawDetail(nodes,L,null);else drawDetail(nodes,L,selected);
  }draw();GS.on('tree-sample-select',label=>{let hit=null;for(const s of segs){const i=tr[s].nodes.findIndex(n=>n[3]===label&&!n[6]);if(i>=0){hit={s,i};break;}}if(!hit){status.textContent='This sample has no displayed tree tip in the available segment trees.';return;}seg=hit.s;segSel.value=seg;selected=hit.i;isolated='';query=label;search.value=label;draw();});});
GS.renderer('tangle',(el,d,c)=>{const tr=c.shared.trees,sA=d.segments[0],sB=d.segments[1],nA=tr[sA].nodes,nB=tr[sB].nodes,LA=layoutTree(nA),LB=layoutTree(nB);const flagged=new Set(d.flagged);
  legend(el,[{color:'var(--c-ref)',label:'same position in both trees'},{color:'var(--c8)',label:'flagged by the S-versus-L screen'}]);const W=880,rh=Math.max(2.5,Math.min(10,520/Math.max(LA.nleaf,LB.nleaf))),Ht=Math.max(LA.nleaf,LB.nleaf)*rh+44;const svg=c.svg(el,W,Ht,'tanglegram of '+sA+' and '+sB);
  const xa0=10,xa1=300,xb0=W-10,xb1=W-300,y0=22;S('text',{x:xa0,y:12,class:'lbl',style:'font-weight:700'},svg,sA+' segment tree');S('text',{x:xb0,y:12,'text-anchor':'end',class:'lbl',style:'font-weight:700'},svg,sB+' segment tree');
  const posA={},posB={};LA.leaves.forEach(i=>{const n=nA[i];if(n[3]&&!n[6])posA[n[3]]=y0+LA.y[i]*rh+rh/2;});LB.leaves.forEach(i=>{const n=nB[i];if(n[3]&&!n[6])posB[n[3]]=y0+LB.y[i]*rh+rh/2;});
  Object.keys(posA).forEach(k=>{if(posB[k]==null)return;const fl=flagged.has(k);S('line',{x1:xa1+4,x2:xb1-4,y1:posA[k],y2:posB[k],style:'stroke:'+(fl?'var(--c8)':'var(--c-ref)'),'stroke-width':fl?1.3:0.6,opacity:fl?0.95:0.55},svg);});
  drawTree(svg,nA,LA,xa0,xa1,y0,rh,1,n=>n[6]?'var(--c-ref)':c.catColor(n[4]),{catName:d.cat_name});drawTree(svg,nB,LB,xb0,xb1,y0,rh,-1,n=>n[6]?'var(--c-ref)':c.catColor(n[4]),{catName:d.cat_name});
  H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},el,fmt.n(d.screened)+' genomes screened · '+d.flagged.length+' flagged'+(d.rf!=null?' · normalised Robinson-Foulds distance '+d.rf:''));});


/* ---------- help: one popup for the whole page and one per tab, built only from data already in the page ---------- */
const HELP={dlg:null,opener:null,text:''};
function firstSentence(t){t=String(t||'').trim();const m=/^(.+?[.!?])(\s|$)/.exec(t);return (m?m[1]:t).slice(0,220);}
function helpQuestion(){const s=S('svg',{viewBox:'0 0 24 24','aria-hidden':'true',focusable:'false'});S('circle',{cx:12,cy:12,r:10},s);S('path',{d:'M9.1 9a3 3 0 0 1 5.8 1c0 2-3 2.5-3 4.5'},s);S('line',{x1:12,y1:17.5,x2:12.01,y2:17.5},s);return s;}
function infoIcon(){const s=S('svg',{viewBox:'0 0 24 24','aria-hidden':'true',focusable:'false'});S('circle',{cx:12,cy:12,r:10},s);S('circle',{cx:12,cy:7.3,r:.8,style:'fill:currentColor;stroke:none'},s);S('line',{x1:12,y1:10.5,x2:12,y2:16.2},s);return s;}
function helpDialog(){
  if(HELP.dlg)return HELP.dlg;const d=H('dialog',{class:'hlp',id:'gs-help','aria-labelledby':'gs-help-title'},document.body);
  const hd=H('div',{class:'hlp-hd'},d);H('h2',{id:'gs-help-title'},hd);const x=H('button',{type:'button','aria-label':'Close help'},hd,'Close');x.onclick=()=>d.close();
  H('div',{class:'hlp-body',tabindex:'0'},d);const ft=H('div',{class:'hlp-ft'},d);const cp=H('button',{type:'button'},ft,'Copy as text');H('span',{class:'hlp-st',role:'status','aria-live':'polite'},ft);
  cp.onclick=()=>{const st=$('.hlp-st',d);const done=ok=>{st.textContent=ok?'Copied.':'Could not copy: select the text and copy it by hand.';};
    if(navigator.clipboard&&navigator.clipboard.writeText)navigator.clipboard.writeText(HELP.text).then(()=>done(true),()=>done(false));else done(false);};
  d.addEventListener('click',e=>{if(e.target===d)d.close();});
  d.addEventListener('close',()=>{const o=HELP.opener;HELP.opener=null;if(o&&o.isConnected){try{o.focus();}catch(e){}}});
  HELP.dlg=d;return d;}
/* content = {title, sections:[{h, p?:string, items?:[string]}]} */
function openHelp(content,opener){
  const d=helpDialog();HELP.opener=opener||document.activeElement;$('#gs-help-title',d).textContent=content.title;const b=$('.hlp-body',d);b.textContent='';$('.hlp-st',d).textContent='';
  const lines=[content.title,''];
  content.sections.forEach(sec=>{H('h3',null,b,sec.h);lines.push(sec.h+':');if(sec.p){H('p',null,b,sec.p);lines.push(sec.p);}
    if(sec.items&&sec.items.length){const ul=H('ul',null,b);sec.items.forEach(it=>{H('li',null,ul,it);lines.push('- '+it);});}
    if(sec.action){const ab=H('button',{type:'button',class:'hlp-act'},b,sec.action.label);ab.onclick=()=>sec.action.fn(ab);}lines.push('');});
  HELP.text=lines.join('\n');b.scrollTop=0;if(!d.open)d.showModal();}
function helpBtn(label,fn,cls){const b=H('button',{type:'button',class:cls||'hbtn','aria-haspopup':'dialog','aria-label':'Help: '+label,title:'Help: '+label},null);b.appendChild(helpQuestion());b.onclick=()=>fn(b);return b;}
function privacyLines(M){return ['Groups with fewer than '+M.k+' records are pooled or shown as "<'+M.k+'". A hidden cell is withheld, not zero.',
  'Places are shown at '+(M.geo_level==='lga'?'local-government-area':'state')+' level.',
  M.show_ids?'Sample rows show sample IDs. Do not share this file.':'Sample rows use anonymous labels (S001, S002, ...). The key to the labels is a separate file kept in the lab, never inside this page.',
  'Dates are shown no finer than the month.'];}
/* ---------- interpretation cards (panel pop-ups) ---------- */
function rs(v){const t=(GS.data&&GS.data.interp_strings)||[];return typeof v==='number'?t[v]:v;}
function ro(v){const t=(GS.data&&GS.data.interp_objs)||[];return typeof v==='number'?t[v]:v;}
function interpBtn(label,fn){const b=H('button',{type:'button',class:'hbtn ibtn','aria-haspopup':'dialog','aria-label':'Chart interpretation: '+label,title:'Chart interpretation: '+label},null);b.appendChild(infoIcon());b.onclick=()=>fn(b);return b;}
function setLine(s){const v=s.value;return s.label+' ('+s.name+') = '+v+' - '+(s.is_default?'default':'changed from the default')+(s.note?'; '+s.note:'');}
function srcLine(s){return s.path+(s.step?': '+s.step+(s.program?' ('+s.program+')':''):'')+(s.found?'':' (looked for, not found)');}
function interpContent(pack,d){const c=d.interp,M=GS.data.meta,secs=[];
  if(c.state)secs.push({h:'Status in this run',p:(c.state==='insufficient'?'Too few records to say anything.':'Not assessed.')+' '+(c.need||'')+(c.setting?' To get it: '+c.setting+'.':'')});
  secs.push({h:'What it shows',p:rs(c.what)});secs.push({h:'Research question and why this analysis',p:rs(c.why)});
  const how=c.how.map(rs);(c.settings||[]).forEach(s=>how.push(setLine(ro(s))));secs.push({h:'How it is computed',items:how});
  const src=(c.sources||[]).map(s=>srcLine(ro(s)));if(c.columns&&c.columns.length)src.push('Sample-table columns used: '+c.columns.join(', '));
  src.push('Pack: '+pack.title+'; GenoSuv '+M.version+'; parameters hash '+M.params_hash+(M.versions&&M.versions.length?'; tools: '+M.versions.slice(0,6).join('; '):''));
  secs.push({h:'Where the data come from',items:src.length>1?src:['No result file was read for this panel.'].concat(src)});
  secs.push({h:'What the values say now',items:c.reading});secs.push({h:'Significance: how to read the size of the values',items:c.significance.map(rs)});
  secs.push({h:'What it can inform',p:rs(c.informs)});secs.push({h:'Cautions',items:c.cautions.map(rs)});
  return {title:'Interpretation: '+(d.title||d.id),sections:secs};}
function interpMarkdown(){const D=GS.data,M=D.meta,o=['# Interpretation of the dashboard: '+M.run,'','Pathogen: '+M.pathogen.name+'. Generated '+M.generated+' with GenoSuv '+M.version+'; parameters hash '+M.params_hash+'.',''];
  D.packs.forEach(pack=>{o.push('## '+pack.title,'');pack.tabs.forEach(t=>{o.push('### '+t.title,'');t.panels.forEach(pid=>{const d=pack.panels[pid];if(!d||!d.interp)return;const c=d.interp;
    o.push('#### '+(d.title||pid),'','**What it shows.** '+rs(c.what),'','**Why this analysis.** '+rs(c.why),'','**How it is computed.**');c.how.forEach(x=>o.push('- '+rs(x)));
    if(c.settings&&c.settings.length){o.push('','Settings used:');c.settings.forEach(s=>o.push('- '+setLine(ro(s))));}
    o.push('','**Where the data come from.**');if(c.sources&&c.sources.length)c.sources.forEach(s=>o.push('- '+srcLine(ro(s))));else o.push('- no result file was read');if(c.columns&&c.columns.length)o.push('- sample-table columns used: '+c.columns.join(', '));
    o.push('','**What the values say now.**');c.reading.forEach(x=>o.push('- '+x));o.push('','**Significance.**');c.significance.forEach(x=>o.push('- '+rs(x)));
    o.push('','**What it can inform.** '+rs(c.informs),'','**Cautions.**');c.cautions.forEach(x=>o.push('- '+rs(x)));o.push('');});});});
  return o.join('\n');}
/* print: append a compact interpretation block to each visible panel, remove it afterwards (no hidden copy of 200 cards in the page) */
function printBlocks(){document.querySelectorAll('.tab.on section.panel').forEach(sec=>{const g=sec._gs;if(!g||!g.data.interp||sec.querySelector('.iprint'))return;const c=g.data.interp,b=H('div',{class:'iprint'},sec);
  const add=(h,t)=>{if(!t||(Array.isArray(t)&&!t.length))return;const p=H('p',null,b);H('b',null,p,h+' ');p.appendChild(document.createTextNode(Array.isArray(t)?t.join(' '):t));};
  add('What it shows.',rs(c.what));add('Why.',rs(c.why));add('How.',c.how.map(rs));add('Now.',c.reading);add('Significance.',c.significance.map(rs));add('Can inform.',rs(c.informs));add('Cautions.',c.cautions.map(rs));
  add('Data from.',(c.sources||[]).map(s=>ro(s).path).join('; '));});}
function printClean(){document.querySelectorAll('.iprint').forEach(n=>n.remove());}
addEventListener('beforeprint',printBlocks);addEventListener('afterprint',printClean);
function tabHelp(pack,t){
  const M=GS.data.meta,pd=pack.panels||{},shows=[],limits=[];let ok=0,na=0,ins=0;
  (t.panels||[]).forEach(id=>{const d=pd[id];if(!d)return;const ttl=d.title||id;
    if(d.status==='ok'){ok++;shows.push(ttl+(d.caption?': '+firstSentence(d.caption):''));}
    else{if(d.status==='insufficient')ins++;else na++;shows.push(ttl+' (not drawn: see below)');limits.push(ttl+': '+(d.need||'its inputs are not available in this run')+(d.status==='insufficient'&&d.n!=null?' (available: '+d.n+')':''));}});
  const rules=(pack.rules||[]).map(r=>(r.title?r.title+'. ':'')+(r.text||''));
  const secs=[{h:'What this page shows',p:'The "'+t.title+'" page of the "'+pack.title+'" dashboard has '+(t.panels||[]).length+' panels. '+(M.mock?'This preview uses synthetic values for layout demonstration.':'Each is computed from this run\'s own files; nothing is estimated for display.'),items:shows}];
  if(t.question)secs.unshift({h:'Research question',p:t.question+' '+(t.informs||''),items:t.limit?['Read with this limit: '+t.limit]:[]});
  if(rules.length)secs.push({h:'How to read it',items:rules});
  secs.push({h:'What can limit it',p:ok+' panel'+(ok===1?'':'s')+' drawn, '+na+' not assessed, '+ins+' with too few records to say anything.'+(limits.length?' A panel without its inputs says what it needs: that is an honest gap, not a fault.':''),items:limits});
  secs.push({h:'Privacy',items:privacyLines(M)});
  secs.push({h:'Tips',items:['Use the arrow keys, Home and End to move between pages (tabs).','The Table button shows the numbers behind a chart; CSV, SVG and PNG save them.','Hover or tab to a mark for its details.','Print gives one panel per block, without the buttons.']});
  return {title:t.title+' (help)',sections:secs};}
function globalHelp(){
  const D=GS.data,M=D.meta;
  return {title:'About this dashboard',sections:[
    {h:'What this page is',p:M.mock?M.banner+' This preview is for layout only, not a run result. The administrative boundaries are real; every plotted observation is synthetic.':M.banner+' It was computed by GenoSuv from one run\'s own result files and works offline; it never contacts a server.'},
    {h:'Versions and provenance',items:['Run: '+M.run,'Pathogen profile: '+M.pathogen.name,'Samples: '+M.n_samples,'Generated: '+M.generated,'GenoSuv version: '+M.version,'Parameters hash: '+M.params_hash,'Dashboards on this page: '+D.packs.map(p=>p.title).join('; ')]},
    {h:'How suppression works',items:privacyLines(M)},
    {h:'Interpretation of every panel',p:'Each panel has a ? button beside its title that opens its interpretation: what it shows, why, how it is computed and with which settings, which files the numbers came from, what the values say now, how to read their size, what it can inform and the cautions.',action:{label:'Download interpretation (all panels, .md)',fn:()=>saveBlob(new Blob([interpMarkdown()],{type:'text/markdown;charset=utf-8'}),'interpretation_'+GS.data.meta.run+'.md')}},
    {h:'How to cite or compare it',p:'Quote the run name, the generated time, the GenoSuv version and the parameters hash. Two pages with the same hash were built with the same settings.'},
    {h:'Honest limits',items:['Results are exploratory unless a panel says it was checked against real data.','A panel that says "not assessed" lacks an input; "too few" means the records exist but are too few to say anything.','Association is not cause, and a screen is not a confirmation.']}]};}

/* ---------- page assembly ---------- */
function boot(){const el=$('#gs-data');GS.data=JSON.parse(el.textContent);const D=GS.data,M=D.meta;document.title=M.pathogen.name+' · '+M.run+' · genomic surveillance dashboard';
  $('#h1').textContent=M.pathogen.name+' genomic surveillance';
  $('#hsub').innerHTML='<strong>Run:</strong> '+esc(M.run)+' · '+esc(fmt.n(M.n_samples))+' samples · generated '+esc(M.generated)+' · GenoSuv '+esc(M.version)+' · offline, self-contained page';$('#banner').textContent=M.banner;
  const packs=D.packs;const sel=$('#packSel');if(packs.length>1){sel.hidden=false;packs.forEach(p=>H('option',{value:p.id},sel,p.title));}
  let curPack=packs[0].id,curTab=null;
  /* The address carries the view: pack, tab, and any option a panel registered through GS.option. Reloading
     or sharing the link brings the same view back, and Back and Forward step through it. */
  function hashSet(){
    const opts=[];Object.keys(GS.options).sort().forEach(k=>{const v=GS.options[k];if(v!==null&&v!==undefined&&v!=='')opts.push(encodeURIComponent(k)+'='+encodeURIComponent(v));});
    const want='#'+curPack+'/'+curTab+(opts.length?'?'+opts.join('&'):'');
    if(location.hash!==want)history.replaceState(null,'',want);}
  GS.hashSet=hashSet;
  function showPack(pid,tid){const pack=packs.find(p=>p.id===pid)||packs[0];curPack=pack.id;sel.value=pack.id;const def=GS.packs[pack.id]||{tabs:[]};$('#eyebrow').textContent='Genomic surveillance dashboard · '+pack.title;const nav=$('#nav'),main=$('#main'),strip=$('#strip');nav.innerHTML='';main.innerHTML='';strip.innerHTML='';
    (pack.strip||[]).forEach(k=>{const d=H('div',{role:'listitem'},strip);H('div',{class:'v'},d,String(k.v));H('div',{class:'l'},d,k.l);});
    const tabs=pack.tabs;tabs.forEach((t,ti)=>{const jd=(def.tabs||[]).find(x=>x.id===t.id)||{panels:[]};const b=H('button',{type:'button',role:'tab',id:'tb-'+t.id,'aria-selected':'false','aria-controls':'tab-'+t.id,tabindex:'-1'},nav,t.title);
      const sec=H('div',{class:'tab',id:'tab-'+t.id,role:'tabpanel','aria-labelledby':'tb-'+t.id,'data-title':t.title},main);const th=H('div',{class:'tabhd'},sec);H('h2',{class:'tabtitle'},th,t.title);th.appendChild(helpBtn(t.title,b2=>openHelp(tabHelp(pack,t),b2),'hbtn'));if(t.question){const brief=H('section',{class:'tab-brief','aria-label':'Research question and use'},sec),q=H('div',{class:'tab-brief-q'},brief);H('span',{class:'tab-brief-label'},q,'Research question');H('p',null,q,t.question);const use=H('div',{class:'tab-brief-use'},brief);H('b',null,use,'What this can inform');H('p',null,use,t.informs||'');const lim=H('div',{class:'tab-brief-limit'},brief);H('b',null,lim,'Read with this limit');H('p',null,lim,t.limit||'');}const k=H('div',{class:'kpis',role:'list'},sec);makeCtx(pack,{}).kpi(k,t.kpis||[]);if(!(t.kpis||[]).length)k.remove();
      const g=H('div',{class:'grid'},sec);const wide={};(jd.panels||[]).forEach(p=>wide[p.id]=p);t.panels.forEach(pid=>renderPanel(pack,Object.assign({id:pid,wide:12},wide[pid]||{}),g));
      if(ti===tabs.length-1&&pack.rules&&pack.rules.length){const r=H('section',{class:'panel c12'},g);H('h2',null,r,'How to read this dashboard');const rg=H('div',{class:'rules'},r);pack.rules.forEach(x=>{const n=H('div',{class:'note'},rg);H('b',null,n,x.title+'. ');n.appendChild(document.createTextNode(x.text));});}
      b.onclick=()=>showTab(t.id);b.onkeydown=e=>{const bs=[...nav.children];let i=bs.indexOf(b);if(e.key==='ArrowRight')i=(i+1)%bs.length;else if(e.key==='ArrowLeft')i=(i-1+bs.length)%bs.length;else if(e.key==='Home')i=0;else if(e.key==='End')i=bs.length-1;else return;e.preventDefault();bs[i].focus();bs[i].click();};});
    showTab(tabs.some(t=>t.id===tid)?tid:tabs[0].id);}
  function packCsv(){const pack=packs.find(p=>p.id===curPack);const text=pack&&csvBundle(pack);
    if(!text){alert('This page has no pooled table to export.');return;}
    saveBlob(new Blob(['﻿'+text],{type:'text/csv;charset=utf-8'}),'genosuv_'+curPack+'.csv');}
  GS.packCsv=packCsv;
  function showTab(id){curTab=id;if(GS.announce){const b=document.getElementById('tb-'+id);if(b)GS.announce(b.textContent.trim()+' tab shown');}[...$('#nav').children].forEach(b=>{const on=b.id==='tb-'+id;b.setAttribute('aria-selected',String(on));b.tabIndex=on?0:-1;});[...$('#main').children].forEach(s=>s.classList.toggle('on',s.id==='tab-'+id));hashSet();}
  sel.onchange=()=>showPack(sel.value);
  function readHash(){const raw=(location.hash||'').replace('#','');const qi=raw.indexOf('?');
    const opts={};if(qi>=0)raw.slice(qi+1).split('&').forEach(pair=>{const [k,v]=pair.split('=');if(k)opts[decodeURIComponent(k)]=decodeURIComponent(v||'');});
    return {route:(qi>=0?raw.slice(0,qi):raw).split('/'),opts:opts};}
  function applyOptions(opts){GS.options=opts;Object.keys(opts).forEach(k=>{if(GS.carry[k])GS.state[k]=opts[k];});}
  const first=readHash();applyOptions(first.opts);showPack(first.route[0],first.route[1]);
  addEventListener('hashchange',()=>{const got=readHash(),q=got.route;
    const changed=JSON.stringify(got.opts)!==JSON.stringify(GS.options);
    if(changed)applyOptions(got.opts);
    if(q[0]!==curPack||changed)showPack(q[0]||curPack,q[1]||curTab);
    else if(q[1]&&q[1]!==curTab)showTab(q[1]);});
  const ft=$('#foot');ft.textContent='Provenance: parameters hash '+M.params_hash+' · pathogen profile '+M.pathogen.id+' · k = '+M.k+' · place detail: '+M.geo_level+' · sample rows '+(M.show_ids?'show sample IDs (do not share this file)':'use anonymous labels (the key is dashboard_id_map.tsv, kept by the lab)')+(M.versions.length?' · tools: '+M.versions.join('; '):'')+'.';
  const root=document.documentElement;const tb=$('#themeBtn');const modes=['auto','light','dark'];let mi=0;try{const s=localStorage.getItem('gs-theme');if(s&&modes.indexOf(s)>=0)mi=modes.indexOf(s);}catch(e){}
  function applyTheme(){const m=modes[mi];if(m==='auto')root.removeAttribute('data-theme');else root.setAttribute('data-theme',m);tb.textContent='Theme: '+m;tb.setAttribute('aria-label','Colour theme: '+m+'. Activate to change.');try{localStorage.setItem('gs-theme',m);}catch(e){}}
  tb.onclick=()=>{mi=(mi+1)%3;applyTheme();};applyTheme();$('#printBtn').onclick=()=>print();
  const ca=$('#csvAllBtn');if(ca)ca.onclick=packCsv;
  const fb=$('#fullBtn');if(fb&&document.documentElement.requestFullscreen){fb.hidden=false;const sync=()=>{const on=!!document.fullscreenElement;fb.setAttribute('aria-pressed',String(on));fb.textContent=on?'Exit full screen':'Full screen';fb.setAttribute('aria-label',on?'Exit full-screen mode':'Enter full-screen mode');};
    fb.onclick=()=>{if(document.fullscreenElement)document.exitFullscreen();else document.documentElement.requestFullscreen().catch(()=>{});};document.addEventListener('fullscreenchange',sync);sync();}
  const cb=$('#cvdBtn');if(cb){let cv=false;try{cv=localStorage.getItem('gs-cvd')==='1';}catch(e){}
    const applyCvd=()=>{if(cv)root.setAttribute('data-cvd','1');else root.removeAttribute('data-cvd');cb.setAttribute('aria-pressed',String(cv));try{localStorage.setItem('gs-cvd',cv?'1':'0');}catch(e){}};
    cb.onclick=()=>{cv=!cv;applyCvd();};applyCvd();}
  const hb=$('#helpBtn');if(hb){hb.onclick=()=>openHelp(globalHelp(),hb);}}
GS.boot=boot;GS.interpMarkdown=interpMarkdown;GS.printBlocks=printBlocks;
GS.draw={hbars:hbars,heat:heat,dotwhisker:dotwhisker,funnel:funnel,ring:ring,gridX:gridX,gridY:gridY,axisX:axisX,axisY:axisY,scatter:scatter,lineBand:lineBand,layoutTree:layoutTree,drawTree:drawTree,table:table,legend:legend,linear:linear,band:band,ticks:ticks,extent:extent,fmt:fmt,tip:tip,hover:hover,H:H,S:S,esc:esc,csvDownload:csvDownload,csvText:csvText,csvBundle:csvBundle,svgDownload:svgDownload,pngDownload:pngDownload,catColor:catColor};
document.addEventListener('DOMContentLoaded',()=>{if(window.GS_AUTOBOOT!==false)boot();});
})();
