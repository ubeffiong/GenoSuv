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
GS.pack=def=>{GS.packs[def.id]=def;};
GS.renderer=(type,fn)=>{GS.renderers[type]=fn;};
GS.on=(ev,fn)=>{(GS.listeners[ev]=GS.listeners[ev]||[]).push(fn);};
GS.emit=(ev,v)=>{GS.state[ev]=v;(GS.listeners[ev]||[]).forEach(f=>f(v));};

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
  const wrap=H('div',{class:'scroll'},el);const tb=H('table',{class:'t'},wrap);const hr=H('tr',null,H('thead',null,tb));t.columns.forEach(c=>H('th',{scope:'col'},hr,c));
  const body=H('tbody',null,tb);const bars=new Set(opts.bars||[]);
  t.rows.forEach(r=>{const tr=H('tr',null,body);r.forEach((v,i)=>{const td=H('td',null,tr);if(bars.has(i)&&v!==''&&v!=null){td.className='bar';H('i',{style:'width:'+Math.max(0,Math.min(100,100*v/(opts.barMax||100)))+'%'},td);H('span',null,td,fmt.n(v));}else td.textContent=typeof v==='number'?fmt.n(v):v;});});}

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
  if(data.caption)H('p',{class:'cap'},sec,data.caption);if(data.interp&&data.status==='ok'&&data.interp.reading&&data.interp.reading.length)H('p',{class:'live'},sec,data.interp.reading[0]);
  const chart=H('div',{class:'chart'},sec);const tab=H('div',{class:'tabular',hidden:''},sec);
  if(data.status!=='ok'){notAssessed(chart,data);return;}
  const ctx=makeCtx(pack,data);ctx.wide=wide;const rfn=def.render||GS.renderers[data.type];
  try{if(!rfn)throw new Error('no renderer for '+data.type);rfn(chart,data,ctx);}catch(e){chart.innerHTML='';notAssessed(chart,{status:'not_assessed',need:'this panel could not be drawn ('+e.message+')'});console.error(def.id,e);}
  if(data.note)H('div',{class:'note'},sec,data.note);
  if(data.table){table(tab,data.table);
    const bt=H('button',{type:'button','aria-pressed':'false','aria-controls':'t-'+def.id},tools,'Table');tab.id='t-'+def.id;
    bt.onclick=()=>{const on=bt.getAttribute('aria-pressed')==='true';bt.setAttribute('aria-pressed',String(!on));chart.hidden=!on?true:false;tab.hidden=on;};
    const name=(pack.id+'_'+def.id);H('button',{type:'button','aria-label':'Download '+(data.title||def.id)+' as CSV'},tools,'CSV').onclick=()=>csvDownload(data.table,name);
    const sv=()=>chart.querySelector('svg');H('button',{type:'button','aria-label':'Download chart as SVG'},tools,'SVG').onclick=()=>{const s=sv();if(s)svgDownload(s,name);};
    H('button',{type:'button','aria-label':'Download chart as PNG'},tools,'PNG').onclick=()=>{const s=sv();if(s)pngDownload(s,name);};}
}

/* ---------- shared renderers ---------- */
/* horizontal bars: rows [{label,value,se?,n?}] */
function hbars(el,ctx,rows,o){o=o||{};const W=o.W||640,lm=o.lm||170,rm=60,rh=o.rh||24,H0=rows.length*rh+34;const svg=ctx.svg(el,W,H0,o.aria||'bar chart');
  const max=o.max||Math.max(...rows.map(r=>(r.value!=null?r.value:0)+(r.se||0)),o.ref||0,1e-9)*1.08,min=o.min!=null?o.min:0;const x=linear(min,max,lm,W-rm);
  const g=S('g',{class:'grid'},svg);x.ticks(5).forEach(v=>S('line',{x1:x(v),x2:x(v),y1:0,y2:rows.length*rh},g));
  rows.forEach((r,i)=>{const y=i*rh+4,bh=rh-10;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,(()=>{const m=Math.floor((lm-10)/6);return r.label.length>m?r.label.slice(0,m-1)+'…':r.label;})());
    if(r.value==null)return;const x0=x(Math.max(min,0)),x1=x(r.value);const col=o.color?o.color(r):'var(--c1)';
    const bar=S('rect',{x:Math.min(x0,x1),y:y,width:Math.max(1,Math.abs(x1-x0)),height:bh,rx:3,style:'fill:'+col},svg);bar.setAttribute('tabindex','0');
    hover(bar,()=>'<b>'+esc(r.label)+'</b><br>'+(o.unit?esc(o.unit)+': ':'')+fmt.n(r.value)+(r.se!=null?' ± '+fmt.n(r.se)+' (SE)':'')+(r.n!=null?'<br>n = '+fmt.n(r.n):''));
    if(r.se){S('line',{x1:x(r.value-r.se),x2:x(r.value+r.se),y1:y+bh/2,y2:y+bh/2,stroke:'var(--ink)','stroke-width':1.5},svg);}
    S('text',{x:x1+6,y:y+bh/2+4,class:'mut'},svg,(o.fmt||fmt.n)(r.value));});
  if(o.ref!=null){const xr=x(o.ref);S('line',{x1:xr,x2:xr,y1:-2,y2:rows.length*rh,stroke:'var(--c8)','stroke-dasharray':'4 3','stroke-width':1.3},svg);S('text',{x:xr+4,y:rows.length*rh+12,style:'fill:var(--c8)'},svg,o.refLabel||('= '+o.ref));}
  if(o.threshold!=null){const xr=x(o.threshold);S('line',{x1:xr,x2:xr,y1:-2,y2:rows.length*rh,stroke:'var(--warn)','stroke-dasharray':'4 3','stroke-width':1.3},svg);}
  axisX(svg,x,rows.length*rh+2,{x2:W-rm,format:o.axisFmt,cx:(lm+W-rm)/2,label:o.unit});return svg;}

GS.renderer('bars',(el,d,c)=>hbars(el,c,d.rows.map(r=>({label:r.label,value:r.mean,se:r.se,n:r.n})),{unit:d.unit,ref:d.ref,aria:d.title}));
GS.renderer('barspct',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');hbars(el,c,d.rows.map(r=>({label:r.label,value:r.value,n:r.n})),{max:100,unit:'% of records',threshold:d.threshold,fmt:v=>v.toFixed(1)+'%',color:r=>r.value<(d.threshold||0)?'var(--c4)':'var(--c1)'});legend(el,[{color:'var(--c1)',label:'at or above '+d.threshold+'%'},{color:'var(--c4)',label:'below '+d.threshold+'% (flagged)'}]);});
GS.renderer('barsn',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');hbars(el,c,d.rows,{unit:'genomes',fmt:v=>String(v),lm:260});});
GS.renderer('barsgrid',(el,d,c)=>{const g=H('div',{class:'grid'},el);d.charts.forEach(ch=>{const cell=H('div',{class:'c4',style:'grid-column:span 4'},g);H('div',{class:'mut',style:'font-size:11.5px;font-weight:700;margin-bottom:2px'},cell,ch.title);hbars(cell,c,ch.rows.map(r=>({label:r.label,value:r.mean,se:r.se,n:r.n})),{W:420,lm:110,max:100,unit:d.unit,fmt:v=>v.toFixed(0)+'%',rh:26});});});

/* heat map / matrix. rows,cols labels; vals: heat -> rows[{label,vals}], matrix -> cells[][] numbers or '<k' strings */
function heat(el,c,rowsL,cols,cell,o){const cw=Math.max(38,Math.min(90,520/cols.length)),rh=24,lm=Math.max(90,Math.min(210,Math.max(...rowsL.map(r=>r.length))*6.2+14)),W=lm+cw*cols.length+30,Ht=60+rh*rowsL.length+(o.legend?36:0);
  const svg=c.svg(el,Math.max(W,320),Ht,o.aria||'heat map');svg.style.maxWidth=Math.max(W,320)+'px';const dom=o.domain;
  cols.forEach((cl,j)=>S('text',{x:lm+cw*j+cw/2,y:36,'text-anchor':'middle',class:'lbl'},svg,cl.length>12?cl.slice(0,11)+'…':cl));
  if(o.col_title)S('text',{x:lm+cw*cols.length/2,y:14,'text-anchor':'middle',class:'mut'},svg,o.col_title);
  rowsL.forEach((rl,i)=>{S('text',{x:lm-8,y:50+rh*i+rh/2+3,'text-anchor':'end',class:'lbl'},svg,rl.length>30?rl.slice(0,29)+'…':rl);
    cols.forEach((cl,j)=>{const v=cell(i,j);const num=typeof v==='number';const t=num&&dom?Math.max(0,Math.min(1,(v-dom[0])/((dom[1]-dom[0])||1))):0;
      const fill=!num?'var(--c-none)':(v===0?'var(--panel)':'color-mix(in srgb, var(--s550) '+Math.round(8+t*92)+'%, var(--panel))');
      const r=S('rect',{x:lm+cw*j+1,y:50+rh*i+1,width:cw-2,height:rh-2,rx:3,style:'fill:'+fill+';stroke:'+((o.diag&&o.diag[i]&&o.diag[i][j])?'var(--ink)':'var(--line)')+';stroke-width:'+((o.diag&&o.diag[i]&&o.diag[i][j])?1.6:0.6)},svg);r.setAttribute('tabindex','0');
      const txt=num?(v===0?'':(o.fmt?o.fmt(v):fmt.n(v))):(v||'');if(txt!=='')S('text',{x:lm+cw*j+cw/2,y:50+rh*i+rh/2+4,'text-anchor':'middle',style:'fill:'+(num&&t>0.55?'#fff':'var(--ink)')+';font-size:10.5px'},svg,String(txt));
      hover(r,()=>'<b>'+esc(rl)+(o.sep||' × ')+esc(cl)+'</b><br>'+(num?(o.fmt?o.fmt(v):fmt.n(v)):esc(v||''))+(o.unit&&num?'<br>'+esc(o.unit):''));});});
  if(o.row_title)S('text',{x:4,y:44,class:'mut'},svg,o.row_title);return svg;}
GS.renderer('heat',(el,d,c)=>{if(!d.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');heat(el,c,d.rows.map(r=>r.label),d.cols,(i,j)=>d.rows[i].vals[j],{domain:d.domain,unit:d.unit,fmt:v=>v.toFixed(2),aria:d.title,col_title:null});});
GS.renderer('matrix',(el,d,c)=>{const nums=[].concat(...d.cells).filter(v=>typeof v==='number');const mx=Math.max(1,...nums);
  if(d.concordant)H('div',{class:'mut',style:'margin-bottom:6px'},el,'Concordant (diagonal): '+d.concordant);
  heat(el,c,d.rows,d.cols,(i,j)=>d.cells[i][j],{domain:[0,mx],diag:d.diag,col_title:d.col_title,row_title:d.row_title,sep:' / ',fmt:d.numeric?(v=>v.toFixed(1)):null,aria:d.title});
  if(d.interpretation)H('div',{class:'note'},el,d.interpretation);if(d.caveat)H('div',{class:'note warn'},el,d.caveat);});

/* stacked proportions */
GS.renderer('stackpct',(el,d,c)=>{legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const W=640,lm=130,rm=60,rh=26,Ht=d.rows.length*rh+10;const svg=c.svg(el,W,Ht,d.title||'composition');const sel={};
  d.rows.forEach((r,i)=>{const y=i*rh+3,bh=rh-8;const lab=S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.length>18?r.group.slice(0,17)+'…':r.group);let x=lm;const tot=Object.values(r.parts).reduce((a,b)=>a+b,0);
    const order=d.cats.filter(k=>r.parts[k]);order.forEach(k=>{const w=(W-lm-rm)*r.parts[k]/tot;const rc=S('rect',{x:x,y:y,width:Math.max(0.5,w-1),height:bh,rx:2,style:'fill:'+c.catColor(k)},svg);rc.setAttribute('tabindex','0');
      hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k]+' of '+r.total+' ('+(100*r.parts[k]/tot).toFixed(0)+'%)');if(d.drill)rc.style.cursor='pointer';
      rc.addEventListener('click',()=>GS.emit('drill',r.group));x+=w;});
    S('text',{x:W-rm+6,y:y+bh/2+4,class:'mut'},svg,'n='+r.total);});});
GS.renderer('stackperiod',(el,d,c)=>{legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})));const n=d.periods.length,W=Math.max(640,n*34+90),Ht=300,lm=44,tm=10,bm=56;const svg=c.svg(el,W,Ht,d.title||'composition over time');
  const sc=linear(0,1,Ht-bm,tm);gridY(svg,sc,lm,W-10,4);axisY(svg,sc,lm,{format:v=>Math.round(v*100)+'%',ticks:[0,.25,.5,.75,1],cy:(Ht-bm+tm)/2});
  const bw=(W-lm-10)/n;const defs=S('defs',null,svg);const pt=S('pattern',{id:'hatch',width:6,height:6,patternUnits:'userSpaceOnUse',patternTransform:'rotate(45)'},defs);S('rect',{width:6,height:6,fill:'var(--panel)'},pt);S('line',{x1:0,y1:0,x2:0,y2:6,stroke:'var(--c-other)','stroke-width':2},pt);
  d.periods.forEach((p,i)=>{const x=lm+i*bw+2;if(p.hidden){const r=S('rect',{x:x,y:tm,width:bw-4,height:Ht-bm-tm,class:'hatch',style:'opacity:.7'},svg);r.setAttribute('tabindex','0');hover(r,()=>'<b>'+esc(p.label)+'</b><br>fewer than k genomes: not shown');}
    else{const tot=Object.values(p.parts).reduce((a,b)=>a+b,0);let y=Ht-bm;d.cats.filter(k=>p.parts[k]).forEach(k=>{const h=(Ht-bm-tm)*p.parts[k]/tot;const r=S('rect',{x:x,y:y-h+1,width:bw-4,height:Math.max(0.5,h-2),rx:2,style:'fill:'+c.catColor(k)},svg);r.setAttribute('tabindex','0');hover(r,()=>'<b>'+esc(p.label)+'</b><br>'+esc(k)+': '+p.parts[k]+' of '+p.total);y-=h;});
      S('text',{x:x+(bw-4)/2,y:tm+9-6,'text-anchor':'middle',class:'mut',style:'font-size:9.5px'},svg,'n='+p.total);}
    if(n<=24||i%Math.ceil(n/18)===0)S('text',{x:x+(bw-4)/2,y:Ht-bm+14,'text-anchor':'end',transform:'rotate(-40 '+(x+(bw-4)/2)+' '+(Ht-bm+14)+')',class:'mut'},svg,p.label);});});

/* tiles (state tile map) */
GS.renderer('tiles',(el,d,c)=>{legend(el,d.cats.map(k=>({color:c.catColor(k),label:k})).concat([{color:'var(--c-mixed)',label:'no category above half'},{color:'var(--c-none)',label:'fewer than k (not shown)',stroke:1}]));
  const T=58,G=5,per=Math.max(...d.zones.map(z=>z.tiles.length)),cols=Math.min(per,8),W=Math.max(420,cols*(T+G)+130);let Y=6;const rowsN=d.zones.reduce((a,z)=>a+Math.ceil(z.tiles.length/cols),0);const Ht=rowsN*(T+G)+d.zones.length*6+12;const svg=c.svg(el,W,Ht,d.title||'tile map');
  d.zones.forEach(z=>{S('text',{x:0,y:Y+13,class:'lbl',style:'font-weight:700;font-size:11px'},svg,z.zone);const nr=Math.ceil(z.tiles.length/cols);
    z.tiles.forEach((t,i)=>{const x=122+(i%cols)*(T+G),y=Y+Math.floor(i/cols)*(T+G);const fill=t.state==='data'?c.catColor(t.dom):t.state==='pooled'?'var(--c-none)':'transparent';const g=S('g',null,svg);
      const r=S('rect',{x:x,y:y,width:T,height:T,rx:7,style:'fill:'+fill+';stroke:'+(t.state==='none'?'var(--line)':'var(--panel)')+';stroke-dasharray:'+(t.state==='none'?'3 3':'0')},g);g.setAttribute('tabindex','0');
      S('text',{x:x+T/2,y:y+T/2-1,'text-anchor':'middle',style:'font-weight:700;font-size:12px;fill:'+(t.state==='data'&&t.dom!=='mixed'?'#fff':'var(--ink)')},g,t.abbr);
      if(t.state==='data')S('text',{x:x+T/2,y:y+T/2+13,'text-anchor':'middle',style:'font-size:10.5px;fill:'+(t.dom!=='mixed'?'#fff':'var(--ink2)')},g,'n='+t.n);if(t.state==='pooled')S('text',{x:x+T/2,y:y+T/2+13,'text-anchor':'middle',style:'font-size:10.5px'},g,'<k');
      hover(g,()=>'<b>'+esc(t.name)+'</b>'+(t.state==='data'?'<br>'+t.n+' genomes<br>'+Object.entries(t.parts).map(([k,v])=>esc(k)+': '+v).join('<br>'):t.state==='pooled'?'<br>fewer than k genomes (pooled, not shown)':'<br>no genomes'));});
    Y+=nr*(T+G)+6;});});
GS.renderer('drill',(el,d,c)=>{const states=Object.keys(d.states);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=GS.state.drill&&d.states[GS.state.drill]?GS.state.drill:states[0];
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));legend(box,d.cats.map(k=>({color:c.catColor(k),label:k})));const rows=d.states[cur];const W=620,lm=120,rh=24;const svg=c.svg(box,W,rows.length*rh+8,'composition in '+cur);
    rows.forEach((r,i)=>{const y=i*rh+3,bh=rh-8;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,r.group.slice(0,18));let x=lm;const tot=Object.values(r.parts).reduce((a,b)=>a+b,0);d.cats.filter(k=>r.parts[k]).forEach(k=>{const w=(W-lm-50)*r.parts[k]/tot;const rc=S('rect',{x:x,y:y,width:Math.max(.5,w-1),height:bh,rx:2,style:'fill:'+c.catColor(k)},svg);hover(rc,()=>'<b>'+esc(r.group)+'</b><br>'+esc(k)+': '+r.parts[k]+' of '+r.total);x+=w;});S('text',{x:W-44,y:y+bh/2+4,class:'mut'},svg,'n='+r.total);});}
  states.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;GS.emit('drill',s);draw();};});draw();GS.on('drill',s=>{if(d.states[s]&&s!==cur){cur=s;draw();}});});

/* categorical table with optional inline bars */
GS.renderer('table',(el,d,c)=>{if(!d.table.rows.length)return H('div',{class:'empty'},el,d.empty_text||'Nothing to show.');table(el,d.table,{bars:d.bars,barMax:d.bar_max});});

/* line + band plots (rarefaction, profile) */
function lineBand(el,c,o){const W=o.W||(c.wide>=12?980:640),Ht=o.h||280,lm=48,rm=14,tm=12,bm=40;const svg=c.svg(el,W,Ht,o.aria||'line chart');const xs=o.x;const x=linear(Math.min(...xs),Math.max(...xs),lm,W-rm);const ys=[].concat(...o.series.map(s=>(s.hi||s.y)));const y=linear(o.ymin!=null?o.ymin:0,o.ymax!=null?o.ymax:Math.max(...ys)*1.08,Ht-bm,tm);
  gridY(svg,y,lm,W-rm,5);axisY(svg,y,lm,{label:o.ylabel,cy:(Ht-bm+tm)/2,format:o.yfmt});axisX(svg,x,Ht-bm,{x2:W-rm,label:o.xlabel,cx:(lm+W-rm)/2,format:o.xfmt});
  o.series.forEach(s=>{if(s.lo){const up=xs.map((v,i)=>x(v)+','+y(s.hi[i])),dn=xs.map((v,i)=>x(v)+','+y(s.lo[i])).reverse();S('polygon',{points:up.concat(dn).join(' '),style:'fill:'+s.color+';opacity:.18'},svg);}
    const pl=S('polyline',{points:xs.map((v,i)=>x(v)+','+y(s.y[i])).join(' '),fill:'none',style:'stroke:'+s.color,'stroke-width':2,'stroke-linejoin':'round'},svg);});
  const ov=S('rect',{x:lm,y:tm,width:W-lm-rm,height:Ht-bm-tm,fill:'transparent'},svg);ov.addEventListener('mousemove',e=>{const r=svg.getBoundingClientRect();const px=(e.clientX-r.left)/r.width*W;let bi=0,bd=1e9;xs.forEach((v,i)=>{const dd=Math.abs(x(v)-px);if(dd<bd){bd=dd;bi=i;}});tip.show(e,'<b>'+(o.xname||'x')+' '+fmt.n(xs[bi])+'</b><br>'+o.series.map(s=>esc(s.label)+': '+fmt.n(s.y[bi])+(s.lo?' ('+fmt.n(s.lo[bi])+' to '+fmt.n(s.hi[bi])+')':'')).join('<br>'));});ov.addEventListener('mouseleave',tip.hide);
  legend(el,o.series.map(s=>({color:s.color,label:s.label})));return svg;}
GS.renderer('rarefaction',(el,d,c)=>{const r=d.data,ser=[{label:d.cat_name.split(' (')[0]+' categories',color:'var(--c1)',y:r.lin.mid,lo:r.lin.lo,hi:r.lin.hi}];if(r.hap)ser.push({label:'Distinct sequences ('+r.hap.segment+')',color:'var(--c2)',y:r.hap.mid,lo:r.hap.lo,hi:r.hap.hi});
  lineBand(el,c,{x:r.x,series:ser,xlabel:'genomes sampled (random order)',ylabel:'distinct types',xname:'Genomes',aria:'rarefaction curves'});});
GS.renderer('profile',(el,d,c)=>{const segs=Object.keys(d.segments);const cols=['var(--c1)','var(--c2)','var(--c3)'];const o0=d.segments[segs[0]];const xs=o0.mid.map((_,i)=>i+1);
  lineBand(el,c,{x:xs,series:segs.map((s,i)=>({label:s+' (n='+d.segments[s].n+')',color:cols[i%3],y:d.segments[s].mid,lo:d.segments[s].lo,hi:d.segments[s].hi})),xlabel:'position along the segment (50 bins, 5\' to 3\')',ylabel:'share of positions called',ymin:0,ymax:1,yfmt:v=>Math.round(v*100)+'%',xname:'Bin',aria:'called positions along each segment'});});

/* histogram per segment */
GS.renderer('hist',(el,d,c)=>{const segs=Object.keys(d.data);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=segs[0];const cols={};segs.forEach((s,i)=>cols[s]='var(--c'+(i%3+1)+')');
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));const h=d.data[cur],st=d.stats[cur];const W=640,Ht=270,lm=48,rm=14,tm=12,bm=40;const svg=c.svg(box,W,Ht,'distribution of pairwise distance, '+cur);
    const x=linear(h.edges[0],h.edges[h.edges.length-1],lm,W-rm),y=linear(0,Math.max(...h.counts)*1.08,Ht-bm,tm);gridY(svg,y,lm,W-rm,4);axisY(svg,y,lm,{label:'pairs',cy:(Ht-bm+tm)/2});axisX(svg,x,Ht-bm,{x2:W-rm,label:'p-distance (differences per site compared)',cx:(lm+W-rm)/2,format:v=>v.toFixed(3)});
    h.counts.forEach((n,i)=>{const r=S('rect',{x:x(h.edges[i])+0.5,y:y(n),width:Math.max(1,x(h.edges[i+1])-x(h.edges[i])-1),height:Ht-bm-y(n),rx:2,style:'fill:'+cols[cur]},svg);hover(r,()=>'<b>'+h.edges[i].toFixed(4)+' to '+h.edges[i+1].toFixed(4)+'</b><br>'+fmt.n(n)+' pairs');});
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
GS.renderer('scatter',(el,d,c)=>{const segs=Object.keys(d.segments);const row=H('div',{class:'btnrow'},el);const box=H('div',null,el);let cur=segs[0];const stCol={PASS:'var(--c3)',PARTIAL:'var(--c4)'};
  function draw(){box.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===cur)));const s=d.segments[cur];legend(box,[{color:'var(--c3)',label:'PASS'},{color:'var(--c4)',label:'PARTIAL'},{color:'var(--c8)',label:'other'}]);
    scatter(box,c,s.points,{xlabel:'Ct ('+s.ct_col+')',ylabel:cur+' completeness',ydom:[0,1.02],yfmt:v=>Math.round(v*100)+'%',color:p=>stCol[p[2]]||'var(--c8)',tip:p=>'Ct '+p[0]+'<br>'+Math.round(p[1]*100)+'% complete · '+(p[2]||'')});
    H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,cur+': n='+s.n+(s.rho!=null?' · Spearman rho '+s.rho.toFixed(2):''));}
  segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s);b.onclick=()=>{cur=s;draw();};});draw();});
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
GS.renderer('novelty',(el,d,c)=>{table(el,{columns:['Class'].concat(d.segments),rows:d.rows.map(r=>[r.label].concat(d.segments.map(s=>r.counts[s])))},{});if(d.nextclade){H('div',{class:'mut',style:'margin:10px 0 4px;font-weight:700'},el,'Nextclade QC status');table(el,{columns:['Status','Genomes'],rows:Object.entries(d.nextclade)});}});
GS.renderer('tiers',(el,d,c)=>{const segs=d.segments,W=640,lm=70,rh=34,Ht=segs.length*rh+60;const svg=c.svg(el,W,Ht,'quality tiers');const tc=['var(--s700)','var(--s550)','var(--s250)','var(--s100)'];legend(el,d.labels.map((l,i)=>({color:tc[i],label:l,stroke:1})));
  segs.forEach((s,i)=>{const y=i*rh+8,bh=rh-10;S('text',{x:lm-8,y:y+bh/2+4,'text-anchor':'end',class:'lbl'},svg,s);const tot=d.counts[s].reduce((a,b)=>a+b,0)||1;let x=lm;d.counts[s].forEach((n,j)=>{const w=(W-lm-20)*n/tot;if(!n)return;const r=S('rect',{x:x,y:y,width:Math.max(.5,w-2),height:bh,rx:3,style:'fill:'+tc[j]+';stroke:var(--line);stroke-width:.5'},svg);hover(r,()=>'<b>'+s+' · '+d.labels[j]+'</b><br>'+n+' of '+tot+' ('+(100*n/tot).toFixed(0)+'%)');if(w>26)S('text',{x:x+w/2-1,y:y+bh/2+4,'text-anchor':'middle',style:'font-size:10.5px;fill:'+(j<2?'#fff':'var(--ink)')},svg,String(n));x+=w;});});});
GS.renderer('mantel',(el,d,c)=>{Object.keys(d.segments).forEach(seg=>{const s=d.segments[seg];H('div',{class:'mut',style:'font-weight:700;margin:6px 0 4px'},el,seg+' segment');const g=H('div',{class:'cards'},el);
  [['Mantel r',s.r!=null?s.r.toFixed(3):'n/a',(s.method||'')+' · '+(s.kind||'')],['One-sided p',fmt.p(s.p_one),'permutation test'],['Genomes / pairs',fmt.n(s.n)+' / '+fmt.n(s.pairs),''],['Mean distance, same place',s.within!=null?s.within.toFixed(4):'n/a','between genomes from one state'],['Mean distance, different place',s.between!=null?s.between.toFixed(4):'n/a','between states']].forEach(x=>{const k=H('div',{class:'card'},g);H('div',{class:'l'},k,x[0]);H('div',{class:'v'},k,x[1]);H('div',{class:'i'},k,x[2]);});
  if(s.caveat)H('div',{class:'note warn'},el,s.caveat);});});
GS.renderer('casesseq',(el,d,c)=>{const n=d.rows.length,W=Math.max(640,n*40+100),Ht=300,lm=52,rm=52,tm=12,bm=54;const svg=c.svg(el,W,Ht,'genomes sequenced against reported cases');const ym=Math.max(1,...d.rows.map(r=>r.seq||0)),cm=Math.max(1,...d.rows.map(r=>r.cases||0));
  const y=linear(0,ym*1.1,Ht-bm,tm),y2=linear(0,cm*1.1,Ht-bm,tm);gridY(svg,y,lm,W-rm,4);axisY(svg,y,lm,{label:'genomes',cy:(Ht-bm+tm)/2});const bw=(W-lm-rm)/n;
  d.rows.forEach((r,i)=>{const x=lm+i*bw+3;if(r.seq!=null){const rc=S('rect',{x:x,y:y(r.seq),width:bw-6,height:Ht-bm-y(r.seq),rx:3,style:'fill:var(--c1)'},svg);hover(rc,()=>'<b>'+esc(r.label)+'</b><br>'+r.seq+' genomes'+(r.cases!=null?'<br>'+r.cases+' cases':'')+(r.frac!=null?'<br>'+(100*r.frac).toFixed(1)+'% sequenced':''));}
    if(n<=20||i%Math.ceil(n/14)===0)S('text',{x:x+(bw-6)/2,y:Ht-bm+14,'text-anchor':'end',transform:'rotate(-40 '+(x+(bw-6)/2)+' '+(Ht-bm+14)+')',class:'mut'},svg,r.label);});
  const pts=d.rows.map((r,i)=>r.cases!=null?[lm+i*bw+bw/2,y2(r.cases)]:null).filter(Boolean);S('polyline',{points:pts.map(p=>p.join(',')).join(' '),fill:'none',style:'stroke:var(--c2)','stroke-width':2.2},svg);pts.forEach(p=>S('circle',{cx:p[0],cy:p[1],r:3.4,style:'fill:var(--c2);stroke:var(--panel);stroke-width:1.5'},svg));
  S('text',{x:W-rm+8,y:tm+8,class:'mut'},svg,'cases (max '+fmt.n(cm)+')');legend(el,[{color:'var(--c1)',label:'genomes sequenced (left axis)'},{color:'var(--c2)',label:'reported cases (right scale, own axis)'}]);});
GS.renderer('module',(el,d,c)=>{const w=H('div',{class:'mod'},el);(d.caveats||[]).forEach(cv=>{H('h3',null,w,cv.name);H('pre',null,w,cv.text);});(d.files||[]).forEach(f=>{H('h3',null,w,f.name+(f.n_rows>f.rows.length?' (first '+f.rows.length+' of '+f.n_rows+' rows)':''));table(w,{columns:f.columns,rows:f.rows});});});

/* trees */
function layoutTree(nodes){const ch=nodes.map(()=>[]);nodes.forEach((n,i)=>{if(n[0]>=0)ch[n[0]].push(i);});const order=[];const depth=new Array(nodes.length).fill(0);const st=[0];const pre=[];while(st.length){const i=st.pop();pre.push(i);for(let j=ch[i].length-1;j>=0;j--){depth[ch[i][j]]=depth[i]+nodes[ch[i][j]][1];st.push(ch[i][j]);}}
  const y=new Array(nodes.length).fill(0);let leaf=0;const post=pre.slice().reverse();post.forEach(i=>{if(!ch[i].length){y[i]=leaf++;order.push(i);}else y[i]=ch[i].reduce((a,j)=>a+y[j],0)/ch[i].length;});return{ch,depth,y,leaves:order,nleaf:leaf,maxd:Math.max(...depth,1e-12)};}
function drawTree(svg,nodes,L,x0,x1,y0,rh,dir,colorOf,opt){opt=opt||{};const sx=v=>dir>0?x0+(v/L.maxd)*(x1-x0):x0-(v/L.maxd)*(x0-x1);const yy=i=>y0+L.y[i]*rh+rh/2;
  nodes.forEach((n,i)=>{const p=n[0];if(p<0)return;S('line',{x1:sx(L.depth[p]),x2:sx(L.depth[i]),y1:yy(i),y2:yy(i),style:'stroke:var(--ink2)','stroke-width':0.9},svg);});
  L.ch.forEach((cs,i)=>{if(cs.length>1){const ys=cs.map(yy);S('line',{x1:sx(L.depth[i]),x2:sx(L.depth[i]),y1:Math.min(...ys),y2:Math.max(...ys),style:'stroke:var(--ink2)','stroke-width':0.9},svg);
      if(nodes[i][2]!=null&&opt.support){const t=S('circle',{cx:sx(L.depth[i]),cy:(Math.min(...ys)+Math.max(...ys))/2,r:2.2,style:'fill:var(--muted)',opacity:nodes[i][2]>=90?0.9:0.35},svg);hover(t,()=>'support '+nodes[i][2]);}}});
  L.leaves.forEach(i=>{const n=nodes[i];const col=colorOf(n);const r=S('circle',{cx:sx(L.depth[i]),cy:yy(i),r:Math.max(1.6,Math.min(4,rh*0.42)),style:'fill:'+col+';stroke:var(--panel);stroke-width:.6'},svg);r.setAttribute('tabindex','0');hover(r,()=>'<b>'+esc(n[3])+'</b>'+(n[6]?' (reference)':'')+'<br>'+esc(opt.catName||'category')+': '+esc(n[4]||'')+'<br>state: '+esc(n[5]||''));
    if(opt.labels&&rh>=9)S('text',{x:sx(L.depth[i])+(dir>0?6:-6),y:yy(i)+3,'text-anchor':dir>0?'start':'end',style:'font-size:'+Math.min(9,rh-1)+'px'},svg,n[3]);});}
GS.renderer('tree',(el,d,c)=>{const segs=d.segments;const row=H('div',{class:'btnrow'},el);const row2=H('div',{class:'btnrow'},el);const lg=H('div',null,el);const box=H('div',null,el);let seg=segs[0],by='cat';const tr=c.shared.trees;
  function draw(){box.innerHTML='';lg.innerHTML='';[...row.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.s===seg)));[...row2.children].forEach(b=>b.setAttribute('aria-pressed',String(b.dataset.m===by)));const nodes=tr[seg].nodes;const L=layoutTree(nodes);
    const placeCats=[...new Set(nodes.filter(n=>n[3]!==null&&n[5]).map(n=>n[5]))].sort();const idx=n=>n[6]?-1:placeCats.indexOf(n[5]);const pcol=n=>n[6]?'var(--c-ref)':(n[5]==='Other'||n[5]==='Unknown')?'var(--c-other)':'var(--c'+(Math.min(idx(n),6)+1)+')';
    const colorOf=n=>n[6]?'var(--c-ref)':by==='cat'?c.catColor(n[4]):pcol(n);
    legend(lg,(by==='cat'?c.cats.concat(nodes.some(n=>n[3]&&!n[6]&&c.cats.indexOf(n[4])<0)?['Other']:[]).map(k=>({color:c.catColor(k),label:k})):placeCats.slice(0,7).map((p,i)=>({color:(p==='Other'||p==='Unknown')?'var(--c-other)':'var(--c'+(i+1)+')',label:p}))).concat(nodes.some(n=>n[6])?[{color:'var(--c-ref)',label:'reference genome'}]:[]));
    const W=780,rh=Math.max(3,Math.min(14,560/L.nleaf)),Ht=L.nleaf*rh+40;const svg=c.svg(box,W,Ht,'phylogenetic tree of the '+seg+' segment');drawTree(svg,nodes,L,16,W-(rh>=9?120:20),14,rh,1,colorOf,{labels:true,catName:d.cat_name,support:true});
    const wpx=W-(rh>=9?136:36);const sv=[0.0001,0.0005,0.001,0.005,0.01,0.05,0.1].find(v=>v/L.maxd*wpx>=40&&v/L.maxd*wpx<=wpx*0.3)||0.001;const sl=sv/L.maxd*wpx;S('line',{x1:16,x2:16+sl,y1:Ht-8,y2:Ht-8,style:'stroke:var(--ink)','stroke-width':2},svg);S('text',{x:18,y:Ht-12,class:'mut',style:'font-size:9.5px'},svg,sv+' substitutions per site');
    H('div',{class:'mut',style:'font-size:12px;margin-top:4px'},box,seg+': '+tr[seg].n_tips+' tips'+(by==='place'?' · states with fewer than k tips are pooled as Other':''));}
  segs.forEach(s=>{const b=H('button',{class:'btn',type:'button','data-s':s,'aria-pressed':'false'},row,s+' segment');b.onclick=()=>{seg=s;draw();};});
  [['cat','Colour by '+(d.cat_name.split(' (')[0].toLowerCase())],['place','Colour by state']].forEach(x=>{const b=H('button',{class:'btn',type:'button','data-m':x[0],'aria-pressed':'false'},row2,x[1]);b.onclick=()=>{by=x[0];draw();};});draw();});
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
function interpBtn(label,fn){const b=H('button',{type:'button',class:'hbtn ibtn','aria-haspopup':'dialog','aria-label':'Interpretation: '+label,title:'Interpretation: '+label},null);b.appendChild(helpQuestion());b.onclick=()=>fn(b);return b;}
function setLine(s){const v=s.value;return s.label+' ('+s.name+') = '+v+' - '+(s.is_default?'default':'changed from the default')+(s.note?'; '+s.note:'');}
function srcLine(s){return s.path+(s.step?': '+s.step+(s.program?' ('+s.program+')':''):'')+(s.found?'':' (looked for, not found)');}
function interpContent(pack,d){const c=d.interp,M=GS.data.meta,secs=[];
  if(c.state)secs.push({h:'Status in this run',p:(c.state==='insufficient'?'Too few records to say anything.':'Not assessed.')+' '+(c.need||'')+(c.setting?' To get it: '+c.setting+'.':'')});
  secs.push({h:'What it shows',p:rs(c.what)});secs.push({h:'Why this analysis',p:rs(c.why)});
  const how=c.how.map(rs);(c.settings||[]).forEach(s=>how.push(setLine(s)));secs.push({h:'How it is computed',items:how});
  const src=(c.sources||[]).map(srcLine);if(c.columns&&c.columns.length)src.push('Sample-table columns used: '+c.columns.join(', '));
  src.push('Pack: '+pack.title+'; GenoSuv '+M.version+'; parameters hash '+M.params_hash+(M.versions&&M.versions.length?'; tools: '+M.versions.slice(0,6).join('; '):''));
  secs.push({h:'Where the data come from',items:src.length>1?src:['No result file was read for this panel.'].concat(src)});
  secs.push({h:'What the values say now',items:c.reading});secs.push({h:'Significance: how to read the size of the values',items:c.significance.map(rs)});
  secs.push({h:'What it can inform',p:rs(c.informs)});secs.push({h:'Cautions',items:c.cautions.map(rs)});
  return {title:'Interpretation: '+(d.title||d.id),sections:secs};}
function interpMarkdown(){const D=GS.data,M=D.meta,o=['# Interpretation of the dashboard: '+M.run,'','Pathogen: '+M.pathogen.name+'. Generated '+M.generated+' with GenoSuv '+M.version+'; parameters hash '+M.params_hash+'.',''];
  D.packs.forEach(pack=>{o.push('## '+pack.title,'');pack.tabs.forEach(t=>{o.push('### '+t.title,'');t.panels.forEach(pid=>{const d=pack.panels[pid];if(!d||!d.interp)return;const c=d.interp;
    o.push('#### '+(d.title||pid),'','**What it shows.** '+rs(c.what),'','**Why this analysis.** '+rs(c.why),'','**How it is computed.**');c.how.forEach(x=>o.push('- '+rs(x)));
    if(c.settings&&c.settings.length){o.push('','Settings used:');c.settings.forEach(s=>o.push('- '+setLine(s)));}
    o.push('','**Where the data come from.**');if(c.sources&&c.sources.length)c.sources.forEach(s=>o.push('- '+srcLine(s)));else o.push('- no result file was read');if(c.columns&&c.columns.length)o.push('- sample-table columns used: '+c.columns.join(', '));
    o.push('','**What the values say now.**');c.reading.forEach(x=>o.push('- '+x));o.push('','**Significance.**');c.significance.forEach(x=>o.push('- '+rs(x)));
    o.push('','**What it can inform.** '+rs(c.informs),'','**Cautions.**');c.cautions.forEach(x=>o.push('- '+rs(x)));o.push('');});});});
  return o.join('\n');}
/* print: append a compact interpretation block to each visible panel, remove it afterwards (no hidden copy of 200 cards in the page) */
function printBlocks(){document.querySelectorAll('.tab.on section.panel').forEach(sec=>{const g=sec._gs;if(!g||!g.data.interp||sec.querySelector('.iprint'))return;const c=g.data.interp,b=H('div',{class:'iprint'},sec);
  const add=(h,t)=>{if(!t||(Array.isArray(t)&&!t.length))return;const p=H('p',null,b);H('b',null,p,h+' ');p.appendChild(document.createTextNode(Array.isArray(t)?t.join(' '):t));};
  add('What it shows.',rs(c.what));add('Why.',rs(c.why));add('How.',c.how.map(rs));add('Now.',c.reading);add('Significance.',c.significance.map(rs));add('Can inform.',rs(c.informs));add('Cautions.',c.cautions.map(rs));
  add('Data from.',(c.sources||[]).map(s=>s.path).join('; '));});}
function printClean(){document.querySelectorAll('.iprint').forEach(n=>n.remove());}
addEventListener('beforeprint',printBlocks);addEventListener('afterprint',printClean);
function tabHelp(pack,t){
  const M=GS.data.meta,pd=pack.panels||{},shows=[],limits=[];let ok=0,na=0,ins=0;
  (t.panels||[]).forEach(id=>{const d=pd[id];if(!d)return;const ttl=d.title||id;
    if(d.status==='ok'){ok++;shows.push(ttl+(d.caption?': '+firstSentence(d.caption):''));}
    else{if(d.status==='insufficient')ins++;else na++;shows.push(ttl+' (not drawn: see below)');limits.push(ttl+': '+(d.need||'its inputs are not available in this run')+(d.status==='insufficient'&&d.n!=null?' (available: '+d.n+')':''));}});
  const rules=(pack.rules||[]).map(r=>(r.title?r.title+'. ':'')+(r.text||''));
  const secs=[{h:'What this page shows',p:'The "'+t.title+'" page of the "'+pack.title+'" dashboard has '+(t.panels||[]).length+' panels. Each is computed from this run\'s own files; nothing is estimated for display.',items:shows}];
  if(rules.length)secs.push({h:'How to read it',items:rules});
  secs.push({h:'What can limit it',p:ok+' panel'+(ok===1?'':'s')+' drawn, '+na+' not assessed, '+ins+' with too few records to say anything.'+(limits.length?' A panel without its inputs says what it needs: that is an honest gap, not a fault.':''),items:limits});
  secs.push({h:'Privacy',items:privacyLines(M)});
  secs.push({h:'Tips',items:['Use the arrow keys, Home and End to move between pages (tabs).','The Table button shows the numbers behind a chart; CSV, SVG and PNG save them.','Hover or tab to a mark for its details.','Print gives one panel per block, without the buttons.']});
  return {title:t.title+' (help)',sections:secs};}
function globalHelp(){
  const D=GS.data,M=D.meta;
  return {title:'About this dashboard',sections:[
    {h:'What this page is',p:M.banner+' It was computed by GenoSuv from one run\'s own result files and works offline; it never contacts a server.'},
    {h:'Versions and provenance',items:['Run: '+M.run,'Pathogen profile: '+M.pathogen.name,'Samples: '+M.n_samples,'Generated: '+M.generated,'GenoSuv version: '+M.version,'Parameters hash: '+M.params_hash,'Dashboards on this page: '+D.packs.map(p=>p.title).join('; ')]},
    {h:'How suppression works',items:privacyLines(M)},
    {h:'Interpretation of every panel',p:'Each panel has a ? button beside its title that opens its interpretation: what it shows, why, how it is computed and with which settings, which files the numbers came from, what the values say now, how to read their size, what it can inform and the cautions.',action:{label:'Download interpretation (all panels, .md)',fn:()=>saveBlob(new Blob([interpMarkdown()],{type:'text/markdown;charset=utf-8'}),'interpretation_'+GS.data.meta.run+'.md')}},
    {h:'How to cite or compare it',p:'Quote the run name, the generated time, the GenoSuv version and the parameters hash. Two pages with the same hash were built with the same settings.'},
    {h:'Honest limits',items:['Results are exploratory unless a panel says it was checked against real data.','A panel that says "not assessed" lacks an input; "too few" means the records exist but are too few to say anything.','Association is not cause, and a screen is not a confirmation.']}]};}

/* ---------- page assembly ---------- */
function boot(){const el=$('#gs-data');GS.data=JSON.parse(el.textContent);const D=GS.data,M=D.meta;document.title=M.pathogen.name+' · '+M.run+' · genomic surveillance dashboard';
  $('#h1').textContent=M.pathogen.name+' — genomic surveillance';$('#hsub').textContent='Run '+M.run+' · '+M.n_samples+' samples · generated '+M.generated+' · GenoSuv '+M.version;$('#banner').textContent=M.banner;
  const packs=D.packs;const sel=$('#packSel');if(packs.length>1){sel.hidden=false;packs.forEach(p=>H('option',{value:p.id},sel,p.title));}
  let curPack=packs[0].id,curTab=null;
  function hashSet(){history.replaceState(null,'','#'+curPack+'/'+curTab);}
  function showPack(pid,tid){const pack=packs.find(p=>p.id===pid)||packs[0];curPack=pack.id;sel.value=pack.id;const def=GS.packs[pack.id]||{tabs:[]};const nav=$('#nav'),main=$('#main'),strip=$('#strip');nav.innerHTML='';main.innerHTML='';strip.innerHTML='';
    (pack.strip||[]).forEach(k=>{const d=H('div',{role:'listitem'},strip);H('div',{class:'v'},d,String(k.v));H('div',{class:'l'},d,k.l);});
    const tabs=pack.tabs;tabs.forEach((t,ti)=>{const jd=(def.tabs||[]).find(x=>x.id===t.id)||{panels:[]};const b=H('button',{type:'button',role:'tab',id:'tb-'+t.id,'aria-selected':'false','aria-controls':'tab-'+t.id,tabindex:'-1'},nav,t.title);
      const sec=H('div',{class:'tab',id:'tab-'+t.id,role:'tabpanel','aria-labelledby':'tb-'+t.id,'data-title':t.title},main);const th=H('div',{class:'tabhd'},sec);H('h2',{class:'tabtitle'},th,t.title);th.appendChild(helpBtn(t.title,b2=>openHelp(tabHelp(pack,t),b2),'hbtn'));const k=H('div',{class:'kpis',role:'list'},sec);makeCtx(pack,{}).kpi(k,t.kpis||[]);if(!(t.kpis||[]).length)k.remove();
      const g=H('div',{class:'grid'},sec);const wide={};(jd.panels||[]).forEach(p=>wide[p.id]=p);t.panels.forEach(pid=>renderPanel(pack,Object.assign({id:pid,wide:12},wide[pid]||{}),g));
      if(ti===tabs.length-1&&pack.rules&&pack.rules.length){const r=H('section',{class:'panel c12'},g);H('h2',null,r,'How to read this dashboard');const rg=H('div',{class:'rules'},r);pack.rules.forEach(x=>{const n=H('div',{class:'note'},rg);H('b',null,n,x.title+'. ');n.appendChild(document.createTextNode(x.text));});}
      b.onclick=()=>showTab(t.id);b.onkeydown=e=>{const bs=[...nav.children];let i=bs.indexOf(b);if(e.key==='ArrowRight')i=(i+1)%bs.length;else if(e.key==='ArrowLeft')i=(i-1+bs.length)%bs.length;else if(e.key==='Home')i=0;else if(e.key==='End')i=bs.length-1;else return;e.preventDefault();bs[i].focus();bs[i].click();};});
    showTab(tabs.some(t=>t.id===tid)?tid:tabs[0].id);}
  function showTab(id){curTab=id;[...$('#nav').children].forEach(b=>{const on=b.id==='tb-'+id;b.setAttribute('aria-selected',String(on));b.tabIndex=on?0:-1;});[...$('#main').children].forEach(s=>s.classList.toggle('on',s.id==='tab-'+id));hashSet();}
  sel.onchange=()=>showPack(sel.value);
  const h=(location.hash||'').replace('#','').split('/');showPack(h[0],h[1]);
  addEventListener('hashchange',()=>{const q=(location.hash||'').replace('#','').split('/');if(q[0]!==curPack)showPack(q[0],q[1]);else if(q[1]&&q[1]!==curTab)showTab(q[1]);});
  const ft=$('#foot');ft.textContent='Provenance: parameters hash '+M.params_hash+' · pathogen profile '+M.pathogen.id+' · k = '+M.k+' · place detail: '+M.geo_level+' · sample rows '+(M.show_ids?'show sample IDs (do not share this file)':'use anonymous labels (the key is dashboard_id_map.tsv, kept by the lab)')+(M.versions.length?' · tools: '+M.versions.join('; '):'')+'.';
  const root=document.documentElement;const tb=$('#themeBtn');const modes=['auto','light','dark'];let mi=0;try{const s=localStorage.getItem('gs-theme');if(s&&modes.indexOf(s)>=0)mi=modes.indexOf(s);}catch(e){}
  function applyTheme(){const m=modes[mi];if(m==='auto')root.removeAttribute('data-theme');else root.setAttribute('data-theme',m);tb.textContent='Theme: '+m;tb.setAttribute('aria-label','Colour theme: '+m+'. Activate to change.');try{localStorage.setItem('gs-theme',m);}catch(e){}}
  tb.onclick=()=>{mi=(mi+1)%3;applyTheme();};applyTheme();$('#printBtn').onclick=()=>print();
  const hb=$('#helpBtn');if(hb){hb.onclick=()=>openHelp(globalHelp(),hb);}}
GS.boot=boot;GS.interpMarkdown=interpMarkdown;GS.printBlocks=printBlocks;
GS.draw={hbars:hbars,heat:heat,scatter:scatter,lineBand:lineBand,layoutTree:layoutTree,drawTree:drawTree,table:table,legend:legend,linear:linear,band:band,ticks:ticks,extent:extent,fmt:fmt,tip:tip,hover:hover,H:H,S:S,esc:esc,csvDownload:csvDownload,svgDownload:svgDownload,pngDownload:pngDownload,catColor:catColor};
document.addEventListener('DOMContentLoaded',()=>{if(window.GS_AUTOBOOT!==false)boot();});
})();
