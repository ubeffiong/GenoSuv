/* helpers shared by the dashboard pages */
function linMonthly(a){ /* per lineage monthly counts among sequenced genomes with a usable lineage; small cells pooled */
  const per={};LIN.forEach(l=>per[l]=new Array(P).fill(0));a.forEach(r=>{if(r.lin&&per[r.lin])per[r.lin][r.m]++;});
  const out={};LIN.forEach(l=>out[l]=new Array(P).fill(0));const pooled=new Array(P).fill(0);let withheld=0;
  for(let m=0;m<P;m++){const p=pool(LIN.map(l=>({key:l,n:per[l][m]})));p.shown.forEach(e=>out[e.key][m]=e.n);if(p.pooled)pooled[m]=p.pooled.n;withheld+=p.withheld;}
  return{per:per,out:out,pooled:pooled,withheld:withheld};}
function slope(y){ /* least squares slope of y on index (months) */
  const n=y.length;if(n<3)return null;const mx=(n-1)/2,my=sum(y)/n;let a=0,b=0;y.forEach((v,i)=>{a+=(i-mx)*(v-my);b+=(i-mx)*(i-mx);});return b?a/b:null;}
function logit(p){p=Math.min(.995,Math.max(.005,p));return Math.log(p/(1-p));}
function shareSeries(per,l,from,to){const out=[];for(let m=from;m<=to;m++){const t=sum(LIN.map(x=>per[x][m]));out.push(t>=S.k?per[l][m]/t:null);}return out;}
function stateRow(s,a){return a.filter(r=>r.state===s);}
function zoneOf(s){return STATES.find(x=>x[0]===s)[4];}
function winLabel(){return MONTHS[S.from]+' to '+MONTHS[S.to];}
function casesByState(a){return countBy(a,r=>r.state);}
function seqCov(a){const c=a.length,q=a.filter(r=>r.seq).length;return pct(q,c);}
function labSel(){return LABS.map(l=>({label:l,v:seqs({ignore:'lab'}).filter(r=>r.lab===l).length,dim:'lab',val:l}));}
function infoRow(table,grain,rule,caveat){return{'Contract table':'<code>'+table+'</code>','Grain':grain,'Disclosure rule':rule,'Caveat shown with the chart':caveat};}
function csvRowsMonthly(label,series){return MONTHS.map((m,i)=>{const o={Period:m};series.forEach(s=>{o[s.name]=s.vals[i];});return o;}).slice(S.from,S.to+1);}
