/* ================================================================ synthetic world (seeded). Every dashboard reads the SAME records, so totals agree across pages.
   Nothing here is a real Lassa count, lineage call, outcome, EPID number or distance. Lineage names follow the I to VII convention only. */
const MONTHS=[];for(let i=0;i<36;i++)MONTHS.push((2024+Math.floor(i/12))+'-'+String(i%12+1).padStart(2,'0'));
const P=MONTHS.length;
const LIN=['II','III','IV','V','VI','I','VII','VII.2'];
const STATES=[['Edo',6.0,6.3,1.4,'South South'],['Ondo',5.2,7.25,1.3,'South West'],['Ebonyi',8.1,6.3,1.0,'South East'],['Bauchi',9.8,10.3,1.0,'North East'],['Taraba',9.8,8.9,.7,'North East'],
 ['Nasarawa',8.5,8.5,.8,'North Central'],['Plateau',9.2,9.9,.7,'North Central'],['Kogi',6.7,7.8,.6,'North Central'],['Benue',8.5,7.3,.5,'North Central'],['Delta',6.2,5.5,.45,'South South'],
 ['Anambra',7.0,6.2,.4,'South East'],['FCT',7.5,9.1,.5,'North Central'],['Kaduna',7.4,10.5,.3,'North West'],['Gombe',11.2,10.3,.3,'North East'],['Enugu',7.5,6.4,.25,'South East'],['Rivers',7.0,4.8,.2,'South South']];
const AFF={'II':{Edo:5,Ondo:5,Ebonyi:2,Kogi:1,Delta:1,Enugu:.5},'III':{Bauchi:4,Plateau:3,Nasarawa:3,Taraba:3,Gombe:2,Kaduna:1,FCT:1,Benue:1},'IV':{Delta:2,Anambra:2,Rivers:1,Enugu:1},
 'V':{Benue:2,Kogi:1,Taraba:1,Nasarawa:1},'VI':{Edo:1,Ondo:1},'I':{Nasarawa:2,Plateau:1,FCT:1},'VII':{Edo:3,Ondo:3,Ebonyi:3,Kogi:2,Anambra:1},'VII.2':{Ondo:3,Edo:2,Kogi:1}};
const LABS=['Irrua Specialist Teaching Hospital','Abuja Reference Laboratory','Bauchi Teaching Hospital','Owo Federal Medical Centre','Ebonyi Federal Teaching Hospital','Jos University Teaching Hospital'];
const LAB_STATES={'Irrua Specialist Teaching Hospital':['Edo','Delta','Rivers','Anambra'],'Abuja Reference Laboratory':['FCT','Kaduna','Nasarawa','Kogi','Benue','Enugu'],
 'Bauchi Teaching Hospital':['Bauchi','Gombe','Taraba'],'Owo Federal Medical Centre':['Ondo'],'Ebonyi Federal Teaching Hospital':['Ebonyi'],'Jos University Teaching Hospital':['Plateau']};
const labOf=s=>{for(const l of LABS)if(LAB_STATES[l].includes(s))return l;return LABS[1];};
const AGES=['0-19','20-39','40-59','60+'];
function rng(a){return function(){a|=0;a=a+0x6D2B79F5|0;let t=Math.imul(a^a>>>15,1|a);t=t+Math.imul(t^t>>>7,61|t)^t;return((t^t>>>14)>>>0)/4294967296;};}
/* planted truth, stated so a reader can check the dashboards against it */
const TRUTH={deathBase:.17,deathOR:{'III':1.7,'VII':1.35},survivorSeqBias:1.25,seqCoverage:{Edo:.55,Ondo:.5,Ebonyi:.35,Bauchi:.3,Taraba:.18,Nasarawa:.22,Plateau:.25,Kogi:.2,Benue:.12,Delta:.18,Anambra:.15,FCT:.3,Kaduna:.1,Gombe:.12,Enugu:.1,Rivers:.08}};
function buildWorld(seed){
  const R=rng(seed||20261210),gauss=()=>{let u=0;while(!u)u=R();const v=R();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*v);};
  const pois=m=>{if(m<=0)return 0;if(m>30)return Math.max(0,Math.round(m+gauss()*Math.sqrt(m)));let L=Math.exp(-m),k=0,p=1;do{k++;p*=R();}while(p>L);return k-1;};
  const season=i=>1+0.6*Math.cos(2*Math.PI*((i%12)-1)/12);
  const prev=[i=>22*season(i)*(1-0.012*i),i=>11*season(i),i=>5*Math.exp(-i/14)*season(i),i=>3*season(i),i=>1.4*season(i),i=>i<14?3*season(i):0,i=>0.4+22/(1+Math.exp(-(i-33)/1.6))*season(i),i=>i>=32?[3,7,12][i-32]:0];
  const recs=[],clusters=[];let id=0;
  const pick=(w)=>{let t=w.reduce((a,b)=>a+b,0),r=R()*t;for(let i=0;i<w.length;i++){r-=w[i];if(r<=0)return i;}return w.length-1;};
  for(let m=0;m<P;m++)for(let s=0;s<STATES.length;s++){
    const nm=STATES[s][0],lw=LIN.map((l,li)=>{const a=AFF[l],tot=Object.values(a).reduce((x,y)=>x+y,0);return prev[li](m)*((a[nm]||0)/tot)*STATES[s][3];});
    const base=lw.reduce((a,b)=>a+b,0),n=pois(base*4.2);
    for(let c=0;c<n;c++){
      const li=pick(lw.map(x=>x+1e-9)),age=Math.min(85,Math.max(1,Math.round(8+R()*60+gauss()*6))),ag=age<20?0:age<40?1:age<60?2:3,sex=R()<.52?'F':'M';
      const odds=TRUTH.deathBase/(1-TRUTH.deathBase)*(TRUTH.deathOR[LIN[li]]||1)*(ag===3?1.6:ag===0?.8:1),died=R()<odds/(1+odds);
      const lab=labOf(nm),cov=TRUTH.seqCoverage[nm]*(.55+.45*m/(P-1)),pSeq=Math.min(.95,cov*(died?1:TRUTH.survivorSeqBias));
      const r={id:++id,m:m,s:s,state:nm,zone:STATES[s][4],sex:sex,age:age,ag:AGES[ag],died:died,reported:true,lab:lab,onsetToSample:Math.max(0,Math.round(3+R()*7+(died?-1:0))),
        classification:'Confirmed',seq:false};
      if(R()<pSeq){
        r.seq=true;r.lin=LIN[li];r.ct=Math.round((24+gauss()*4.5-(died?3:0))*10)/10;
        const q=R();r.qc=q<.78?'PASS':q<.9?'PARTIAL':'FAIL';r.comp=r.qc==='PASS'?.93+R()*.07:r.qc==='PARTIAL'?.5+R()*.4:R()*.4;
        r.sampleToSeq=Math.max(4,Math.round(({'Irrua Specialist Teaching Hospital':14,'Abuja Reference Laboratory':19,'Bauchi Teaching Hospital':27,'Owo Federal Medical Centre':16,'Ebonyi Federal Teaching Hospital':24,'Jos University Teaching Hospital':31})[lab]+gauss()*6));
        r.depth=Math.round(60+R()*900*(r.qc==='FAIL'?.1:1));
        const g=m/(P-1);r.hasEpid=R()<(.55+.4*g);r.hasLab=R()<(.65+.3*g);r.matched=r.hasEpid?R()<.94:false;r.matchedLab=!r.matched&&r.hasLab?R()<.88:false;
        r.libs=R()<.04?2:1;
        r.mut=[];
      }
      recs.push(r);
    }
  }
  /* planted clusters: same lineage, same state, close in time, a few SNPs apart; one identical pair; some genomes close across states */
  const seqd=recs.filter(r=>r.seq&&r.qc!=='FAIL');
  for(let k=0;k<46;k++){
    const a=seqd[Math.floor(R()*seqd.length)],pool=seqd.filter(r=>r.lin===a.lin&&r.state===a.state&&Math.abs(r.m-a.m)<=2&&r!==a);
    if(pool.length<2)continue;const size=Math.min(pool.length,2+Math.floor(R()*7)),mem=[a];for(let i=0;i<size;i++){const p=pool[Math.floor(R()*pool.length)];if(!mem.includes(p))mem.push(p);}
    if(mem.some(x=>x.cl))continue;const cid='CL'+String(k+1).padStart(3,'0');mem.forEach(x=>x.cl=cid);clusters.push({id:cid,lin:a.lin,state:a.state,mem:mem});
  }
  /* variants: a few GPC changes with lineage-specific frequencies */
  const MUTS=[['K12R',{II:.97}],['T58A',{III:.95}],['S103N',{VII:.96,'VII.2':.96}],['E141D',{VII:.2,V:.7,'VII.2':.15}],['A205T',{I:.9,IV:.05}],['N251S',{III:.35,II:.05,IV:.6}],['G318D',{VI:.8,II:.02}],['V382I',{II:.12,III:.1,IV:.1,V:.1,VI:.1,I:.1,VII:.1,'VII.2':.1}]];
  seqd.concat(recs.filter(r=>r.seq&&r.qc==='FAIL')).forEach(r=>{MUTS.forEach(mu=>{if(R()<(mu[1][r.lin]||.02))r.mut.push(mu[0]);});});
  /* assay mismatches by oligo, resistance markers */
  const ASSAY=[['Lassa-S-assay','LS-F','F'],['Lassa-S-assay','LS-R','R'],['Lassa-S-assay','LS-P','P'],['Lassa-L-assay','LL-F','F'],['Lassa-L-assay','LL-R','R'],['Lassa-L-assay','LL-P','P']];
  const MARK=[['L','L_p1','Ribavirin-linked change L:D1001N','in vitro','Listed in marker table'],['L','L_p2','Favipiravir-linked change L:K1137R','in vitro','Listed in marker table'],['Z','Z_p1','Z protein change Z:T60A','computational','Listed in marker table'],['NP','NP_p1','NP change NP:G392E','in vitro','Listed in marker table']];
  return{R:R,recs:recs,seq:recs.filter(r=>r.seq),clusters:clusters,MUTS:MUTS,ASSAY:ASSAY,MARK:MARK,gauss:gauss,seed:seed};
}
