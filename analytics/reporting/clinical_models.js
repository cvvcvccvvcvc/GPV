// Offline calculations for a newly selected Union rule.
const ClinicalModels = (() => {
  const z95 = 1.959963984540054;
  const sum = xs => xs.reduce((a,b) => a+b, 0);
  const cellNames = ['benign_observed','pathogenic_observed','benign_not_observed','pathogenic_not_observed'];
  const cells = t => Object.fromEntries(t.map((v,i)=>[cellNames[i], v]));
  const unavailable = reason => ({status:'not_estimable', reason});
  const twoClasses = ([a,b,c,d]) => a+c && b+d && a+b && c+d;
  function logAdd(a,b) {const hi=Math.max(a,b); return hi === -Infinity ? hi : hi + Math.log1p(Math.exp(Math.min(a,b)-hi));}
  function fisher(t) {
    const [a,b,c,d]=t, n=a+b+c+d, k=a+c, draws=a+b, lo=Math.max(0,draws-(n-k)), hi=Math.min(k,draws);
    const weights=new Float64Array(hi-lo+1);
    // Relative hypergeometric masses; normalization cancels in the exact two-sided tail.
    for(let i=lo;i<hi;i++) weights[i+1-lo]=weights[i-lo]+Math.log((k-i)*(draws-i)/((i+1)*(n-k-draws+i+1)));
    const cutoff=weights[a-lo]+1e-10;
    let tail=-Infinity,total=-Infinity;
    for(const w of weights) {total=logAdd(total,w); if(w<=cutoff) tail=logAdd(tail,w);}
    return Math.min(0,tail-total);
  }
  function crude(t) {
    if(!twoClasses(t)) return unavailable('Both ClinVar labels and both observation groups are required.');
    const [a,b,c,d]=t, ratio=b*c ? a*d/(b*c) : 'inf', bias=Math.min(...t)===0 ? .5 : 0;
    const adjusted=t.map(n=>n+bias), [aa,bb,cc,dd]=adjusted;
    const logOR=Math.log(aa*dd/(bb*cc)), width=1.96*Math.sqrt(sum(adjusted.map(n=>1/n)));
    return {result_or:ratio,ci_low:Math.exp(logOR-width),ci_high:Math.exp(logOR+width),result_p_log:fisher(t),status:'estimated'};
  }
  // Numerical Recipes approximation of erfc in log space (maximum fractional error 1.2e-7).
  function logChi2(x) {
    if(x<=0) return 0;
    const z=Math.sqrt(x/2), t=1/(1+.5*z);
    const p=[-1.26551223,1.00002368,.37409196,.09678418,-.18628806,.27886807,-1.13520398,1.48851587,-.82215223,.17087277];
    return Math.min(0,Math.log(t)-z*z+p.reduceRight((v,c)=>c+t*v,0));
  }
  function fixed(tables) {
    if(tables.filter(t=>sum(t)>0).length<2) return unavailable('At least two populated phyloP bands are required.');
    let ad=0,bc=0,v1=0,v2=0,v3=0,delta=0,variance=0;
    for(const [a,b,c,d] of tables) {
      const n=a+b+c+d;if(n<=1)continue;
      const r=a*d/n,s=b*c/n,p=(a+d)/n;
      ad+=r;bc+=s;v1+=p*r;v2+=p*s+(1-p)*r;v3+=(1-p)*s;
      delta+=a-(a+b)*(a+c)/n; variance+=(a+b)*(c+d)*(a+c)*(b+d)/(n*n*(n-1));
    }
    if(!variance)return unavailable('CMH variance is zero.');
    const result={status:'test_only',result_p_log:logChi2(delta*delta/variance),reason:'Common odds ratio is not finite.'};
    if(ad>0 && bc>0) {
      const width=z95*Math.sqrt((v1/ad**2+v2/(ad*bc)+v3/bc**2)/2);
      Object.assign(result,{result_or:ad/bc,ci_low:ad/bc*Math.exp(-width),ci_high:ad/bc*Math.exp(width),status:'estimated',reason:''});
    }
    return result;
  }

  function inverse(matrix) {
    const k=matrix.length, rows=matrix.map((a,i)=>[...a,...Array.from({length:k},(_,j)=>Number(j===i))]);
    let logdet=0;
    for(let j=0;j<k;j++){
      // Positive definite information has positive Gaussian pivots.
      const pivot=rows[j][j];
      if(!(pivot>1e-13))throw Error('The model information matrix is singular.');
      logdet+=Math.log(pivot);
      for(let m=j;m<2*k;m++)rows[j][m]/=pivot;
      for(let i=0;i<k;i++)if(i!==j){const scale=rows[i][j];for(let m=j;m<2*k;m++)rows[i][m]-=scale*rows[j][m];}
    }
    return {inv:rows.map(r=>r.slice(k)),logdet};
  }
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
  function likelihood(groups,beta) {
    const k=beta.length, info=Array.from({length:k},()=>Array(k).fill(0));
    const work=[]; let ll=0;
    for(const {x,y,n} of groups){
      const eta=dot(x,beta),e=Math.exp(-Math.abs(eta)),p=eta>=0 ? 1/(1+e) : e/(1+e);
      const w=n*e/(1+e)**2;
      ll-=(eta>=0 ? (n-y)*eta : -y*eta)+n*Math.log1p(e);
      for(let i=0;i<k;i++)for(let j=0;j<=i;j++)info[i][j]+=w*x[i]*x[j];
      work.push([x,y-n*p,w,.5-p]);
    }
    for(let i=0;i<k;i++)for(let j=0;j<i;j++)info[j][i]=info[i][j];
    const {inv,logdet}=inverse(info),score=Array(k).fill(0);
    for(const [x,residual,w,adjust] of work){
      const corrected=residual+adjust*w*dot(x,inv.map(r=>dot(r,x)));
      for(let i=0;i<k;i++)score[i]+=x[i]*corrected;
    }
    return {ll:ll+logdet/2, score, info};
  }
  function fit(groups,start,constrained=null){
    let beta=start.slice();
    const free=beta.map((_,i)=>i).filter(i=>constrained===null || i!==1);
    if(constrained!==null)beta[1]=constrained;
    for(let step=0;step<150;step++){
      const state=likelihood(groups,beta), score=free.map(i=>state.score[i]);
      const {inv}=inverse(free.map(i=>free.map(j=>state.info[i][j])));
      const direction=inv.map(row=>dot(row,score)), length=Math.max(...direction.map(Math.abs));
      if(length<1e-7)return {beta,ll:state.ll,info:state.info};
      let scale=Math.min(1,5/length), accepted=false;
      for(let trial=0;trial<24;trial++){
        const next=beta.slice();free.forEach((v,j)=>{next[v]+=scale*direction[j];});
        if(likelihood(groups,next).ll>=state.ll-1e-10){beta=next;accepted=true;break;}
        scale/=2;
      }
      if(!accepted)throw Error('Firth profile did not converge.');
    }
    throw Error('Firth iteration limit reached.');
  }
  function firth(points){
    const unique=[...new Set(points.map(v=>v[0]))].sort((a,b)=>a-b);
    if(unique.length<4)return unavailable('At least four distinct phyloP scores are required.');
    const sorted=points.slice().sort((a,b)=>a[0]-b[0]), n=sum(sorted.map(v=>v[2]+v[3]));
    const at=i=>{let m=0;for(const [score,,b,p] of sorted){m+=b+p;if(i<m)return score;}};
    const quantile=q=>{const r=(n-1)*q;return at(Math.floor(r))+(r%1)*(at(Math.ceil(r))-at(Math.floor(r)));};
    const low=unique[0],high=unique.at(-1), norm=v=>(v-low)/(high-low);
    const knots=[norm(quantile(1/3)), norm(quantile(2/3))];
    for(const [i,edge] of [[0,0],[1,1]]) if(knots[i]===edge){
      const inner=knots.find(k=>k!==edge) ?? (1-edge);
      for(let j=0;j<2;j++) if(knots[j]===edge)knots[j]=edge+(inner-edge)/8;
    }
    if (knots[0] === knots[1]) return unavailable('The natural spline has repeated interior knots.');
    const ranges=[0,1].map(group=>sorted.filter(v=>v[1]===group));
    if(ranges.some(g=>!g.length) || Math.min(...ranges.map(g=>g.at(-1)[0]))<Math.max(...ranges.map(g=>g[0][0])))
      return unavailable('The two phyloP score ranges do not overlap.');
    // A restricted cubic basis spans the same natural spline as ns(score, df=3).
    const groups=points.map(([s,observed,y,p])=>{
      const t=norm(s), d=k=>Math.max(0,t-k)**3/(1-k);
      return {x:[1,observed,t,d(0)-d(knots[1]),d(knots[0])-d(knots[1])],y,n:y+p};
    });
    try {
      const full=fit(groups,Array(5).fill(0)), beta=full.beta[1];
      const profile=b=>2*(full.ll-fit(groups,full.beta,b).ll);
      const se=Math.sqrt(inverse(full.info).inv[1][1]);
      function limit(sign){
        let near=beta,far=beta+sign*se;
        for(let i=0;profile(far)<z95*z95;i++){if(i===20)throw Error('No finite profile likelihood bound.');far=beta+2*(far-beta);}
        for(let i=0;i<22;i++){const mid=(near+far)/2;if(profile(mid)<z95*z95)near=mid;else far=mid;}
        return Math.exp((near+far)/2);
      }
      return {status:'estimated',result_or:Math.exp(beta),ci_low:limit(-1),ci_high:limit(1),result_p_log:logChi2(profile(0))};
    } catch(error){return unavailable(error.message);}
  }

  function calculate(rows,selection){
    const {type,context,mask,thresholds,mode}=selection, [orth,strategies,depth,radius]=thresholds;
    const tables=Array.from({length:3},()=>[0,0,0,0]), total=[0,0,0,0], byScore=new Map();
    const active=thresholds.some(Boolean);
    let unchanged=true;
    for(const [kind,ctx,effect,benign,score,genes] of rows){
      if((type==='indel' ? !['insertion','deletion'].includes(kind) : kind!==type)
        || (context!=='all' && ctx!==context) || (mask && !(mask&effect)) || (mode!=='unadjusted' && score===null))continue;
      const observed = genes.length > 0;
      const kept = observed && (!active || genes.some(calls => {
        let strategiesPassing = 0;
        for (const [targetContext, effectMask, profile] of calls) {
          if ((context !== 'all' && context !== targetContext) || (mask && !(mask & effectMask))) continue;
          let survivingOrthologs = 0;
          for (const [lineage, clearance, count] of profile) {
            if (lineage >= depth && (type !== 'snv' || clearance >= radius)) survivingOrthologs += count;
          }
          if (survivingOrthologs >= Math.max(1, orth)) strategiesPassing++;
        }
        return strategiesPassing >= Math.max(1, strategies);
      }));
      if (!kept && observed) unchanged = false;
      const index=(kept?0:2)+(benign?0:1);total[index]++;
      if(score!==null){
        tables[score<=-1.30103?0:score>=1.30103?2:1][index]++;
        if(mode==='continuous'){
          const key=score+':'+Number(kept);
          if(!byScore.has(key))byScore.set(key,[score,Number(kept),0,0]);
          byScore.get(key)[benign?2:3]++;
        }
      }
    }
    let effect={};
    if(!unchanged)effect=mode==='unadjusted'?crude(total):!twoClasses(total)?unavailable('Both labels and both observation groups are required.')
          :mode==='fixed'?fixed(tables):firth([...byScore.values()]);
    return {unchanged,row:{...effect,...cells(total),usable_rows:sum(total)},tables:tables.map(t=>({...cells(t),row_count:sum(t),...crude(t)})),
            scores:[...byScore.values()]};
  }
  return {calculate, crude, fixed, firth, logChi2};
})();
