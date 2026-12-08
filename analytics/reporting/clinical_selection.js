const element = suffix => document.getElementById(config.viewId+'-'+suffix);
const field = key => element('filters').querySelector('[data-clinical="'+key+'"]');
const output=element('output'), calculate=element('calculate'), message=element('selection');
const filterInputs=['orth','strategies','depth','radius'].map(field);
config.lineage.forEach((v,i)=>field('depth').add(new Option(v,i)));
if(config.unionData) {
  strategyLabels.union_filtered='Union after filtering';
  strategySelect.add(new Option(strategyLabels.union_filtered,'union_filtered'));
}
let revision=0, first=null, worker=null;
function resetSelection() {
  revision++;output.hidden=true;calculate.disabled=false;
  field('radius').disabled=variantSelect.value!=='snv';
  message.textContent='Choose the analysis and thresholds, then calculate.';
}
function adjustBH(rows,p,q) {
  const valid=rows.filter(r=>finite(r[p])).sort((a,b)=>a[p]-b[p]);
  let best=0;
  for(let i=valid.length-1;i>=0;i--) {
    best=Math.min(best,valid[i][p]+Math.log(valid.length/(i+1)));
    valid[i][q]=best;
  }
}
function workerRequest(selection) {
  let pack;
  if (!worker) {
    const source = element('model').textContent + `
      let pendingRows;
      onmessage = async ({data}) => {
        try {
          pendingRows ??= decode(data.pack);
          postMessage({id: data.id, result: ClinicalModels.calculate(await pendingRows, data.selection)});
        } catch (error) {
          postMessage({id: data.id, error: error.message});
        }
      };
      async function decode(pack) {
        const bytes = Uint8Array.from(atob(pack), c => c.charCodeAt(0));
        const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
        return new Response(stream).json();
      }
    `;
    const url = URL.createObjectURL(new Blob([source], {type:'text/javascript'}));
    worker = new Worker(url);
    URL.revokeObjectURL(url);
    pack = config.unionData;
  }
  const currentWorker = worker;
  const id = revision;
  return new Promise((resolve, reject) => {
    function cleanup() {
      currentWorker.removeEventListener('message', done);
      currentWorker.removeEventListener('error', fail);
    }
    function done({data}) {
      if (data.id !== id) return;
      cleanup();
      if (data.error) reject(Error(data.error));
      else resolve(data.result);
    }
    function fail(event) {
      cleanup();
      currentWorker.terminate();
      if (worker === currentWorker) worker = null;
      reject(Error(event.message));
    }
    currentWorker.addEventListener('message', done);
    currentWorker.addEventListener('error', fail);
    currentWorker.postMessage({id, pack, selection});
  });
}
function updateDetail(result,mode) {
  const source=mode==='fixed'?config.fixedDetail:config.continuousDetail;
  const matches=r=>r.variant_type===variantSelect.value && r.target_context===targetContextSelect.value && r.consequence===consequenceSelect.value;
  const primary=source.filter(r=>matches(r) && r.strategy==='union');
  const extra=primary.map(r=>({...r,strategy:'union_filtered'}));
  if(!result.unchanged && mode==='fixed') for(const r of extra){
    const t=result.tables[r.band_index-1];
    Object.assign(r,t,{odds_ratio:t.result_or,fisher_p_log:t.result_p_log??null,fisher_q_log:null,
      fisher_p:t.result_p_log==null?null:Math.exp(t.result_p_log),fisher_q:null});
  }
  if(!result.unchanged && mode==='continuous') {
    for(const group of ['ALT observed','ALT not observed']){
      const bins=extra.filter(r=>r.group===group).sort((a,b)=>a.bin_left-b.bin_left);
      if(!bins.length)continue;
      const data=result.scores.filter(r=>Boolean(r[1])===(group==='ALT observed')).sort((a,b)=>a[0]-b[0]);
      const n=data.reduce((s,r)=>s+r[2]+r[3],0);
      if(!n){extra.splice(0,extra.length,...extra.filter(r=>r.group!==group));continue;}
      let cursor=0;bins.forEach(r=>r.count=0);
      for(const row of data){while(cursor+1<bins.length && row[0]>=bins[cursor].bin_right)cursor++;bins[cursor].count+=row[2]+row[3];}
      const at=k=>{let cum=0;for(const [v,,b,p] of data){cum+=b+p;if(k<cum)return v;}};
      const quant=q=>{const x=(n-1)*q;return at(Math.floor(x))+(x%1)*(at(Math.ceil(x))-at(Math.floor(x)));};
      const q1=quant(.25),q3=quant(.75),iqr=q3-q1;
      const summary={q1,median:quant(.5),q3,lower_whisker:data.find(r=>r[0]>=q1-1.5*iqr)[0],
        upper_whisker:data.findLast(r=>r[0]<=q3+1.5*iqr)[0],group_count:n};
      bins.forEach(r=>Object.assign(r,summary,{fraction:r.count/n}));
    }
  }
  const base=(mode==='fixed'?originalBins:originalDistributions).map(r=>({...r}));
  if(mode==='fixed') for(const band of extra){
    if (result.unchanged) continue;
    adjustBH([...base.filter(r=>matches(r)&&r.band===band.band),band],'fisher_p_log','fisher_q_log');
  }
  if(mode==='fixed')config.fixedDetail=base.concat(extra);else config.continuousDetail=base.concat(extra);
}
const originalBins=config.fixedDetail, originalDistributions=config.continuousDetail;
calculate.addEventListener('click',async ()=>{
  if(filterInputs.some(f=>!f.disabled && (f.value==='' || !f.reportValidity())))return;
  const id=++revision, thresholds=filterInputs.map(f=>f.disabled?0:Number(f.value));
  const signature=[modeSelect.value,variantSelect.value,targetContextSelect.value,consequenceSelect.value,...thresholds].join('|');
  calculate.disabled=true;message.textContent='Calculating…';
  try {
    let rows=config.primary.filter(matchesSelection).map(r=>({...r}));
    if(config.unionData){
      const mode=modeSelect.value, union=rows.find(r=>r.strategy==='union');
      const result=await workerRequest({mode,type:variantSelect.value,context:targetContextSelect.value,
        mask:config.bits[consequenceSelect.value]||0,thresholds});
      if(revision!==id)return;
      if(union){
        const filtered={...union,...(result.unchanged?{}:{result_or:null,ci_low:null,ci_high:null,result_p:null,result_q:null,
          result_p_log:null,result_q_log:null,reason:'',...result.row}),strategy:'union_filtered'};
        if(!result.unchanged)adjustBH([...rows,filtered],'result_p_log','result_q_log');
        rows.push(filtered);
        config.fixedDetail=originalBins;config.continuousDetail=originalDistributions;
        if(mode!=='unadjusted')updateDetail(result,mode);
      }
    }
    displayed=rows;output.hidden=false;render();
    const prefix=first===null || signature===first ? 'Initial selection' : 'Exploratory selection after viewing ClinVar';
    first??=signature;
    message.textContent=prefix+' · '+modeSelect.selectedOptions[0].text+' · '+variantSelect.selectedOptions[0].text+
      ' · '+targetContextSelect.selectedOptions[0].text+' · '+consequenceSelect.selectedOptions[0].text+
      (config.unionData?' · Union: ≥'+thresholds[0]+' orthologs, ≥'+thresholds[1]+' strategies, '+config.lineage[thresholds[2]]+
       ', indel radius '+thresholds[3]+' bp.':'');
  }catch(error){if(revision===id){output.hidden=true;message.textContent='Calculation failed: '+error.message;}}
  finally{if(revision===id)calculate.disabled=false;}
});
[modeSelect,variantSelect,targetContextSelect].forEach(select=>select.addEventListener('change',()=>{refreshConsequences();resetSelection();}));
[consequenceSelect,...filterInputs].forEach(select=>select.addEventListener('input',resetSelection));
strategySelect.addEventListener('change',()=>{if(!output.hidden)render();});
refreshConsequences();resetSelection();
