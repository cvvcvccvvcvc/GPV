(() => {
  const section = document.getElementById('joint-filters');
  const get = name => section.querySelector('[data-joint="' + name + '"]');
  const config = JSON.parse(document.getElementById('joint-grid').textContent);
  if (!config.axes) { get('summary').textContent = 'No joint filter data.'; return; }
  const axes = config.axes;
  const labels = ['Minimum orthologs per strategy', 'Minimum qualifying strategies', 'Supporting clade', 'Indel exclusion radius (bp)'];
  const roles = ['strategy', 'type', 'context', 'consequence'];
  const sources = ['candidate-strategy', 'variant-type', 'target-context', 'consequence'];
  const entries = Object.keys(config.cohorts).map(key => key.split('|'));
  const axisSelect = [], sliders = [];
  let grid, shape, points = [], frontier = [], pointByCell, request = 0;
  let chosen = [0, 0, 0, 0];
  const plot = get('plot');
  const count = n => n.toLocaleString('en-US');
  const percent = n => n == null ? 'NA' : (100 * n).toFixed(2) + '%';
  const axisLabel = (axis, index) => !index ? 'Off' : axis === 2 ? lineage[index] : String(axes[axis][index]);
  const lineage = config.lineage;
  for (const [i, role] of roles.entries()) {
    const source = document.querySelector('#tab-basic-filtering [data-role="' + sources[i] + '"]');
    for (const opt of source.options) if (opt.value !== 'compare') get(role).add(new Option(opt.text, opt.value));
    if (i === 0) get(role).value = entries.some(key => key[0] === 'union') ? 'union' : get(role).value;
    get(role).addEventListener('change', load);
  }
  for (const [i, values] of axes.entries()) {
    const label = document.createElement('label');
    label.textContent = labels[i];
    const select = document.createElement('select'), slider = document.createElement('input');
    slider.type = 'range'; slider.min = '0'; slider.max = values.length - 1; slider.value = '0';
    slider.setAttribute('aria-label', labels[i]);
    values.forEach((v, j) => select.add(new Option(axisLabel(i, j), j)));
    label.append(select, slider); get('thresholds').append(label);
    axisSelect.push(select); sliders.push(slider);
    function change(e) { chosen[i] = Number(e.target.value); selectPoint(); }
    select.addEventListener('change', change); slider.addEventListener('input', change);
  }

  const indexOf = indices => indices.reduce((cell, index, axis) => cell * shape[axis] + index, 0);
  function indicesOf(cell) {
    const result = [];
    for (let k = shape.length - 1; k >= 0; k--) { result[k] = cell % shape[k]; cell = Math.floor(cell / shape[k]); }
    return result;
  }
  const describe = cell => indicesOf(cell).map((v, i) => axisLabel(i, v)).join(' / ');
  function selectPoint(draw = true) {
    chosen.forEach((v, i) => { axisSelect[i].value = v; sliders[i].value = v; });
    if (!grid) return;
    const cell = indexOf(chosen), j = cell * 3;
    const [found, absent, failed] = grid.subarray(j, j + 3);
    const total = found + absent + failed, baseline = grid[0] + grid[1] + grid[2];
    const fraction = found + absent ? found / (found + absent) : null;
    get('summary').textContent = count(total) + ' / ' + count(baseline) + ' retained (' + percent(total / baseline)
      + '). gnomAD ' + count(found) + ' / ' + count(found + absent) + ' (' + percent(fraction) + '). Failed lookups: ' + count(failed) + '.';
    const point = pointByCell.get(cell), ties = get('ties');
    // Identical coordinates can represent thousands of settings. Keep the selector bounded.
    const members = point?.members || [cell], position = members.indexOf(cell);
    ties.replaceChildren(...[...new Set([0, position - 1, position, position + 1, members.length - 1])]
      .filter(i => i >= 0 && i < members.length).sort((a,b) => a-b).map(i =>
        new Option((i+1) + '/' + members.length + ' · ' + describe(members[i]), members[i])));
    ties.value = cell;
    if (draw && plot.data) Plotly.restyle(plot, {x: [[total/baseline]], y: [[fraction]]}, [2]);
  }
  function apply(cell) {chosen = indicesOf(cell); selectPoint();}
  get('ties').addEventListener('change', () => apply(Number(get('ties').value)));
  get('best').addEventListener('click', () => {
    const floor = get('floor');
    if (!floor.reportValidity() || floor.value === '') return;
    const point = frontier.filter(p => 100*p.x >= Number(floor.value)).at(-1);
    if (point) apply(point.members[0]); else get('summary').textContent = 'No settings with a defined gnomAD fraction meet this retention target.';
  });
  async function load() {
    const token = ++request;
    const key = roles.map(role => get(role).value).join('|'), encoded = config.cohorts[key];
    grid = null; points = []; frontier = []; pointByCell = new Map();
    get('ties').replaceChildren(); get('best').disabled = true;
    if (plot.data) Plotly.purge(plot);
    get('summary').textContent = encoded ? 'Loading filter combinations…' : 'No candidate alleles for this selection.';
    const indel = get('type').value !== 'snv';
    shape = axes.map((axis, i) => indel && i === 3 ? 1 : axis.length);
    if (indel) chosen[3] = 0;
    const individual = get('strategy').value !== 'union';
    if (individual) chosen[1] = 0;
    axisSelect[1].disabled = sliders[1].disabled = individual;
    axisSelect[3].disabled = sliders[3].disabled = indel;
    selectPoint(false);
    if (!encoded) return;
    try {
      const bytes = Uint8Array.from(atob(encoded), c => c.charCodeAt(0));
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
      const buffer = await new Response(stream).arrayBuffer();
      if (token !== request) return;
      grid = new Float64Array(buffer);
      const baseline = grid[0] + grid[1] + grid[2], coordinates = new Map();
      for (let j = 0; j < grid.length; j += 3) {
        if (individual && Math.floor(j/3 / (shape[2]*shape[3])) % shape[1]) continue;
        const successful = grid[j] + grid[j+1];
        if (!successful) continue;
        const total = successful + grid[j+2], y = grid[j] / successful, key = total + ':' + y;
        let point = coordinates.get(key);
        if (!point) {point = {x:total/baseline, y, members:[]}; coordinates.set(key,point);}
        point.members.push(j/3); pointByCell.set(j/3,point);
      }
      points = [...coordinates.values()].sort((a,b) => b.x-a.x || b.y-a.y);
      let best = -1;
      for (const p of points) if (p.y > best) {frontier.push(p); best=p.y;}
      const trace = (points,name,mode,color) => ({x: points.map(p=>p.x), y:points.map(p=>p.y),
        customdata: points.map(p=>p.members[0]), text: points.map(p=>describe(p.members[0])),
        type:'scattergl',mode,name,marker:{color,size:mode==='markers'?4:7},line:{color},
        hovertemplate:'Retention %{x:.2%}<br>gnomAD %{y:.2%}<br>Thresholds %{text}<extra></extra>'});
      await Plotly.newPlot(plot,[trace(points,'All settings','markers','#98a9b5'),
        trace(frontier,'Pareto frontier','lines+markers','#287454'),
        {x:[],y:[],name:'Selected',mode:'markers',marker:{size:12,symbol:'diamond',color:'#bc512c'}}],
        {height:440,margin:{l:70,r:20,t:20,b:76},xaxis:{title:{text:'Candidates retained'},tickformat:'.0%'},
         yaxis:{title:{text:'Found in gnomAD / successful lookups'},tickformat:'.0%'},
         legend:{orientation:'h',y:-.22}}, {responsive:true});
      if (token !== request) return;
      plot.on('plotly_click', e => {const cell=e.points[0]?.customdata;if(Number.isInteger(cell))apply(cell);});
      get('best').disabled = !frontier.length;
      selectPoint();
    } catch (error) {if(token === request) get('summary').textContent = 'Could not load filter grid: ' + error.message;}
  }
  load();
})();
