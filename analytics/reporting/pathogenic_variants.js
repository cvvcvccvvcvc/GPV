/* Compact P/LP data only. All controls share one allele-level selection. */
const PathogenicView = (() => {
  function select(config, state) {
    const union = state.view === 'union';
    const thresholds = [state.orthologMin, union ? state.strategyMin : 0, state.depth, state.radius];
    const byAllele = new Map();
    for (const [key, gene, strategy, profile] of config.calls) {
      if (union && strategy === config.excludedStrategy) continue;
      if (!byAllele.has(key)) byAllele.set(key, new Map());
      const byGene = byAllele.get(key);
      if (!byGene.has(gene)) byGene.set(gene, []);
      byGene.get(gene).push(['all', 0, profile, gene, strategy]);
    }
    const selected = [];
    for (const row of config.variants) {
      if (state.type !== 'all' && row.type !== state.type) continue;
      const calls = [];
      for (const geneCalls of byAllele.get(row.key)?.values() || []) {
        for (const {call, surviving} of SupportFilters.passingGene(geneCalls, row.type, thresholds)) {
          calls.push({variant_key: row.key, gene_id: call[3], strategy: call[4], alt_support_ortholog_count: surviving});
        }
      }
      if (calls.length) selected.push({...row, calls, strategies: [...new Set(calls.map(call => call.strategy))]});
    }
    return selected;
  }
  function summarize(config, state) {
    const variants = select(config, state);
    const keys = new Set(variants.map(row => row.key));
    const selectedByKey = new Map(variants.map(row => [row.key, row]));
    const labels = state.view === 'union' ? ['union'] : config.strategies.map(s => s.key);
    const groups = row => state.view === 'union' ? ['union'] : row.strategies;
    const stars = new Map(), consequences = new Map();
    const increment = (map, group, value) => {
      if (!map.has(group)) map.set(group, new Map());
      const counts = map.get(group);
      counts.set(value, (counts.get(value) || 0) + 1);
    };
    variants.forEach(row => groups(row).forEach(group => increment(stars, group,
      config.starOrder.includes(row.stars) ? row.stars : 'Unmapped')));
    // Context rows are unique allele–gene observations, with their own strategy membership.
    config.contexts.filter(row => keys.has(row.key)).forEach(row => {
      const strategies = new Set(selectedByKey.get(row.key).calls.filter(call => call.gene_id === String(row.gene)).map(call => call.strategy));
      if (strategies.size) (state.view === 'union' ? ['union'] : strategies).forEach(group => increment(consequences, group, row.group));
    });
    const support = new Map(labels.map(label => [label, new Map()]));
    variants.filter(row => row.type === 'snv').flatMap(row => row.calls).forEach(row => {
      const group = state.view === 'union' ? 'union' : row.strategy;
      const observations = support.get(group);
      const previous = observations.get(row.variant_key);
      if (!previous || row.alt_support_ortholog_count > previous.alt_support_ortholog_count ||
          (row.alt_support_ortholog_count === previous.alt_support_ortholog_count &&
           String(row.gene_id).localeCompare(String(previous.gene_id)) < 0)) {
        observations.set(row.variant_key, row);
      }
    });
    return {variants, keys, labels, stars, consequences, support};
  }
  function conditions(config, state, selectedStrategy, backgroundKind) {
    const strategy = state.view === 'union' ? 'union' : selectedStrategy;
    const variants = select(config, state).filter(row => strategy === 'union' || row.strategies.includes(strategy));
    const observed = new Map();
    variants.forEach(row => row.conditions.forEach(condition => {
      if (!observed.has(condition.key)) observed.set(condition.key, {name: condition.name, count: 0});
      observed.get(condition.key).count += 1;
    }));
    const background = new Map(config.background.filter(row =>
      row.cohort === backgroundKind && row.variant_type === state.type &&
      (backgroundKind === 'global' || row.strategy === strategy)
    ).map(row => [row.condition_key, {name: row.condition, count: row.variant_count, total: row.total_variant_count}]));
    return {observed, background, total: variants.length};
  }
  function selectedCsv(rows, variants) {
    const columns = rows[0], indices = ['variant_key', 'gene_id', 'strategy'].map(name => columns.indexOf(name));
    const selected = new Set(variants.flatMap(row => row.calls.map(call =>
      JSON.stringify([call.variant_key, call.gene_id, call.strategy]))));
    const quote = value => '"' + String(value).replace(/"/g, '""') + '"';
    const passing = rows.slice(1).filter(row => selected.has(JSON.stringify(indices.map(index => row[index]))));
    return [columns, ...passing].map(row => row.map(quote).join(',')).join('\n') + '\n';
  }
  return {select, summarize, conditions, selectedCsv};
})();

document.addEventListener('DOMContentLoaded', () => {
  const config = JSON.parse(document.getElementById('pathogenic-data').textContent);
  const controls = document.getElementById('pathogenic-controls');
  const conditionsControls = document.getElementById('pathogenic-condition-controls');
  const control = role => controls.querySelector('[data-role="' + role + '"]');
  const conditionControl = role => conditionsControls.querySelector('[data-role="' + role + '"]');
  const names = new Map(config.strategies.map(s => [s.key, s.label]));
  names.set('union', config.unionLabel);
  control('strategy-min').max = config.strategies.filter(s => s.key !== config.excludedStrategy).length;
  config.strategies.forEach(s => conditionControl('strategy').add(new Option(s.label, s.key)));
  const number = role => {
    const input = control(role);
    const parsed = Number(input.value);
    const max = input.max === '' ? Infinity : Number(input.max);
    const value = Number.isFinite(parsed) && parsed >= 0 ? Math.min(max, Math.floor(parsed)) : 0;
    input.value = value;
    return value;
  };
  const state = () => ({
    view: control('view').value, type: control('type').value,
    orthologMin: number('ortholog-min'), strategyMin: number('strategy-min'),
    depth: Number(control('taxonomy').value), radius: number('radius'),
  });
  const label = (s, count) => {
    const filters = [];
    if (s.orthologMin) filters.push('orthologs ≥ ' + s.orthologMin);
    if (s.view === 'union' && s.strategyMin) filters.push('strategies ≥ ' + s.strategyMin);
    if (s.depth) filters.push(config.lineage[s.depth]);
    if (s.radius && s.type !== 'indel') filters.push('SNV radius ' + s.radius + ' bp');
    return (s.view === 'union' ? config.unionLabel : 'Compare all strategies') +
      ' · ' + ({all: 'SNV + INDEL', snv: 'SNV', indel: 'INDEL'}[s.type]) + ' · ' +
      (filters.join(' AND ') || 'no support filters') + ' · ' + count.toLocaleString() + ' unique P/LP alleles';
  };
  const safeText = text => String(text).replace(/[&<>"']/g, c => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
  const plot = (id, traces, layout, hasData) => Plotly.react(id, traces, {
    template: 'plotly_white', height: 390, margin: {l: 70, r: 25, t: 45, b: 100},
    ...layout,
    annotations: hasData ? [] : [{text: 'No eligible observations for this selection.', x: .5, y: .5, xref: 'paper', yref: 'paper', showarrow: false}],
  }, {responsive: true});
  function bars(id, counts, labels, order, colors, yTitle) {
    const categories = order.filter(category => labels.some(group => counts.get(group)?.has(category)));
    const traces = categories.map(category => ({
      type: 'bar', name: category, marker: {color: colors[category]},
      x: labels.map(group => names.get(group)), y: labels.map(group => counts.get(group)?.get(category) || 0),
      hovertemplate: '%{x}<br>%{fullData.name}: %{y:,}<extra></extra>',
    }));
    plot(id, traces, {barmode: 'stack', xaxis: {title: {text: ''}}, yaxis: {title: {text: yTitle}, rangemode: 'tozero'}}, categories.length > 0);
  }
  function supportPlot(view) {
    const allCounts = [];
    const traces = view.labels.flatMap(group => {
      const rows = [...view.support.get(group).values()];
      if (!rows.length) return [];
      const counts = rows.map(row => row.alt_support_ortholog_count);
      allCounts.push(...counts);
      const points = counts.length <= 250 ? 'all' : false;
      const violin = new Set(counts).size >= 3;
      return [{
        type: violin ? 'violin' : 'box', name: names.get(group) + '<br>n=' + counts.length.toLocaleString(),
        y: counts.map(Math.log10), marker: {color: '#356d8f'}, line: {color: '#356d8f'},
        customdata: rows.map(r => [r.variant_key, r.gene_id, r.alt_support_ortholog_count]),
        hovertemplate: '%{customdata[0]}<br>Gene: %{customdata[1]}<br>Supporting orthologs: %{customdata[2]}<extra>%{fullData.name}</extra>',
        ...(violin ? {points, box: {visible: true}, meanline: {visible: true}, spanmode: 'hard'} : {boxpoints: points}),
      }];
    });
    const maximum = allCounts.length ? Math.max(...allCounts) : 1;
    const ticks = [];
    for (let power = 1; power <= maximum; power *= 10) {
      [1, 2, 5].forEach(multiplier => {if (multiplier * power <= maximum) ticks.push(multiplier * power);});
    }
    plot('pathogenic-support', traces, {height: 440, showlegend: false, yaxis: {
      title: {text: 'Supporting orthologs (log scale)'}, tickmode: 'array', tickvals: ticks.map(Math.log10), ticktext: ticks.map(String),
    }}, traces.length > 0);
  }
  function renderConditions() {
    const s = state();
    const {observed, background, total} = PathogenicView.conditions(config, s, conditionControl('strategy').value, conditionControl('background').value);
    const fraction = (map, key, denominator) => (denominator ? (map.get(key)?.count || 0) / denominator : 0);
    const backgroundTotal = background.values().next().value?.total || 0;
    const score = key => {
      const a = fraction(observed, key, total), b = fraction(background, key, backgroundTotal);
      if (conditionControl('sort').value === 'clinvar') return b;
      if (conditionControl('sort').value === 'absolute-difference') return Math.abs(a - b);
      return a;
    };
    const name = key => observed.get(key)?.name || background.get(key)?.name || '';
    const query = conditionControl('search').value.trim().toLowerCase();
    const keys = [...new Set([...observed.keys(), ...background.keys()])].filter(key =>
      key && name(key).toLowerCase().includes(query)
    ).sort((a, b) => score(b) - score(a) || name(a).localeCompare(name(b))).slice(0, 15).reverse();
    const traces = [[observed, total, 'GAPH', '#356d8f'], [background, backgroundTotal, 'ClinVar', '#9ca3af']].map(([map, denominator, title, color]) => ({
      type: 'bar', orientation: 'h', name: title, marker: {color},
      y: keys.map(key => safeText(name(key))),
      x: keys.map(key => denominator ? fraction(map, key, denominator) : null),
      customdata: keys.map(key => [map.get(key)?.count || 0, denominator]),
      hovertemplate: '%{y}<br>Alleles: %{customdata[0]} / %{customdata[1]}<br>Fraction: %{x:.2%}<extra>%{fullData.name}</extra>',
    }));
    plot('pathogenic-conditions-plot', traces, {height: 600, barmode: 'group', margin: {l: 270, r: 25, t: 30, b: 70},
      xaxis: {title: {text: 'Fraction of P/LP alleles'}, tickformat: '.0%', rangemode: 'tozero'}, yaxis: {automargin: true},
    }, keys.length > 0 && total > 0);
  }
  function render() {
    const s = state(), view = PathogenicView.summarize(config, s);
    control('strategy-min').disabled = s.view !== 'union';
    control('radius').disabled = s.type === 'indel';
    conditionControl('strategy').disabled = s.view === 'union';
    // Display the actual group in the disabled selector, rather than a stale strategy name.
    const selector = conditionControl('strategy');
    const unionOption = [...selector.options].find(o => o.value === 'union');
    if (s.view === 'union') {
      if (!unionOption) selector.add(new Option(names.get('union'), 'union'));
      selector.value = 'union';
    } else if (unionOption) {unionOption.remove(); selector.selectedIndex = 0;}
    const description = label(s, view.variants.length);
    document.getElementById('pathogenic-selection').textContent = description;
    const qcLabel = document.getElementById('pathogenic-qc-selection');
    if (qcLabel) qcLabel.textContent = description;
    const metrics = document.getElementById('pathogenic-metrics');
    metrics.replaceChildren();
    [
      ['Unique P/LP alleles', view.variants.length],
      ['With ≥2 review stars', view.variants.filter(row => Number(row.stars) >= 2).length],
      ['Named conditions', new Set(view.variants.flatMap(row => row.conditions.map(c => c.key))).size],
    ].forEach(([title, count]) => {
      const card = document.createElement('div'); card.className = 'metric-card';
      const caption = document.createElement('div'); caption.className = 'metric-label'; caption.textContent = title;
      const value = document.createElement('div'); value.className = 'metric-value'; value.textContent = count.toLocaleString();
      card.append(caption, value); metrics.append(card);
    });
    bars('pathogenic-stars', view.stars, view.labels, config.starOrder, config.starColors, 'Unique P/LP alleles');
    bars('pathogenic-consequences', view.consequences, view.labels, config.consequenceOrder, config.consequenceColors, 'Allele–target-gene observations');
    supportPlot(view);
    renderConditions();
    document.dispatchEvent(new CustomEvent('pathogenic-selection-change', {detail: {keys: [...view.keys]}}));
  }
  function openTab(tab, anchor) {
    document.querySelector('.tab-button[data-tab="' + tab + '"]')?.click();
    document.getElementById(anchor)?.scrollIntoView({block: 'start', behavior: 'smooth'});
  }
  controls.querySelectorAll('select,input').forEach(input => input.addEventListener('change', render));
  conditionsControls.querySelectorAll('select').forEach(input => input.addEventListener('change', renderConditions));
  conditionControl('search').addEventListener('input', renderConditions);
  document.querySelectorAll('[data-pathogenic-reset]').forEach(button => button.addEventListener('click', () => {
    control('type').value = 'all'; control('view').value = 'strategy';
    ['ortholog-min', 'strategy-min', 'taxonomy', 'radius'].forEach(role => control(role).value = '0');
    render();
  }));
  const exportButton = document.getElementById('pathogenic-export-selection');
  exportButton?.addEventListener('click', async () => {
    const s = state();
    const variants = PathogenicView.select(config, s);
    exportButton.disabled = true;
    const status = document.getElementById('pathogenic-export-status');
    status.textContent = '';
    try {
      const compressed = Uint8Array.from(atob(config.export), c => c.charCodeAt(0));
      const rows = await new Response(new Blob([compressed]).stream().pipeThrough(new DecompressionStream('gzip'))).json();
      const blob = new Blob([PathogenicView.selectedCsv(rows, variants)], {type: 'text/csv;charset=utf-8'});
      const url = URL.createObjectURL(blob);
      const link = document.createElement('a');
      link.href = url;
      link.download = `pathogenic_clinvar_support_selected_${s.view}_${s.type}_orth${s.orthologMin}_strat${s.view === 'union' ? s.strategyMin : 0}_depth${s.depth}_radius${s.type === 'indel' ? 0 : s.radius}.csv`;
      link.click();
      setTimeout(() => URL.revokeObjectURL(url), 1000);
    } catch (error) {
      status.textContent = 'CSV export failed: ' + error.message;
    } finally { exportButton.disabled = false; }
  });
  document.getElementById('pathogenic-open-qc').addEventListener('click', () => openTab('qc', 'pathogenic-qc-cases'));
  document.getElementById('pathogenic-edit-filters')?.addEventListener('click', () => openTab('pathogenic-clinvar-hits', 'pathogenic-controls'));
  render();
});
