"""Descriptive, context-specific candidate filtering controls."""

from __future__ import annotations

import json
from pathlib import Path

from analytics.analyses.basic_filtering import (
    BasicFilteringAnalysis,
    FILTER_OPTIONS,
    UNION_STRATEGY,
    UNION_LABEL,
    CANDIDATE_CONSEQUENCE_OPTIONS as CONSEQUENCE_OPTIONS,
)
from analytics.analyses.conservation_validation import TARGET_CONTEXT_OPTIONS, VARIANT_TYPE_OPTIONS
from analytics.derivations.taxonomy import HUMAN_LINEAGE
from .components import dataframe_records, strategy_label


def build_basic_filtering_sections(analysis: BasicFilteringAnalysis) -> list[str]:
    return ["<h2>Basic Filtering</h2>", "<h3>Individual filters</h3>", basic_filtering_view(analysis),
            joint_filter_view(analysis)]


def basic_filtering_view(analysis: BasicFilteringAnalysis) -> str:
    strategies = (
        analysis.candidate_curves["strategy"].drop_duplicates().astype(str).tolist()
        if not analysis.candidate_curves.empty
        else []
    )
    payload = {
        "lineage": [{"taxId": tax_id, "label": label} for tax_id, label in HUMAN_LINEAGE],
        "unionLabel": UNION_LABEL,
        "filters": [{"key": key, "label": label} for key, label, _column in FILTER_OPTIONS],
        "strategies": [
            {"key": key, "label": strategy_label(key)}
            for key in strategies
            if key != UNION_STRATEGY
        ],
        "variantTypes": [{"key": key, "label": label} for key, label in VARIANT_TYPE_OPTIONS],
        "contexts": [{"key": key, "label": label} for key, label in TARGET_CONTEXT_OPTIONS],
        "consequences": [{"key": key, "label": label} for key, label in CONSEQUENCE_OPTIONS],
        "candidate": dataframe_records(analysis.candidate_curves),
    }
    payload_json = json.dumps(payload, separators=(",", ":"), allow_nan=False).replace("</", "<\\/")
    return (
        """
    <div class="analysis-controls" id="basic-filtering-global-controls">
      <label>Filter<select data-role="filter"></select></label>
      <label>Variant type<select data-role="variant-type"></select></label>
      <label>Target context<select data-role="target-context"></select></label>
      <label>Consequence (VEP)<select data-role="consequence"></select></label>
    </div>
    <div class="analysis-controls analysis-controls-single" id="basic-filtering-candidate-controls">
      <label>Strategies<select data-role="candidate-strategy"></select></label>
      <label>Retention threshold scale<select data-role="threshold-scale"><option value="log">Logarithmic (N + 1)</option><option value="linear">Linear</option></select></label>
    </div>
    <div id="basic-filtering-candidate-status" class="analysis-note" hidden></div>
    <div id="basic-filtering-retention" class="analysis-plot"></div>
    <div id="basic-filtering-gnomad" class="analysis-plot"></div>
    <script>(() => {
      const config = """
        + payload_json
        + """;
      const roles = ['filter', 'variant-type', 'candidate-strategy', 'target-context', 'consequence', 'threshold-scale'];
      const selects = Object.fromEntries(roles.map(role => [role,
        document.querySelector('#tab-basic-filtering [data-role="' + role + '"]')]));
      const addOptions = (select, options) => options.forEach(item => select.add(new Option(item.label, item.key)));
      const union = {key: 'union', label: config.unionLabel};
      addOptions(selects.filter, config.filters);
      addOptions(selects['variant-type'], config.variantTypes);
      addOptions(selects['candidate-strategy'], [{key: 'compare', label: 'Compare all strategies'}, ...config.strategies, union]);
      addOptions(selects['target-context'], config.contexts);
      addOptions(selects.consequence, config.consequences);
      const colors = ['#356d8f', '#e1812c', '#499c68', '#9b5c98', '#c24d4d', '#79706e'];
      const labels = Object.fromEntries([...config.strategies, union].map(item => [item.key, item.label]));
      const color = strategy => strategy === 'union' ? '#242424' : colors[config.strategies.findIndex(item => item.key === strategy) % colors.length];
      const count = value => Number(value || 0).toLocaleString('en-US');
      const taxonomy = () => selects.filter.value === 'taxonomy';
      const indelClearance = () => selects.filter.value === 'indel_clearance';
      const symbol = () => '≥';
      const commonRows = row => row.filter_key === selects.filter.value && row.variant_type === selects['variant-type'].value
        && row.target_context === selects['target-context'].value && row.consequence === selects.consequence.value;
      const logarithmic = () => selects['threshold-scale'].value === 'log';
      const xaxis = (groups, logScale) => {
        if (taxonomy()) return {title: {text: 'Human lineage: broad → narrow'}, type: 'category',
          categoryorder: 'array', categoryarray: config.lineage.map(item => item.label), tickangle: -55};
        const title = indelClearance() ? 'Indel exclusion radius (bp; 0 = off)' : 'Threshold (' + symbol() + ' N)';
        if (!logScale) return {title: {text: title}, type: 'linear', rangemode: 'tozero'};
        const max = Math.max(1, ...groups.map(group => group.rows.length ? group.rows[group.rows.length - 1].threshold : 0));
        const ticks = [0];
        for (let power = 1; power <= max; power *= 10) {
          for (const multiplier of [1, 2, 5]) if (power * multiplier <= max) ticks.push(power * multiplier);
        }
        return {title: {text: title + '; log scale of N + 1'}, type: 'log',
          tickvals: ticks.map(value => value + 1), ticktext: ticks.map(String)};
      };
      function note(id, text) {
        const element = document.getElementById(id);
        element.textContent = text;
        element.hidden = !text;
      }
      function renderCandidate() {
        selects['threshold-scale'].disabled = taxonomy();
        const selection = selects['candidate-strategy'].value;
        const strategies = selection === 'compare' ? config.strategies.map(item => item.key) : [selection];
        const groups = strategies.map(strategy => ({strategy, rows: config.candidate.filter(row =>
          commonRows(row) && row.strategy === strategy).sort((a, b) => a.threshold - b.threshold)}));
        const traces = (gnomad, logScale) => groups.filter(group => group.rows.length).map(({strategy, rows}) => ({
          type: 'scatter', mode: taxonomy() ? 'lines+markers' : 'lines', name: labels[strategy], line: {color: color(strategy), width: 2, shape: 'hv'},
          connectgaps: false, x: rows.map(row => taxonomy() ? config.lineage[row.threshold].label : logScale ? row.threshold + 1 : row.threshold),
          y: rows.map(row => gnomad ? row.gnomad_found_fraction : row.retained_fraction),
          customdata: rows.map(row => gnomad
            ? [taxonomy() ? config.lineage[row.threshold].label : row.threshold, count(row.gnomad_found_count), count(row.gnomad_eligible_count), count(row.gnomad_lookup_failed_count)]
            : [taxonomy() ? config.lineage[row.threshold].label : row.threshold, count(row.retained_variant_count), count(row.total_variant_count)]),
          hovertemplate: (taxonomy() ? 'Clade: ' : indelClearance() ? 'Indel exclusion radius (bp): ' : 'Threshold ' + symbol() + ' ') + '%{customdata[0]}<br>' + (gnomad
            ? 'gnomAD: %{customdata[1]} / %{customdata[2]}<br>Found: %{y:.2%}<br>Failed lookups excluded: %{customdata[3]}'
            : 'Retained: %{customdata[1]} / %{customdata[2]}<br>Fraction: %{y:.2%}') + '<extra>%{fullData.name}</extra>',
        }));
        for (const [id, gnomad, title, ylabel] of [
          ['retention', false, 'Candidate alleles retained', 'Fraction retained'],
          ['gnomad', true, 'Exact alleles found in gnomAD', 'gnomAD found fraction'],
        ]) {
          const logScale = !taxonomy() && !gnomad && logarithmic();
          Plotly.react('basic-filtering-' + id, traces(gnomad, logScale), {
            title: {text: title}, template: 'plotly_white', height: taxonomy() ? 510 : 410, margin: {l: 72, r: 25, t: 55, b: taxonomy() ? 175 : 110},
            xaxis: xaxis(groups, logScale), yaxis: {title: {text: ylabel}, tickformat: '.0%', range: [0, 1]},
            legend: {orientation: 'h', x: 0, y: -0.3, yanchor: 'top'},
          }, {responsive: true});
        }
        note('basic-filtering-candidate-status', indelClearance() && selects['variant-type'].value !== 'snv'
          ? 'Indel exclusion is available for SNVs only.'
          : groups.every(group => !group.rows.length) ? 'No candidate alleles for this selection.'
          : indelClearance() ? 'Keep an SNV when at least one supporting ortholog has no indel within the selected radius in the same gene and strategy. Radius 0 keeps all SNVs.' : '');
      }
      roles.forEach(role => selects[role].addEventListener('change', renderCandidate));
      renderCandidate();
    })();</script>
    """
    )

def joint_filter_view(analysis: BasicFilteringAnalysis) -> str:
    payload = json.dumps({**analysis.joint, "lineage": [name for _, name in HUMAN_LINEAGE]}, separators=(",", ":"), allow_nan=False)
    return """
    <section id="joint-filters"><h3>Combined filters</h3>
      <p>Each point represents settings on the threshold grid. Orthologs must pass the clade and indel filters before they count. For SNVs, distances must exceed the indel radius. A radius of 0 disables this filter. A variant passes when enough strategies meet the ortholog minimum in the same target gene. The frontier maximizes both candidate retention
      and the fraction found in gnomAD among successful lookups. Click a point to apply its thresholds.</p>
      <div class="analysis-controls"><label>Strategy<select data-joint="strategy"></select></label>
      <label>Variant type<select data-joint="type"></select></label>
      <label>Target context<select data-joint="context"></select></label>
      <label>Consequence (VEP)<select data-joint="consequence"></select></label></div>
      <div class="analysis-controls" data-joint="thresholds"></div>
      <p data-joint="summary" role="status"></p><div data-joint="plot" class="analysis-plot"></div>
      <div class="analysis-controls"><label>Minimum retained (%)<input type="number" min="0" max="100"
        step="any" value="10" data-joint="floor"></label>
        <button type="button" data-joint="best">Apply best gnomAD fraction</button>
        <label>Setting at selected point<select data-joint="ties"></select></label></div>
    </section>
    <script type="application/json" id="joint-grid">""" + payload + """</script>
    <script>""" + Path(__file__).with_name("joint_filters.js").read_text() + "</script>"
