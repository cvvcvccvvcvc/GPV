/* Profiles contain distinct ortholog counts at joint lineage/clearance scores. */
const SupportFilters = (() => {
  function passingCalls(calls, type, thresholds, context = 'all', mask = 0) {
    const [orthologs, , depth, radius] = thresholds;
    const passing = [];
    for (const call of calls) {
      const [targetContext, effectMask, profile] = call;
      if ((context !== 'all' && context !== targetContext) || (mask && !(mask & effectMask))) continue;
      let surviving = 0;
      for (const [lineage, clearance, count] of profile) {
        if (lineage >= depth && (type !== 'snv' || clearance >= radius)) surviving += count;
      }
      if (surviving >= Math.max(1, orthologs)) passing.push({call, surviving});
    }
    return passing;
  }
  function passingGene(calls, type, thresholds, context = 'all', mask = 0) {
    const passing = passingCalls(calls, type, thresholds, context, mask);
    return passing.length >= Math.max(1, thresholds[1]) ? passing : [];
  }
  return {passingGene};
})();
