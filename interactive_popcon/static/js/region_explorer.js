const regionSettings = {'region-respect': 'respect', 'region-visible': 'visible',
  'region-color': 'color', 'region-opacity': 'opacity'};
const regionOperators = {'>': '>', '>=': '≥', '<': '<', '<=': '≤'};
const regionComparisons = {
  '>': (value, threshold) => value > threshold,
  '>=': (value, threshold) => value >= threshold,
  '<': (value, threshold) => value < threshold,
  '<=': (value, threshold) => value <= threshold,
};

function setupRegionExplorer() {
  const byId = id => document.getElementById(id);
  const tabs = [byId('lines-tab'), byId('region-tab')];
  for (const tab of tabs) {
    tab.addEventListener('click', () => {
      for (const item of tabs) {
        const active = item === tab;
        item.setAttribute('aria-selected', active);
        item.tabIndex = active ? 0 : -1;
        byId(item.getAttribute('aria-controls')).hidden = !active;
      }
    });
    tab.addEventListener('keydown', event => {
      if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(event.key)) return;
      event.preventDefault();
      const next = event.key === 'Home' ? tabs[0] : event.key === 'End' ? tabs[1] : tabs.find(item => item !== tab);
      next.click();
      next.focus();
    });
  }
  byId('add-region-condition').addEventListener('click', () => {
    if (!state.explorer) return;
    const condition = {enabled: true, quantity: 'Q', operator: '>=', threshold: ''};
    state.explorer.conditions.push(condition);
    appendRegionCondition(condition).querySelector('[data-condition="quantity"]').focus();
    schedulePlot();
  });
  byId('clear-region-conditions').addEventListener('click', () => {
    if (!state.explorer) return;
    state.explorer.conditions.length = 0;
    byId('region-conditions').replaceChildren();
    schedulePlot();
  });
  for (const [id, key] of Object.entries(regionSettings)) {
    byId(id).addEventListener('input', event => {
      if (!state.explorer) return;
      const input = event.target;
      state.explorer[key] = input.type === 'checkbox' ? input.checked :
        input.type === 'range' ? input.valueAsNumber : input.value;
      schedulePlot();
    });
  }
}

function setRegionExplorer(session) {
  state.explorer = session.explorer ??= {conditions: [], respect: false, visible: true, color: '#338a75', opacity: 0.35};
  document.getElementById('region-summary').textContent = 'Waiting for the applied grid…';
  document.getElementById('region-conditions').replaceChildren();
  for (const condition of state.explorer.conditions) appendRegionCondition(condition);
  for (const [id, key] of Object.entries(regionSettings)) {
    const input = document.getElementById(id);
    if (input.type === 'checkbox') input.checked = state.explorer[key];
    else input.value = state.explorer[key];
  }
}

function appendRegionCondition(condition) {
  const row = document.createElement('div');
  row.className = 'region-condition';
  row.innerHTML = `<input type="checkbox" data-condition="enabled" aria-label="Enable condition">
    <select data-condition="quantity" aria-label="Calculated quantity"></select>
    <select data-condition="operator" aria-label="Inequality"></select>
    <input type="number" step="any" data-condition="threshold" aria-label="Threshold">
    <span class="region-unit"></span>
    <button type="button" class="remove" aria-label="Remove condition">×</button>`;
  const quantity = row.querySelector('[data-condition="quantity"]');
  for (const [key, item] of Object.entries(state.quantities)) quantity.add(new Option(item.name, key));
  const operator = row.querySelector('[data-condition="operator"]');
  for (const [key, symbol] of Object.entries(regionOperators)) operator.add(new Option(symbol, key));
  const unit = row.querySelector('.region-unit');
  const showUnit = () => {unit.textContent = state.quantities[quantity.value].unit || 'dimensionless';};
  for (const input of row.querySelectorAll('[data-condition]')) {
    const field = input.dataset.condition;
    if (input.type === 'checkbox') input.checked = condition[field];
    else input.value = condition[field];
  }
  showUnit();
  row.addEventListener('input', event => {
    const input = event.target;
    condition[input.dataset.condition] = input.type === 'checkbox' ? input.checked : input.value;
    showUnit();
    schedulePlot();
  });
  row.querySelector('button').addEventListener('click', () => {
    state.explorer.conditions.splice(state.explorer.conditions.indexOf(condition), 1);
    row.remove();
    document.getElementById('add-region-condition').focus({preventScroll: true});
    schedulePlot();
  });
  document.getElementById('region-conditions').append(row);
  return row;
}

// plotFields already use the units shown in the filter controls.
function regionIntersection(valid, plotFields, conditions, configured) {
  const comparisons = conditions.map(({quantity, operator, threshold}) => ({
    field: plotFields[quantity], compare: regionComparisons[operator], threshold: Number(threshold),
  }));
  return valid.map((row, j) => row.map((cell, i) => {
    if (!cell || (configured && !configured[j][i])) return false;
    return comparisons.every(({field, compare, threshold}) => {
      const value = field[j][i];
      return Number.isFinite(value) && compare(value, threshold);
    });
  }));
}

function regionExplorerTrace(grid) {
  const summary = document.getElementById('region-summary');
  const {conditions, respect, visible, color, opacity} = state.explorer;
  const enabled = conditions.filter(condition => condition.enabled);
  if (!enabled.length) {
    summary.textContent = 'Add or enable a condition to explore the applied grid.';
    return null;
  }
  if (enabled.some(({threshold}) => threshold === '' || !Number.isFinite(Number(threshold)))) {
    summary.textContent = 'Enter a numerical threshold for every enabled condition.';
    return null;
  }
  const descriptions = enabled.map(({quantity, operator, threshold}) => {
    const {name, unit} = state.quantities[quantity];
    return [name, regionOperators[operator], threshold, unit].filter(Boolean).join(' ');
  });
  if (respect) descriptions.push('meet configured operating constraints');
  const mask = regionIntersection(grid.fields.valid, state.plotFields, enabled, respect ? grid.fields.feasible : null);
  let count = 0;
  const z = mask.map(row => row.map(cell => {
    if (!cell) return null;
    count++;
    return 1;
  }));
  summary.textContent = descriptions.join(' AND ') + '. ' + (count ? count.toLocaleString() + ' satisfying grid points.' :
    'No calculated operating points satisfy these conditions.');
  if (!visible || !count) return null;
  return {type: 'heatmap', x: grid.temperature_keV, y: grid.density_20, z, zmin: 0, zmax: 1,
    colorscale: [[0, color], [1, color]], opacity, meta: {regionExplorer: descriptions}, name: 'Region explorer',
    showlegend: false, showscale: false, hoverinfo: 'skip', hoverongaps: false, zsmooth: false};
}
