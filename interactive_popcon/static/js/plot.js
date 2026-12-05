/* Plot presentation uses the current grid in browser memory. */
const boundaryDefinitions = [
  {id: 'greenwald', key: 'greenwald_fraction', name: 'Greenwald fraction', setting: 'greenwald_fraction_limit', factor: 1, color: '#2b8055', style: 'dashdot'},
  {id: 'beta', key: 'beta_N', name: 'Normalized beta', setting: 'beta_N_limit', factor: 1, color: '#a43979', style: 'dashdot'},
  {id: 'auxiliary', key: 'auxiliary_W', name: 'Auxiliary ceiling', setting: 'auxiliary_ceiling_MW', factor: 1e-6, color: '#2368a0', style: 'dash'},
  {id: 'fusion', key: 'fusion_W', name: 'Fusion boundary', setting: 'fusion_boundary_MW', factor: 1e-6, color: '#b54739', style: 'solid'},
  {id: 'lh', key: 'lh_difference_W', name: 'L–H: total loss = Martin', value: 0, factor: 1e-6, color: '#9b781d', style: 'dot'},
  {id: 'zero', key: 'auxiliary_W', name: 'Zero auxiliary heating', value: 0, factor: 1e-6, color: '#303c36', style: 'solid'},
];
const regionDefinitions = [
  {id: 'invalid', name: 'Invalid calculation', color: '#848c88'},
  {id: 'heating_surplus', name: 'Heating surplus', color: '#d89863'},
  {id: 'h_mode_extrapolation', name: 'H-mode extrapolation', color: '#dfcb77'},
];
const fireBoundaries = [
  ...boundaryDefinitions.filter(item => item.id !== 'lh').map(item => ({
    ...item, category: ['greenwald', 'beta'].includes(item.id) ? 'physics' : item.id === 'zero' ? 'regime' : 'engineering',
  })),
  {id: 'h_mode', key: 'h_mode_margin', name: 'H-mode power margin', color: '#9b781d', style: 'dot', category: 'physics'},
  {id: 'wall', key: 'wall_loading_W_m2', name: 'Wall loading ceiling', color: '#806749', style: 'dash', category: 'engineering'},
];
const fireRegions = [
  ...regionDefinitions,
  {id: 'unsupported_temperature', name: 'Unsupported local temperatures', color: '#787b95'},
  {id: 'negative_transport', name: 'Negative transport power', color: '#89877a'},
  {id: 'nonfinite', name: 'Nonfinite calculation', color: '#776d77'},
  {id: 'invalid_balance', name: 'Nonpositive loss or confinement', color: '#948075'},
  {id: 'undefined_Q', name: 'Undefined Q', color: '#9f87bf'},
  {id: 'alpha_only', name: 'Alpha-only heating sufficient', color: '#cc9862'},
  {id: 'feasible', name: 'Configured feasibility', color: '#53a684'},
  {id: 'atomic_extrapolation', name: 'CFS: extrapolated atomic data', color: '#7a8aa6'},
];
const legendCategories = {
  performance: 'Performance contours', physics: 'Physics constraints', engineering: 'Engineering constraints',
  regulatory: 'Regulatory or administrative constraints', target: 'Historical performance targets',
  regime: 'Model validity and physical regimes',
};

// Educational copy only. Names, units, levels and conversion factors still come
// from the backend registry. Each contour joins points with the same value.
const contourHelp = {
  fusion_W: 'Total D–T fusion output, including alpha and neutron energy. Only the alpha portion heats the plasma.',
  alpha_W: 'Energy carried by fusion alpha particles per second. The model assumes that they deposit all of their energy in the plasma.',
  neutron_W: 'Energy carried by fusion neutrons per second. It contributes to total fusion output and is excluded from plasma heating.',
  auxiliary_W: 'External heating required to maintain steady state after alpha and Ohmic heating. A negative value indicates a heating surplus.',
  Q: 'Ratio of total fusion power to required auxiliary power. Defined only when required auxiliary power is positive.',
  ohmic_W: 'Resistive heating from the plasma current. Uses classical resistivity and uniform current density. It is zero when Ohmic heating is disabled.',
  bremsstrahlung_W: 'Electron–ion bremsstrahlung radiated by the uniform plasma. Impurity line radiation and synchrotron losses are outside this model.',
  loss_W: 'Total thermal power lost at the selected density and temperature under IPB98(y,2). It includes both transport and bremsstrahlung.',
  transport_W: 'Total thermal loss less bremsstrahlung. A negative result invalidates the point under this loss model.',
  separatrix_W: 'Estimated power crossing the plasma boundary. In this model it equals transport power after subtracting bremsstrahlung.',
  confinement_time_s: 'Stored thermal energy divided by total loss power. The IPB98(y,2) scaling predicts this energy confinement time.',
  thermal_energy_J: 'Energy stored in the uniform electrons and ions. Both species are assumed to have the same temperature.',
  pressure_Pa: 'Total thermal pressure from electrons and ions, assuming equal densities and temperatures throughout the plasma.',
  greenwald_fraction: 'Ratio of uniform electron density to the empirical Greenwald density, which depends on current and minor radius.',
  beta_T: 'Thermal pressure divided by toroidal magnetic pressure, expressed as a percentage.',
  beta_N: 'Toroidal beta normalized by plasma current, minor radius and magnetic field. It provides a simplified pressure stability screen.',
  lh_threshold_W: 'Martin scaling estimate of the power required for the L–H transition. The boundary separately compares this estimate with total thermal loss.',
  reactivity_m3_s: 'Thermally averaged D–T fusion cross section times relative speed. The Bosch–Hale fit depends only on temperature in this model.',
};
const fireContourHelp = {
  ohmic_W: 'Electrical heating from the applied Ohmic model. It is zero when the model is disabled.',
  bremsstrahlung_W: 'Optically thin electron–ion radiation integrated using the applied profiles and effective charge.',
  loss_W: 'Sum of transport and bremsstrahlung. The role of this sum in the confinement law depends on the applied loss convention.',
  transport_W: 'Loss carried by transport. It is used as the approximate power crossing the separatrix.',
  separatrix_W: 'Approximate power through the last closed flux surface. This model takes it to be the transport loss.',
  confinement_time_s: 'Stored energy divided by the power used in the applied confinement law.',
  scaling_power_W: 'Power entering the empirical confinement fit. The loss convention identifies this with either total or transport loss.',
  thermal_energy_J: 'Volume integral of electron plus ion thermal energy at equal electron and ion temperatures.',
  pressure_Pa: 'Volume-averaged electron plus ion thermal pressure.',
  greenwald_fraction: 'Central chord line-averaged electron density divided by the Greenwald density.',
  lh_threshold_W: 'Martin L–H threshold from line-averaged density, field and surface area, with the optional isotope correction.',
  h_mode_margin: 'Applied comparison power divided by the applied L–H threshold.',
  reactivity_m3_s: 'Local Bosch–Hale reactivity averaged with the fuel-pair density weighting.',
  wall_loading_W_m2: 'Neutron power divided by the applied first-wall area or its plasma surface proxy.',
  resistance_ohm: 'Effective resistance from the applied Ohmic model.',
  loop_voltage_V: 'Plasma current times effective resistance.',
  alpha_heating_fraction: 'Alpha heating divided by total thermal loss.',
  line_density_m3: 'Approximate electron density averaged along the horizontal central chord.',
  central_density_m3: 'Electron density at the profile center.',
  central_temperature_keV: 'Electron and ion temperature at the profile center.',
  density_weighted_temperature_keV: 'Volume-averaged density times temperature divided by volume-averaged density.',
};

const boundaryHelp = {
  greenwald: 'Empirical density screen based on plasma current and minor radius. With uniform density, the model compares electron density to the configured fraction of Greenwald density. Higher fractions exceed the configured threshold.',
  beta: 'Empirical pressure stability screen based on beta normalized by current, size and magnetic field. Points with βN above the configured threshold exceed this simplified screen.',
  auxiliary: 'User-selected limit on external heating availability. Points requiring more auxiliary power exceed this scenario ceiling.',
  fusion: 'User-selected ceiling on total alpha plus neutron fusion power. Higher fusion power exceeds the scenario limit.',
  lh: 'Empirical L–H transition screen from the Martin deuterium scaling. This model compares total thermal loss, including radiation, with the predicted threshold. Below it, the H-mode confinement scaling is an extrapolation.',
  zero: 'At this line required auxiliary heating is zero. On the negative side internal heating exceeds total loss. With Ohmic heating enabled, current heating can contribute. With it off, this marks alpha-only ignition in the model.',
};

const regionHelp = {
  invalid: 'The model cannot evaluate these points consistently, for example because transport power is negative or a result is nonfinite. The underlying values stay missing if the shading is hidden.',
  heating_surplus: 'Internal heating exceeds total thermal loss, so calculated required auxiliary heating is negative. Fusion gain Q is undefined in this region.',
  h_mode_extrapolation: 'Total thermal loss falls below the Martin L–H threshold. Values are shown as extrapolations of the H-mode confinement scaling.',
};

const appearanceLabels = {gridlines: 'Gridlines', labels: 'Contour labels', legend: 'Legend', marker: 'Point marker'};

function setPlotMode(editing) {
  if (editing) exitTrace({restoreFocus: false});
  state.editingPlot = editing;
  document.getElementById('plot-view').hidden = editing;
  document.getElementById('plot-edit').hidden = !editing;
  document.getElementById('plot-title').textContent = editing ? 'Edit POPCON view' : 'Interactive POPCON';
  document.getElementById('return-view').hidden = !editing;
  document.getElementById('edit-view').hidden = editing;
  document.getElementById(editing ? 'return-view' : 'edit-view').focus({preventScroll: true});
  if (!editing) {
    if (state.plotDirty) schedulePlot();
    else resizePlot();
  }
}

function makePlotControls() {
  document.getElementById('legend-entries').addEventListener('click', event => {
    const button = event.target.closest('[data-lesson]');
    if (button) selectPlotHighlight(button.dataset.lesson);
  });
  document.getElementById('clear-highlight').addEventListener('click', () => {
    exitTrace({restoreFocus: false});
    const selected = [...document.querySelectorAll('#legend-entries [data-lesson]')]
      .find(button => button.dataset.lesson === state.highlightedLesson && button.getClientRects().length);
    clearPlotHighlight();
    (selected || document.getElementById('lines-tab')).focus({preventScroll: true});
  });
  const appearanceList = document.getElementById('appearance-list');
  for (const [key, name] of Object.entries(appearanceLabels)) {
    const label = document.createElement('label');
    label.innerHTML = `<input type="checkbox" data-appearance="${key}" checked> ${name}`;
    label.querySelector('input').addEventListener('change', event => {
      state.appearance[key] = event.target.checked;
      schedulePlot();
    });
    appearanceList.append(label);
  }
  const reset = document.createElement('button');
  reset.type = 'button';
  reset.className = 'small';
  reset.textContent = 'Reset plot appearance';
  reset.addEventListener('click', () => {
    for (const input of appearanceList.querySelectorAll('input')) {
      input.checked = true;
      state.appearance[input.dataset.appearance] = true;
    }
    schedulePlot();
  });
  appearanceList.append(reset);
  document.getElementById('edit-view').addEventListener('click', () => setPlotMode(true));
  document.getElementById('return-view').addEventListener('click', () => setPlotMode(false));
  document.getElementById('add-contour').addEventListener('click', () => addContour(document.getElementById('quantity-select').value));
  document.getElementById('reset-view').addEventListener('click', () => {
    if (!state.grid || !state.plotReady || document.getElementById('plot-view').hasAttribute('data-updating')) return;
    const grid = plotGrid();
    Plotly.relayout('popcon', {'xaxis.range': [grid.temperature_keV[0], grid.temperature_keV.at(-1)], 'yaxis.range': [grid.density_20[0], grid.density_20.at(-1)]});
  });
  document.getElementById('export-popcon').addEventListener('click', exportPopcon);
}

function setMachinePlot(session) {
  const fire = profileMachine();
  state.quantities = preset().quantities;
  state.fieldRanges = null;
  // A preset may choose its own starting contours and display settings.
  const plotDefaults = preset().plot_defaults || {};
  state.contours = session.contours ??= Object.fromEntries((plotDefaults.contours || ['fusion_W', 'auxiliary_W', 'Q']).map(key => {
    const {levels, color, style} = state.quantities[key];
    return [key, {levels: [...levels], color, style, visible: true}];
  }));
  state.boundaries = session.boundaries ??= {};
  state.regions = session.regions ??= {};
  state.targetVisibility = session.targets ??= {};
  state.boundaryItems = fire ? fireBoundaries : boundaryDefinitions;
  state.regionItems = fire ? fireRegions : regionDefinitions;
  state.targetItems = fire ? Object.entries(preset().targets).map(([id, item]) => ({
    ...item, id, color: state.quantities[item.quantity].color, style: 'dot',
  })) : [];
  document.getElementById('targets-section').hidden = !state.targetItems.length;
  document.getElementById('boundaries-title').textContent = fire ? 'Constraint and regime boundaries' : 'Operational boundaries';
  document.getElementById('regions-title').textContent = fire ? 'Model validity and physical regimes' : 'Physical regions';
  const groups = [
    [state.boundaryItems, state.boundaries, 'boundary', boundaryHelp],
    [state.regionItems, state.regions, 'region', regionHelp],
    [state.targetItems, state.targetVisibility, 'target', {}],
  ];
  for (const [definitions, visibility, group, help] of groups) {
    const list = document.getElementById(group + '-list');
    list.replaceChildren();
    const sorted = fire && group === 'boundary'
      ? Object.keys(legendCategories).flatMap(category => definitions.filter(item => item.category === category))
      : definitions;
    let category;
    for (const item of sorted) {
      if (fire && group === 'boundary' && item.category !== category) {
        category = item.category;
        const heading = document.createElement('h4');
        heading.className = 'legend-group';
        heading.textContent = legendCategories[category];
        list.append(heading);
      }
      visibility[item.id] ??= plotDefaults[group]?.[item.id] ??
        (group === 'boundary' || regionDefinitions.some(region => region.id === item.id));
      const control = document.createElement('div');
      control.className = 'display-control';
      control.innerHTML = `<label><input type="checkbox" data-${group}="${item.id}" ${visibility[item.id] ? 'checked' : ''}>
        <span><span class="display-name">${item.name}</span>
        ${group === 'boundary' ? '<small data-threshold="' + item.id + '"></small>' : ''}
        ${group === 'target' ? '<small>' + item.threshold + ' ' + item.unit + '</small>' : ''}</span>
        </label>`;
      const swatch = document.createElement('span');
      swatch.className = group === 'region' ? 'region-swatch' : 'legend-line ' + item.style;
      swatch.style.setProperty('--trace-color', item.color);
      swatch.setAttribute('aria-hidden', 'true');
      control.querySelector('.display-name').prepend(swatch);
      const explanation = fire && group === 'boundary' && item.id !== 'zero'
        ? 'Show the applied threshold on the plot. Use Input parameters to change the threshold or its enforcement.'
        : help[item.id] || (group === 'target' ? 'Historical FIRE reference from PPPL-3646 Table 1. This line has no effect on feasibility.' : 'Show this region from the applied calculation.');
      addHelp(control, item.name, explanation);
      control.querySelector('input').addEventListener('change', event => {
        visibility[item.id] = event.target.checked;
        schedulePlot();
      });
      list.append(control);
    }
  }
  document.getElementById('contour-list').replaceChildren();
  for (const key of Object.keys(state.contours)) renderContourControl(key);
  updateQuantitySelect();
}

function updateBoundaryThresholds(result) {
  const {machine, constraints, configuration} = result;
  const ohmic = configuration.models ? configuration.models.ohmic !== 'disabled' : machine.ohmic_heating;
  const descriptions = {
    greenwald: 'fG = ' + formatNumber(machine.greenwald_fraction_limit),
    beta: 'βN = ' + formatNumber(machine.beta_N_limit),
    auxiliary: 'Paux = ' + formatNumber(machine.auxiliary_ceiling_MW) + ' MW',
    fusion: 'Pfusion = ' + formatNumber(machine.fusion_boundary_MW) + ' MW',
    lh: 'Total loss = local Martin threshold',
    zero: 'Paux = 0 MW · ' + (ohmic ? 'Ohmic on' : 'alpha-only ignition'),
  };
  for (const [id, item] of Object.entries(constraints || {})) {
    descriptions[id] = item.threshold === null ? 'No ceiling specified' :
      [item.inequality === '<=' ? '≤' : '≥', formatNumber(item.threshold), item.unit,
        item.enabled ? '· enforced' : '· display only'].filter(Boolean).join(' ');
  }
  for (const [id, description] of Object.entries(descriptions)) {
    const element = document.querySelector('[data-threshold="' + id + '"]');
    if (element) element.textContent = description;
  }
}

function updateQuantitySelect() {
  const select = document.getElementById('quantity-select');
  select.replaceChildren();
  for (const [key, quantity] of Object.entries(state.quantities)) {
    if (!state.contours[key]) select.add(new Option(`${quantity.name}${quantity.unit ? ` [${quantity.unit}]` : ''}`, key));
  }
  document.getElementById('add-contour').disabled = !select.options.length;
}

function addContour(key, redraw = true) {
  if (!state.quantities[key] || state.contours[key]) return;
  const quantity = state.quantities[key];
  state.contours[key] = {levels: [...quantity.levels], color: quantity.color, style: quantity.style, visible: true};
  renderContourControl(key);
  updateQuantitySelect();
  if (redraw) schedulePlot();
}

function renderContourControl(key) {
  const quantity = state.quantities[key];
  const settings = state.contours[key];
  const row = document.createElement('div');
  row.className = 'contour-row';
  row.dataset.quantity = key;
  const unit = quantity.unit || 'dimensionless';
  row.innerHTML = `<div class="contour-top"><input id="show-${key}" type="checkbox" ${settings.visible ? 'checked' : ''} aria-label="Show ${quantity.name}">
    <label for="show-${key}">${quantity.name} <small>(${unit})</small></label>
    <button class="remove" type="button" aria-label="Remove ${quantity.name}">×</button></div>
    <div class="contour-settings">
      <label class="contour-levels">Levels<input type="text" value="${settings.levels.join(', ')}" aria-label="${quantity.name} contour levels"></label>
      <label>Colour<input type="color" value="${settings.color}" aria-label="${quantity.name} color"></label>
      <label>Line style<select aria-label="${quantity.name} line style"><option value="solid">Solid</option><option value="dash">Dash</option><option value="dot">Dot</option><option value="dashdot">Dash-dot</option></select></label>
    </div><p class="contour-message" aria-live="polite"></p>`;
  const help = (profileMachine() && fireContourHelp[key]) || contourHelp[key];
  addHelp(row.querySelector('.contour-top'), quantity.name, (help ? help + ' ' : '') +
    'Each line connects density and temperature combinations with the same value (' + unit + ').');
  const heading = row.querySelector('.contour-top');
  heading.insertBefore(heading.querySelector('.help-button'), heading.querySelector('.remove'));
  row.querySelector('select').value = settings.style;
  row.querySelector('input[type=checkbox]').addEventListener('change', event => {state.contours[key].visible = event.target.checked; updateContourMessage(key); schedulePlot();});
  row.querySelector('input[type=color]').addEventListener('input', event => {state.contours[key].color = event.target.value; schedulePlot();});
  row.querySelector('select').addEventListener('change', event => {state.contours[key].style = event.target.value; schedulePlot();});
  row.querySelector('.remove').addEventListener('click', () => {delete state.contours[key]; row.remove(); updateQuantitySelect(); schedulePlot();});
  row.querySelector('input[type=text]').addEventListener('keydown', event => {
    if (event.key === 'Enter') event.target.blur();
  });
  row.querySelector('input[type=text]').addEventListener('change', event => {
    const tokens = event.target.value.trim().split(',').map(token => token.trim());
    const levels = tokens.map(Number);
    const message = row.querySelector('.contour-message');
    if (tokens.some(token => !token) || levels.some(value => !Number.isFinite(value)) || levels.length > 30) {
      message.textContent = 'Enter 1–30 finite numbers separated by commas. Last valid levels are still displayed.';
      message.classList.add('error');
      event.target.setAttribute('aria-invalid', 'true');
      return;
    }
    event.target.removeAttribute('aria-invalid');
    message.classList.remove('error');
    state.contours[key].levels = [...new Set(levels)].sort((a, b) => a - b);
    updateContourMessage(key);
    schedulePlot();
  });
  document.getElementById('contour-list').append(row);
  updateContourMessage(key);
}

function updateContourMessage(key) {
  if (!state.fieldRanges) return;
  const message = document.querySelector('[data-quantity="' + key + '"] .contour-message');
  if (message.classList.contains('error')) return;
  const settings = state.contours[key];
  const [min, max] = state.fieldRanges[key];
  const skipped = settings.levels.filter(level => !(min < level && level < max));
  message.textContent = settings.visible && skipped.length
    ? 'Outside finite range; skipped: ' + skipped.map(formatNumber).join(', ') +
      (Number.isFinite(min) ? '. Range ' + formatNumber(min) + '–' + formatNumber(max) + '.' : '. No defined values.')
    : '';
}

function preparePlotFields() {
  const grid = plotGrid();
  if (!grid) return;
  const fields = grid.fields;
  state.plotFields = {};
  state.fieldRanges = {};
  for (const [key, quantity] of Object.entries(state.quantities)) {
    // The CFS reference has no value for a few explorer-only quantities.
    const values = fields[key] || fields.valid.map(row => row.map(() => null));
    const converted = values.map(row => row.map(value => Number.isFinite(value) ? value * quantity.factor : null));
    state.plotFields[key] = converted;
    let min = Infinity, max = -Infinity;
    for (const row of converted) for (const value of row) {
      if (value !== null) { min = Math.min(min, value); max = Math.max(max, value); }
    }
    state.fieldRanges[key] = [min, max];
  }
  Object.keys(state.contours).forEach(updateContourMessage);
  state.plotFields.lh_difference_W = fields.loss_W.map((row, j) => row.map((value, i) => value === null ? null : (value - fields.lh_threshold_W[j][i]) * 1e-6));
  state.hoverValues = fields.fusion_W.map((row, j) => row.map((value, i) => [value === null ? null : value * 1e-6, fields.auxiliary_W[j][i] === null ? null : fields.auxiliary_W[j][i] * 1e-6, fields.Q[j][i]]));
}

function contourTrace(z, level, color, style, name, width) {
  return {type: 'contour', x: plotGrid().temperature_keV, y: plotGrid().density_20, z,
    name, showlegend: false, showscale: false, connectgaps: false, autocontour: false,
    contours: {start: level, end: level, size: Math.max(1, Math.abs(level)) * 1e-6,
      coloring: 'none', showlabels: state.appearance.labels, labelfont: {size: 10, color}, labelformat: '.3~g'},
    line: {color, width, dash: style, smoothing: 0}, hoverinfo: 'skip'};
}

// Custom Tokamak: the main plot shows either the applied explorer solution or
// the cached CFS POPCON reference. Both use the same contour, boundary, region
// and axis settings; only the grid being drawn changes.
function plotGrid() {
  return state.display === 'cfs' ? state.cfsGrid : state.grid;
}

async function setDisplay(display) {
  if (!state.grid || state.machineId !== 'custom') return;
  exitTrace({restoreFocus: false});
  clearPlotHighlight();
  state.display = display;
  updateDisplaySwitch();
  if (display !== 'model') {
    const grid = state.grid;
    document.getElementById('plot-view').setAttribute('data-updating', '');
    try {
      // Thresholds and screens come from the applied explorer configuration.
      if (!state.cfsGrid) {
        const result = await api('/api/cfs-reference', grid.configuration);
        if (state.grid !== grid) return;
        state.cfsGrid = result;
      }
      if (display === 'compare') await loadComparison();
      if (state.grid !== grid) return;
    } catch (error) {
      showError(error.message);
      state.display = 'model';
    }
    updateDisplaySwitch();
  }
  preparePlotFields();
  schedulePlot();
}

function updateDisplaySwitch() {
  const custom = state.machineId === 'custom';
  const cfs = custom && ['cfs', 'compare'].includes(state.display) && state.cfsGrid;
  document.getElementById('display-switch').hidden = !custom;
  if (custom) {
    const modelButton = document.querySelector('#display-switch [data-display="model"]');
    modelButton.textContent = state.grid ? 'Explorer: ' + state.grid.model.mode_label : 'Explorer model';
    const cfsButton = document.querySelector('#display-switch [data-display="cfs"]');
    cfsButton.disabled = !preset().cfs_available;
    cfsButton.title = cfsButton.disabled ? 'Run cfs_comparison/generate_custom_tokamak.py to create the CFS reference.' : '';
    for (const button of document.querySelectorAll('#display-switch [data-display]')) {
      button.setAttribute('aria-pressed', String(button.dataset.display === state.display));
    }
  }
  const comparing = custom && state.display === 'compare';
  document.getElementById('compare-controls').hidden = !comparing;
  const notice = document.getElementById('cfs-notice');
  notice.hidden = !cfs;
  if (cfs) notice.textContent = [...state.cfsGrid.warnings,
    state.display === 'cfs' ? 'Hover shows CFS values. Clicking the plot still inspects the explorer model in the equation panel.' : ''].join(' ');
  if (comparing) {
    document.getElementById('applied-caption').textContent = 'Model comparison · Basic and Advanced use the applied machine; CFS is the fixed reference. Each model is contoured on its own grid.';
  } else if (cfs) {
    const grid = state.cfsGrid;
    document.getElementById('applied-caption').textContent = appliedLabel(grid.model) + ' · ' + grid.density_20.length +
      ' × ' + grid.temperature_keV.length + ' grid · reference machine, fixed';
  } else if (state.grid && state.appliedCaption) {
    document.getElementById('applied-caption').textContent = state.appliedCaption;
  }
}

// Comparison mode overlays one quantity from the three models on empty axes.
// Only contour lines are drawn; boundaries, regions and traces are not used.
const comparisonModels = [
  {id: 'basic', name: 'Basic', color: '#0072b2', dash: 'dash'},
  {id: 'advanced', name: 'Advanced', color: '#009e73', dash: 'solid'},
  {id: 'cfs', name: 'CFS POPCON', color: '#d55e00', dash: 'dot'},
];

function setupComparison() {
  const select = document.getElementById('compare-quantity');
  const levels = document.getElementById('compare-levels');
  select.addEventListener('change', () => {
    const key = select.value;
    state.comparison.quantity = key;
    // Start from the levels already used for this quantity, if any.
    const start = key ? (state.contours[key]?.levels || state.quantities[key].levels) : [];
    state.comparison.levels = [...start];
    levels.value = start.join(', ');
    schedulePlot();
  });
  levels.addEventListener('change', () => {
    const tokens = levels.value.split(',').map(token => token.trim()).filter(Boolean);
    const values = tokens.map(Number);
    if (values.some(value => !Number.isFinite(value)) || values.length > 30) {
      document.getElementById('compare-status').textContent = 'Enter up to 30 numbers separated by commas.';
      return;
    }
    state.comparison.levels = [...new Set(values)].sort((a, b) => a - b);
    schedulePlot();
  });
  levels.addEventListener('keydown', event => { if (event.key === 'Enter') levels.blur(); });
}

async function loadComparison() {
  // Basic and Advanced use the applied machine settings. The applied mode is
  // reused; the other mode is calculated once per applied solution.
  const applied = state.grid;
  if (state.comparison.revision === state.gridRevision) return;
  const {configuration} = applied;
  const base = {machine_id: 'custom', machine: applied.machine, grid: applied.grid, enforcement: configuration.enforcement};
  const models = configuration.mode === 'advanced' ? configuration.models : preset().models.advanced;
  const [basic, advanced] = await Promise.all([
    configuration.mode === 'basic' ? applied : api('/api/calculate', {...base, mode: 'basic'}),
    configuration.mode === 'advanced' ? applied : api('/api/calculate', {...base, mode: 'advanced', models}),
  ]);
  if (state.grid !== applied) return;
  Object.assign(state.comparison, {basic, advanced, revision: state.gridRevision});
  const select = document.getElementById('compare-quantity');
  if (select.options.length === 1) {
    for (const [key, quantity] of Object.entries(state.quantities)) {
      select.add(new Option(quantity.name + (quantity.unit ? ' [' + quantity.unit + ']' : ''), key));
    }
  }
}

function comparisonTraces() {
  const {quantity, levels, hidden} = state.comparison;
  const traces = [];
  const notes = [];
  if (!quantity) return {traces, notes: ['Choose a quantity to compare.']};
  const info = state.quantities[quantity];
  const grids = {basic: state.comparison.basic, advanced: state.comparison.advanced, cfs: state.cfsGrid};
  for (const model of comparisonModels) {
    const grid = grids[model.id];
    const visible = hidden[model.id] ? 'legendonly' : true;
    // One legend entry per model, kept even when none of its levels is drawn.
    traces.push({type: 'scatter', mode: 'lines', x: [null], y: [null], name: model.name, legendgroup: model.id,
      visible, line: {color: model.color, dash: model.dash, width: 2.2}, hoverinfo: 'skip'});
    const values = grid?.fields[quantity];
    const z = values?.map(row => row.map(value => Number.isFinite(value) ? value * info.factor : null));
    const finite = z ? z.flat().filter(value => value !== null) : [];
    if (!finite.length) {
      notes.push(model.name + ' has no ' + info.name.toLowerCase() + ' values.');
      continue;
    }
    const min = Math.min(...finite);
    const max = Math.max(...finite);
    const skipped = [];
    for (const level of levels) {
      // Draw only levels the model's grid actually crosses.
      if (!(min < level && level < max)) {
        skipped.push(formatNumber(level));
        continue;
      }
      traces.push({type: 'contour', x: grid.temperature_keV, y: grid.density_20, z, name: model.name,
        legendgroup: model.id, showlegend: false, visible, showscale: false, connectgaps: false, autocontour: false,
        contours: {start: level, end: level, size: Math.max(1, Math.abs(level)) * 1e-6, coloring: 'none',
          showlabels: state.appearance.labels, labelfont: {size: 10, color: model.color}, labelformat: '.3~g'},
        line: {color: model.color, dash: model.dash, width: 2}, hoverinfo: 'skip'});
    }
    if (skipped.length) notes.push(model.name + ': ' + skipped.join(', ') + ' not reached (range ' + formatNumber(min) + '–' + formatNumber(max) + ').');
  }
  return {traces, notes};
}

async function drawComparison() {
  const graph = document.getElementById('popcon');
  const grid = state.grid;
  const {traces, notes} = comparisonTraces();
  document.getElementById('compare-status').textContent = notes.join(' ');
  const sameGrid = drawnGridRevision === state.gridRevision && state.plotReady;
  const xRange = sameGrid ? graph._fullLayout.xaxis.range.slice() : [grid.temperature_keV[0], grid.temperature_keV.at(-1)];
  const yRange = sameGrid ? graph._fullLayout.yaxis.range.slice() : [grid.density_20[0], grid.density_20.at(-1)];
  const axis = {showgrid: state.appearance.gridlines, gridcolor: '#e9eeea', zeroline: false, mirror: true, showline: true, linecolor: '#bac8be'};
  // Clear the explorer legend; this mode has no highlight or trace targets.
  renderEducationalLegend([], new Map(), false);
  await Plotly.react(graph, traces, {margin: {l: 60, r: 17, t: 22, b: 48},
    paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {family: 'system-ui, sans-serif', size: 11, color: '#4f6358'},
    xaxis: {...axis, title: {text: 'Volume-averaged plasma temperature [keV]', standoff: 8}, range: xRange},
    yaxis: {...axis, title: {text: 'Volume-averaged electron density [10²⁰ m⁻³]', standoff: 8}, range: yRange},
    showlegend: true, legend: {orientation: 'h', x: 0.5, xanchor: 'center', y: 1.0, yanchor: 'bottom', font: {size: 11}},
    dragmode: graph.layout?.dragmode || 'zoom', hovermode: false, uirevision: state.gridRevision},
    {responsive: false, displaylogo: false, scrollZoom: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'sendChartToCloud']});
  if (!graph.dataset.comparisonLegend) {
    // Clicking a model in the legend hides or shows all of its lines.
    graph.dataset.comparisonLegend = 'true';
    graph.on('plotly_legendclick', event => {
      if (state.display !== 'compare') return true;
      const id = event.data[event.curveNumber].legendgroup;
      state.comparison.hidden[id] = !state.comparison.hidden[id];
      schedulePlot();
      return false;
    });
  }
  drawnGridRevision = state.gridRevision;
  document.getElementById('plot-view').removeAttribute('data-updating');
  document.getElementById('export-popcon').disabled = exportInProgress;
  updateHighlightControls();
}

let plotTimer;
let plotVersion = 0;
let drawnGridRevision;
let plotRunning = false;
function schedulePlot() {
  plotVersion++;
  state.plotDirty = true;
  if (state.editingPlot) return;
  clearTimeout(plotTimer);
  plotTimer = setTimeout(drawPlot, 80);
}

async function drawPlot() {
  clearTimeout(plotTimer);
  plotTimer = null;
  if (!plotGrid() || plotRunning || state.editingPlot) return;
  plotRunning = true;
  const version = plotVersion;
  try {
    state.plotDirty = false;
    if (state.display === 'compare') {
      await drawComparison();
      return;
    }
    const grid = plotGrid();
    const fields = grid.fields;
    const fire = profileMachine(grid.configuration.machine_id);
    const ohmic = fire ? grid.configuration.models.ohmic !== 'disabled' : grid.machine.ohmic_heating;
    const gridRevision = state.gridRevision;
    const traces = [{type: 'heatmap', x: grid.temperature_keV, y: grid.density_20,
      z: fields.valid.map(row => row.map(value => value ? 1 : 0)), zmin: 0, zmax: 1,
      colorscale: [[0, '#ffffff'], [1, '#ffffff']], showscale: false,
      customdata: state.hoverValues, name: 'Operating point', hovertemplate: 'T = %{x:.3g} keV<br>nₑ = %{y:.3g} × 10²⁰ m⁻³<br>Fusion: %{customdata[0]:.4g} MW<br>Required aux.: %{customdata[1]:.4g} MW<br>Q: %{customdata[2]:.4g}<extra>Click to inspect</extra>'}];
    const legend = [];
    const targets = new Map();
    for (const region of state.regionItems) {
      if (!state.regions[region.id]) continue;
      const mask = region.id === 'invalid' ? fields.valid.map(row => row.map(value => !value)) : fields[region.id];
      if (!mask || !mask.some(row => row.some(Boolean))) continue;
      const id = 'region:' + region.id;
      const target = {id, kind: 'region', key: region.id, name: region.name, color: region.color, mask};
      targets.set(id, target);
      traces.push({type: 'heatmap', meta: {traceLesson: id}, x: grid.temperature_keV, y: grid.density_20,
        z: mask.map(row => row.map(value => value ? 1 : null)), zmin: 0, zmax: 1,
        colorscale: [[0, region.color], [1, region.color]], opacity: 0.2,
        showscale: false, hoverinfo: 'skip', connectgaps: false, name: region.name});
      legend.push({name: region.name, color: region.color, region: true, target, category: 'regime'});
    }
    const exploration = regionExplorerTrace(grid);
    if (exploration) traces.push(exploration);
    const enabledBoundaries = state.boundaryItems.filter(boundary => state.boundaries[boundary.id]).map(boundary => {
      const constraint = grid.constraints?.[boundary.id];
      const level = constraint ? constraint.threshold : boundary.setting ? grid.machine[boundary.setting] : boundary.value;
      return {...boundary, level, name: constraint?.name || boundary.name, unit: constraint?.unit};
    }).filter(boundary => Number.isFinite(boundary.level));
    const enabledTargets = state.targetItems.filter(item => state.targetVisibility[item.id]);
    for (const [key, settings] of Object.entries(state.contours)) {
      if (!settings.visible) continue;
      const quantity = state.quantities[key];
      const [min, max] = state.fieldRanges[key];
      const levels = [];
      for (const level of settings.levels) {
        const duplicate = enabledBoundaries.find(boundary => boundary.key === key && Math.abs(level - boundary.level) <= 1e-10 * Math.max(1e-20, Math.abs(level)));
        const historical = enabledTargets.find(item => item.quantity === key && item.threshold === level);
        const id = duplicate ? 'boundary:' + duplicate.id : historical ? 'target:' + historical.id : 'contour:' + key + ':' + level;
        levels.push({id, value: level});
        if (duplicate || historical || !(min < level && level < max)) continue;
        const z = state.plotFields[key];
        const target = {id, kind: 'contour', key, name: quantity.name, unit: quantity.unit,
          color: settings.color, level, z};
        targets.set(id, target);
        traces.push({...contourTrace(z, level, settings.color, settings.style, quantity.name, 1.2), meta: {traceLesson: id}});
      }
      legend.push({key, name: quantity.name, unit: quantity.unit, color: settings.color, style: settings.style, levels, category: 'performance'});
    }
    for (const boundary of enabledBoundaries) {
      const {level} = boundary;
      const title = boundary.id === 'zero' && !ohmic ? 'Alpha-only ignition (Ohmic off)' : boundary.name;
      const unit = boundary.unit ?? (boundary.factor === 1e-6 && boundary.id !== 'lh' ? 'MW' : boundary.id === 'beta' ? 'βN' : '');
      const name = boundary.id === 'zero' || boundary.id === 'lh' ? title : title + ' = ' + level + (unit ? ' ' + unit : '');
      const z = state.plotFields[boundary.key];
      const crosses = z.some(row => row.some(value => value !== null && value < level)) && z.some(row => row.some(value => value !== null && value > level));
      if (crosses) {
        const id = 'boundary:' + boundary.id;
        const target = {id, kind: 'boundary', key: boundary.id, field: boundary.key, name: title, unit,
          color: boundary.color, level: boundary.id === 'lh' ? null : level, crossingLevel: level,
          sampleUnit: boundary.id === 'lh' ? 'MW difference' : unit, z};
        targets.set(id, target);
        traces.push({...contourTrace(z, level, boundary.color, boundary.style, name, 2.3), meta: {traceLesson: id}});
        legend.push({name: title, color: boundary.color, style: boundary.style, target, category: boundary.category,
          caption: document.querySelector('[data-threshold="' + boundary.id + '"]').textContent});
      }
    }
    for (const item of enabledTargets) {
      const [min, max] = state.fieldRanges[item.quantity];
      const level = item.threshold;
      if (!(min < level && level < max)) continue;
      const id = 'target:' + item.id;
      const z = state.plotFields[item.quantity];
      const target = {id, kind: 'target', key: item.quantity, name: item.name, unit: item.unit,
        color: item.color, level, z};
      targets.set(id, target);
      if (!enabledBoundaries.some(boundary => boundary.key === item.quantity && boundary.level === level)) {
        traces.push({...contourTrace(z, level, item.color, item.style, item.name, 2), meta: {traceLesson: id}});
      } else {
        const trace = traces.find(trace => trace.meta?.traceLesson === 'boundary:' +
          enabledBoundaries.find(boundary => boundary.key === item.quantity && boundary.level === level)?.id);
        if (trace) trace.meta.targetLesson = id;
      }
      legend.push({name: item.name, color: item.color, style: item.style, target, category: 'target',
        caption: formatNumber(level) + (item.unit ? ' ' + item.unit : '') + ' · PPPL-3646'});
    }
    traces.push({type: 'scatter', mode: 'markers', x: state.point ? [state.point.temperature_keV] : [], y: state.point ? [state.point.density_20] : [], name: 'Selected point', showlegend: false, visible: state.appearance.marker,
      marker: {size: 11, color: '#243735', symbol: 'circle', line: {width: 2, color: '#ffffff'}}, hovertemplate: 'Selected: %{x:.4g} keV<br>%{y:.4g} × 10²⁰ m⁻³<extra></extra>'});
    document.getElementById('plot-legend').hidden = !state.appearance.legend;
    renderEducationalLegend(legend, targets, fire);
    const firstPlot = !state.plotReady;
    const graph = document.getElementById('popcon');
    // Keep the rendered axes when only the display settings change. The
    // default extents still apply when a different grid has been calculated.
    const sameGrid = drawnGridRevision === gridRevision;
    const xRange = sameGrid ? graph._fullLayout.xaxis.range.slice() : [grid.temperature_keV[0], grid.temperature_keV.at(-1)];
    const yRange = sameGrid ? graph._fullLayout.yaxis.range.slice() : [grid.density_20[0], grid.density_20.at(-1)];
    const dragmode = sameGrid ? graph.layout.dragmode : 'zoom';
    plotSize = graph.clientWidth + '×' + graph.clientHeight;
    await Plotly.react(graph, traces, {margin: {l: 60, r: 17, t: 22, b: 48},
      paper_bgcolor: '#ffffff', plot_bgcolor: '#ffffff', font: {family: 'system-ui, sans-serif', size: 11, color: '#4f6358'},
      xaxis: {title: {text: fire ? 'Volume-averaged plasma temperature [keV]' : 'Plasma temperature [keV]', standoff: 8}, range: xRange, showgrid: state.appearance.gridlines, gridcolor: '#e9eeea', zeroline: false, mirror: true, showline: true, linecolor: '#bac8be'},
      yaxis: {title: {text: fire ? 'Volume-averaged electron density [10²⁰ m⁻³]' : 'Electron density [10²⁰ m⁻³]', standoff: 8}, range: yRange, showgrid: state.appearance.gridlines, gridcolor: '#e9eeea', zeroline: false, mirror: true, showline: true, linecolor: '#bac8be'},
      dragmode, hovermode: 'closest', showlegend: false, uirevision: gridRevision},
      {responsive: false, displaylogo: false, scrollZoom: false, modeBarButtonsToRemove: ['select2d', 'lasso2d', 'sendChartToCloud'], toImageButtonOptions: {format: 'png', filename: 'popcon', scale: 2}});
    state.plotReady = true;
    drawnGridRevision = gridRevision;
    if (firstPlot) graph.on('plotly_afterplot', applyPlotEmphasis);
    if (firstPlot) document.getElementById('popcon').on('plotly_click', event => {
      if (!event.points?.length || state.calculating || traceSession || state.display === 'compare') return;
      const selected = event.points[0];
      document.getElementById('point-temperature').value = Number(selected.x.toPrecision(7));
      document.getElementById('point-density').value = Number(selected.y.toPrecision(7));
      inspectPoint();
    });
    if (plotGrid() === grid && gridRevision === state.gridRevision) {
      document.getElementById('plot-view').removeAttribute('data-updating');
      document.getElementById('export-popcon').disabled = exportInProgress;
      updateLegendAvailability();
      if (state.highlightedLesson && !applyPlotEmphasis()) clearPlotHighlight();
      updateHighlightControls();
      updateOutsideGrid();
    }
  } catch (error) { showError(`Plot could not be drawn: ${error.message}`); }
  finally {
    plotRunning = false;
    if (version !== plotVersion) schedulePlot();
    else resizePlot();
  }
}

function updateOutsideGrid() {
  if (!state.grid || !state.point) return;
  const grid = state.grid;
  const point = state.point;
  document.getElementById('outside-grid').hidden = point.temperature_keV >= grid.temperature_keV[0] && point.temperature_keV <= grid.temperature_keV.at(-1) && point.density_20 >= grid.density_20[0] && point.density_20 <= grid.density_20.at(-1);
}

async function updatePointMarker() {
  if (state.editingPlot || state.plotDirty || !state.plotReady || plotRunning || plotTimer) {
    schedulePlot();
    return;
  }
  plotRunning = true;
  const version = plotVersion;
  try {
    const graph = document.getElementById('popcon');
    await Plotly.restyle(graph, {x: [[state.point.temperature_keV]], y: [[state.point.density_20]]}, [graph.data.length - 1]);
    updateOutsideGrid();
  } finally {
    plotRunning = false;
    if (version !== plotVersion) schedulePlot();
    else resizePlot();
  }
}

// Resize the existing graph after its container settles, including on return
// from Edit view. Plotly keeps the axes and current traces on resize.
let resizeTimer;
let plotSize;
function resizePlot() {
  const graph = document.getElementById('popcon');
  const size = graph.clientWidth + '×' + graph.clientHeight;
  if (!state.plotReady || state.editingPlot || plotRunning || size === plotSize) return;
  clearTimeout(resizeTimer);
  resizeTimer = setTimeout(async () => {
    if (state.editingPlot || plotRunning || !graph.clientWidth) return;
    try {
      plotSize = graph.clientWidth + '×' + graph.clientHeight;
      await Plotly.Plots.resize(graph);
    } catch {
      // The plot may be hidden while a resize is queued.
      plotSize = null;
    }
  }, 40);
}

// Match an already-rendered Plotly SVG group to the public trace metadata.
// Only this adapter depends on the bundled Plotly renderer's bound SVG data.
function renderedLesson(id) {
  const groups = document.querySelectorAll('#popcon .contourlayer > g, #popcon .heatmaplayer > g');
  for (const group of groups) {
    const meta = group.__data__?.[0]?.trace?.meta;
    if ((meta?.traceLesson === id || meta?.targetLesson === id) &&
        group.querySelector('path[d], image')) return group;
  }
  return null;
}

let legendTargets = new Map();
let exportLegend = [];

function clearPlotHighlight() {
  state.highlightedLesson = null;
  state.highlightedLevel = null;
  document.getElementById('legend-message').hidden = true;
  applyPlotEmphasis();
  updateHighlightControls();
}

function selectPlotHighlight(id) {
  const message = document.getElementById('legend-message');
  if (!state.grid || drawnGridRevision !== state.gridRevision || plotRunning || plotTimer) {
    message.textContent = 'Wait for the applied plot to finish updating.';
    message.hidden = false;
    return;
  }
  exitTrace({restoreFocus: false});
  clearPlotHighlight();
  const target = legendTargets.get(id);
  if (!target || !renderedLesson(id)) {
    message.textContent = 'This selection has no drawn line or region on the applied grid. Choose another level or adjust the plot settings.';
    message.hidden = false;
    return;
  }
  state.highlightedLesson = id;
  state.highlightedLevel = target.level;
  applyPlotEmphasis();
  updateHighlightControls();
}

function applyPlotEmphasis() {
  const graph = document.getElementById('popcon');
  const id = traceSession?.target.id || state.highlightedLesson;
  const target = legendTargets.get(id);
  // A boundary can have the same ID at a different value after a new grid.
  const sameLevel = target && target.level === state.highlightedLevel;
  const selected = sameLevel && state.grid && drawnGridRevision === state.gridRevision ? renderedLesson(id) : null;
  graph.toggleAttribute('data-highlight', Boolean(selected));
  graph.toggleAttribute('data-tracing', Boolean(traceSession));
  for (const group of graph.querySelectorAll('.trace-revealed')) {
    if (group !== selected) group.classList.remove('trace-revealed');
  }
  if (selected) selected.classList.add('trace-revealed');
  return Boolean(selected);
}

function updateHighlightControls() {
  const target = state.highlightedLesson && legendTargets.get(state.highlightedLesson);
  const active = target && state.grid && drawnGridRevision === state.gridRevision && renderedLesson(target.id);
  document.getElementById('highlight-tools').hidden = !active;
  if (active) {
    document.getElementById('highlight-status').textContent = traceTargetText(target);
    document.getElementById('explain-highlight').disabled = !supportsTrace(plotGrid().model, target);
  }
  for (const button of document.querySelectorAll('#legend-entries [data-lesson]')) {
    button.setAttribute('aria-pressed', Boolean(active && button.dataset.lesson === target.id));
  }
}

function renderEducationalLegend(entries, targets, fire) {
  legendTargets = targets;
  exportLegend = entries;
  const list = document.getElementById('legend-entries');
  const expanded = list.querySelector('[data-contour-family][aria-expanded=true]')?.dataset.contourFamily;
  const scrollOffset = list.scrollTop;
  const focused = list.contains(document.activeElement) ? document.activeElement.dataset : null;
  list.replaceChildren();
  document.getElementById('legend-message').hidden = true;
  const ordered = fire ? Object.keys(legendCategories).flatMap(category => entries.filter(entry => entry.category === category)) :
    [...entries.filter(entry => entry.levels), ...entries.filter(entry => entry.target?.kind === 'boundary'), ...entries.filter(entry => entry.region)];
  let category;
  for (const entry of ordered) {
    if (fire && entry.category !== category) {
      category = entry.category;
      const heading = document.createElement('h4');
      heading.className = 'legend-group';
      heading.textContent = legendCategories[category];
      list.append(heading);
    }
    const available = entry.levels?.filter(level => targets.has(level.id));
    const item = document.createElement('div');
    item.className = 'legend-entry';
    const button = document.createElement('button');
    button.type = 'button';
    if (entry.key) button.dataset.contourFamily = entry.key;
    const units = entry.unit ? ' (' + entry.unit + ')' : '';
    const caption = entry.caption || (entry.region ? 'Physical region' : entry.levels
      .map(level => formatNumber(level.value)).join(', '));
    const sample = entry.region ? 'region-swatch' : 'legend-line ' + entry.style;
    button.innerHTML = `<span class="legend-caption"><span aria-hidden="true" class="${sample}" style="--trace-color:${entry.color}"></span><strong>${entry.name}${units}</strong><span class="trace-symbol" aria-hidden="true">▸</span></span><small>${caption}</small>`;
    if (entry.target) button.dataset.lesson = entry.target.id;
    else if (entry.levels.length === 1) button.dataset.lesson = entry.levels[0].id;
    else if (available.length === 1 && entry.levels.length === available.length) button.dataset.lesson = available[0].id;
    item.append(button);
    if (!button.dataset.lesson) {
      const choices = document.createElement('div');
      choices.className = 'legend-levels';
      choices.hidden = entry.key !== expanded;
      button.setAttribute('aria-expanded', !choices.hidden);
      item.append(choices);
      // Levels suppressed as duplicate lines can still open the corresponding
      // drawn boundary, using its actual colour and threshold explanation.
      for (const level of entry.levels) {
        const choice = document.createElement('button');
        choice.type = 'button';
        choice.dataset.lesson = level.id;
        choice.textContent = formatNumber(level.value) + (entry.unit ? ' ' + entry.unit : '');
        choices.append(choice);
      }
      button.addEventListener('click', () => {
        const open = choices.hidden;
        list.querySelectorAll('.legend-levels').forEach(group => {
          group.hidden = true;
          group.parentElement.firstElementChild.setAttribute('aria-expanded', 'false');
        });
        choices.hidden = !open;
        button.setAttribute('aria-expanded', open);
        document.getElementById('legend-message').hidden = true;
        if (open) choices.scrollIntoView({block: 'nearest'});
      });
    }
    list.append(item);
  }
  list.scrollTop = scrollOffset;
  if (focused) {
    const replacement = [...list.querySelectorAll('button')].find(button =>
      focused.lesson ? button.dataset.lesson === focused.lesson : button.dataset.contourFamily === focused.contourFamily);
    replacement?.focus({preventScroll: true});
  }
}

let exportInProgress = false;
async function exportPopcon() {
  const button = document.getElementById('export-popcon');
  const status = document.getElementById('export-status');
  status.hidden = false;
  if (state.calculating || plotRunning || plotTimer || !state.grid || !state.plotReady ||
      document.getElementById('plot-view').hasAttribute('data-updating')) {
    status.textContent = 'Wait for the plot update to finish.';
    return;
  }
  if (exportInProgress) return;
  exportInProgress = true;
  const revision = state.gridRevision;
  const model = plotGrid().model;
  button.disabled = true;
  button.textContent = 'Exporting…';
  status.textContent = 'Preparing the POPCON image…';
  const graph = document.getElementById('popcon');
  const canvas = document.createElement('div');
  canvas.style.cssText = 'position:fixed;left:-16000px;top:0;width:1400px;height:900px';
  canvas.setAttribute('aria-hidden', 'true');
  document.body.append(canvas);
  try {
    const data = graph.data.map(trace => ({...trace}));
    // The on-screen legend is HTML. Give the standalone image equivalent
    // swatches for the contours, boundaries and masks actually rendered.
    for (const entry of exportLegend) {
      const drawn = entry.target ? renderedLesson(entry.target.id) : entry.levels.some(level => {
        const target = legendTargets.get(level.id);
        return target?.kind === 'contour' && renderedLesson(target.id);
      });
      if (!drawn) continue;
      const name = entry.caption || entry.unit
        ? entry.name + (entry.unit ? ' [' + entry.unit + ']' : '') + (entry.caption ? ' · ' + entry.caption : '')
        : entry.name;
      data.push({type: 'scatter', x: [null], y: [null], showlegend: true, name,
        mode: entry.region ? 'markers' : 'lines',
        marker: {symbol: 'square', color: entry.color, opacity: 0.45},
        line: {color: entry.color, dash: entry.style, width: 2}});
    }
    const exploration = data.find(trace => trace.meta?.regionExplorer);
    const regionLines = [];
    if (exploration) {
      data.push({type: 'scatter', mode: 'markers', x: [null], y: [null], name: 'Region explorer',
        showlegend: true, marker: {symbol: 'square', color: exploration.colorscale[0][1], opacity: exploration.opacity}});
      let line = 'Region explorer · ';
      for (const [i, condition] of exploration.meta.regionExplorer.entries()) {
        const part = (i ? ' AND ' : '') + condition.replaceAll('&', '&amp;').replaceAll('<', '&lt;');
        if (line.length + part.length > 125 && line) {
          regionLines.push(line);
          line = '';
        }
        line += part;
      }
      regionLines.push(line);
    }
    const height = Math.max(900, 820 + 18 * regionLines.length);
    // Clean figure for reports: no title, legend boxed inside the top-right
    // corner of the axes, and larger axis titles and tick labels.
    const axisTitle = axis => ({...axis.title, font: {size: 18, color: '#243735'}});
    const layout = {...graph.layout, width: 1400, height, autosize: false, title: {text: ''},
      xaxis: {...graph.layout.xaxis, autorange: false, range: graph._fullLayout.xaxis.range.slice(),
        title: axisTitle(graph.layout.xaxis), tickfont: {size: 14}},
      yaxis: {...graph.layout.yaxis, autorange: false, range: graph._fullLayout.yaxis.range.slice(),
        title: axisTitle(graph.layout.yaxis), tickfont: {size: 14}},
      showlegend: true,
      legend: {x: 0.99, y: 0.99, xanchor: 'right', yanchor: 'top', orientation: 'v', font: {size: 13},
        bgcolor: 'rgba(255,255,255,0.88)', bordercolor: '#bac8be', borderwidth: 1},
      margin: {l: 90, r: 30, t: 25, b: 80 + 18 * regionLines.length}};
    if (regionLines.length) layout.annotations = [{text: regionLines.join('<br>'), align: 'left',
      x: 0, y: 0, xref: 'paper', yref: 'paper', xanchor: 'left', yanchor: 'top', yshift: -60,
      showarrow: false, font: {size: 12}}];
    await Plotly.newPlot(canvas, data, layout, {staticPlot: true, responsive: false});
    const url = await Plotly.toImage(canvas, {format: 'png', width: 1400, height});
    if (revision !== state.gridRevision || plotGrid()?.model !== model) return;
    const link = document.createElement('a');
    link.href = url;
    // Custom Tokamak exports are named by model so the three graphs stay apart.
    link.download = state.machineId !== 'custom' ? 'popcon.png'
      : state.display === 'compare' ? 'popcon_custom_compare_' + (state.comparison.quantity || 'empty') + '.png'
      : 'popcon_custom_' + (model.id === 'cfs' ? 'cfs' : state.grid.configuration.mode) + '.png';
    document.body.append(link);
    link.click();
    link.remove();
    status.textContent = 'POPCON PNG downloaded.';
  } catch (error) {
    if (plotGrid()?.model === model) status.textContent = 'Could not export the POPCON. ' + error.message;
  } finally {
    Plotly.purge(canvas);
    canvas.remove();
    exportInProgress = false;
    button.disabled = !state.grid || document.getElementById('plot-view').hasAttribute('data-updating');
    button.textContent = 'Export POPCON';
  }
}

function updateLegendAvailability() {
  // A trace can have values on both sides globally but no line across gaps.
  for (const button of document.querySelectorAll('#legend-entries [data-lesson]')) {
    const target = legendTargets.get(button.dataset.lesson);
    const available = target && renderedLesson(target.id);
    button.classList.toggle('unavailable', !available);
    if (!available) button.title = 'This level has no line on the current grid.';
    else if (!supportsTrace(plotGrid().model, target)) button.title = 'Mathematical trace unavailable.';
    else button.title = 'Highlight this line or region';
  }
}
