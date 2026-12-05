const state = {
  defaults: null, grid: null, point: null, contours: {}, boundaries: {}, regions: {},
  machineId: 'iter', mode: 'reference', sessions: {}, display: 'model', cfsGrid: null,
  // Custom Tokamak comparison mode: one quantity overlaid from Basic, Advanced and CFS.
  comparison: {quantity: '', levels: [], hidden: {}, basic: null, advanced: null, revision: null},
  gridRevision: 0, plotReady: false, calculating: false, editingPlot: false, plotDirty: true,
  appearance: {gridlines: true, labels: true, legend: true, marker: true},
};
const parameterGroups = [
  {title: 'Machine geometry', open: true, geometry: true, fields: ['major_radius_m', 'minor_radius_m', 'elongation']},
  {title: 'Magnetic configuration', open: true, fields: ['toroidal_field_T', 'plasma_current_MA']},
  {title: 'Physics assumptions', open: true, fields: ['H98', 'deuterium_fraction', 'coulomb_logarithm', 'ohmic_heating']},
  {title: 'Operational thresholds', fields: ['auxiliary_ceiling_MW', 'fusion_boundary_MW', 'greenwald_fraction_limit', 'beta_N_limit']},
  {title: 'Calculation grid', config: 'grid', fields: ['temperature_min_keV', 'temperature_max_keV', 'density_min_20', 'density_max_20', 'temperature_points', 'density_points']},
];
const fireGroups = [
  {title: 'Machine geometry', open: true, geometry: true, model: 'geometry', fields: ['major_radius_m', 'minor_radius_m', 'elongation', 'triangularity']},
  parameterGroups[1],
  {title: 'Density profile', model: 'density', fields: ['density_exponent', 'density_edge_fraction']},
  {title: 'Temperature profile', model: 'temperature', fields: ['temperature_exponent', 'temperature_edge_fraction']},
  {title: 'Plasma composition', model: 'composition', fields: ['helium_fraction', 'beryllium_fraction', 'deuterium_fraction']},
  {title: 'Ohmic heating', model: 'ohmic', fields: ['coulomb_logarithm']},
  {title: 'Energy confinement', model: 'confinement', fields: ['H98', 'H20']},
  {title: 'Loss accounting', model: 'loss', fields: []},
  {title: 'H-mode comparison', model: 'comparison', fields: []},
  {title: 'H-mode threshold', model: 'threshold', fields: []},
  {title: 'Physics constraints', screens: {greenwald: 'greenwald_fraction_limit', beta: 'beta_N_limit', h_mode: 'h_mode_margin_limit'}},
  {title: 'Engineering constraints', screens: {auxiliary: 'auxiliary_ceiling_MW', fusion: 'fusion_boundary_MW', wall: 'wall_loading_limit'}, fields: ['wall_area_m2']},
  parameterGroups.at(-1),
];

// Label, units, explanation, and native input bounds when available.
// The API validates strict positivity and relationships between fields.
const inputHelp = {
  major_radius_m: ['Major radius, R', 'm', 'Distance from the symmetry axis to the plasma centre. Must be positive and exceed the minor radius. Sets the volume, surface area and aspect ratio, and enters IPB98(y,2).'],
  minor_radius_m: ['Minor radius, a', 'm', 'Horizontal half-width of the plasma cross section. Must be positive and smaller than the major radius. Sets the cross-sectional area, aspect ratio and Greenwald density.'],
  elongation: ['Elongation, κ', 'dimensionless', 'Ratio of vertical to horizontal half-width of the plasma cross section. Must be positive. Changes plasma volume and surface area and enters the confinement scaling.'],
  toroidal_field_T: ['Toroidal field, B', 'T', 'Strength of the toroidal magnetic field in tesla. Must be positive. Enters the confinement scaling, plasma beta and the Martin L–H threshold.'],
  plasma_current_MA: ['Plasma current, Iₚ', 'MA', 'Total toroidal plasma current in megaamperes. Must be positive. Enters Ohmic heating, confinement, Greenwald density and normalized beta.'],
  H98: ['Confinement, H98', 'dimensionless', 'Positive multiplier on IPB98(y,2). A value of 1 gives the nominal prediction. Larger values improve confinement and change the total loss and auxiliary heating required.'],
  deuterium_fraction: ['Deuterium fraction', 'dimensionless', 'Fraction of fuel ions that are deuterium, from 0 to 1 inclusive. The remainder is tritium. The mixture sets the fusion reaction rate and mean ion mass for confinement.', 'min="0" max="1"'],
  coulomb_logarithm: ['Coulomb logarithm, ln Λ', 'dimensionless', 'Positive measure of the cumulative effect of Coulomb collisions. The simplified Spitzer resistivity model uses a user-specified constant to calculate Ohmic heating.'],
  ohmic_heating: ['Enable Ohmic heating', '', 'Include electrical heating from the plasma current and classical resistivity. Turning this off sets the Ohmic contribution to zero.'],
  auxiliary_ceiling_MW: ['Auxiliary ceiling', 'MW', 'Positive scenario ceiling for the required external heating, in megawatts. It marks a power availability limit on the plot.'],
  fusion_boundary_MW: ['Fusion boundary', 'MW', 'Positive scenario ceiling for total D–T fusion power, in megawatts. It can represent a design, engineering or administrative constraint.'],
  greenwald_fraction_limit: ['Greenwald fraction limit', 'dimensionless', 'Positive threshold for the ratio of model electron density to the empirical Greenwald density. A value of 1 places the boundary at the Greenwald density.'],
  beta_N_limit: ['Normalized beta limit', 'βN', 'Positive threshold in conventional normalized beta units. It is a simplified pressure and stability screen chosen for this scenario.'],
  temperature_min_keV: ['Minimum temperature', 'keV', 'Lower end of the temperature axis. Must lie in the 0.2–100 keV Bosch–Hale fit range and be smaller than the maximum. The model sets electron and ion temperatures equal.', 'min="0.2" max="100"'],
  temperature_max_keV: ['Maximum temperature', 'keV', 'Upper end of the temperature axis. Must lie in the 0.2–100 keV Bosch–Hale fit range and exceed the minimum.', 'min="0.2" max="100"'],
  density_min_20: ['Minimum density', '10²⁰ m⁻³', 'Lower end of the electron density axis, in units of 10²⁰ m⁻³. Must be positive and smaller than the maximum. The model uses uniform density.'],
  density_max_20: ['Maximum density', '10²⁰ m⁻³', 'Upper end of the electron density axis, in units of 10²⁰ m⁻³. Must be finite in SI units and exceed the positive minimum.'],
  temperature_points: ['Temperature points', '', 'Number of uniformly spaced temperature samples, including both ends. Enter an integer from 2 to 501. Increasing it gives finer contour resolution.', 'min="2" max="501"'],
  density_points: ['Density points', '', 'Number of uniformly spaced density samples, including both ends. Enter an integer from 2 to 501. Increasing it gives finer contour resolution.', 'min="2" max="501"'],
  temperature_keV: ['Temperature', 'keV', 'Electron and ion temperature at the inspected point. Enter 0.2–100 keV. Inspection evaluates this exact coordinate using the applied machine settings.', 'min="0.2" max="100"'],
  density_20: ['Electron density', '10²⁰ m⁻³', 'Uniform electron density at the inspected point. Enter a positive value in units of 10²⁰ m⁻³. Inspection can evaluate points outside the plotted grid.'],
};
Object.assign(inputHelp, {
  triangularity: ['Separatrix triangularity, δ', '', 'Shape of the prescribed plasma boundary. Zero recovers an ellipse. FIRE Table 1 lists 0.7 at the separatrix and 0.4 at 95% flux.', 'min="-0.999999" max="0.999999"'],
  density_exponent: ['Density exponent, αₙ', '', 'Controls how quickly density falls from center to edge at fixed volume average.', 'min="0"'],
  density_edge_fraction: ['Edge / central density', '', 'Electron density at the edge divided by its central value. The POPCON density remains the volume average.', 'min="0" max="1"'],
  temperature_exponent: ['Temperature exponent, αₜ', '', 'Controls temperature peaking at fixed volume average. Electron and ion temperature profiles are equal.', 'min="0"'],
  temperature_edge_fraction: ['Edge / central temperature', '', 'Temperature at the edge divided by its central value. Every local temperature must remain in 0.2–100 keV for the Bosch–Hale fit.', 'min="0" max="1"'],
  helium_fraction: ['Helium fraction, nHe/nₑ', '', 'Fully ionized helium supplies two electrons per ion. Use a fraction, e.g. 0.02 for 2%.', 'min="0" max="1"'],
  beryllium_fraction: ['Beryllium fraction, nBe/nₑ', '', 'Fully ionized beryllium supplies four electrons per ion. Use a fraction, e.g. 0.03 for 3%.', 'min="0" max="1"'],
  H20: ['ITPA20 multiplier', '', 'Confinement multiplier relative to the nominal Verdoolaege et al. 2021 Eq. 7 fit.'],
  h_mode_margin_limit: ['Minimum H-mode margin', '', 'Minimum ratio of the selected comparison power to the L–H threshold. A ratio of one places the screen at the model threshold.'],
  wall_area_m2: ['Effective first wall area', 'm²', 'Enter the effective neutron-facing first-wall area. Zero uses the applied plasma surface area as an approximate proxy.', 'min="0"'],
  wall_loading_limit: ['Wall loading ceiling', 'MW/m²', 'An optional user-specified engineering screen. Zero leaves this ceiling unspecified.', 'min="0"'],
});
const modelHelp = {
  geometry: ['Plasma boundary', 'Choose an ellipse or a prescribed Miller-type triangular surface. Both use the same radii and elongation.'],
  density: ['Density profile', 'The radial model varies density from axis to boundary while holding volume-averaged density fixed.'],
  temperature: ['Temperature profile', 'The radial model varies temperature from axis to boundary while holding volume-averaged temperature fixed.'],
  composition: ['Plasma composition', 'Helium and beryllium dilute the fuel at fixed electron density. The model derives total ion density and effective charge.'],
  ohmic: ['Ohmic model', 'Uniform uses average temperature. Conductivity weighted sums parallel channels across the plasma area. Both assume that the specified current is carried Ohmically.'],
  confinement: ['Energy confinement law', 'Choose a published scaling for global thermal confinement. The profile models use the central chord line-averaged density.'],
  loss: ['Confinement loss convention', 'Use the scaling power as total loss, or treat it as transport and add radiation once as an approximation.'],
  threshold: ['L–H threshold law', 'The isotope option multiplies the Martin deuterium threshold by 2 divided by the mean D–T fuel mass.'],
  comparison: ['H-mode comparison power', 'Compare the threshold to total loss or to transport as an estimate of separatrix power.'],
};

// FIRE and the Custom Tokamak share the Basic/Advanced profile model and controls.
function profileMachine(id = state.machineId) {
  return id === 'fire' || id === 'custom';
}

function preset() {
  return profileMachine() ? state.defaults.presets[state.machineId] : state.defaults;
}

function newDraft() {
  const defaults = preset();
  return {machine: {...defaults.machine}, grid: {...defaults.grid}, point: {...defaults.point},
    models: {...defaults.models?.advanced}, enforcement: {...defaults.enforcement}};
}

function showError(message = '') {
  const banner = document.getElementById('error');
  banner.textContent = message;
  banner.hidden = !message;
}

async function api(url, payload, signal) {
  const response = await fetch(url, payload ? {method: 'POST', headers: {'Content-Type': 'application/json'}, body: JSON.stringify(payload), signal} : {signal});
  const result = await response.json();
  if (!response.ok) throw new Error(result.error || `Request failed (${response.status}).`);
  return result;
}

function createField(key, config, id) {
  const fireHelp = {
    elongation: ['Separatrix elongation, κ', '', 'Applied vertical-to-horizontal half-width ratio. FIRE reports κ = 2.0 at the separatrix and 1.77 at 95% flux. The confinement law uses effective elongation from the modeled area or volume.'],
    fusion_boundary_MW: ['20 s fusion power ceiling', 'MW', 'FIRE’s design study used 200 MW at the 20 second flat top as a vessel-heating screen. Edit to explore a different assumed ceiling.'],
    density_min_20: ['Minimum volume-averaged density', '10²⁰ m⁻³', 'Positive lower end of the volume-averaged electron density axis.'],
    density_max_20: ['Maximum volume-averaged density', '10²⁰ m⁻³', 'Positive upper end of the volume-averaged electron density axis.'],
    temperature_min_keV: ['Minimum volume-averaged temperature', 'keV', 'Lower end of the volume-averaged temperature scan. Local temperatures are checked against the reactivity domain independently.', 'min="0.2" max="100"'],
    temperature_max_keV: ['Maximum volume-averaged temperature', 'keV', 'Upper end of the volume-averaged temperature scan. Local temperatures are checked against the reactivity domain independently.', 'min="0.2" max="100"'],
    temperature_keV: ['Volume-averaged temperature', 'keV', 'Exact volume-averaged temperature of both electrons and ions.', 'min="0.2" max="100"'],
    density_20: ['Volume-averaged electron density', '10²⁰ m⁻³', 'Exact volume-averaged density. The line average is calculated separately.'],
  };
  const customHelp = {
    elongation: ['Separatrix elongation, κ', '', 'Applied boundary elongation. Triangular shaped geometry uses it with δ. The equivalent-area ellipse (Basic) uses κ_eq = A_shaped/(πa²), about 1.680 for κ = 1.70 and δ = 0.30.'],
    triangularity: ['Separatrix triangularity, δ', '', 'Shape of the prescribed boundary. The equivalent-area ellipse uses it only to calculate the area it preserves.', 'min="-0.999999" max="0.999999"'],
    fusion_boundary_MW: ['Fusion power ceiling', 'MW', 'Optional. The Custom Tokamak specifies no ceiling; zero leaves it unspecified.', 'min="0"'],
  };
  const [name, unit, description, bounds = ''] = (state.machineId === 'custom' && customHelp[key]) ||
    (profileMachine() && fireHelp[key]) || inputHelp[key];
  const field = document.createElement('div');
  const checkbox = key === 'ohmic_heating' || config === 'enforcement';
  field.className = checkbox ? 'parameter-field checkbox-field' : 'parameter-field';
  const configAttribute = config ? 'data-config="' + config + '"' : '';
  const label = '<label for="' + id + '">' + (config === 'enforcement' ? 'Enforce' : name) + (unit && config !== 'enforcement' ? ' <span>(' + unit + ')</span>' : '') + '</label>';
  const input = checkbox
    ? '<input id="' + id + '" type="checkbox" name="' + key + '" ' + configAttribute + '>'
    : '<input id="' + id + '" type="number" name="' + key + '" ' + configAttribute +
      ' step="' + (key.endsWith('points') ? '1' : 'any') + '" ' + bounds + ' required>';
  field.innerHTML = '<div class="field-label">' + (checkbox ? input : '') + label + '</div>' + (checkbox ? '' : input);
  if (config !== 'enforcement') addHelp(field.querySelector('.field-label'), name + (unit ? ' (' + unit + ')' : ''), description);
  return field;
}

function createModelField(key) {
  const [label, help] = modelHelp[key];
  const field = document.createElement('div');
  field.className = 'parameter-field model-select-field';
  field.innerHTML = '<div class="field-label"><label for="model-' + key + '">' + label + '</label></div>' +
    '<select id="model-' + key + '" name="' + key + '" data-config="models"></select>';
  const select = field.querySelector('select');
  for (const [value, name] of Object.entries(preset().model_options[key])) select.add(new Option(name, value));
  addHelp(field.querySelector('.field-label'), label, help);
  return field;
}

function createInputs() {
  const container = document.getElementById('parameter-groups');
  container.replaceChildren();
  if (profileMachine()) container.setAttribute('role', 'tabpanel');
  else {
    container.removeAttribute('role');
    container.removeAttribute('aria-labelledby');
  }
  for (const group of profileMachine() ? fireGroups : parameterGroups) {
    const details = document.createElement('details');
    details.className = 'parameter-group';
    details.open = Boolean(group.open);
    details.innerHTML = '<summary>' + group.title + '</summary><div class="parameter-fields"></div>';
    const fields = details.querySelector('.parameter-fields');
    if (group.model) {
      fields.append(createModelField(group.model));
      details.dataset.modelGroup = group.model;
    }
    for (const [key, parameter] of Object.entries(group.screens || {})) {
      const heading = document.createElement('h3');
      heading.className = 'screen-heading';
      heading.textContent = preset().constraint_labels[key];
      const toggle = createField(parameter, 'enforcement', 'enforce-' + key);
      toggle.querySelector('input').name = key;
      toggle.querySelector('input').setAttribute('aria-label', 'Enforce ' + heading.textContent);
      fields.append(heading, createField(parameter, 'machine', 'input-' + parameter), toggle);
    }
    for (const key of group.fields || []) fields.append(createField(key, group.config || 'machine', 'input-' + key));
    if (group.geometry) {
      details.id = 'machine-geometry';
      details.insertAdjacentHTML('beforeend', '<div id="derived-geometry"></div>');
    }
    container.append(details);
  }
  const pointForm = document.getElementById('point-form');
  pointForm.replaceChildren();
  pointForm.append(createField('temperature_keV', null, 'point-temperature'),
    createField('density_20', null, 'point-density'));
  pointForm.insertAdjacentHTML('beforeend', '<button id="inspect" type="submit" disabled>Inspect point</button>');
}

function fillDefaults(draft = newDraft()) {
  for (const input of document.querySelectorAll('[data-config]')) {
    const value = draft[input.dataset.config][input.name];
    if (input.type === 'checkbox') input.checked = value;
    else input.value = value ?? '';
  }
  document.getElementById('point-temperature').value = draft.point.temperature_keV;
  document.getElementById('point-density').value = draft.point.density_20;
  showModelInputs();
}

function readPoint() {
  return {temperature_keV: document.getElementById('point-temperature').valueAsNumber,
    density_20: document.getElementById('point-density').valueAsNumber};
}

function readConfiguration(includeInactive = false) {
  const config = {machine_id: state.machineId, mode: state.mode, machine: {}, grid: {}};
  if (profileMachine()) Object.assign(config, {models: {}, enforcement: {}});
  for (const input of document.querySelectorAll('[data-config]')) {
    if (input.disabled && !includeInactive) continue;
    config[input.dataset.config][input.name] = input.type === 'checkbox' ? input.checked :
      input.tagName === 'SELECT' ? input.value : input.valueAsNumber;
  }
  return config;
}

function showModelInputs() {
  if (!profileMachine()) return;
  const advanced = state.mode === 'advanced';
  document.getElementById('parameter-groups').setAttribute('aria-labelledby', state.mode + '-tab');
  const {model_inputs, models} = preset();
  for (const tab of document.querySelectorAll('#physics-tabs [role=tab]')) {
    const selected = tab.dataset.mode === state.mode;
    tab.setAttribute('aria-selected', selected);
    tab.tabIndex = selected ? 0 : -1;
  }
  for (const select of document.querySelectorAll('[data-config="models"]')) {
    const key = select.name;
    const selected = advanced ? select.value : models.basic[key];
    select.disabled = !advanced;
    select.closest('.parameter-field').hidden = !advanced;
    const active = model_inputs[key]?.[selected] || [];
    for (const field of new Set(Object.values(model_inputs[key] || {}).flat())) {
      const input = document.getElementById('input-' + field);
      input.disabled = !active.includes(field);
      input.closest('.parameter-field').hidden = input.disabled;
    }
    const group = select.closest('details');
    group.hidden = !advanced && !group.querySelector('.parameter-field:not([hidden])');
  }
}

function updateDirty() {
  showModelInputs();
  if (!state.grid) return;
  const current = readConfiguration();
  const applied = state.grid.configuration;
  const changed = (settings, previous) => Object.entries(settings || {}).some(([key, value]) => value !== previous?.[key]);
  const dirty = current.mode !== applied.mode || changed(current.machine, applied.machine) ||
    changed(current.grid, state.grid.grid) || changed(current.models, applied.models) || changed(current.enforcement, applied.enforcement);
  document.getElementById('dirty').hidden = !dirty;
  const geometryChanged = ['major_radius_m', 'minor_radius_m', 'elongation', 'triangularity']
    .some(key => current.machine[key] !== state.grid.machine[key]) ||
    (profileMachine() && (current.models.geometry || preset().models.basic.geometry) !== applied.models.geometry);
  const description = document.getElementById('geometry-config');
  if (description) description.textContent = geometryChanged
    ? 'Showing the last applied geometry. Calculate POPCON to apply your edits.'
    : 'Calculated from the applied machine geometry.';
}

let calculationRequest = 0;
let calculationController;
let pointRequest = 0;
let pointController;
const sessionKey = 'popcon-machine-settings-v2';

function rememberMachine() {
  const session = state.sessions[state.machineId];
  if (!session || !document.getElementById('point-temperature')) return;
  session.draft = {...readConfiguration(true), point: readPoint()};
  session.grid = state.grid;
  session.pointResult = state.pointResult;
  if (state.grid) session.applied = {...state.grid.configuration, grid: state.grid.grid};
  if (state.pointResult) session.inspected = state.pointResult.point;
}

function saveMachineSessions() {
  rememberMachine();
  // Recalculate the saved settings after reload. Keep the large grids in memory.
  const sessions = {};
  for (const [id, session] of Object.entries(state.sessions)) {
    const {draft, applied, inspected, contours, boundaries, regions, targets, explorer} = session;
    sessions[id] = {draft, applied, inspected, contours, boundaries, regions, targets, explorer};
  }
  try {
    sessionStorage.setItem(sessionKey, JSON.stringify({machine: state.machineId, sessions}));
  } catch {
    // Switching machines still works when browser storage is unavailable.
  }
}

function appliedLabel(model) {
  return [model.name, model.mode_label].filter(Boolean).join(' · ');
}

function applySolution(result) {
  const oldModel = state.grid?.model;
  const modelsChanged = oldModel?.id !== result.model.id ||
    JSON.stringify(oldModel?.labels) !== JSON.stringify(result.model.labels);
  state.grid = result;
  // A new explorer solution may change the applied screens; refetch CFS.
  state.cfsGrid = null;
  state.point = null;
  state.pointResult = null;
  state.gridRevision++;
  document.getElementById('plot-view').setAttribute('data-updating', '');
  document.getElementById('export-popcon').disabled = true;
  if (modelsChanged) {
    renderModelConstants(result.model.constants, result.configuration);
    createEquationCards(result);
  }
  clearPointDisplay();
  preparePlotFields();
  renderAppliedGeometry(result.machine, result.geometry);
  updateBoundaryThresholds(result);
  document.getElementById('machine-context').textContent = appliedLabel(result.model);
  // The applied caption is restored when the plot returns from the CFS view.
  const machine = result.machine;
  const enhancement = machine.H98 === undefined ? 'ITPA20 × ' + machine.H20 : 'H98 ' + machine.H98;
  state.appliedCaption =
    appliedLabel(result.model) + ' · ' + result.grid.density_points + ' × ' + result.grid.temperature_points +
    ' grid · B ' + machine.toroidal_field_T + ' T · Iₚ ' + machine.plasma_current_MA + ' MA · ' + enhancement;
  updateDisplaySwitch();
  document.getElementById('consistency').textContent = `${result.consistency.valid_points.toLocaleString()} valid grid points. Maximum relative power-balance error: ${result.consistency.maximum_relative_balance_error === null ? 'no valid points' : result.consistency.maximum_relative_balance_error.toExponential(3)}.`;
  document.getElementById('grid-warnings').innerHTML = result.warnings.map(warning => `<p class="footnote">${warning}</p>`).join('');
  if (profileMachine(result.configuration.machine_id)) {
    const description = document.getElementById('fire-description');
    description.textContent = '';
    for (const paragraph of [result.model.summary,
      'The axes hold volume-averaged electron density and equal electron and ion temperature fixed. The central chord density enters the empirical scalings. Changing geometry can change particle inventory at the same average density.',
      'Global steady state with full alpha deposition and approximate separatrix power. The empirical confinement and H-mode scalings are extrapolations to ' + result.model.name + '.']) {
      const line = document.createElement('p');
      line.textContent = paragraph;
      description.append(line);
    }
  }
  for (const id of ['point-summary', 'point-warnings']) document.getElementById(id).hidden = true;
  document.getElementById('equation-cards').hidden = false;
  document.getElementById('point-caption').textContent = 'Updating point for the applied configuration…';
  document.getElementById('equation-point').textContent = 'Updating operating point…';
  document.getElementById('outside-grid').hidden = true;
  updateDirty();
  if (state.display !== 'model') setDisplay(state.display);
}

function displayPoint(result) {
  state.point = result.point;
  state.pointResult = result;
  renderPoint(result);
  for (const id of ['equation-cards', 'point-summary', 'point-warnings']) document.getElementById(id).hidden = false;
}

async function selectMachine(id) {
  exitTrace({restoreFocus: false});
  rememberMachine();
  calculationRequest++;
  pointRequest++;
  calculationController?.abort();
  pointController?.abort();
  state.calculating = false;
  state.grid = null;
  state.point = null;
  state.pointResult = null;
  state.machineId = id;
  state.mode = state.sessions[id]?.draft?.mode || (profileMachine(id) ? 'basic' : 'reference');
  state.display = 'model';
  state.cfsGrid = null;
  state.comparison = {quantity: '', levels: [], hidden: {}, basic: null, advanced: null, revision: null};
  const fire = profileMachine(id);
  const name = state.defaults.presets[id].name;
  document.getElementById('machine-context').textContent = name;
  document.getElementById('applied-caption').textContent = 'Waiting for ' + name + ' calculation…';
  document.getElementById('point-caption').textContent = 'Waiting for calculation…';
  document.getElementById('equation-point').textContent = 'Waiting for ' + name + '…';
  for (const element of ['dirty', 'point-pending', 'point-summary', 'point-warnings', 'outside-grid', 'equation-cards']) {
    document.getElementById(element).hidden = true;
  }
  document.getElementById('export-status').hidden = true;
  document.getElementById('export-popcon').disabled = true;
  document.getElementById('consistency').textContent = '';
  document.getElementById('grid-warnings').replaceChildren();
  document.getElementById('fire-description').textContent = 'Waiting for the applied configuration…';
  document.getElementById('constant-groups').replaceChildren();
  document.getElementById('plot-view').setAttribute('data-updating', '');
  document.getElementById('physics-tabs').hidden = !fire;
  document.getElementById('reference-assumptions').hidden = fire;
  document.getElementById('fire-assumptions').hidden = !fire;
  document.getElementById('fire-history').hidden = id !== 'fire';
  updateDisplaySwitch();
  const session = state.sessions[id] ??= {};
  clearEquationCards();
  createInputs();
  fillDefaults(session.draft);
  setMachinePlot(session);
  setRegionExplorer(session);
  clearPlotHighlight();
  if (!session.grid) {
    await calculate(session.applied, session.inspected);
    return;
  }
  showError();
  const requestId = calculationRequest;
  applySolution(session.grid);
  if (session.pointResult) displayPoint(session.pointResult);
  else await inspectPoint(session.inspected);
  if (requestId !== calculationRequest) return;
  schedulePlot();
  document.getElementById('calculate').disabled = false;
  document.getElementById('calculate').textContent = 'Calculate POPCON';
  document.getElementById('inspect').disabled = false;
  document.getElementById('status').textContent = 'Local model · solution ready';
}

async function calculate(config = readConfiguration(), selectedPoint) {
  exitTrace({restoreFocus: false});
  const requestId = ++calculationRequest;
  calculationController?.abort();
  calculationController = new AbortController();
  pointController?.abort();
  pointRequest++;
  document.getElementById('point-pending').hidden = true;
  state.calculating = true;
  document.getElementById('calculate').disabled = true;
  document.getElementById('inspect').disabled = true;
  document.getElementById('calculate').textContent = 'Calculating…';
  document.getElementById('status').textContent = 'Calculating plasma grid…';
  showError();
  try {
    const result = await api('/api/calculate', config, calculationController.signal);
    if (requestId !== calculationRequest) return;
    applySolution(result);
    await inspectPoint(selectedPoint);
    if (requestId === calculationRequest) {
      // Size the plot after the new point summary and warnings are visible.
      schedulePlot();
      document.getElementById('status').textContent = 'Local model · solution ready';
    }
  } catch (error) {
    if (requestId === calculationRequest && error.name !== 'AbortError') {
      showError(error.message + (state.grid && profileMachine()
        ? ' Showing the last successful ' + appliedLabel(state.grid.model) + ' solution.' : ''));
      document.getElementById('status').textContent = state.grid ? 'Last successful solution displayed' : 'Calculation failed';
    }
  } finally {
    if (requestId === calculationRequest) {
      state.calculating = false;
      document.getElementById('calculate').disabled = false;
      document.getElementById('inspect').disabled = !state.grid;
      document.getElementById('calculate').textContent = 'Calculate POPCON';
    }
  }
}

async function inspectPoint(point = readPoint()) {
  if (!state.grid) return;
  const requestId = ++pointRequest;
  const gridRevision = state.gridRevision;
  pointController?.abort();
  pointController = new AbortController();
  document.getElementById('point-pending').hidden = false;
  showError();
  try {
    const result = await api('/api/point', {...state.grid.configuration, point}, pointController.signal);
    if (requestId !== pointRequest || gridRevision !== state.gridRevision) return;
    displayPoint(result);
    if (!state.calculating) await updatePointMarker();
  } catch (error) {
    if (requestId === pointRequest && gridRevision === state.gridRevision && error.name !== 'AbortError') {
      showError(error.message);
      if (!state.pointResult) {
        document.getElementById('point-caption').textContent = 'Enter a valid point to inspect this configuration.';
        document.getElementById('equation-point').textContent = 'No operating point selected.';
      }
    }
  } finally {
    if (requestId === pointRequest) document.getElementById('point-pending').hidden = true;
  }
}

async function initialize() {
  try {
    setupWorkspace();
    setupHelp();
    setupTrace();
    setupEquationLinks();
    state.defaults = await api('/api/defaults');
    makePlotControls();
    setupRegionExplorer();
    if (window.MathJax?.startup?.promise) await MathJax.startup.promise;
    const machine = document.getElementById('machine-select');
    for (const [id, definition] of Object.entries(state.defaults.presets)) machine.add(new Option(definition.full_name || definition.name, id));
    machine.addEventListener('change', () => selectMachine(machine.value));
    const history = state.defaults.presets.fire;
    document.getElementById('fire-history-content').innerHTML = '<p>PPPL-3646 design values and historical predictions. Table 1 gives Q = 10 and a rounded post-sawtooth peak of 12 keV. The separate §4 simulation reports Q = 12 and 11.6 keV.</p>' +
      '<table class="results-table"><tbody>' + history.history.map(([label, value]) => '<tr><td>' + label + '</td><td>' + value + '</td></tr>').join('') +
      '</tbody></table><p><a href="' + history.history_source + '" target="_blank" rel="noopener">PPPL-3646 ↗</a></p>';
    const form = document.getElementById('machine-form');
    form.addEventListener('submit', event => {event.preventDefault(); calculate();});
    form.addEventListener('input', updateDirty);
    const tabs = document.getElementById('physics-tabs');
    tabs.addEventListener('click', event => {
      if (!event.target.dataset.mode) return;
      state.mode = event.target.dataset.mode;
      updateDirty();
    });
    tabs.addEventListener('keydown', event => {
      if (!['ArrowLeft', 'ArrowRight', 'Home', 'End'].includes(event.key)) return;
      event.preventDefault();
      const next = event.key === 'Home' ? 'basic' : event.key === 'End' ? 'advanced' :
        state.mode === 'basic' ? 'advanced' : 'basic';
      const tab = document.getElementById(next + '-tab');
      tab.click();
      tab.focus();
    });
    document.getElementById('point-form').addEventListener('submit', event => {event.preventDefault(); inspectPoint();});
    for (const button of document.querySelectorAll('#display-switch [data-display]')) {
      button.addEventListener('click', () => setDisplay(button.dataset.display));
    }
    setupComparison();
    document.getElementById('reset').addEventListener('click', () => {fillDefaults(); calculate();});
    let saved;
    try { saved = JSON.parse(sessionStorage.getItem(sessionKey)); } catch {}
    state.sessions = saved?.sessions || {};
    machine.value = Object.hasOwn(state.defaults.presets, saved?.machine) ? saved.machine : 'iter';
    window.addEventListener('pagehide', saveMachineSessions);
    machine.disabled = false;
    await selectMachine(machine.value);
  } catch (error) {
    showError(`Could not start the explorer: ${error.message}. Check that app.py is running.`);
    document.getElementById('status').textContent = 'Startup failed';
  }
}
initialize();
