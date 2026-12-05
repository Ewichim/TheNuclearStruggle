/* Equation descriptions match physics.py. No physics is evaluated here. */
function equationCards(model) {
  const {units, reaction, ipb98, radiation, spitzer, martin} = model;
  const n = value => traceTexNumber(value, 12);
  return [
    {id: 'geometry', title: 'Plasma geometry', formula: String.raw`A=\pi\kappa a^2,\quad V=2\pi R A\\ S=2\pi R L,\quad R/a,\quad \epsilon=a/R`, fallback: 'A = πκa²; V = 2π²Ra²κ; S = 2πRL; Aᵣ = R/a; ε = a/R',
     text: 'An elliptical cross section is revolved around the toroidal axis. The ellipse perimeter L is integrated numerically; there is no triangularity.',
     inputs: 'Machine inputs: R, a and κ.', downstream: 'Volume → state, fusion, Ohmic heating and radiation; surface → Martin threshold.',
     rows: [['Cross section', 'cross_section_m2', 'm²'], ['Ellipse perimeter', 'ellipse_perimeter_m', 'm'], ['Plasma volume', 'volume_m3', 'm³'], ['Plasma surface', 'surface_m2', 'm²'], ['Aspect ratio R/a', 'aspect_ratio', ''], ['Inverse aspect ratio', 'inverse_aspect_ratio', '']]},
    {id: 'state', title: 'Plasma state & stored energy', formula: String.raw`T_{\rm J}=T_{\rm keV}(${n(units.keV_to_J)})\\ p=2n_eT_{\rm J},\qquad W=3n_eT_{\rm J}V`, fallback: 'T[J] = T[keV] × 1.602176634e−16; p = 2nₑT[J]; W = 3nₑT[J]V',
     text: 'Pure fully ionized D–T: nᵢ = nₑ, nD = fD nₑ and nT = (1 − fD)nₑ. Uniform temperatures Tₑ = Tᵢ. SI pressure and energy require temperature in joules.',
     inputs: 'Selected nₑ and T; fuel fraction; volume from geometry.', upstream: ['geometry'], downstream: 'Pressure → beta; stored energy → confinement.',
     rows: [['Electron density', 'density_20', '10²⁰ m⁻³'], ['Ion density', 'ion_density_20', '10²⁰ m⁻³'], ['Deuterium density', 'deuterium_density_20', '10²⁰ m⁻³'], ['Tritium density', 'tritium_density_20', '10²⁰ m⁻³'], ['Temperature energy', 'temperature_J', 'J'], ['Pressure', 'pressure_Pa', 'kPa', 1e-3], ['Stored energy', 'thermal_energy_J', 'MJ', 1e-6]]},
    {id: 'fusion', title: 'Fusion reactivity & power', formula: String.raw`\dot N=n_Dn_T\langle\sigma v\rangle V\\ P_\alpha=\dot N(${n(reaction.alpha_MeV)}\,{\rm MeV}),\quad P_n=\dot N(${n(reaction.neutron_MeV)}\,{\rm MeV})\\ P_{\rm fus}=P_\alpha+P_n`, fallback: 'Reaction rate = nD nT ⟨σv⟩ V; Pα = rate × 3.5 MeV; Pn = rate × 14.1 MeV; Pfus = Pα + Pn',
     text: 'Both presets use the published Bosch–Hale D–T coefficients (Table VII). Alpha particles deposit all their energy in the plasma. Neutrons leave the thermal balance.',
     inputs: 'D and T densities from plasma state; T for reactivity; volume from geometry.', upstream: ['state', 'geometry'], downstream: 'Alpha heating → balance; fusion power → gain.',
     reference: ['Bosch–Hale (1992), Table VII', 'https://doi.org/10.1088/0029-5515/32/4/I07'],
     rows: [['Deuterium density', 'deuterium_density_20', '10²⁰ m⁻³'], ['Tritium density', 'tritium_density_20', '10²⁰ m⁻³'], ['D–T reactivity', 'reactivity_m3_s', 'm³/s'], ['Reaction rate', 'reaction_rate_s', 's⁻¹'], ['Alpha heating', 'alpha_W', 'MW', 1e-6], ['Neutron power', 'neutron_W', 'MW', 1e-6], ['Total fusion power', 'fusion_W', 'MW', 1e-6]]},
    {id: 'confinement', title: 'Confinement & total thermal loss', formula: String.raw`\tau_E=K\left(\frac{P_{\rm loss}}{10^6\,{\rm W}}\right)^{${n(ipb98.power)}}\\ P_{\rm loss}=10^6\,{\rm W}\left(\frac{W}{10^6\,{\rm W}\,K}\right)^{1/${n(ipb98.stored_energy_exponent)}}`, fallback: `τE = K (Ploss / 1 MW)^${ipb98.power}; Ploss[W] = 10⁶ (W[J] / (10⁶ K[s]))^(1/${ipb98.stored_energy_exponent})`,
     text: 'Combining W = τE Ploss with IPB98(y,2) gives an analytic solution. Total thermal loss includes radiation in this model; adding radiation again would double count it.',
     inputs: 'Stored energy, nₑ, machine geometry, Iₚ, B, H98 and mean ion mass M = 2fD + 3(1−fD).', upstream: ['state', 'geometry'], downstream: 'Total loss → transport and power balance.',
     extra: String.raw`K=${n(ipb98.coefficient)} H_{98} I_{\rm MA}^{${n(ipb98.current)}}B_{\rm T}^{${n(ipb98.field)}} n_{19}^{${n(ipb98.density)}}R_{\rm m}^{${n(ipb98.radius)}}\epsilon^{${n(ipb98.inverse_aspect_ratio)}}\kappa^{${n(ipb98.elongation)}}M^{${n(ipb98.mass)}}\;{\rm s}`,
     extraFallback: 'K[s] = 0.0562 H98 I[MA]^0.93 B[T]^0.15 n19^0.41 R[m]^1.97 ε^0.58 κ^0.78 M[amu]^0.19',
     reference: ['Doyle et al. (2007), Eq. 30', 'https://doi.org/10.1088/0029-5515/47/6/S02'],
     rows: [['Confinement factor K', 'confinement_factor_s', 's'], ['Stored thermal energy', 'thermal_energy_J', 'MJ', 1e-6], ['Total thermal loss', 'loss_W', 'MW', 1e-6], ['Confinement time', 'confinement_time_s', 's']]},
    {id: 'ohmic', title: 'Ohmic heating', formula: String.raw`\eta=\frac{${n(spitzer.coefficient)}\ln\Lambda}{T_{\rm keV}^{${n(spitzer.temperature_exponent)}}}\;\Omega\,{\rm m}\\ j=\frac{I_p}{A},\qquad P_{\rm OH}=\eta j^2V`, fallback: 'η[Ω m] = 1.65e−9 lnΛ / T[keV]^1.5; j[A/m²] = Iₚ[A]/A[m²]; POH = ηj²V',
     text: 'Simplified classical parallel resistivity with uniform current density and Zeff = 1. Disabling Ohmic heating sets its power contribution to zero; the classical resistivity can still be inspected.',
     inputs: 'Selected T, Coulomb logarithm, plasma current, area and volume.', upstream: ['geometry'], downstream: 'Ohmic contribution → balance.',
     reference: [modelReferences.spitzer[0], modelReferences.spitzer[2]],
     rows: [['Classical resistivity', 'resistivity_ohm_m', 'Ω m'], ['Current density', 'current_density_A_m2', 'A/m²'], ['Ohmic heating', 'ohmic_W', 'MW', 1e-6]]},
    {id: 'radiation', title: 'Bremsstrahlung radiation', formula: String.raw`P_{\rm brem}=${n(radiation.coefficient)}Z_{\rm eff} n_e^2\sqrt{T_{\rm keV}}V\;{\rm W}`, fallback: 'Pbrem[W] = 5.35e−37 Zeff nₑ[m⁻³]² √T[keV] V[m³]',
     text: 'Optically thin electron–ion bremsstrahlung, Zeff = 1. No impurity line radiation or synchrotron radiation. The normalization follows MIT PSFC’s Magnetic Fusion Energy Formulary §12.2.1.',
     inputs: 'Selected nₑ and T; volume from geometry.', upstream: ['state', 'geometry'], downstream: 'Radiation → transport split; already included in total loss.',
     rows: [['Bremsstrahlung', 'bremsstrahlung_W', 'MW', 1e-6]]},
    {id: 'transport', title: 'Transport & separatrix power', formula: String.raw`P_{\rm transport}=P_{\rm loss}-P_{\rm brem}\\ P_{\rm sep}=P_{\rm transport}`, fallback: 'Ptransport = Ploss − Pbrem; Psep = Ptransport',
     text: 'This model identifies transport loss with separatrix power. A negative transport contribution is inconsistent with these assumptions and invalidates the point.',
     inputs: 'Total thermal loss from confinement and bremsstrahlung from radiation.', upstream: ['confinement', 'radiation'], downstream: 'Transport and radiation → power balance.',
     rows: [['Total thermal loss', 'loss_W', 'MW', 1e-6], ['Bremsstrahlung', 'bremsstrahlung_W', 'MW', 1e-6], ['Transport loss', 'transport_W', 'MW', 1e-6], ['Separatrix power', 'separatrix_W', 'MW', 1e-6]]},
    {id: 'balance', title: 'Steady state power balance', formula: String.raw`P_{\rm aux}+P_\alpha+P_{\rm OH}=P_{\rm transport}+P_{\rm brem}\\ P_{\rm aux,req}=P_{\rm loss}-P_\alpha-P_{\rm OH}`, fallback: 'Paux + Pα + POH = Ptransport + Pbrem; Paux,required = Ploss − Pα − POH',
     text: 'Auxiliary heating couples completely. Negative required auxiliary power indicates a heating surplus. No neutron power is deposited into the plasma thermal balance.',
     inputs: 'Alpha heating from fusion, Ohmic heating, total loss from confinement.', upstream: ['fusion', 'ohmic', 'confinement', 'transport'], downstream: 'Required auxiliary heating → fusion gain.',
     rows: [['Alpha heating', 'alpha_W', 'MW', 1e-6], ['Required auxiliary (signed)', 'auxiliary_W', 'MW', 1e-6], ['Ohmic heating', 'ohmic_W', 'MW', 1e-6], ['Transport', 'transport_W', 'MW', 1e-6], ['Bremsstrahlung', 'bremsstrahlung_W', 'MW', 1e-6]]},
    {id: 'performance', title: 'Fusion performance', formula: String.raw`Q=\frac{P_{\rm fus}}{P_{\rm aux,req}}\quad(P_{\rm aux,req}>0)`, fallback: 'Q = Pfus / Paux,required, only when Paux,required > 0',
     text: 'Q uses positive required auxiliary heating alone in its denominator. Q is undefined at zero or negative auxiliary power. Zero auxiliary heating with Ohmic heating enabled is not alpha-only ignition.',
     inputs: 'Fusion power and signed required auxiliary power.', upstream: ['fusion', 'balance'], downstream: 'Performance contours on the POPCON.',
     rows: [['Fusion power', 'fusion_W', 'MW', 1e-6], ['Fusion gain Q', 'Q', ''], ['Confinement time', 'confinement_time_s', 's'], ['Required auxiliary', 'auxiliary_W', 'MW', 1e-6], ['Separatrix power', 'separatrix_W', 'MW', 1e-6]]},
    {id: 'limits', title: 'Plasma physics & operational limits', formula: String.raw`n_G=10^{20}\frac{I_{\rm MA}}{\pi a_{\rm m}^2}\;{\rm m}^{-3},\quad f_G=\frac{n_e}{n_G}\\ \beta_T=\frac{2\mu_0p}{B^2},\quad\beta_N=\frac{100\beta_T a_{\rm m} B_{\rm T}}{I_{\rm MA}}\\ P_{\rm LH}=10^6(${n(martin.coefficient)})n_{20}^{${n(martin.density)}}B_{\rm T}^{${n(martin.field)}}S_{\rm m^2}^{${n(martin.surface)}}\;{\rm W}`, fallback: 'nG[m⁻³] = 10²⁰ I[MA]/(πa[m]²); fG = nₑ/nG; βT = 2μ₀p/B²; βN = 100 βT a[m] B[T]/I[MA]; PLH[MW] = 0.0488 n20^0.717 B[T]^0.803 S[m²]^0.941',
     text: 'Greenwald and beta are empirical screens. The Martin deuterium scaling screens TOTAL loss here: Ploss ≥ PLH. Auxiliary and fusion boundaries are user scenario settings. Crossing a boundary does not invalidate a mathematical point.',
     inputs: 'Selected density, pressure, geometry, magnetic field and current; user thresholds.', upstream: ['state', 'geometry', 'confinement'], downstream: 'Boundary overlays and selected-point status.',
     references: [['Greenwald (1988)', 'https://doi.org/10.1088/0029-5515/28/12/009'], ['Troyon (1984)', 'https://doi.org/10.1088/0741-3335/26/1A/319'], ['Martin and Takizuka (2008)', 'https://doi.org/10.1088/1742-6596/123/1/012033']],
     rows: [['Greenwald density', 'greenwald_density_20', '10²⁰ m⁻³'], ['Greenwald fraction', 'greenwald_fraction', ''], ['Toroidal beta', 'beta_T', '%', 100], ['Normalized beta', 'beta_N', 'βN'], ['Martin L–H threshold', 'lh_threshold_W', 'MW', 1e-6]]},
  ];
}

function formatNumber(value) {
  if (value === null || value === undefined || !Number.isFinite(value)) return 'undefined';
  if (value === 0) return '0';
  if (Math.abs(value) < 0.001 || Math.abs(value) >= 1e5) return value.toExponential(3);
  return Number(value.toPrecision(5)).toLocaleString('en-US', {maximumFractionDigits: 4});
}

function formulaMarkup(latex, fallback) {
  const element = document.createElement('div');
  element.className = 'formula';
  if (window.MathJax?.typesetPromise) element.textContent = `\\[\\begin{gathered}${latex}\\end{gathered}\\]`;
  else {
    element.classList.add('fallback');
    element.textContent = fallback;
  }
  return element.outerHTML;
}

let equationMathQueue = Promise.resolve();

function clearEquationCards() {
  const containers = ['equation-cards', 'derived-geometry'].map(id => document.getElementById(id)).filter(Boolean);
  window.MathJax?.typesetClear?.(containers);
  containers.forEach(container => container.replaceChildren());
}

function setupEquationLinks() {
  document.getElementById('equation-cards').addEventListener('click', followEquationLink);
  document.getElementById('parameter-groups').addEventListener('click', followEquationLink);
}

function followEquationLink(event) {
  const add = event.target.closest('[data-add]');
  if (add) addContour(add.dataset.add);
  const jump = event.target.closest('[data-jump]');
  if (!jump) return;
  event.preventDefault();
  const target = document.getElementById('eq-' + jump.dataset.jump);
  target.open = true;
  const geometryGroup = target.closest('#machine-geometry');
  if (geometryGroup) geometryGroup.open = true;
  target.querySelector('summary').focus({preventScroll: true});
  target.scrollIntoView({block: 'nearest'});
}

function createEquationCards(result) {
  const container = document.getElementById('equation-cards');
  const geometryContainer = document.getElementById('derived-geometry');
  const openCards = new Set(document.querySelectorAll('.equation-card[open]'));
  const openIds = [...openCards].map(card => card.id);
  clearEquationCards();
  const constants = result.model.constants;
  const cards = result.configuration.models ? fireEquationCards(result) : equationCards(constants);
  const fit = constants.bosch_hale;
  const fitCoefficients = Object.keys(fit).filter(key => /^c[1-7]$/.test(key))
    .map(key => key.toUpperCase() + ' = ' + constantText(fit[key])).join(' · ');
  for (const card of cards) {
    const details = document.createElement('details');
    details.id = `eq-${card.id}`;
    details.className = `equation-card ${card.id === 'balance' ? 'balance-card' : ''}`;
    details.open = openIds.length ? openIds.includes(details.id) : card.id === 'balance';
    const references = card.references || (card.reference ? [card.reference] : []);
    const geometryCard = card.id === 'geometry';
    details.innerHTML = `<summary>${geometryCard ? 'Derived plasma geometry' : card.title}</summary><div class="equation-body">
      ${formulaMarkup(card.formula, card.fallback)}<p>${card.text}</p>
      ${card.extra ? `<details><summary>${card.extraTitle || 'IPB98 scaling factor'}</summary>${formulaMarkup(card.extra, card.extraFallback)}<p>${card.extraHelp || 'K uses I in MA, B in T, R in m, n₁₉ = nₑ/(10¹⁹ m⁻³), and M in amu. Loss power enters the empirical scaling as a numerical value in MW.'}</p></details>` : ''}
      ${card.id === 'fusion' ? `<details><summary>Bosch–Hale fit and coefficients</summary><p>θ = T / [1 − T(C₂ + T(C₄ + TC₆))/(1 + T(C₃ + T(C₅ + TC₇)))]; ξ = (${constantText(fit.gamow)}²/(4θ))^(1/3). ⟨σv⟩ = 10⁻⁶ C₁θ √[ξ/(${constantText(fit.reduced_mass_keV)} T³)] exp(−3ξ), in m³/s, with T in keV.</p><p>${fitCoefficients}</p></details>` : ''}
      ${card.id === 'geometry' ? '<p id="geometry-config">Waiting for the applied geometry…</p><div id="geometry-diagram"></div>' : ''}
      ${card.id === 'balance' ? '<div id="power-budget"></div>' : ''}
      ${card.id === 'ohmic' ? '<p id="ohmic-status"></p>' : ''}
      ${card.id === 'profiles' ? '<div id="profile-chart"></div><div id="radial-samples"></div>' : ''}
      ${card.id === 'engineering' ? '<p id="wall-area-status"></p>' : ''}
      <table class="results-table"><tbody>${card.rows.map(row => `<tr><td>${row[0]} ${state.quantities[row[1]] ? `<button type="button" data-add="${row[1]}" title="Add ${row[0]} to POPCON" aria-label="Add ${row[0]} to POPCON">+</button>` : ''}</td><td data-result="${row[1]}" data-factor="${row[3] ?? 1}">— <small>${row[2]}</small></td></tr>`).join('')}</tbody></table>
      ${card.id === 'limits' ? '<div id="point-limits"></div>' : ''}
      <div class="dependency">Inputs: ${card.inputs} ${card.upstream?.map(id => `<a href="#eq-${id}" data-jump="${id}">${cards.find(item => item.id === id).title.split(' &')[0]}</a>`).join(' · ') || ''}<br>Outputs: ${card.downstream}</div>
      ${references.map(ref => `<a class="footnote" href="${ref[1]}" target="_blank" rel="noopener">${ref[0]} ↗</a>`).join(' · ')}
      </div>`;
    (geometryCard ? geometryContainer : container).append(details);
  }
  if (window.MathJax?.typesetPromise) {
    const cardsToTypeset = [...container.children, ...geometryContainer.children];
    equationMathQueue = equationMathQueue.catch(() => {}).then(() =>
      MathJax.typesetPromise(cardsToTypeset.filter(card => card.isConnected))
    ).catch(error => console.warn('MathJax could not render; readable equation text remains.', error));
  }
}

function clearPointDisplay() {
  updateResults(document.getElementById('equation-cards'), {});
  for (const id of ['profile-chart', 'radial-samples', 'wall-area-status', 'power-budget', 'point-limits', 'ohmic-status']) {
    document.getElementById(id)?.replaceChildren();
  }
}

function updateResults(container, values) {
  container.querySelectorAll('[data-result]').forEach(cell => {
    const value = values[cell.dataset.result];
    const unit = cell.querySelector('small').outerHTML;
    cell.innerHTML = `${formatNumber(value === null ? null : value * Number(cell.dataset.factor))} ${unit}`;
  });
}

function renderAppliedGeometry(machine, geometry) {
  updateResults(document.getElementById('eq-geometry'), geometry);
  renderGeometry(machine, geometry);
}

function renderPoint(result) {
  const {fields, intermediate, point, machine} = result;
  const coordinate = `${formatNumber(point.temperature_keV)} keV · ${formatNumber(point.density_20)} × 10²⁰ m⁻³`;
  document.getElementById('point-caption').textContent = coordinate;
  document.getElementById('equation-point').textContent = 'At ' + coordinate + (result.profiles ? ' (volume averages)' : '');
  const metrics = [['Fusion power', 'fusion_W', 1e-6, 'MW'], ['Required auxiliary', 'auxiliary_W', 1e-6, 'MW'], ['Fusion gain Q', 'Q', 1, '']];
  document.getElementById('point-summary').innerHTML = metrics.map(([name, key, factor, unit]) =>
    `<div class="metric"><span>${name}</span><strong>${fields[key] === null ? '—' : formatNumber(fields[key] * factor)}</strong><small>${fields[key] === null ? '' : unit}</small></div>`
  ).join('');
  updateResults(document.getElementById('equation-cards'), {...fields, ...intermediate});
  if (result.profiles) {
    renderFirePoint(result);
    return;
  }

  const warnings = [...result.warnings];
  const limits = [['greenwald', 'Greenwald fraction'], ['beta', 'normalized beta'],
    ['auxiliary', 'auxiliary heating capacity'], ['fusion', 'fusion power']];
  if (fields.valid) {
    const outside = limits.filter(([key]) => !result.limits[key]).map(([, name]) => name);
    if (outside.length) warnings.push('Outside configured limits: ' + outside.join(', ') + '.');
    if (fields.Q === null && !fields.heating_surplus) {
      warnings.push(fields.auxiliary_W === 0
        ? 'Fusion gain Q is undefined at zero required auxiliary power.'
        : 'Fusion gain Q is undefined at this point.');
    }
  }
  const notice = document.getElementById('point-warnings');
  notice.textContent = warnings.join(' ');
  notice.classList.toggle('point-warning', warnings.length > 0);
  document.getElementById('ohmic-status').textContent = machine.ohmic_heating ? 'Ohmic heating enabled.' : 'Ohmic heating disabled: contribution = 0 MW.';
  const limitLabels = [['greenwald', 'Greenwald fraction', `≤ ${machine.greenwald_fraction_limit}`], ['beta', 'Normalized beta', `≤ ${machine.beta_N_limit}`], ['h_mode', 'H-mode screen (total loss)', '≥ Martin threshold'], ['auxiliary', 'Scenario: auxiliary heating', `≤ ${machine.auxiliary_ceiling_MW} MW`], ['fusion', 'Scenario: fusion boundary', `≤ ${machine.fusion_boundary_MW} MW`]];
  document.getElementById('point-limits').innerHTML = `${feasibilityNote(fields)}<table class="results-table">${limitLabels.map(([key, name, threshold]) => `<tr><td>${name}<br><small>${threshold}</small></td><td class="limit-result ${result.limits[key] ? '' : 'exceeded'}">${!fields.valid ? 'Not evaluated' : result.limits[key] ? 'Satisfied' : 'Outside screen'}</td></tr>`).join('')}</table>`;
  renderBudget(fields, result.consistency);
}

function feasibilityNote(fields) {
  if (!fields.valid) return '<p class="footnote">Configured feasibility is unavailable at this invalid point.</p>';
  const screens = fields.feasible ? 'Meets the applied operating screens.' : 'Outside the applied operating screens.';
  const steady = fields.steady_state_feasible ? 'Supplied steady state is feasible.' :
    fields.heating_surplus ? 'Heating surplus prevents steady state with supplied auxiliary heating.' :
    'Supplied steady state is outside the configured limits.';
  return '<p class="footnote">' + screens + ' ' + steady + '</p>';
}

function renderBudget(fields, consistency) {
  const element = document.getElementById('power-budget');
  if (!fields.valid) {
    element.innerHTML = '<p class="notice">Invalid point: no ordinary steady state power budget is shown.</p>';
    return;
  }
  const alpha = fields.alpha_W / 1e6;
  const ohmic = fields.ohmic_W / 1e6;
  const auxiliary = fields.auxiliary_W / 1e6;
  const loss = fields.loss_W / 1e6;
  const heating = alpha + ohmic + Math.max(0, auxiliary);
  const scale = Math.max(heating, loss);
  const parts = {alpha: '#be7627', aux: '#3678aa', ohmic: '#6c8a48', transport: '#236b60', radiation: '#ac7293'};
  element.innerHTML = `<div class="budget-label"><span>${auxiliary < 0 ? 'Internal heating (auxiliary = 0)' : 'Heating contributions'}</span><strong>${formatNumber(heating)} MW</strong></div>
    <div class="budget-bar">${[[alpha, parts.alpha], [Math.max(0, auxiliary), parts.aux], [ohmic, parts.ohmic]].map(([value, color]) => `<span style="width:${100 * value / scale}%;background:${color}" title="${formatNumber(value)} MW"></span>`).join('')}</div>
    <div class="budget-label"><span>Loss contributions</span><strong>${formatNumber(loss)} MW</strong></div>
    <div class="budget-bar"><span style="width:${100 * fields.transport_W / 1e6 / scale}%;background:${parts.transport}" title="Transport"></span><span style="width:${100 * fields.bremsstrahlung_W / 1e6 / scale}%;background:${parts.radiation}" title="Radiation"></span></div>
    <div class="budget-key">${Object.entries({Alpha: parts.alpha, Auxiliary: parts.aux, Ohmic: parts.ohmic, Transport: parts.transport, Radiation: parts.radiation}).map(([name, color]) => `<span><i style="background:${color}"></i>${name}</span>`).join('')}</div>
    <p class="budget-error">${auxiliary < 0 ? `Heating surplus: ${formatNumber(-auxiliary)} MW. Negative auxiliary power is a balance requirement, not supplied heating.` : `Relative balance residual: ${consistency.maximum_relative_balance_error.toExponential(2)}. Both bars use the same MW scale.`}</p>`;
}

function renderGeometry(machine, geometry) {
  const R = machine.major_radius_m;
  const a = machine.minor_radius_m;
  // The equivalent-area ellipse is drawn with κ_eq, not the input κ.
  const height = (geometry.ellipse_elongation ?? machine.elongation) * a;
  const scale = Math.min(245 / (R + a), 95 / (2 * height));
  const cx = 25 + R * scale;
  const shaped = Boolean(geometry.boundary_R_m && geometry.triangularity);
  const outline = shaped ? '<polygon points="' + geometry.boundary_R_m.map((r, i) =>
    (25 + r * scale) + ',' + (60 - geometry.boundary_Z_m[i] * scale)).join(' ') +
    '" fill="#e8f1eb" stroke="#236b60"/>' :
    `<ellipse cx="${cx}" cy="60" rx="${a * scale}" ry="${height * scale}" fill="#e8f1eb" stroke="#236b60"/>`;
  document.getElementById('geometry-diagram').innerHTML = `<svg class="geometry-diagram" viewBox="0 0 310 130" role="img" aria-label="${shaped ? 'Triangular shaped' : 'Elliptical'} plasma cross section with major radius, minor radius and vertical radius to scale"><path d="M25 10V116" stroke="#78899d" stroke-dasharray="3 3"/>${outline}<path d="M25 60H${cx + a * scale} M${cx} 60V${60 - height * scale}" stroke="#596579"/><text x="${25 + R * scale / 2}" y="76" text-anchor="middle" font-size="10" fill="#243735">R = ${R} m</text><text x="${cx + a * scale / 2}" y="56" text-anchor="middle" font-size="9" fill="#243735">a</text><text x="${cx + 5}" y="${60 - height * scale / 2}" font-size="9" fill="#243735">κa</text><text x="155" y="124" text-anchor="middle" font-size="10" fill="#596579">V = ${formatNumber(geometry.volume_m3)} m³ · axis at R = 0</text></svg>`;
}

function fireEquationCards(result) {
  const {constants, labels} = result.model;
  const {models} = result.configuration;
  const cards = equationCards(constants);
  const math = String.raw;
  const value = traceTexNumber;
  const ref = key => [modelReferences[key][0], modelReferences[key][2]];
  const update = (id, settings) => Object.assign(cards.find(card => card.id === id), settings);
  const radial = models.density === 'radial' || models.temperature === 'radial';
  const shaped = models.geometry === 'shaped';
  const corrected = models.loss === 'corrected';
  const comparison = models.comparison === 'total' ? 'total thermal loss' : 'approximate separatrix power';
  const scaling = constants[models.confinement];
  const power = value(scaling.power);
  const volumeElongation = models.confinement === 'itpa20';
  const elongationSubscript = volumeElongation ? 'V' : 'A';
  const multiplier = models.confinement === 'itpa20' ? 'H_{20}' : 'H_{98}';
  const elongationRows = [['Areal elongation A/πa²', 'areal_elongation', ''], ['Volume elongation V/(2π²Ra²)', 'volume_elongation', '']];
  const geometry = cards[0];
  geometry.rows[1] = ['Poloidal perimeter', 'perimeter_m', 'm'];
  geometry.rows.push(...elongationRows);
  const isFire = result.configuration.machine_id === 'fire';
  geometry.text = isFire ? 'The modeled boundary uses separatrix elongation. The 95% flux shape and reported area of 2.06 m² are historical references.'
    : 'The modeled boundary uses separatrix elongation.';
  if (models.geometry === 'equivalent') {
    // Same ellipse equations; only the elongation is mapped to equal area.
    geometry.text = 'Equivalent-area ellipse: the ellipse equations use κ_eq = A_shaped/(πa²), where A_shaped is the area of the (κ, δ) boundary. The poloidal area matches the shaped plasma; volume and surface area are not forced to agree.';
    geometry.rows.push(['Equivalent ellipse elongation κ_eq', 'ellipse_elongation', '']);
  }
  if (shaped) update('geometry', {
    formula: math`R(\theta)=R_0+a\cos[\theta+\arcsin(\delta)\sin\theta]\\Z(\theta)=\kappa a\sin\theta\\A=\oint (R-R_0)\,dZ,\quad L=\oint ds\\V=2\pi\int_A R\,dA,\quad S=2\pi\oint R\,ds`,
    fallback: 'Miller boundary R(θ), Z(θ); A = ∮(R − R₀)dZ; L = ∮ds; V = 2π ∫R dA; S = 2π ∮R ds.',
    text: 'A trapezoidal quadrature follows the prescribed boundary. The toroidal volume includes the area centroid offset. The surface integral weights each arc by its actual R.' + (isFire ? ' FIRE’s 95% flux shape is a historical reference.' : ''),
    inputs: 'Major radius R₀, minor radius a, separatrix elongation κ and triangularity δ.',
    reference: ref('geometry'),
  });

  cards.splice(1, 0, {
    id: 'profiles', title: 'Density & temperature profiles',
    formula: radial ? math`s_X(\rho)=f_{\rm edge}+(1-f_{\rm edge})(1-\rho^2)^\alpha\\
      X(\rho)=\langle X\rangle_V\,\frac{s_X(\rho)}{\int_0^1 s_X(\rho')\,dV/V}\\
      \bar n_{e,\rm line}=\int_0^1 n_e(\rho)\,d\rho`
      : math`n_e(\rho)=\langle n_e\rangle_V=\bar n_{e,\rm line},\quad T_e=T_i=\langle T\rangle_V`,
    fallback: 'X = volume average × sX / ∫sX dV/V; central chord density = ∫nₑ dρ.',
    text: `Density is ${labels.density.toLowerCase()} and temperature is ${labels.temperature.toLowerCase()}. The central chord is horizontal and runs through the modeled axis. Area weights use 2ρ dρ. Volume weights differentiate V(ρ) for nested similar boundaries.${shaped ? ' Shaped shells include their toroidal centroid offset.' : ''} Gauss–Legendre nodes sample the radial integrands.`,
    inputs: 'Volume-averaged density and temperature; edge-to-center fractions and exponents when enabled.',
    upstream: ['geometry'], downstream: 'Line density → empirical scalings; local densities and temperatures → pressure, fusion, radiation and weighted Ohmic heating.',
    rows: [['Volume-averaged density', 'density_20', '10²⁰ m⁻³'], ['Central chord line-averaged density', 'line_density_m3', '10²⁰ m⁻³', 1e-20],
      ['Central electron density', 'central_density_m3', '10²⁰ m⁻³', 1e-20], ['Edge electron density', 'edge_density_20', '10²⁰ m⁻³'],
      ['Density peaking', 'density_peak', ''], ['Volume-averaged temperature', 'temperature_keV', 'keV'],
      ['Central temperature', 'central_temperature_keV', 'keV'], ['Edge temperature', 'edge_temperature_keV', 'keV'],
      ['Temperature peaking', 'temperature_peak', ''], ['Density-weighted temperature', 'density_weighted_temperature_keV', 'keV']],
  }, {
    id: 'composition', title: 'Plasma composition & effective charge',
    formula: models.composition === 'impure' ? math`n_f=n_e-2n_{\rm He}-4n_{\rm Be}\\
      n_D=f_Dn_f,\quad n_T=(1-f_D)n_f\\
      n_i=n_f+n_{\rm He}+n_{\rm Be},\quad Z_{\rm eff}=\frac{\sum_s Z_s^2 n_s}{n_e}`
      : math`n_D=f_D n_e,\quad n_T=(1-f_D)n_e,\quad n_i=n_e,\quad Z_{\rm eff}=1`,
    fallback: 'Quasineutrality sets the fuel density. Zeff = Σ ns Zs² / nₑ.',
    text: `${labels.composition}. The fully ionized species fractions are constant in radius. The D–T fuel mass for scaling uses approximate isotope masses of 2 and 3 amu.`,
    inputs: 'Deuterium fraction and, when active, helium (charge 2) and beryllium (charge 4) fractions relative to electrons.',
    upstream: ['profiles'], downstream: 'Species densities → fusion and pressure; Zeff → Ohmic heating and bremsstrahlung.',
    rows: [['Fuel fraction nᶠ/nₑ', 'fuel_fraction', ''], ['Effective charge', 'zeff', ''],
      ['Ion density (volume average)', 'ion_density_20', '10²⁰ m⁻³'], ['Deuterium density (volume average)', 'deuterium_density_20', '10²⁰ m⁻³'],
      ['Tritium density (volume average)', 'tritium_density_20', '10²⁰ m⁻³'],
      ['Helium nHe/nₑ', 'He', ''], ['Beryllium nBe/nₑ', 'Be', ''], ['Mean D–T fuel mass', 'fuel_mass_amu', 'amu']],
  });
  update('state', {
    formula: math`p(\rho)=\big(n_e(\rho)+n_i(\rho)\big)T_{\rm keV}(\rho)\,${value(constants.units.keV_to_J)}\\
      \langle p\rangle_V=\frac{1}{V}\int p\,dV,\quad W_{\rm th}=\frac32\int p\,dV`,
    fallback: 'p(ρ) = (nₑ + nᵢ)T[J]; average p = ∫p dV/V; Wth = 3/2 ∫p dV.',
    text: 'Equal local electron and ion temperatures. The volume average of the density–temperature product enters pressure. Density and temperature may be correlated across the volume.',
    inputs: 'Local electron and total ion density, local temperature and volume.',
    upstream: ['profiles', 'composition', 'geometry'],
    rows: [['Volume-averaged pressure', 'pressure_Pa', 'kPa', 1e-3], ['Stored thermal energy', 'thermal_energy_J', 'MJ', 1e-6]],
  });
  const fusion = cards.find(card => card.id === 'fusion');
  update('fusion', {
    formula: (radial ? math`\dot N=\int n_D(\rho)n_T(\rho)\langle\sigma v\rangle[T(\rho)]\,dV` :
      math`\dot N=n_Dn_T\langle\sigma v\rangle(T)V`) + math`\\
      P_\alpha=\dot N(${value(constants.reaction.alpha_MeV)}\,{\rm MeV}),\quad
      P_n=\dot N(${value(constants.reaction.neutron_MeV)}\,{\rm MeV})\\P_{\rm fus}=P_\alpha+P_n`,
    fallback: 'Reaction rate = ∫nD nT ⟨σv⟩ dV; powers = reaction rate × reaction energies.',
    text: 'Both presets use published Table VII. Evaluated local temperatures and the center and edge must lie in 0.2–100 keV. The effective reactivity is weighted by nD nT where fuel is present, and equivalently by nₑ² for these fixed species fractions.',
    inputs: 'D and T densities, local ion temperature in keV, and normalized volume quadrature weights.',
    upstream: ['profiles', 'composition', 'geometry'],
    rows: fusion.rows.slice(2).map(row => row[1] === 'reactivity_m3_s' ? ['Effective D–T reactivity', ...row.slice(1)] : row),
  });
  update('confinement', {
    title: `Confinement & scaling power (${labels.confinement})`,
    formula: math`\tau_E=K(P_{\rm scale,MW})^{${power}},\quad W_{\rm th}=\tau_E P_{\rm scale}\\
      P_{\rm scale,MW}=\left(\frac{W_{\rm th,MJ}}{K}\right)^{1/(1+(${power}))}`,
    fallback: `τE = K Pscale[MW]^(${power}); Pscale[MW] = (Wth[MJ]/K)^(1/(1+(${power}))).`,
    extra: math`K=${value(scaling.coefficient)} ${multiplier} I_{\rm MA}^{${value(scaling.current)}} B_{\rm T}^{${value(scaling.field)}} \bar n_{19}^{${value(scaling.density)}}\\
      \times R_{\rm m}^{${value(scaling.radius)}}\kappa_{${elongationSubscript}}^{${value(scaling.elongation)}}\epsilon^{${value(scaling.inverse_aspect_ratio)}}M_{\rm fuel}^{${value(scaling.mass)}}${scaling.triangularity ? math`(1+\delta)^{${value(scaling.triangularity)}}` : ''}`,
    extraTitle: labels.confinement + ' scaling factor',
    extraFallback: `${labels.confinement} coefficients appear in Constants and model coefficients.`,
    extraHelp: 'K uses current in MA, magnetic field in T, central chord density in 10¹⁹ m⁻³, major radius in m and fuel mass in amu. ' +
      (volumeElongation ? 'ITPA20 uses volume elongation V/(2π²Ra²).' : 'IPB98 uses areal elongation A/(πa²).'),
    text: corrected
      ? 'Radiation-corrected approximation. The solved scaling power is treated as transport loss. The reported confinement time is stored energy divided by transport power. Published fits did not explicitly subtract radiation inside the last closed flux surface.'
      : 'Total thermal loss convention. The scaling power includes radiation, and the reported confinement time is stored energy divided by total loss.',
    inputs: `Stored energy, ${labels.confinement} multiplier, line density, fuel mass, current, field and applied geometry.`,
    upstream: ['state', 'profiles', 'composition', 'geometry'],
    downstream: 'Scaling power → loss accounting and steady state balance.',
    reference: ref(models.confinement),
    rows: [['Confinement factor K', 'confinement_factor_s', 's'], ['Scaling power', 'scaling_power_W', 'MW', 1e-6],
      ['Confinement time (' + (corrected ? 'transport' : 'total loss') + ')', 'confinement_time_s', 's']],
  });
  const eta = math`\eta(T)=\frac{${value(constants.spitzer.coefficient)}Z_{\rm eff}\ln\Lambda}{T_{\rm keV}^{3/2}}\;\Omega\,{\rm m}`;
  const weighted = models.ohmic === 'weighted';
  const ohmicEnabled = models.ohmic !== 'disabled';
  update('ohmic', {
    title: `Ohmic heating (${labels.ohmic})`,
    formula: !ohmicEnabled ? math`P_{\rm OH}=0` : weighted
      ? eta + math`\\\sigma(\rho)=1/\eta[T(\rho)],\quad L=V/A\\
        R_p=\frac{L}{\int_A\sigma\,dA},\quad P_{\rm OH}=I_p^2R_p,\quad V_{\rm loop}=I_pR_p`
      : eta + math`\\j=I_p/A,\quad P_{\rm OH}=\eta(\langle T\rangle_V)j^2 V\\R_p=P_{\rm OH}/I_p^2,\quad V_{\rm loop}=I_pR_p`,
    fallback: !ohmicEnabled ? 'Ohmic contribution = 0.' : weighted
      ? 'σ = 1/η; Rp = (V/A)/∫σ dA; POH = Ip²Rp; Vloop = Ip Rp.'
      : 'η evaluated at average T; j = Ip/A; POH = ηj²V; Rp = POH/Ip²; Vloop = Ip Rp.',
    text: !ohmicEnabled ? 'The model sets Ohmic power to zero. No resistance or loop voltage is inferred.'
      : weighted ? 'Parallel conducting channels share a path length V/A. The conductivity integral uses area weights. The specified plasma current is assumed entirely Ohmic.'
      : 'Classical parallel Spitzer resistivity evaluated at volume-averaged temperature with a linear effective-charge multiplier. Current density is uniform and the specified current is assumed entirely Ohmic.',
    inputs: ohmicEnabled ? 'Temperature, Zeff, Coulomb logarithm, plasma current, area and volume.' : 'Applied Ohmic setting.',
    upstream: ['profiles', 'composition', 'geometry'],
    rows: [...(weighted ? [['Area-averaged conductivity', 'conductivity_mean_S_m', 'S/m']] :
      ohmicEnabled ? [['Classical resistivity at average T', 'resistivity_ohm_m', 'Ω m'], ['Current density', 'current_density_A_m2', 'A/m²']] : []),
    ['Ohmic heating', 'ohmic_W', 'MW', 1e-6], ['Effective resistance', 'resistance_ohm', 'nΩ', 1e9], ['Loop voltage', 'loop_voltage_V', 'V']],
  });
  update('radiation', {
    formula: math`P_{\rm brem}=${value(constants.radiation.coefficient)}\int Z_{\rm eff} n_e^2(\rho)\sqrt{T_{\rm keV}(\rho)}\,dV`,
    fallback: 'Pbrem[W] = 5.35e−37 ∫ Zeff nₑ[m⁻³]² √T[keV] dV[m³].',
    text: 'Optically thin electron–ion bremsstrahlung evaluated with the applied local profiles and effective charge.',
    inputs: 'Local density, electron temperature, effective charge and volume weights.',
    upstream: ['profiles', 'composition', 'geometry'], reference: ref('radiation'),
  });
  update('transport', {
    formula: corrected ? math`P_{\rm transport}=P_{\rm scale}\\P_{\rm total}=P_{\rm transport}+P_{\rm brem}\\P_{\rm sep}\simeq P_{\rm transport}`
      : math`P_{\rm total}=P_{\rm scale}\\P_{\rm transport}=P_{\rm total}-P_{\rm brem}\\P_{\rm sep}\simeq P_{\rm transport}`,
    fallback: corrected ? 'Ptransport = Pscale; Ptotal = Ptransport + Pbrem; Psep ≈ Ptransport.'
      : 'Ptotal = Pscale; Ptransport = Ptotal − Pbrem; Psep ≈ Ptransport.',
    text: 'Separatrix power is approximated by transport loss. Total loss is always the sum of transport and radiation. A negative transport result invalidates the point.',
    inputs: 'Scaling power and integrated bremsstrahlung.',
  });
  const martin = constants.martin;
  const isotope = models.threshold === 'isotope';
  update('limits', {
    formula: math`n_G=10^{20}\frac{I_{\rm MA}}{\pi a_{\rm m}^2}\;{\rm m}^{-3},\quad f_G=\frac{\bar n_{e,\rm line}}{n_G}\\
      \beta_T=\frac{2\mu_0\langle p\rangle_V}{B^2},\quad\beta_N=\frac{100\beta_T a_{\rm m}B_{\rm T}}{I_{\rm MA}}\\
      P_{\rm LH,MW}=${value(martin.coefficient)}\,\bar n_{20}^{${value(martin.density)}} B_{\rm T}^{${value(martin.field)}} S_{\rm m^2}^{${value(martin.surface)}}${isotope ? math`\,(2/M_{\rm fuel})` : ''}\\
      \mathrm{margin}=\frac{P_{\rm ${models.comparison === 'total' ? 'total' : 'sep'}}}{P_{\rm LH}}`,
    fallback: 'fG = line density / Greenwald density; βT = 2 μ₀ average pressure / B²; H-mode margin = comparison / threshold.',
    text: `${labels.threshold} compared with ${comparison}. Greenwald uses the circular reference area πa². A margin below one flags H-mode extrapolation. The configured minimum margin can be set independently.`,
    inputs: 'Central chord line density, volume-averaged pressure, applied geometry, fuel mass, field, current and comparison power.',
    upstream: ['profiles', 'state', 'geometry', 'transport'],
  });
  const limits = cards.find(card => card.id === 'limits');
  if (isotope) limits.references = [...limits.references, ref('isotope')];
  limits.rows.push(['Comparison power', 'h_mode_comparison_W', 'MW', 1e-6], ['H-mode power margin', 'h_mode_margin', '']);
  cards.splice(-1, 0, {
    id: 'engineering', title: 'Neutron wall loading & alpha fraction',
    formula: math`q_n=P_n/A_{\rm wall},\quad f_\alpha=P_\alpha/P_{\rm total}`,
    fallback: 'Average neutron wall loading = neutron power / wall area; alpha fraction = alpha heating / total loss.',
    text: 'A zero first-wall area setting uses the plasma surface area as a proxy. This average does not resolve wall geometry or local neutron loading.',
    inputs: 'Neutron and alpha power, total thermal loss and the applied wall area.',
    upstream: ['fusion', 'transport', 'geometry'],
    downstream: 'Wall loading → optional engineering ceiling. Alpha fraction ≥ 1 identifies alpha-only heating sufficient to cover modeled losses.',
    rows: [['Effective first-wall area', 'wall_area_m2', 'm²'], ['Average neutron wall loading', 'wall_loading_W_m2', 'MW/m²', 1e-6],
      ['Alpha fraction of total loss', 'alpha_heating_fraction', '%', 100]],
  });
  return cards;
}

function renderFirePoint(result) {
  const {fields, intermediate, model, constraints, profiles} = result;
  const limits = Object.entries(constraints);
  const warnings = [...result.warnings];
  if (fields.valid) {
    const outside = limits.filter(([key, item]) => item.enabled && !result.limits[key]).map(([, item]) => item.name);
    if (outside.length) warnings.push('Outside configured limits: ' + outside.join(', ') + '.');
    if (fields.alpha_only) warnings.push('Alpha heating alone is sufficient to cover the modeled loss.');
  }
  const notice = document.getElementById('point-warnings');
  notice.textContent = warnings.join(' ');
  notice.classList.toggle('point-warning', warnings.length > 0);
  document.getElementById('point-limits').innerHTML = `${feasibilityNote(fields)}
    <table class="results-table"><tbody>${limits.map(([key, item]) => `<tr><td>${item.name}
      <br><small>${item.threshold === null ? item.source : `${item.inequality === '<=' ? '≤' : '≥'} ${formatNumber(item.threshold)} ${item.unit} · ${item.source}`}</small></td>
      <td class="limit-result ${item.enabled && !result.limits[key] ? 'exceeded' : ''}">${item.threshold === null ? 'Unspecified' : !item.enabled ? 'Screen disabled' :
        !fields.valid ? 'Unavailable' : result.limits[key] ? 'Satisfied' : 'Outside screen'}</td></tr>`).join('')}</tbody></table>`;
  document.getElementById('ohmic-status').textContent = model.labels.ohmic === 'Disabled'
    ? 'The applied Ohmic contribution is 0 MW.' : '';
  document.getElementById('wall-area-status').textContent = intermediate.wall_area_proxy
    ? 'Applied wall-area proxy: plasma surface area.' : 'Applied wall area: user-entered first-wall area.';
  renderProfiles(profiles, intermediate.reaction_rate_s);
  renderBudget(fields, result.consistency);
}

function renderProfiles(profiles, integral) {
  const chart = document.getElementById('profile-chart');
  if (!profiles.density_20.every(Number.isFinite) || !profiles.temperature_keV.every(Number.isFinite)) {
    chart.textContent = 'The radial profiles exceed the numerical range.';
    return;
  }
  const max = Math.max(...profiles.density, ...profiles.temperature, 1);
  const ys = shape => 88 - 67 * shape / max;
  const x = rho => 29 + 246 * rho;
  const curves = [
    [profiles.density, '#236b60', 'nₑ / volume average'],
    [profiles.temperature, '#9b6330', 'T / volume average'],
  ];
  chart.innerHTML = `<svg class="profile-diagram" viewBox="0 0 290 115" role="img" aria-label="Normalized density and temperature profiles from center to edge">
    <path d="M29 10V88H275" fill="none" stroke="#78899d"/><path d="M29 ${ys(1)}H275" stroke="#98a4a0" stroke-dasharray="3 3"/>
    <text x="22" y="${ys(1) + 3}" text-anchor="end" font-size="9">1</text>
    ${curves.map(([shape, color, label], i) => `<polyline points="${profiles.rho.map((rho, j) => x(rho) + ',' + ys(shape[j])).join(' ')}" fill="none" stroke="${color}" stroke-width="2" ${i ? 'stroke-dasharray="5 3"' : ''}/>
      <text x="${29 + i * 125}" y="110" fill="${color}" font-size="9">${label}</text>`).join('')}
    <text x="29" y="99" font-size="9">0</text><text x="151" y="99" text-anchor="middle" font-size="9">ρ</text><text x="275" y="99" font-size="9">1</text>
    </svg>`;
  const indices = [0, 1, Math.floor(profiles.rho.length / 4), Math.floor(profiles.rho.length / 2),
    Math.floor(3 * profiles.rho.length / 4), profiles.rho.length - 1];
  const columns = [
    ['ρ', 'rho'], ['dV/V weight', 'volume_weights'], ['dA/A weight', 'area_weights'],
    ['nₑ (10²⁰ m⁻³)', 'density_20'], ['T (keV)', 'temperature_keV'],
    ['nDnT⟨σv⟩ (m⁻³ s⁻¹)', 'reaction_rate_m3_s'],
  ];
  document.getElementById('radial-samples').innerHTML = `<details><summary>Radial quadrature samples</summary>
    <p>Representative rows from the Python integration. The center and edge are diagnostic samples with zero weight. The reaction-rate integral is V times the volume-weighted sum of the final column.</p>
    <div class="radial-samples"><table class="results-table"><thead><tr>${columns.map(([label]) => `<th scope="col">${label}</th>`).join('')}</tr></thead><tbody>
    ${indices.map(i => '<tr>' + columns.map(([, key]) => `<td>${formatNumber(profiles[key][i])}</td>`).join('') + '</tr>').join('')}
    </tbody></table></div><p>Integrated reaction rate: ${formatNumber(integral)} s⁻¹</p></details>`;
}
