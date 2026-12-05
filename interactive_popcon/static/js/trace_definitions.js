/* Authored equations for physics.py's uniform-dt model. These describe the
   calculation. The numerical replay uses the backend's existing fields. */
const traceModel = 'uniform-dt';
const traceSupports = {
  contour: ['fusion_W', 'alpha_W', 'neutron_W', 'auxiliary_W', 'Q', 'bremsstrahlung_W',
    'beta_N', 'beta_T', 'greenwald_fraction', 'pressure_Pa', 'thermal_energy_J',
    'confinement_time_s', 'loss_W', 'ohmic_W', 'transport_W', 'separatrix_W',
    'reactivity_m3_s', 'lh_threshold_W'],
  boundary: ['greenwald', 'beta', 'auxiliary', 'fusion', 'lh', 'zero'],
  region: ['invalid', 'heating_surplus', 'h_mode_extrapolation'],
};

function traceTexNumber(value, precision = 7) {
  if (!Number.isFinite(value)) return String.raw`\text{unavailable}`;
  const rounded = Number(value.toPrecision(precision));
  const size = Math.abs(rounded);
  const [coefficient, exponent] = (size >= 1e5 || (size && size < .001)
    ? rounded.toExponential() : rounded.toString()).split('e');
  return exponent ? String.raw`${coefficient}\times 10^{${Number(exponent)}}` : coefficient;
}

function uniformDTTrail(snapshot, target) {
  const m = snapshot.machine;
  const g = snapshot.geometry;
  const fixedResults = snapshot.intermediate;
  const {units, reaction: dt, ipb98, radiation, spitzer, martin} = snapshot.constants;
  const c = value => traceTexNumber(value, 12);
  const n = traceTexNumber;
  const math = String.raw;
  const values = {};
  // A value can point to a machine field, a geometry table cell or an output
  // chip on an earlier card. Only fixed quantities have numerical values here.
  function fixed(id, symbol, key, unit = '') {
    values[id] = {kind: 'fixed', text: symbol + ' = ' + (typeof m[key] === 'boolean' ? (m[key] ? 'on' : 'off') : m[key]) + (unit ? ' ' + unit : ''),
      selector: '#input-' + key};
  }
  function value(id, kind, text, geometryKey) {
    values[id] = {kind, text, selector: geometryKey ? '#eq-geometry [data-result="' + geometryKey + '"]' : null};
  }
  function output(id, text) { value(id, 'derived', text); }
  function constant(id, group, key, label) {
    const kind = ['units', 'reaction'].includes(group) ? 'constant' : 'coefficient';
    const [title, entries] = constantGroups[group];
    if (key) {
      const [name, symbol, unit] = entries[key];
      value(id, kind, (label || symbol || name) + ' = ' + constantText(snapshot.constants[group][key]) + (unit ? ' ' + unit : ''));
    } else value(id, kind, label || title);
    values[id].selector = '#constant-' + group + (key ? '-' + key : '');
  }
  fixed('R', 'R', 'major_radius_m', 'm');
  fixed('a', 'a', 'minor_radius_m', 'm');
  fixed('kappa', 'κ', 'elongation');
  fixed('Ip', 'Iₚ', 'plasma_current_MA', 'MA');
  fixed('B', 'B', 'toroidal_field_T', 'T');
  fixed('H', 'H98', 'H98');
  fixed('fD', 'fD', 'deuterium_fraction');
  fixed('log', 'ln Λ', 'coulomb_logarithm');
  fixed('ohmic', 'Ohmic heating', 'ohmic_heating');
  for (const [id, symbol, unit, key] of [
    ['V', 'V', 'm³', 'volume_m3'], ['A', 'A', 'm²', 'cross_section_m2'],
    ['S', 'S', 'm²', 'surface_m2'], ['eps', 'ε', '', 'inverse_aspect_ratio'],
  ]) value(id, 'derived', symbol + ' ≈ ' + Number(g[key].toPrecision(7)).toLocaleString('en-US', {maximumSignificantDigits: 7}) + (unit ? ' ' + unit : ''), key);
  const j = fixedResults.current_density_A_m2;
  const greenwald = fixedResults.greenwald_density_20;
  const jText = Number.isFinite(j) ? ' ≈ ' + formatNumber(j) + ' A/m²' : ' = Iₚ/A';
  const greenwaldText = Number.isFinite(greenwald) ? ' ≈ ' + formatNumber(greenwald) + ' × 10²⁰ m⁻³' : ' = 10²⁰ Iₚ,MA/(πa²) m⁻³';
  output('j', 'j' + jText);
  output('nG', 'nG' + greenwaldText);
  value('ne', 'sweep', 'nₑ · vertical axis');
  value('T', 'sweep', 'T · horizontal axis');
  constant('cJ', 'units', 'keV_to_J', 'cⱼ');
  constant('cMeV', 'units', 'MeV_to_J', 'MeV to J');
  constant('mega', 'units', 'mega', 'Mega');
  constant('density19', 'units', 'density_19', 'n₁₉ scale');
  constant('density20', 'units', 'density_20', 'n₂₀ scale');
  constant('cm3', 'units', 'cm3_to_m3', 'cm³ to m³');
  constant('Zeff', 'radiation', 'zeff');
  constant('mu', 'units', 'mu0');
  constant('alphaE', 'reaction', 'alpha_MeV');
  constant('neutronE', 'reaction', 'neutron_MeV');
  constant('totalE', 'reaction', 'total_MeV');
  constant('mD', 'reaction', 'deuterium_amu');
  constant('mT', 'reaction', 'tritium_amu');
  constant('bh', 'bosch_hale', null, 'Bosch–Hale fit');
  constant('ipb', 'ipb98', null, 'IPB98(y,2) fit');
  constant('ipbPower', 'ipb98', 'power', 'Loss power exponent');
  constant('brem', 'radiation', 'coefficient');
  constant('spitzer', 'spitzer', null, 'Spitzer fit');
  constant('martin', 'martin', null, 'Martin fit');
  const symbols = {
    fuel: 'nD, nT ∝ nₑ', rate: '⟨σv⟩(T)', reactions: 'Reaction rate Ṅ(nₑ,T)',
    fusion_W: 'Pfusion(nₑ,T)', alpha_W: 'Pα(nₑ,T)', neutron_W: 'Pₙ(nₑ,T)',
    pressure_Pa: 'p(nₑ,T)', thermal_energy_J: 'W(nₑ,T)', K: 'K(nₑ)',
    loss_W: 'Ploss(nₑ,T)', confinement_time_s: 'τE(nₑ,T)', ohmic_W: m.ohmic_heating ? 'POH(T)' : 'POH = 0 W',
    bremsstrahlung_W: 'Pbrem(nₑ,T)', transport_W: 'Ptransport(nₑ,T)',
    separatrix_W: 'Psep = Ptransport', auxiliary_W: 'Paux(nₑ,T)', Q: 'Q(nₑ,T), Paux > 0',
    greenwald_fraction: 'fG(nₑ)', beta_T: 'βT(nₑ,T)', beta_N: 'βN(nₑ,T)', lh_threshold_W: 'PLH(nₑ)',
  };
  for (const [id, symbol] of Object.entries(symbols)) output(id, symbol);

  function step(id, title, inputs, equation, outputs = [], note = '', substitution = '') {
    return {id, title, inputs, equation, outputs, note, substitution};
  }
  const steps = {
    axes: step('axes', 'Set up the density–temperature sweep', ['T', 'ne', 'density20'],
      math`x=T\;[\mathrm{keV}],\qquad y=n_{20}=\frac{n_e}{10^{20}\,\mathrm{m}^{-3}}`, [],
      'The machine settings stay fixed across this plot. Temperature and density remain symbolic because the contour represents many operating points.'),
    volume: step('volume', 'Calculate the plasma volume', ['R', 'a', 'kappa'],
      math`V=2\pi^2Ra^2\kappa`, ['V'], 'The elliptical cross section sweeps around the toroidal axis.',
      math`V=2\pi^2(${n(m.major_radius_m)}\,\mathrm m)(${n(m.minor_radius_m)}\,\mathrm m)^2(${n(m.elongation)})`),
    area: step('area', 'Find the cross-sectional area', ['a', 'kappa'], math`A=\pi a^2\kappa`, ['A'], '',
      math`A=\pi(${n(m.minor_radius_m)}\,\mathrm m)^2(${n(m.elongation)})`),
    surface: step('surface', 'Find the plasma surface area', ['R', 'a', 'kappa'], math`S=2\pi R L_{\rm ellipse}`, ['S'],
      'The backend integrates the ellipse perimeter from the cross section.', math`S=2\pi(${n(m.major_radius_m)}\,\mathrm m)(${n(g.ellipse_perimeter_m)}\,\mathrm m)`),
    fuel: step('fuel', 'Divide the fuel between deuterium and tritium', ['fD', 'ne'],
      math`n_D=f_D n_e,\qquad n_T=(1-f_D)n_e`, ['fuel'], 'Pure fully ionized D–T gives a total fuel ion density of nₑ.',
      math`n_D=(${n(m.deuterium_fraction)})n_e,\qquad n_T=(1-${n(m.deuterium_fraction)})n_e`),
    reactivity: step('reactivity', 'Introduce D–T fusion reactivity', ['T', 'bh', 'cm3'],
      math`r(T)=\langle\sigma v\rangle_{\rm Bosch\text{–}Hale}(T)\;[\mathrm{m}^3/\mathrm s]`, ['rate'],
      'The backend applies the Bosch–Hale Table VII fit across 0.2–100 keV. At each temperature, reactivity is the same across the density column.'),
    reactions: step('reactions', 'Combine volume, fuel densities and reactivity', ['V', 'fuel', 'rate'],
      math`\dot N=V n_D n_T r(T)\\ \dot N=V f_D(1-f_D)n_e^2 r(T)`, ['reactions'], 'The expression gives reactions per second.',
      math`\dot N=(${n(g.volume_m3)}\,\mathrm{m}^3)(${n(m.deuterium_fraction)})(1-${n(m.deuterium_fraction)})n_e^2r(T)`),
    pressure: step('pressure', 'Calculate thermal pressure', ['ne', 'T', 'cJ'],
      math`T_J=c_J T_{\rm keV},\qquad p=2n_eT_J`, ['pressure_Pa'],
      'Electrons and ions have the same density and temperature. The stored energy calculation uses temperature in joules.',
      math`p=2n_e(${c(units.keV_to_J)}\,\mathrm{J/keV})T_{\rm keV}`),
    energy: step('energy', 'Calculate stored thermal energy', ['pressure_Pa', 'V'],
      math`W=\tfrac32 pV=3n_e T_J V`, ['thermal_energy_J'], '',
      math`W=3n_e T_J(${n(g.volume_m3)}\,\mathrm{m}^3)`),
    confinement: step('confinement', 'Assemble the IPB98(y,2) scaling', ['H', 'Ip', 'B', 'R', 'eps', 'kappa', 'fD', 'ne', 'density19', 'mD', 'mT', 'ipb'],
      math`K=${c(ipb98.coefficient)} H_{98} I_{\rm MA}^{${c(ipb98.current)}} B_{\rm T}^{${c(ipb98.field)}} n_{19}^{${c(ipb98.density)}}\\ {}\times R_{\rm m}^{${c(ipb98.radius)}}\epsilon^{${c(ipb98.inverse_aspect_ratio)}}\kappa^{${c(ipb98.elongation)}} M^{${c(ipb98.mass)}}\\ M=${c(dt.deuterium_amu)}f_D+${c(dt.tritium_amu)}(1-f_D),\quad n_{19}=n_e/(10^{19}\,\mathrm{m}^{-3})`, ['K'],
      'K depends on density. Use MA, T, m and amu in the empirical fit. ε is the inverse aspect ratio.',
      math`K=${c(ipb98.coefficient)}(${n(m.H98)})(${n(m.plasma_current_MA)})^{${c(ipb98.current)}}(${n(m.toroidal_field_T)})^{${c(ipb98.field)}} n_{19}^{${c(ipb98.density)}}\\ {}\times (${n(m.major_radius_m)})^{${c(ipb98.radius)}}(${n(g.inverse_aspect_ratio)})^{${c(ipb98.inverse_aspect_ratio)}}(${n(m.elongation)})^{${c(ipb98.elongation)}}\\ {}\times [${c(dt.deuterium_amu)}(${n(m.deuterium_fraction)})+${c(dt.tritium_amu)}(1-${n(m.deuterium_fraction)})]^{${c(ipb98.mass)}}`),
    loss: step('loss', 'Solve for total thermal loss', ['K', 'thermal_energy_J', 'ipbPower', 'mega'],
      math`\tau_E=K\left(\frac{P_{\rm loss}}{1\,\mathrm{MW}}\right)^{${c(ipb98.power)}},\quad W=\tau_EP_{\rm loss}\\ P_{\rm loss}=1\,\mathrm{MW}\left(\frac{W}{K(1\,\mathrm{MW})}\right)^{1/${c(ipb98.stored_energy_exponent)}}`,
      ['loss_W'], 'The fitted power is in MW. Combining the two equations gives the 0.31 exponent. The solved total already includes radiation.'),
    time: step('time', 'Recover energy confinement time', ['thermal_energy_J', 'loss_W'], math`\tau_E(n_e,T)=W/P_{\rm loss}`,
      ['confinement_time_s'], 'The stored energy divided by the total loss power gives seconds.'),
    current: step('current', 'Find the uniform current density', ['Ip', 'A', 'mega'], math`j=I_p/A`, ['j'],
      'The current density uses amperes.' + (!Number.isFinite(j) ? ' The numerical current density is unavailable for this grid response.' : ''),
      math`j=\frac{(${n(m.plasma_current_MA)}\,\mathrm{MA})(${c(units.mega)}\,\mathrm{A/MA})}{${n(g.cross_section_m2)}\,\mathrm{m}^2}`),
    ohmic: m.ohmic_heating
      ? step('ohmic', 'Calculate Ohmic heating', ['ohmic', 'log', 'T', 'j', 'V', 'spitzer'],
        math`\eta(T)=${c(spitzer.coefficient)}\ln\Lambda\,T_{\rm keV}^{-${c(spitzer.temperature_exponent)}}\\ P_{\rm OH}(T)=\eta(T)j^2V`, ['ohmic_W'],
        'Classical resistivity uses temperature in keV. The uniform geometry and current are fixed.',
        math`P_{\rm OH}(T)=${c(spitzer.coefficient)}(${n(m.coulomb_logarithm)})T_{\rm keV}^{-${c(spitzer.temperature_exponent)}}j^2(${n(g.volume_m3)})\,\mathrm W`)
      : step('ohmic', 'Apply the Ohmic heating switch', ['ohmic'], math`P_{\rm OH}(T)=0\,\mathrm W`, ['ohmic_W'],
        'The applied configuration disables Ohmic heating.'),
    radiation: step('radiation', 'Calculate bremsstrahlung', ['ne', 'T', 'Zeff', 'V', 'brem'],
      math`P_{\rm brem}=${c(radiation.coefficient)}Z_{\rm eff} n_e^2\sqrt{T_{\rm keV}}V`, ['bremsstrahlung_W'],
      'The coefficient uses density in m⁻³, volume in m³ and temperature in keV to give watts.',
      math`P_{\rm brem}=${c(radiation.coefficient)}(${c(radiation.zeff)})(${n(g.volume_m3)})n_e^2\sqrt{T_{\rm keV}}\,\mathrm W`),
    transport: step('transport', 'Partition the total loss', ['loss_W', 'bremsstrahlung_W'],
      math`P_{\rm transport}=P_{\rm loss}-P_{\rm brem}\\ P_{\rm sep}=P_{\rm transport}`,
      ['transport_W', 'separatrix_W'], 'Bremsstrahlung and transport partition the total loss. A negative transport value fails the backend validity check.'),
    balance: step('balance', 'Combine the heating and loss branches', ['alpha_W', 'ohmic_W', 'transport_W', 'bremsstrahlung_W', 'loss_W'],
      math`P_{\rm aux}+P_\alpha+P_{\rm OH}=P_{\rm transport}+P_{\rm brem}\\ P_{\rm aux}+P_\alpha+P_{\rm OH}=P_{\rm loss}\\ P_{\rm aux}=P_{\rm loss}-P_\alpha-P_{\rm OH}`,
      ['auxiliary_W'], 'The loss split sums back to total loss. Neutrons leave the plasma, and radiation enters the balance once through total loss.'),
    gain: step('gain', 'Form fusion gain from the two branches', ['fusion_W', 'auxiliary_W'],
      math`Q(n_e,T)=\frac{P_{\rm fus}(n_e,T)}{P_{\rm aux}(n_e,T)},\qquad P_{\rm aux}>0`, ['Q'],
      'Q is undefined wherever required auxiliary power is zero or negative.'),
    greenwald: step('greenwald', 'Calculate the Greenwald density', ['Ip', 'a', 'density20'],
      math`n_{G,20}=\frac{I_{\rm MA}}{\pi a_{\rm m}^2}`, ['nG'],
      'nG,20 is Greenwald density in units of 10²⁰ m⁻³.',
      math`n_{G,20}=\frac{${n(m.plasma_current_MA)}}{\pi(${n(m.minor_radius_m)})^2}`),
    fraction: step('fraction', 'Compare density with Greenwald density', ['ne', 'nG'],
      math`f_G=\frac{n_e}{n_G}=\frac{n_{20}}{n_{G,20}}`, ['greenwald_fraction']),
    betaT: step('betaT', 'Compare thermal and magnetic pressure', ['pressure_Pa', 'mu', 'B'],
      math`\beta_T=\frac{2\mu_0p}{B^2}=\frac{4\mu_0n_eT_J}{B^2}`, ['beta_T'],
      'βT is a fraction in the equations. The plot converts it to percent.', math`\beta_T=\frac{4(${c(units.mu0)})n_eT_J}{(${n(m.toroidal_field_T)})^2}`),
    betaN: step('betaN', 'Normalize beta', ['beta_T', 'a', 'B', 'Ip'],
      math`\beta_N=100\beta_T\,a_{\rm m}B_{\rm T}/I_{\rm MA}`, ['beta_N'], '',
      math`\beta_N=100\beta_T\,\frac{(${n(m.minor_radius_m)})(${n(m.toroidal_field_T)})}{${n(m.plasma_current_MA)}}`),
    martin: step('martin', 'Evaluate the Martin threshold', ['ne', 'B', 'S', 'martin', 'density20'],
      math`P_{\rm LH}=(1\,\mathrm{MW})\,${c(martin.coefficient)}\,n_{20}^{${c(martin.density)}}B_{\rm T}^{${c(martin.field)}}S_{\rm m^2}^{${c(martin.surface)}}`, ['lh_threshold_W'],
      'This empirical deuterium scaling is the model’s H-mode screen. It is compared with total loss.',
      math`P_{\rm LH}=(1\,\mathrm{MW})\,${c(martin.coefficient)}\,n_{20}^{${c(martin.density)}}(${n(m.toroidal_field_T)})^{${c(martin.field)}}(${n(g.surface_m2)})^{${c(martin.surface)}}`),
  };

  const sources = {
    axes: [null, 'Plot coordinate and SI unit definitions'],
    volume: [null, 'Geometry of an elliptical torus'], area: [null, 'Area of an ellipse'],
    surface: [null, 'Surface of revolution from the ellipse perimeter'],
    fuel: [null, 'Fuel fraction and quasineutrality in the pure D–T model'],
    reactivity: ['bosch_hale', 'Empirical reactivity fit'],
    reactions: [null, 'Binary reaction rate in a uniform volume'],
    pressure: [null, 'Ideal plasma thermal pressure and the keV-to-joule conversion'],
    energy: [null, 'Thermal energy of a nonrelativistic ideal plasma'],
    confinement: ['ipb98', 'Empirical scaling law'],
    loss: ['ipb98', 'Confinement scaling and stored energy definition'],
    time: [null, 'Derived from the stored energy and total thermal loss'],
    current: [null, 'Uniform current density approximation'],
    ohmic: m.ohmic_heating ? ['spitzer', 'Simplified classical resistivity'] : [null, 'Applied Ohmic heating switch'],
    radiation: ['radiation', 'Optically thin electron–ion bremsstrahlung'],
    transport: [null, 'Total-loss partition used by this model'],
    balance: [null, 'Steady-state thermal energy conservation'],
    gain: [null, 'Fusion gain definition used by this model'],
    greenwald: ['greenwald', 'Empirical density limit'],
    fraction: [null, 'Ratio to the calculated Greenwald density'],
    betaT: [null, 'Thermal pressure divided by toroidal magnetic pressure'],
    betaN: ['troyon', 'Conventional normalized beta'],
    martin: ['martin', 'Empirical deuterium L–H threshold'],
  };
  for (const [id, [reference, classification]] of Object.entries(sources)) {
    steps[id].reference = reference;
    steps[id].classification = classification;
  }

  // Each transformation is a separately revealed algebraic line. These are
  // authored relationships, and the numbers still come from the snapshot.
  steps.reactions.equation = math`\dot N=Vn_Dn_T r(T)`;
  steps.reactions.transforms = [['Insert both fuel densities', math`\dot N=V(f_D n_e)\big[(1-f_D)n_e\big]r(T)`],
    ['Collect the density factors', math`\dot N=Vf_D(1-f_D)n_e^2r(T)`]];
  steps.pressure.equation = math`T_J=c_JT_{\rm keV},\quad p=n_eT_{e,J}+n_iT_{i,J}`;
  steps.pressure.substitution = math`T_J=(${c(units.keV_to_J)}\,\mathrm{J/keV})T_{\rm keV}`;
  steps.pressure.transforms = [['Use equal temperatures and quasineutrality', math`p=2n_eT_J`]];
  steps.energy.equation = math`W=\tfrac32 pV`;
  steps.energy.substitution = math`W=\tfrac32 p(${n(g.volume_m3)}\,\mathrm{m}^3)`;
  steps.energy.transforms = [['Insert the pressure', math`W=\tfrac32(2n_eT_J)V=3n_eT_JV`]];
  steps.loss.equation = math`\tau_E=K(P_{\rm loss}/P_0)^{${c(ipb98.power)}},\quad W=\tau_E P_{\rm loss},\quad P_0=1\,\mathrm{MW}`;
  steps.loss.transforms = [
    ['Combine the two power factors', math`\frac{W}{KP_0}=\left(\frac{P_{\rm loss}}{P_0}\right)^{${c(ipb98.stored_energy_exponent)}}`],
    ['Solve for total thermal loss', math`P_{\rm loss}=P_0\left(\frac{W}{KP_0}\right)^{1/${c(ipb98.stored_energy_exponent)}}`],
  ];
  steps.balance.equation = math`P_{\rm aux}+P_\alpha+P_{\rm OH}=P_{\rm transport}+P_{\rm brem}`;
  steps.balance.transforms = [['Combine the loss terms', math`P_{\rm aux}+P_\alpha+P_{\rm OH}=P_{\rm loss}`],
    ['Isolate required auxiliary heating', math`P_{\rm aux}=P_{\rm loss}-P_\alpha-P_{\rm OH}`]];
  steps.betaT.equation = math`\beta_T=\frac{2\mu_0p}{B^2}`;
  steps.betaT.substitution = math`\beta_T=\frac{2(${c(units.mu0)}\,\mathrm{H/m})p}{(${n(m.toroidal_field_T)}\,\mathrm{T})^2}`;
  steps.betaT.transforms = [['Insert the pressure', math`\beta_T=4\mu_0 n_eT_J/B^2`]];
  steps.betaN.transforms = [['Insert toroidal beta', math`\beta_N=\frac{400\mu_0a_{\rm m}n_eT_J}{B_{\rm T}I_{\rm MA}}`]];
  values.fuel.result = 'nᴅ(nₑ) = ' + n(m.deuterium_fraction) + ' nₑ · nₜ(nₑ) = (1 − ' + n(m.deuterium_fraction) + ') nₑ';
  values.pressure_Pa.result = 'p(nₑ,T) = 2 nₑ Tⱼ';
  values.thermal_energy_J.result = 'W(nₑ,T) = 3 nₑ Tⱼ V';
  values.auxiliary_W.result = 'Paux(nₑ,T) = Ploss − Pα − POH';

  const energies = {fusion_W: ['\\mathrm{fus}', dt.total_MeV, ['totalE', 'alphaE', 'neutronE']],
    alpha_W: ['\\alpha', dt.alpha_MeV, ['alphaE']], neutron_W: ['\\mathrm n', dt.neutron_MeV, ['neutronE']]};
  for (const [key, [sub, energy, parts]] of Object.entries(energies)) {
    steps[key] = step(key, 'Calculate ' + symbols[key].split('(')[0] + ' from reaction power', ['reactions', ...parts, 'cMeV'],
      math`P_{${sub}}=\dot N E_{${sub}}`, [key],
      key === 'fusion_W' ? 'The total includes ' + dt.alpha_MeV + ' MeV of alpha energy and ' + dt.neutron_MeV + ' MeV of neutron energy per reaction.' :
        key === 'alpha_W' ? 'The model deposits all alpha energy in the plasma.' : 'Neutron power contributes to fusion output and is excluded from the thermal balance.',
      math`P_{${sub}}=\dot N(${energy}\,\mathrm{MeV})(${c(units.MeV_to_J)}\,\mathrm{J/MeV})`);
    steps[key].classification = 'Power from the reaction rate and product energy';
  }

  const reaction = ['volume', 'fuel', 'reactivity', 'reactions'];
  const loss = ['volume', 'pressure', 'energy', 'confinement', 'loss'];
  const ohmic = m.ohmic_heating ? ['volume', 'area', 'current', 'ohmic'] : ['ohmic'];
  const split = [...loss, 'radiation', 'transport'];
  const balance = [...reaction, 'alpha_W', ...loss, ...ohmic, 'radiation', 'transport', 'balance'];
  const beta = ['pressure', 'betaT'];
  const pathways = {
    fusion_W: [...reaction, 'fusion_W'], alpha_W: [...reaction, 'alpha_W'], neutron_W: [...reaction, 'neutron_W'],
    auxiliary_W: balance, Q: [...reaction, 'fusion_W', ...balance, 'gain'],
    pressure_Pa: ['pressure'], thermal_energy_J: ['volume', 'pressure', 'energy'],
    loss_W: loss, confinement_time_s: [...loss, 'time'], ohmic_W: ohmic,
    bremsstrahlung_W: ['volume', 'radiation'], transport_W: split, separatrix_W: split,
    greenwald_fraction: ['greenwald', 'fraction'], beta_T: beta, beta_N: [...beta, 'betaN'],
    lh_threshold_W: ['surface', 'martin'], reactivity_m3_s: ['reactivity'],
    lh: [...loss, 'surface', 'martin'], invalid: split,
  };

  const key = target.kind === 'region'
    ? {heating_surplus: 'auxiliary_W', h_mode_extrapolation: 'lh', invalid: 'invalid'}[target.key]
    : target.kind === 'boundary'
      ? {fusion: 'fusion_W', auxiliary: 'auxiliary_W', zero: 'auxiliary_W', greenwald: 'greenwald_fraction', beta: 'beta_N', lh: 'lh'}[target.key]
      : target.key;
  const thresholdKeys = {fusion: 'fusion_boundary_MW', auxiliary: 'auxiliary_ceiling_MW',
    greenwald: 'greenwald_fraction_limit', beta: 'beta_N_limit'};
  const level = n(target.level);
  const watts = math`${level}\,\mathrm{MW}=${n(target.level * units.mega)}\,\mathrm W`;
  const chosen = Number.isFinite(target.level);
  if (chosen) {
    const setting = target.kind === 'boundary' && thresholdKeys[target.key];
    if (setting) fixed('level', 'Threshold', setting, target.unit);
    else value('level', 'fixed', 'Selected value = ' + formatNumber(target.level) + (target.unit ? ' ' + target.unit : ''));
  }
  let equation, note, substitution;
  let transforms = [];
  let result;
  let method = 'grid';
  let inputs = [key === 'reactivity_m3_s' ? 'rate' : key, 'ne', 'T'];
  if (energies[key]) {
    const [sub, energy] = energies[key];
    if (target.level <= 0 || m.deuterium_fraction === 0 || m.deuterium_fraction === 1) {
      throw new Error('There is no positive D–T power contour for this fuel mix and level.');
    }
    method = 'explicit';
    inputs = [key, 'V', 'fD', 'rate', 'T'];
    equation = math`P_{${sub}}^*=Vn_Dn_T r(T)E_{${sub}}`;
    transforms = [
      ['Substitute the fuel densities', math`P_{${sub}}^*=V f_D(1-f_D)n_e^2r(T)E_{${sub}}`],
      ['Isolate the squared density', math`n_e^2=\frac{P_{${sub}}^*}{V f_D(1-f_D)r(T)E_{${sub}}}`],
      ['Take the positive root', math`n_e(T)=\sqrt{\frac{P_{${sub}}^*}{V f_D(1-f_D)r(T)E_{${sub}}}}`],
    ];
    substitution = math`P_{${sub}}^*=${watts},\quad E_{${sub}}=${energy}\,\mathrm{MeV}\\ V=${n(g.volume_m3)}\,\mathrm{m}^3,\quad f_D=${n(m.deuterium_fraction)}`;
    note = 'At each temperature, the fitted reactivity determines the density needed to reach this power. Divide the resulting SI density by 10²⁰ m⁻³ for the vertical axis.';
    if (target.kind === 'boundary') note += ' Higher fusion power exceeds this user-selected scenario ceiling.';
  } else if (key === 'greenwald_fraction') {
    method = 'explicit';
    inputs = [key, 'nG', 'ne'];
    equation = math`f_G^*=\frac{n_{20}}{n_{G,20}}`;
    substitution = math`f_G^*=${level}` + (Number.isFinite(greenwald) ? math`,\quad n_{G,20}\approx${n(greenwald)}` : '');
    transforms = [['Solve for the boundary density', math`n_{20}=f_G^*n_{G,20}`]];
    if (Number.isFinite(greenwald)) result = 'Horizontal line at n₂₀ ≈ ' + n(target.level * greenwald);
    note = 'Temperature is absent, so the contour is horizontal.';
    if (target.kind === 'boundary') note += ' Densities above the line exceed this configured empirical screen. Satisfying it addresses only the density constraint.';
  } else if (key === 'auxiliary_W') {
    inputs = [key, 'loss_W', 'alpha_W', 'ohmic_W'];
    if (target.kind === 'region') {
      method = 'mask';
      equation = math`P_{\rm aux}<0\quad\Longleftrightarrow\quad P_\alpha+P_{\rm OH}>P_{\rm loss}`;
      note = 'Only valid grid cells enter the heating-surplus mask. Internal heating exceeds total loss in this region.';
    } else {
      equation = math`P_{\rm loss}(n_e,T)-P_\alpha(n_e,T)-P_{\rm OH}(T)-P_{\rm aux}^*=0`;
      substitution = math`P_{\rm aux}^*=${watts}`;
      note = 'The branches have different density and temperature dependences. Locate the chosen signed auxiliary power on the numerical field.';
      if (target.key === 'auxiliary') note += ' Higher required auxiliary power exceeds the available scenario heating.';
      if (target.key === 'zero') note += m.ohmic_heating
        ? ' At zero auxiliary power, alpha and Ohmic heating together balance the loss. Alpha-only ignition requires the Ohmic contribution to vanish.'
        : ' Ohmic heating is off, so this line marks alpha-only ignition within the model.';
    }
  } else if (key === 'Q') {
    inputs = ['Q', 'fusion_W', 'auxiliary_W'];
    equation = math`P_{\rm fus}(n_e,T)-Q^*P_{\rm aux}(n_e,T)=0\\ \text{Domain: valid points with }P_{\rm aux}>0`;
    substitution = math`Q^*=${level}`;
    note = 'The plot contours the backend Q field. Missing Q stays missing, including where auxiliary heating is nonpositive.';
  } else if (key === 'bremsstrahlung_W') {
    method = 'explicit';
    equation = math`n_e(T)=\sqrt{\frac{P_{\rm brem}^*}{${c(radiation.coefficient)}Z_{\rm eff}V\sqrt{T_{\rm keV}}}}`;
    substitution = math`P_{\rm brem}^*=${watts},\quad V=${n(g.volume_m3)}\,\mathrm{m^3}`;
    note = 'At a fixed temperature, radiation varies with the square of electron density.';
  } else if (['pressure_Pa', 'thermal_energy_J', 'beta_T', 'beta_N'].includes(key)) {
    method = 'explicit';
    const conditions = {
      pressure_Pa: [math`n_e(T)=p^*/(2T_J)`, math`p^*=${level}\times10^3\,\mathrm{Pa}`],
      thermal_energy_J: [math`n_e(T)=W^*/(3T_J V)`, math`W^*=${level}\times10^6\,\mathrm J`],
      beta_T: [math`n_e(T)=\beta_T^*B^2/(4\mu_0T_J)`, math`\beta_T^*=${level}/100`],
      beta_N: [math`n_e(T)=\frac{\beta_N^* B_{\rm T} I_{\rm MA}}{400\mu_0 a_{\rm m}T_J}`, math`\beta_N^*=${level}`],
    };
    [equation, substitution] = conditions[key];
    note = 'With the machine fixed, the required density is inversely proportional to temperature.';
    if (target.kind === 'boundary') note += ' Higher normalized beta exceeds the configured pressure stability screen.';
  } else if (key === 'lh') {
    inputs = ['loss_W', 'lh_threshold_W'];
    method = target.kind === 'region' ? 'mask' : 'grid';
    equation = method === 'mask' ? math`P_{\rm loss}(n_e,T)<P_{\rm LH}(n_e)` : math`P_{\rm loss}(n_e,T)-P_{\rm LH}(n_e)=0`;
    note = 'The empirical H-mode screen compares the Martin threshold with total thermal loss. On the lower-loss side the scaling is an extrapolation.';
  } else if (key === 'invalid') {
    method = 'mask';
    inputs = ['loss_W', 'transport_W', 'ne', 'T'];
    equation = math`P_{\rm transport}<0 \quad\text{or}\quad P_{\rm loss}\leq0 \quad\text{or}\quad \tau_E\leq0`;
    note = 'Nonfinite required fields and unsupported input coordinates also fail validity. The existing mask does not give the reason for each invalid cell.';
  } else {
    const fieldSymbols = {
      loss_W: 'P_{\\rm loss}', confinement_time_s: '\\tau_E', ohmic_W: 'P_{\\rm OH}',
      transport_W: 'P_{\\rm transport}', separatrix_W: 'P_{\\rm sep}',
      reactivity_m3_s: 'r', lh_threshold_W: 'P_{\\rm LH}',
    };
    const symbol = fieldSymbols[key];
    equation = math`${symbol}(${key === 'reactivity_m3_s' || key === 'ohmic_W' ? 'T' : key === 'lh_threshold_W' ? 'n_e' : 'n_e,T'})-${symbol}^*=0`;
    substitution = math`${symbol}^*=${target.unit === 'MW' ? watts : level}${target.unit === 's' ? '\\,\\mathrm s' : key === 'reactivity_m3_s' ? '\\,\\mathrm{m^3/s}' : ''}`;
    note = key === 'reactivity_m3_s' || key === 'ohmic_W'
      ? 'This field depends only on temperature. For each crossing, the plotted line is vertical wherever the field is valid.'
      : 'Use the backend field to locate this value over the density–temperature grid.';
  }
  if (chosen) inputs.push('level');
  const condition = step('condition', method === 'mask' ? 'Define the region' : 'Set the contour condition',
    inputs, equation, [], note, substitution);
  condition.target = true;
  condition.classification = 'Derived from the equations above and the selected plot target';
  condition.transforms = transforms;
  condition.result = result;
  const sequence = ['axes', ...new Set(pathways[key])].map(id => steps[id]);
  return {values, steps: [...sequence, condition], method};
}

function supportsTrace(model, target) {
  // The cached CFS reference has no explorer derivation to trace.
  if (model.id === 'cfs') return false;
  return model.id !== traceModel || traceSupports[target.kind]?.includes(target.key);
}

function fireTrail(snapshot, target) {
  const {machine, geometry, configuration, model, intermediate, profiles} = snapshot;
  const {models} = configuration;
  const math = String.raw;
  const n = traceTexNumber;
  const cards = Object.fromEntries(fireEquationCards({model, configuration}).map(card => [card.id, card]));
  const values = {
    T: {kind: 'sweep', text: 'Volume-averaged T · horizontal axis'},
    ne: {kind: 'sweep', text: 'Volume-averaged nₑ · vertical axis'},
    level: {kind: 'fixed', text: 'Selected level = ' + formatNumber(target.level) + (target.unit ? ' ' + target.unit : '')},
  };
  const sources = {
    major_radius_m: ['R₀', 'geometry'], minor_radius_m: ['a', 'geometry'], elongation: ['κ', 'geometry'],
    triangularity: ['δ', 'geometry'], density_exponent: ['αₙ', 'profiles'],
    density_edge_fraction: ['Density edge fraction', 'profiles'], temperature_exponent: ['αₜ', 'profiles'],
    temperature_edge_fraction: ['Temperature edge fraction', 'profiles'],
    deuterium_fraction: ['fD', 'composition'], helium_fraction: ['nHe/nₑ', 'composition'],
    beryllium_fraction: ['nBe/nₑ', 'composition'], coulomb_logarithm: ['ln Λ', 'ohmic'],
    plasma_current_MA: ['Iₚ (MA)', 'limits'], toroidal_field_T: ['B (T)', 'limits'],
    H98: ['H98', 'confinement'], H20: ['ITPA20 multiplier', 'confinement'], wall_area_m2: ['Wall area setting (m²)', 'engineering'],
  };
  for (const [key, [label, card]] of Object.entries(sources)) {
    if (!(key in machine)) continue;
    values[key] = {kind: 'fixed', text: label + ' = ' + formatNumber(machine[key]),
      selector: '#input-' + key + ':not(:disabled), #eq-' + card};
  }
  for (const [key, [card, label]] of Object.entries({
    geometry: ['geometry', model.labels.geometry], ohmic: ['ohmic', model.labels.ohmic],
    comparison: ['limits', model.labels.comparison], threshold: ['limits', model.labels.threshold],
    loss: ['transport', model.labels.loss],
  })) values['choice_' + key] = {kind: 'fixed', text: label, selector: '#model-' + key + ':not(:disabled), #eq-' + card};
  const constant = (key, group, coefficient, label, kind = 'coefficient') => {
    values[key] = {kind, text: label, selector: '#constant-' + group + (coefficient ? '-' + coefficient : '')};
  };
  constant('energy_conversion', 'units', 'keV_to_J', 'keV → J', 'constant');
  constant('reaction_energies', 'reaction', null, 'D–T reaction energies', 'constant');
  constant('fit', 'bosch_hale', null, 'Published Bosch–Hale coefficients');
  constant('confinement_fit', models.confinement, null, model.labels.confinement + ' coefficients');
  constant('spitzer', 'spitzer', null, 'Spitzer normalization');
  constant('brem', 'radiation', 'coefficient', 'Bremsstrahlung normalization');
  constant('martin', 'martin', null, 'Martin coefficients');
  const outputLabels = {
    geometry: 'Area, volume, surface and scaling geometry', profiles: 'Local profiles and central chord density',
    composition: 'Local species densities and effective charge', pressure: 'Volume-averaged pressure and stored energy',
    reactivity: 'Local D–T reactivity', rate: 'Integrated reaction rate', fusion: 'Fusion, alpha and neutron power',
    conduction: 'Ohmic power, resistance and loop voltage', radiation: 'Integrated bremsstrahlung',
    scaling: 'Scaling power and confinement time', transport: 'Total, transport and separatrix power',
    balance: 'Signed auxiliary requirement', gain: 'Fusion gain Q', greenwald: 'Greenwald fraction',
    beta: 'Normalized and toroidal beta', hmode: 'L–H threshold and power margin',
    engineering: 'Wall loading and alpha heating fraction',
  };
  for (const [key, label] of Object.entries(outputLabels)) values[key] = {kind: 'derived', text: label};
  const steps = {};
  const add = (id, title, inputs, equation, outputs, note, reference, substitution = '') => {
    steps[id] = {id, title, inputs, equation, outputs, note, reference, substitution,
      classification: reference ? 'Published relation or model normalization' : 'Applied model relation'};
  };
  const fromCard = (id, card, title, inputs, reference, substitution = '') => {
    add(id, title, inputs, cards[card].formula, [id], cards[card].text, reference, substitution);
  };
  add('axes', 'Set the volume-averaged coordinates', ['T', 'ne'],
    math`x=\langle T\rangle_V\;[\mathrm{keV}],\quad y=\frac{\langle n_e\rangle_V}{10^{20}\,\mathrm{m}^{-3}}`, [],
    'The two averages stay symbolic. Changing the profile changes local values, even when these coordinates remain fixed.');
  fromCard('geometry', 'geometry', 'Calculate the applied plasma geometry',
    ['major_radius_m', 'minor_radius_m', 'elongation', 'triangularity', 'choice_geometry'],
    models.geometry === 'shaped' ? 'geometry' : undefined,
    math`A\simeq${n(geometry.cross_section_m2)}\,\mathrm{m^2},\quad V\simeq${n(geometry.volume_m3)}\,\mathrm{m^3}\\
      S\simeq${n(geometry.surface_m2)}\,\mathrm{m^2}\quad\kappa_A\simeq${n(geometry.areal_elongation)},\quad\kappa_V\simeq${n(geometry.volume_elongation)}`);
  fromCard('profiles', 'profiles', 'Normalize the applied profiles', ['geometry', 'ne', 'T',
    'density_exponent', 'density_edge_fraction', 'temperature_exponent', 'temperature_edge_fraction'],
    undefined, Number.isFinite(intermediate.density_peak) ?
      math`\frac{n_e(0)}{\langle n_e\rangle_V}=${n(intermediate.density_peak)},\quad\frac{T(0)}{\langle T\rangle_V}=${n(intermediate.temperature_peak)}` : '');
  fromCard('composition', 'composition', 'Calculate local species densities', ['profiles', 'deuterium_fraction', 'helium_fraction', 'beryllium_fraction'],
    undefined, Number.isFinite(intermediate.zeff) ? math`Z_{\rm eff}=${n(intermediate.zeff)},\quad n_f/n_e=${n(intermediate.fuel_fraction)}` : '');
  fromCard('pressure', 'state', 'Integrate pressure and thermal energy', ['geometry', 'profiles', 'composition', 'energy_conversion']);
  const {gamow, reduced_mass_keV} = model.constants.bosch_hale;
  add('reactivity', 'Evaluate the local Bosch–Hale fit', ['profiles', 'fit'],
    math`\theta=\frac{T}{1-T\frac{C_2+T(C_4+TC_6)}{1+T(C_3+T(C_5+TC_7))}}\\
      \xi=\left(\frac{${n(gamow, 12)}^2}{4\theta}\right)^{1/3}\\
      \langle\sigma v\rangle
      =10^{-6}C_1\theta\sqrt{\frac{\xi}{${n(reduced_mass_keV, 12)}T^3}}\,e^{-3\xi}\;\mathrm{m^3/s}`,
    ['reactivity'], 'At every radial sample, T is the local ion temperature in keV. The evaluated domain is 0.2–100 keV, including the center and edge.', 'bosch_hale');
  const sample = profiles?.rho.length ? Math.floor(profiles.rho.length / 2) : 0;
  const sampled = sample && Number.isFinite(profiles?.reaction_rate_m3_s[sample]) && Number.isFinite(intermediate.reaction_rate_s);
  add('rate', 'Integrate the D–T reaction rate', ['geometry', 'composition', 'reactivity'],
    math`\dot N=\int n_Dn_T\langle\sigma v\rangle\,dV
      \simeq V\sum_j w_{V,j} n_{D,j}n_{T,j}\langle\sigma v\rangle_j`,
    ['rate'], 'Dimensionless volume weights sum to one. The sample and integral shown here, when available, are from the selected operating point.',
    undefined, sampled ? math`\rho_j\simeq${n(profiles.rho[sample])},\quad w_{V,j}\simeq${n(profiles.volume_weights[sample])}\\
      (n_Dn_T\langle\sigma v\rangle)_j\simeq${n(profiles.reaction_rate_m3_s[sample])}\;\mathrm{m}^{-3}\mathrm{s}^{-1}\\
      \dot N\simeq${n(intermediate.reaction_rate_s)}\;\mathrm{s}^{-1}` : '');
  const reaction = model.constants.reaction;
  add('fusion', 'Convert reaction rate to fusion power', ['rate', 'reaction_energies'],
    math`P_\alpha=\dot N(${n(reaction.alpha_MeV)}\,\mathrm{MeV}),\quad P_n=\dot N(${n(reaction.neutron_MeV)}\,\mathrm{MeV})\\P_{\rm fus}=P_\alpha+P_n`,
    ['fusion'], 'Full alpha deposition is assumed. Neutrons contribute to total fusion power and wall loading.');
  const ohmicInputs = models.ohmic === 'disabled' ? ['choice_ohmic'] :
    ['choice_ohmic', 'geometry', 'profiles', 'composition', 'plasma_current_MA', 'coulomb_logarithm', 'spitzer'];
  fromCard('conduction', 'ohmic', 'Evaluate the applied Ohmic contribution', ohmicInputs, models.ohmic === 'disabled' ? undefined : 'spitzer');
  fromCard('radiation', 'radiation', 'Integrate bremsstrahlung', ['geometry', 'profiles', 'composition', 'brem'], 'radiation');
  add('scaling', 'Solve the confinement power law', ['pressure', 'profiles', 'geometry', 'composition', 'H98', 'H20',
    'plasma_current_MA', 'toroidal_field_T', 'confinement_fit'],
    cards.confinement.extra + math`\\` + cards.confinement.formula,
    ['scaling'], cards.confinement.text, models.confinement);
  fromCard('transport', 'transport', 'Apply the loss accounting convention', ['choice_loss', 'scaling', 'radiation']);
  fromCard('balance', 'balance', 'Balance heating and loss', ['fusion', 'conduction', 'transport']);
  fromCard('gain', 'performance', 'Calculate fusion gain where defined', ['fusion', 'balance']);
  add('greenwald', 'Evaluate the Greenwald density fraction', ['profiles', 'plasma_current_MA', 'minor_radius_m'],
    math`n_G=10^{20}\frac{I_{\rm MA}}{\pi a_{\rm m}^2}\;\mathrm{m}^{-3},\quad f_G=\frac{\bar n_{e,\rm line}}{n_G}`,
    ['greenwald'], 'The line average here is derived from the selected density profile. The Greenwald reference uses the circular minor-radius area.', 'greenwald');
  add('beta', 'Evaluate normalized beta', ['pressure', 'minor_radius_m', 'toroidal_field_T', 'plasma_current_MA'],
    math`\beta_T=\frac{2\mu_0\langle p\rangle_V}{B^2},\quad\beta_N=\frac{100\beta_T a_{\rm m}B_{\rm T}}{I_{\rm MA}}`,
    ['beta'], 'The pressure is a volume average. Normalized beta provides an empirical stability screen.', 'troyon');
  const martin = model.constants.martin;
  const isotope = models.threshold === 'isotope';
  const comparison = models.comparison === 'separatrix' ? 'sep' : 'total';
  add('hmode', 'Evaluate the applied L–H threshold and margin', ['profiles', 'geometry', 'toroidal_field_T', 'martin',
    'choice_threshold', 'choice_comparison', 'transport', ...(isotope ? ['composition'] : [])],
    math`P_{\rm LH,MW}=${n(martin.coefficient)}\bar n_{20}^{${n(martin.density)}}B_{\rm T}^{${n(martin.field)}}S_{\rm m^2}^{${n(martin.surface)}}${isotope ? '(2/M_{\\rm fuel})' : ''}\\
      \mathrm{margin}=P_{\rm ${comparison}}/P_{\rm LH}`,
    ['hmode'], cards.limits.text, isotope ? 'isotope' : 'martin');
  fromCard('engineering', 'engineering', 'Calculate the wall loading and alpha fraction', ['wall_area_m2', 'geometry', 'fusion', 'transport']);

  const dependencies = {
    geometry: [], profiles: ['geometry'], composition: ['profiles'], pressure: ['profiles', 'composition'],
    reactivity: ['profiles'], rate: ['composition', 'reactivity'], fusion: ['rate'],
    conduction: models.ohmic === 'disabled' ? [] : ['profiles', 'composition'], radiation: ['profiles', 'composition'],
    scaling: ['pressure'], transport: ['scaling', 'radiation'], balance: ['fusion', 'conduction', 'transport'],
    gain: ['balance'], greenwald: ['profiles'], beta: ['pressure'], hmode: ['profiles', 'transport'],
    engineering: ['fusion', 'transport'],
  };
  const fields = {
    fusion_W: ['fusion', 'P_{\\rm fus}'], alpha_W: ['fusion', 'P_\\alpha'], neutron_W: ['fusion', 'P_n'],
    auxiliary_W: ['balance', 'P_{\\rm aux,req}'], Q: ['gain', 'Q'], ohmic_W: ['conduction', 'P_{\\rm OH}'],
    resistance_ohm: ['conduction', 'R_p'], loop_voltage_V: ['conduction', 'V_{\\rm loop}'],
    bremsstrahlung_W: ['radiation', 'P_{\\rm brem}'], loss_W: ['transport', 'P_{\\rm total}'],
    transport_W: ['transport', 'P_{\\rm transport}'], separatrix_W: ['transport', 'P_{\\rm sep}'],
    scaling_power_W: ['scaling', 'P_{\\rm scale}'], confinement_time_s: ['scaling', '\\tau_E'],
    thermal_energy_J: ['pressure', 'W_{\\rm th}'], pressure_Pa: ['pressure', '\\langle p\\rangle_V'],
    greenwald_fraction: ['greenwald', 'f_G'], beta_T: ['beta', '\\beta_T'], beta_N: ['beta', '\\beta_N'],
    lh_threshold_W: ['hmode', 'P_{\\rm LH}'], h_mode_margin: ['hmode', '\\mathrm{margin}'],
    reactivity_m3_s: ['reactivity', '\\langle\\sigma v\\rangle_{\\rm eff}'],
    wall_loading_W_m2: ['engineering', 'q_n'], alpha_heating_fraction: ['engineering', 'f_\\alpha'],
    line_density_m3: ['profiles', '\\bar n_{e,\\rm line}'], central_density_m3: ['profiles', 'n_e(0)'],
    central_temperature_keV: ['profiles', 'T(0)'], density_weighted_temperature_keV: ['pressure', '\\langle n_eT\\rangle_V/\\langle n_e\\rangle_V'],
  };
  if (target.key === 'reactivity_m3_s') {
    add('effective', 'Weight reactivity by fuel-pair density', ['composition', 'reactivity'],
      math`\langle\sigma v\rangle_{\rm eff}=
        \frac{\sum_j w_{V,j}n_{e,j}^2\langle\sigma v\rangle_j}{\sum_jw_{V,j}n_{e,j}^2}`,
      ['effective'], 'Constant species fractions make electron-density-squared weighting equivalent to fuel-pair weighting for nonzero fuel pairs.');
    values.effective = {kind: 'derived', text: 'Effective D–T reactivity'};
    dependencies.effective = ['composition', 'reactivity'];
    fields.reactivity_m3_s[0] = 'effective';
  }
  const maskConditions = {
    invalid: [['profiles', 'transport', 'balance'], math`\neg\,\mathrm{valid}`, 'Unsupported local temperatures, nonfinite required results, negative transport, and nonpositive loss or confinement invalidate a cell.'],
    unsupported_temperature: [['profiles'], math`\min T(\rho)<0.2\ \mathrm{keV}\quad\text{or}\quad\max T(\rho)>100\ \mathrm{keV}`, 'Center, edge and all quadrature samples are checked.'],
    negative_transport: [['transport'], math`P_{\rm transport}<0`, 'The transport and radiation split fails in this region.'],
    nonfinite: [['balance'], math`\exists\,X_{\rm required}:\ \neg\mathrm{finite}(X_{\rm required})`, 'The required numerical fields must be finite.'],
    invalid_balance: [['transport'], math`P_{\rm total}\le0\quad\text{or}\quad P_{\rm scale}\le0\quad\text{or}\quad\tau_E\le0`, 'All three must be positive.'],
    heating_surplus: [['balance'], math`P_{\rm aux,req}<0`, 'Internal heating exceeds modeled loss. The signed requirement remains visible.'],
    undefined_Q: [['gain'], math`P_{\rm aux,req}\le0\quad\text{or}\quad \neg\mathrm{finite}(Q)`, 'The mask applies to valid cells where Q is undefined.'],
    alpha_only: [['fusion', 'transport'], math`P_\alpha\ge P_{\rm total}`, 'Alpha heating is sufficient on its own to cover the modeled loss.'],
    h_mode_extrapolation: [['hmode'], math`P_{\rm ${comparison}}/P_{\rm LH}<1`, 'Within this valid region the H-mode scaling is extrapolated below the model threshold.'],
    feasible: [['balance', 'greenwald', 'beta', 'hmode', 'engineering'], math`\mathrm{valid}\;\land\!\bigwedge_{\mathrm{enabled}\ i}\mathrm{screen}_i`,
      'The valid cells are intersected with all enabled physics and engineering screens. Historical targets never enter this mask.'],
  };
  let needed, equation, note, method, substitution;
  if (target.kind === 'region') {
    [needed, equation, note] = maskConditions[target.key];
    method = 'mask';
  } else {
    const [step, symbol] = fields[target.field || target.key];
    needed = [step, 'level'];
    equation = math`${symbol}(\langle n_e\rangle_V,\langle T\rangle_V)=${symbol}^{*}`;
    const unit = {'MW': '\\mathrm{MW}', 's': '\\mathrm{s}', 'V': '\\mathrm{V}', 'MW/m²': '\\mathrm{MW/m^2}',
      '10²⁰ m⁻³': '10^{20}\\,\\mathrm{m}^{-3}', '%': '\\%', 'm³/s': '\\mathrm{m^3/s}', 'nΩ': '\\mathrm{n\\Omega}',
      'MJ': '\\mathrm{MJ}', 'kPa': '\\mathrm{kPa}', 'keV': '\\mathrm{keV}'}[target.unit] || '';
    substitution = math`${symbol}^{*}=${n(target.level)}${unit ? '\\;' + unit : ''}`;
    const screen = snapshot.grid.constraints[target.key];
    note = target.kind === 'target' ? 'This selected historical comparison level comes from PPPL-3646 Table 1.' :
      screen ? `${screen.name} is ${screen.enabled ? 'enforced in feasibility' : 'available for display'}. Source: ${screen.source}.` :
      'The level is applied to the backend values in the plotted units.';
    method = 'grid';
  }
  const sequence = ['axes'];
  const visit = id => {
    for (const upstream of dependencies[id]) visit(upstream);
    if (!sequence.includes(id)) sequence.push(id);
  };
  for (const id of needed) if (id !== 'level') visit(id);
  add('condition', method === 'mask' ? 'Define the region' : 'Set the contour condition',
    needed, equation, [], note, undefined, substitution);
  steps.condition.target = true;
  return {values, steps: [...sequence, 'condition'].map(id => steps[id]), method};
}
