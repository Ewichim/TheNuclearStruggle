/* Display labels and references for coefficients supplied by Python. */
const modelReferences = {
  bosch_hale: ['Bosch and Hale (1992), Table VII', 'Improved formulas for fusion cross-sections and thermal reactivities', 'https://doi.org/10.1088/0029-5515/32/4/I07'],
  ipb98: ['Doyle et al. (2007), Eq. 30', 'Chapter 2: Plasma confinement and transport', 'https://doi.org/10.1088/0029-5515/47/6/S02'],
  spitzer: ['MIT PSFC (2014), Magnetic Fusion Energy Formulary, §5.6', 'Classical Spitzer resistivity. Reference for the form of the model.', 'https://library.psfc.mit.edu/catalog/online_pubs/MFE_formulary_2014.pdf'],
  martin: ['Martin and Takizuka (2008)', 'Power requirement for accessing the H-mode in ITER', 'https://doi.org/10.1088/1742-6596/123/1/012033'],
  greenwald: ['Greenwald et al. (1988)', 'New look at density limits in tokamaks', 'https://doi.org/10.1088/0029-5515/28/12/009'],
  troyon: ['Troyon et al. (1984)', 'MHD-Limits to Plasma Confinement', 'https://doi.org/10.1088/0741-3335/26/1A/319'],
  itpa20: ['Verdoolaege et al. (2021), Eq. 7', 'Updated ITPA global H-mode confinement database', 'https://doi.org/10.1088/1741-4326/abdb91'],
  geometry: ['Miller et al. (1998)', 'Noncircular, finite aspect ratio, local equilibrium model', 'https://doi.org/10.1063/1.872666'],
  radiation: ['MIT PSFC (2014), Magnetic Fusion Energy Formulary, §12.2.1', 'Optically thin bremsstrahlung', 'https://library.psfc.mit.edu/catalog/online_pubs/MFE_formulary_2014.pdf'],
  isotope: ['Righi et al. (1998), JET isotope scan', 'Measured isotope dependence of the H-mode threshold', 'https://scipub.euro-fusion.org/wp-content/uploads/2014/11/JETP980471.pdf'],
};

const constantGroups = {
  units: ['Physical constants and unit conversions', {
    keV_to_J: ['Energy conversion', 'cⱼ', 'J/keV', 'Converts the plotted temperature to particle energy for pressure and stored energy.'],
    MeV_to_J: ['Reaction energy conversion', '', 'J/MeV', 'Converts the energy per reaction from MeV to SI.'],
    mu0: ['Vacuum permeability used in the model', 'μ₀', 'H/m', 'The model uses 4π × 10⁻⁷ H/m to calculate magnetic pressure and beta.'],
    mega: ['Mega prefix', '', 'W/MW · A/MA · J/MJ', 'Converts megawatts, megaamperes or megajoules to their base units.'],
    density_19: ['Confinement density scale', '', 'm⁻³', 'Divide the SI density by this value to obtain n₁₉ in the confinement fit.'],
    density_20: ['POPCON density scale', '', 'm⁻³', 'Divide SI density by this value for n₂₀ on the vertical axis and in the Martin model.'],
    cm3_to_m3: ['Volume conversion', '', 'm³/cm³', 'Converts Bosch–Hale reactivity from cm³/s to m³/s.'],
  }],
  reaction: ['D–T reaction and fuel', {
    alpha_MeV: ['Alpha energy', 'Eα', 'MeV/reaction', 'The model deposits this energy in the plasma.'],
    neutron_MeV: ['Neutron energy', 'Eₙ', 'MeV/reaction', 'This energy contributes to fusion output and leaves the plasma heating balance.'],
    total_MeV: ['Total reaction energy', 'Efus', 'MeV/reaction', 'Sum of the alpha and neutron energies used by the Python model.'],
    deuterium_amu: ['Approximate deuterium ion mass', 'Mᴅ', 'amu', 'The model uses the mass number to evaluate the mean ion mass for confinement.'],
    tritium_amu: ['Approximate tritium ion mass', 'Mᴛ', 'amu', 'The model uses the mass number to evaluate the mean ion mass for confinement.'],
  }],
  bosch_hale: ['Bosch–Hale D–T reactivity', {
    gamow: ['Gamow constant', 'Bɢ', 'keV½', 'Tunnelling parameter used by the D–T fit.'],
    reduced_mass_keV: ['Reduced mass energy', 'mᵣc²', 'keV', 'Mass-energy parameter in the reactivity fit.'],
    ...Object.fromEntries(Array.from({length: 7}, (_, i) => ['c' + (i + 1),
      ['Fit coefficient', 'C' + (i + 1), 'fit convention', 'Bosch–Hale Table VII uses numerical T in keV and returns reactivity in cm³/s before conversion.']])),
  }],
  ipb98: ['IPB98(y,2) confinement', {
    coefficient: ['Normalization', '', 'fit convention', 'The fit returns seconds using MA, T, n₁₉, MW, m and amu.'],
    current: ['Plasma current exponent', 'Iₚ', '', 'Power applied to the numerical plasma current in MA.'],
    field: ['Magnetic field exponent', 'B', '', 'Power applied to the field in tesla.'],
    density: ['Density exponent', 'n₁₉', '', 'Power applied to density in units of 10¹⁹ m⁻³.'],
    radius: ['Major radius exponent', 'R', '', 'Power applied to major radius in metres.'],
    inverse_aspect_ratio: ['Inverse aspect ratio exponent', 'ε', '', 'Power applied to a/R.'],
    elongation: ['Elongation exponent', 'κ', '', 'Power applied to the cross section elongation.'],
    mass: ['Ion mass exponent', 'M', '', 'Power applied to mean ion mass in amu.'],
    power: ['Loss power exponent', 'P_loss', '', 'Power applied to the numerical total loss in MW.'],
    stored_energy_exponent: ['Stored-energy exponent', '', '', 'The solved relation combines the loss power factor with W = τE P_loss to give 1 − 0.69.'],
  }],
  radiation: ['Bremsstrahlung', {
    coefficient: ['Radiation normalization', 'C_brem', 'W·m³·keV⁻½', 'Optically thin electron–ion term from the MIT PSFC Formulary §12.2.1.'],
    zeff: ['Fixed effective charge', 'Zeff', '', 'The pure fully ionized D–T model sets this value to unity.'],
  }],
  spitzer: ['Simplified Spitzer resistivity', {
    coefficient: ['Resistivity normalization', 'Cη', 'Ω·m·keV³⁄²', 'The simplified parallel approximation assumes Z = 1 and uses the applied Coulomb logarithm.'],
    temperature_exponent: ['Temperature denominator exponent', 'Tₑ', '', 'The model divides by temperature in keV raised to this power.'],
  }],
  martin: ['Martin L–H threshold', {
    coefficient: ['Normalization', '', 'MW with fit units', 'Uses n₂₀, field in T and surface area in m². The power compared with this threshold follows the applied settings.'],
    density: ['Density exponent', 'n₂₀', '', 'Exponent for the normalized density in the deuterium scaling.'],
    field: ['Field exponent', 'B', '', 'Exponent for field in tesla.'],
    surface: ['Surface area exponent', 'S', '', 'Exponent for surface area in square metres.'],
  }],
};
constantGroups.itpa20 = ['ITPA20 confinement', {
  ...constantGroups.ipb98[1],
  triangularity: ['Triangularity exponent', '1 + δ', '', 'Exponent on one plus the separatrix triangularity.'],
  power: ['Scaling power exponent', 'P', '', 'Exponent on the numerical power in MW, under the applied loss convention.'],
}];

function constantText(value) {
  if (!Number.isFinite(value)) return 'Unavailable';
  // Keep enough significant digits to show the supplied coefficients exactly.
  const rounded = Number(value.toPrecision(12));
  const size = Math.abs(rounded);
  return size >= 1e5 || (size && size < .001) ? rounded.toExponential() : rounded.toString();
}

function modelReference(key, classification) {
  const line = document.createElement('p');
  line.className = 'model-reference';
  const reference = modelReferences[key];
  if (!reference) {
    line.textContent = classification || 'Source: Definition or relation used by this model.';
    return line;
  }
  const [label, title, url] = reference;
  line.textContent = 'Source: ';
  const link = document.createElement('a');
  link.href = url;
  link.target = '_blank';
  link.rel = 'noopener noreferrer';
  link.textContent = label;
  link.title = title;
  line.append(link);
  return line;
}

function renderModelConstants(constants, config) {
  const container = document.getElementById('constant-groups');
  container.replaceChildren();
  for (const [key, [title, entries]] of Object.entries(constantGroups)) {
    if (!constants[key] || (['ipb98', 'itpa20'].includes(key) && config.models && key !== config.models.confinement)) continue;
    if (key === 'spitzer' && config.models?.ohmic === 'disabled') continue;
    const group = document.createElement('details');
    group.id = 'constant-' + key;
    group.className = 'constant-group';
    const summary = document.createElement('summary');
    summary.textContent = title;
    group.append(summary);
    for (const [name, [label, symbol, unit, help]] of Object.entries(entries)) {
      if (!(name in constants[key])) continue;
      const row = document.createElement('div');
      row.id = 'constant-' + key + '-' + name;
      row.className = 'constant-row';
      row.tabIndex = -1;
      const info = document.createElement('div');
      const value = document.createElement('span');
      const heading = document.createElement('strong');
      heading.textContent = label + (symbol ? ' · ' + symbol : '');
      value.textContent = constantText(constants[key]?.[name]) + (unit ? ' ' + unit : '');
      info.append(heading, value);
      row.append(info);
      addHelp(row, label, help);
      group.append(row);
    }
    if (modelReferences[key]) group.append(modelReference(key));
    container.append(group);
  }
}
