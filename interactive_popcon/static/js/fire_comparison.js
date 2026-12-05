const comparisonPlot = document.getElementById('comparison-plot');
const comparisonLevel = document.getElementById('comparison-level');
const comparisonQuantity = document.getElementById('comparison-quantity');
const comparisonH98 = document.getElementById('comparison-h98');
const comparisonStatus = document.getElementById('comparison-plot-status');
const comparisonPointForm = document.getElementById('comparison-point-form');

async function showComparison() {
  try {
    const response = await fetch(comparisonPlot.dataset.source);
    if (!response.ok) throw new Error('The comparison data could not be loaded.');
    const data = await response.json();
    const axes = {x: data.temperature_keV, y: data.density_20};
    const benchmark = data.benchmark;
    const referencePoint = {
      coordinates: data.reference,
      points: {basic: data.cases.basic.point, advanced: data.cases.advanced.point},
      cfs_points: Object.fromEntries(Object.entries(benchmark?.cases ?? {}).map(([key, model]) => [key, model.point])),
    };
    let selectedPoint = referencePoint;
    let pointRequest;

    function fillPointCells(model, point) {
      for (const cell of document.querySelectorAll(`[data-${model}-field]`)) {
        const field = cell.getAttribute(`data-${model}-field`);
        const value = point[field];
        cell.textContent = Number.isFinite(value) ? value.toFixed(2) : '—';
        if (point.undefined_Q && (field === 'Q' || (field === 'Q_native' && model !== 'cfs'))) {
          cell.textContent = 'Undefined';
        }
      }
    }

    function updatePoint() {
      const {density_20, temperature_keV} = selectedPoint.coordinates;
      document.getElementById('comparison-point-coordinates').textContent =
        `${density_20} × 10²⁰ m⁻³ · ${temperature_keV} keV`;
      for (const [model, point] of Object.entries(selectedPoint.points)) fillPointCells(model, point);
      if (!benchmark) return;
      const h98 = comparisonH98.value;
      const point = selectedPoint.cfs_points[h98];
      document.getElementById('comparison-cfs-heading').textContent = `CFS (H98 ${h98})`;
      document.getElementById('comparison-input-h98').textContent = `H98 = ${h98}`;
      fillPointCells('cfs', point);
    }

    async function draw() {
      const quantity = comparisonQuantity.value;
      const level = Number(comparisonLevel.value);
      const cfsCase = benchmark?.cases[comparisonH98?.value];
      const models = [
        {...data.cases.basic, uid: 'basic', axes, line: {color: '#263f49', width: 3}},
        {...data.cases.advanced, uid: 'advanced', axes, line: {color: '#39764a', width: 3, dash: 'dash'}},
      ];
      if (cfsCase) models.push({
        ...cfsCase, label: `CFS POPCON (H98 ${cfsCase.H98})`, uid: 'cfs',
        axes: {x: benchmark.temperature_keV, y: benchmark.density_20},
        line: {color: '#a94729', width: 3, dash: 'dot'},
      });
      const traces = models.map(model => ({
        ...model.axes,
        type: 'contour',
        uid: model.uid,
        name: model.label,
        z: model.contours[quantity],
        autocontour: false,
        connectgaps: false,
        showlegend: true,
        showscale: false,
        line: model.line,
        hoverinfo: 'skip',
        contours: {coloring: 'none', size: 1, start: level, end: level},
      }));
      traces.push({
        type: 'scatter', mode: 'markers', name: 'Compared point', uid: 'point',
        x: [selectedPoint.coordinates.temperature_keV], y: [selectedPoint.coordinates.density_20],
        marker: {symbol: 'diamond', color: '#392630', size: 10, line: {color: '#fff', width: 1}},
        hovertemplate: '%{x:.2f} keV, %{y:.2f} × 10²⁰ m⁻³<extra>Compared point</extra>',
      });
      updatePoint();
      await Plotly.react(comparisonPlot, traces, {
        margin: {l: 65, r: 15, t: 20, b: 105},
        xaxis: {title: {text: 'Volume-average temperature (keV)'}},
        yaxis: {title: {text: 'Volume-average density (10²⁰ m⁻³)'}},
        font: {family: 'system-ui, sans-serif', color: '#243735'},
        showlegend: true,
        legend: {orientation: 'h', y: -0.24},
        uirevision: 'contours',
      }, {responsive: true, displaylogo: false, modeBarButtonsToRemove: ['select2d', 'lasso2d']});
      comparisonStatus.textContent = '';
    }

    await draw();
    comparisonH98?.addEventListener('change', draw);
    comparisonLevel.addEventListener('change', draw);
    comparisonQuantity.addEventListener('change', () => {
      const {levels, unit, default: initial} = data.contour_fields[comparisonQuantity.value];
      comparisonLevel.replaceChildren(...levels.map(level => new Option(
        unit ? `${level} ${unit}` : String(level), level, false, level === initial,
      )));
      draw();
    });
    if (comparisonPointForm && benchmark) {
      const pointStatus = document.getElementById('comparison-point-request');
      for (const button of comparisonPointForm.querySelectorAll('button')) button.disabled = false;
      comparisonPointForm.addEventListener('submit', async event => {
        event.preventDefault();
        pointRequest?.abort();
        pointRequest = new AbortController();
        const {signal} = pointRequest;
        const query = new URLSearchParams(new FormData(comparisonPointForm));
        pointStatus.textContent = 'Loading point…';
        try {
          const response = await fetch(`${comparisonPlot.dataset.pointSource}?${query}`, {signal});
          if (!response.ok) throw new Error('The point could not be loaded.');
          const point = await response.json();
          if (signal.aborted) return;
          selectedPoint = point;
          pointStatus.textContent = '';
          await draw();
        } catch (error) {
          if (!signal.aborted) pointStatus.textContent = error.message;
        }
      });
      comparisonPointForm.addEventListener('reset', () => {
        pointRequest?.abort();
        selectedPoint = referencePoint;
        pointStatus.textContent = '';
        draw();
      });
    }
  } catch (error) {
    comparisonStatus.textContent = error.message;
  }
}

showComparison();
