/* Playback for an authored derivation. Only trace_definitions.js knows the
   model's equations. Plotly keeps ownership of the calculated plot. */
let traceSession = null;
let traceWorkspace = null;
let traceMathQueue = Promise.resolve();
const traceTiming = {layout: 375, highlight: 420, equation: 740, substitution: 800, output: 370, condition: 1550};
const traceMotion = matchMedia('(prefers-reduced-motion: reduce)');
const traceNode = id => document.getElementById(id);

function setupTrace() {
  traceNode('explain-highlight').addEventListener('click', event => startLegendTrace(event.currentTarget));
  traceNode('trace-show-all').addEventListener('click', () => {
    const session = traceSession;
    if (session) navigateTrace(session, session.lesson.steps.length, false, false, true);
  });
  traceNode('trace-previous').addEventListener('click', () => {
    if (traceSession?.index > 0) navigateTrace(traceSession, traceSession.index - 1, false);
  });
  traceNode('trace-next').addEventListener('click', () => {
    const session = traceSession;
    if (!session) return;
    if (session.paused) resumeTraceStep(session);
    else navigateTrace(session, session.index + 1);
  });
  traceNode('trace-jump').addEventListener('change', event => {
    if (traceSession) navigateTrace(traceSession, Number(event.target.value));
  });
  traceNode('trace-play').addEventListener('click', () => {
    const session = traceSession;
    if (!session?.ready || session.completed) return;
    session.autoplay = true;
    if (session.paused) resumeTraceStep(session);
    else if (!session.busy) navigateTrace(session, session.index + 1, true, true);
    updateTraceControls(session);
  });
  traceNode('trace-pause').addEventListener('click', () => pauseTraceStep(traceSession));
  traceNode('trace-canvas').addEventListener('click', event => {
    const chip = event.target.closest('button[data-source]');
    if (chip) navigateTraceSource(chip.dataset.source);
  });
  traceNode('trace-restart').addEventListener('click', () => {
    if (traceSession) playTrace(traceSession.target, traceSession.snapshot, traceSession.anchor);
  });
  traceNode('trace-speed').addEventListener('change', () => {
    if (!traceSession) return;
    const speed = Number(traceNode('trace-speed').value);
    for (const flight of traceSession.flights) flight.animation.playbackRate = speed;
  });
  traceNode('trace-exit').addEventListener('click', () => exitTrace());
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && traceSession && !event.defaultPrevented) exitTrace();
  });
  document.addEventListener('click', event => {
    if (event.target.closest('.model-reference a') && traceSession?.autoplay) pauseTraceStep(traceSession);
  });
}

function startLegendTrace(button) {
  const target = legendTargets.get(state.highlightedLesson);
  const message = traceNode('legend-message');
  if (state.calculating || !traceNode('point-pending').hidden || plotRunning || plotTimer || !state.plotReady || !state.grid) {
    message.textContent = 'Wait for the current calculation or plot update to finish.';
  } else if (!target || !renderedLesson(target.id)) {
    message.textContent = 'This level has no drawn line on the current grid. Choose another level or adjust the contours in Edit POPCON view.';
  } else if (!supportsTrace(state.grid.model, target)) {
    message.textContent = 'A mathematical trace for this target is unavailable.';
  } else {
    message.hidden = true;
    const snapshot = {model: state.grid.model, constants: state.grid.model.constants,
      configuration: state.grid.configuration, machine: {...state.grid.machine}, geometry: {...state.grid.geometry},
      intermediate: {...state.pointResult?.intermediate}, profiles: state.pointResult?.profiles,
      grid: state.grid, revision: state.gridRevision};
    try {
      playTrace(target, snapshot, button);
      return;
    } catch (error) {
      message.textContent = error.message;
    }
  }
  message.hidden = false;
}

function traceTargetText(target) {
  if (!Number.isFinite(target.level)) return target.name;
  return target.name + ' · ' + formatNumber(target.level) + (target.unit ? ' ' + target.unit : '');
}

function playTrace(target, snapshot, anchor) {
  const lesson = snapshot.model.id === traceModel ? uniformDTTrail(snapshot, target) : fireTrail(snapshot, target);
  const workspace = document.querySelector('.workspace');
  const graph = traceNode('popcon');
  const left = document.querySelector('.inputs-panel .panel-scroll');
  const canvas = traceNode('trace-canvas');
  const entering = !traceWorkspace;
  if (entering) {
    traceWorkspace = {revision: snapshot.revision, x: graph._fullLayout.xaxis.range.slice(),
      y: graph._fullLayout.yaxis.range.slice(), scroll: [left, traceNode('equation-view'), traceNode('plot-view'), traceNode('legend-entries')]
        .map(panel => [panel, panel.scrollTop]),
      expanded: [...left.querySelectorAll('details')].map(item => [item, item.open]),
      pageY: window.scrollY};
    workspace.classList.add('trace-layout', 'tracing');
    for (const divider of workspace.querySelectorAll('[role=separator]')) divider.setAttribute('aria-disabled', 'true');
  } else {
    restoreTraceInputs();
  }
  clearTraceWork();
  const session = {target, snapshot, anchor, lesson, outputs: new Map(), flights: new Set(),
    paused: false, completed: false, ready: false, busy: false, autoplay: false, index: -1, version: 0};
  traceSession = session;
  state.highlightedLesson = target.id;
  state.highlightedLevel = target.level;

  traceNode('equation-view').hidden = true;
  traceNode('equations-title').textContent = 'Animated mathematical explorer';
  const view = traceNode('trace-view');
  view.hidden = false;
  view.style.setProperty('--trace-target', target.color);
  traceNode('trace-title').textContent = traceTargetText(target);
  traceNode('trace-context').textContent = snapshot.model.id === traceModel
    ? 'Uniform D–T · applied machine settings'
    : appliedLabel(snapshot.model) + ' · ' + snapshot.model.summary;
  if (!traceNode('dirty').hidden) {
    traceNode('trace-context').textContent += ' · pending edits excluded';
  }
  traceNode('point-form').inert = true;
  document.querySelector('.plot-hint').textContent = 'Drag to zoom · shift-drag to pan · camera to export';
  const jump = traceNode('trace-jump');
  jump.replaceChildren(...lesson.steps.map((step, i) => new Option((i + 1) + '. ' + step.title, i)),
    new Option((lesson.steps.length + 1) + '. Read the calculated plot', lesson.steps.length));
  traceNode('trace-progress').max = lesson.steps.length + 1;
  updateTraceControls(session);
  setTraceProgress(0, 'Preparing the derivation…');
  setTracePlotStatus(session, 'Highlighted · ' + traceTargetText(target));
  applyPlotEmphasis();
  if (entering && innerWidth > 1050) traceNode('plot-view').scrollTop = 0;
  canvas.scrollTop = 0;
  traceNode('trace-exit').focus({preventScroll: true});
  if (entering && innerWidth <= 1050) view.scrollIntoView({block: 'start'});
  if (entering) {
    const grid = snapshot.grid;
    const x = [grid.temperature_keV[0], grid.temperature_keV.at(-1)];
    const y = [grid.density_20[0], grid.density_20.at(-1)];
    if (x.some((value, i) => value !== traceWorkspace.x[i]) || y.some((value, i) => value !== traceWorkspace.y[i])) {
      session.plotLayout = Plotly.relayout(graph, {'xaxis.range': x, 'yaxis.range': y});
    }
  }
  runTrace(session, entering).catch(error => reportTraceError(session, error));
}

function restoreTraceInputs() {
  if (!traceWorkspace) return;
  for (const [item, open] of traceWorkspace.expanded) item.open = open;
  const [left, offset] = traceWorkspace.scroll[0];
  left.scrollTop = offset;
}

function stopTraceStep(session) {
  session.version++;
  session.stopWait?.();
  for (const flight of session.flights) {
    flight.animation.cancel();
    flight.node.remove();
  }
  session.flights.clear();
}

function clearTraceCanvas() {
  clearTraceHighlight();
  const canvas = traceNode('trace-canvas');
  window.MathJax?.typesetClear?.([canvas]);
  canvas.replaceChildren();
}

function clearTraceWork() {
  if (traceSession) stopTraceStep(traceSession);
  clearTraceCanvas();
  document.querySelectorAll('.chip-source-focus, .trace-axis-source')
    .forEach(element => element.classList.remove('chip-source-focus', 'trace-axis-source'));
}

function exitTrace({restoreFocus = true} = {}) {
  if (!traceSession) return;
  const saved = traceWorkspace;
  const anchor = traceSession.anchor;
  clearTraceWork();
  traceSession = null;
  traceWorkspace = null;
  const workspace = document.querySelector('.workspace');
  workspace.classList.remove('tracing');
  for (const divider of workspace.querySelectorAll('[role=separator]')) divider.removeAttribute('aria-disabled');
  traceNode('trace-view').hidden = true;
  traceNode('equation-view').hidden = false;
  traceNode('equations-title').textContent = 'Physics equation explorer';
  traceNode('point-form').inert = false;
  document.querySelector('.plot-hint').textContent = 'Click to inspect · drag to zoom · shift-drag to pan · camera to export';
  traceNode('trace-plot-status').hidden = true;
  applyPlotEmphasis();
  for (const [item, open] of saved.expanded) item.open = open;
  for (const [panel, offset] of saved.scroll) panel.scrollTop = offset;
  if (innerWidth <= 1050) window.scrollTo(0, saved.pageY);
  const graph = traceNode('popcon');
  if (saved.revision === state.gridRevision &&
      (saved.x.some((v, i) => v !== graph._fullLayout.xaxis.range[i]) ||
       saved.y.some((v, i) => v !== graph._fullLayout.yaxis.range[i]))) {
    Plotly.relayout(graph, {'xaxis.range': saved.x, 'yaxis.range': saved.y});
  }
  if (restoreFocus && anchor?.isConnected) anchor.focus({preventScroll: true});
  workspace.dispatchEvent(new Event('trace-exit'));
  // Let the exit transition settle before returning to freely draggable widths.
  setTimeout(() => { if (!traceSession) workspace.classList.remove('trace-layout'); }, 390);
}

// A single scheduled frame at a time. Pausing stops the clock, and changing
// speed affects the running wait as well as later steps.
function traceWait(session, milliseconds, useSpeed = true) {
  const version = session.version;
  return new Promise(resolve => {
    let remaining = milliseconds;
    let last = performance.now();
    let frame;
    function finish(active) {
      cancelAnimationFrame(frame);
      session.stopWait = null;
      resolve(active);
    }
    function tick(now) {
      if (traceSession !== session || session.version !== version) return finish(false);
      if (!session.paused || !useSpeed) {
        const speed = useSpeed ? Number(traceNode('trace-speed').value) : 1;
        remaining -= Math.max(0, now - last) * speed;
        if (remaining <= 0) return finish(true);
      }
      last = now;
      frame = requestAnimationFrame(tick);
    }
    session.stopWait = () => finish(false);
    frame = requestAnimationFrame(tick);
  });
}

function setTraceProgress(index, label) {
  const progress = traceNode('trace-progress');
  progress.value = index;
  traceNode('trace-progress-label').textContent = index
    ? index + ' / ' + progress.max + ' · ' + label : label;
}

function clearTraceHighlight() {
  for (const element of document.querySelectorAll('.trace-source, .trace-current')) {
    element.classList.remove('trace-source', 'trace-current');
  }
}

function scrollPanelTo(panel, element) {
  if (!panel || !element) return;
  const region = panel.getBoundingClientRect();
  const rect = element.getBoundingClientRect();
  if (rect.top < region.top || rect.bottom > region.bottom) {
    panel.scrollTop += rect.top - region.top - 8;
  }
}

function highlightTraceInputs(session, keys) {
  clearTraceHighlight();
  const sources = new Map();
  let leftSource;
  for (const key of keys) {
    const value = session.lesson.values[key];
    if (!value) continue;
    const earlier = session.outputs.get(key);
    let source = earlier;
    if (!source && value.selector) {
      source = document.querySelector(value.selector);
      source = source?.closest('.parameter-field') ?? source;
      if (source?.classList.contains('constant-group')) source = source.querySelector('summary');
      for (let parent = source; parent; parent = parent.parentElement) {
        if (parent.tagName === 'DETAILS') parent.open = true;
      }
      if (source && !leftSource) leftSource = source;
    }
    if (source) {
      source.classList.add('trace-source');
      sources.set(key, source);
    }
  }
  if (innerWidth > 1050) scrollPanelTo(document.querySelector('.inputs-panel .panel-scroll'), leftSource);
  return sources;
}

function makeTraceChip(value, key) {
  const chip = document.createElement(key ? 'button' : 'span');
  chip.className = 'trace-chip ' + value.kind;
  chip.textContent = value.text;
  if (key) {
    chip.type = 'button';
    chip.dataset.source = key;
    chip.title = 'Go to source';
  }
  return chip;
}

function makeEquation(markup, label, style = '', id = '') {
  const box = document.createElement('div');
  box.className = 'trace-stage ' + style;
  if (id) {
    box.id = id;
    box.tabIndex = -1;
  }
  const heading = document.createElement('strong');
  heading.className = 'trace-stage-title';
  heading.textContent = label;
  const equation = document.createElement('div');
  equation.className = 'trace-formula';
  equation.textContent = window.MathJax?.typesetPromise
    ? '\\[\\begin{gathered}' + markup + '\\end{gathered}\\]'
    : markup;
  box.append(heading, equation);
  return box;
}

function typesetTrace(card) {
  if (!window.MathJax?.typesetPromise) return Promise.resolve();
  traceMathQueue = traceMathQueue.catch(() => {}).then(() => {
    if (card.isConnected) return MathJax.typesetPromise([card]);
  });
  return traceMathQueue;
}

function insertTraceStep(session, step) {
  const canvas = traceNode('trace-canvas');
  for (const previous of canvas.querySelectorAll('.trace-card[data-auto-open]')) {
    previous.open = false;
    delete previous.dataset.autoOpen;
  }
  const card = document.createElement('details');
  card.className = 'trace-card trace-current' + (step.target ? ' target' : '');
  card.dataset.step = step.id;
  card.dataset.autoOpen = '';
  card.open = true;
  const summary = document.createElement('summary');
  summary.textContent = step.title;
  const body = document.createElement('div');
  body.className = 'trace-step-body';
  const destinations = new Map();
  if (step.inputs.length) {
    const inputs = document.createElement('div');
    inputs.className = 'trace-inputs';
    inputs.innerHTML = '<strong>Inputs</strong>';
    for (const key of [...new Set(step.inputs)]) {
      const value = session.lesson.values[key];
      if (!value) continue;
      const chip = makeTraceChip(value, key);
      destinations.set(key, chip);
      inputs.append(chip);
    }
    body.append(inputs);
  }
  const label = step.target && !step.transforms?.length ? 'Selected condition' :
    step.reference ? step.classification : 'Original equation';
  const original = makeEquation(step.equation, label, 'trace-original', 'trace-original-' + step.id);
  original.append(modelReference(step.reference, 'Source: ' + step.classification));
  body.append(original);
  if (step.note) {
    const note = document.createElement('p');
    note.textContent = step.note;
    body.append(note);
  }
  card.append(summary, body);
  canvas.append(card);
  scrollPanelTo(canvas, card);
  return {card, summary, body, destinations};
}

function flyTraceInputs(session, sources, destinations) {
  if (traceMotion.matches || typeof Element.prototype.animate !== 'function') return;
  // A visible source gets a short transfer. Offscreen sources retain the
  // paired highlight and labelled input chip as the accessible fallback.
  for (const [key, source] of sources) {
    if (session.flights.size >= 3) break;
    const destination = destinations.get(key);
    if (!destination) continue;
    const from = source.getBoundingClientRect();
    const to = destination.getBoundingClientRect();
    const clip = source.closest('.panel-scroll')?.getBoundingClientRect();
    if (!from.width || !to.width || from.bottom < Math.max(0, clip?.top ?? 0) ||
        from.top > Math.min(innerHeight, clip?.bottom ?? innerHeight) || to.top > innerHeight) continue;
    const chip = makeTraceChip(session.lesson.values[key]);
    chip.classList.add('trace-flying');
    chip.style.left = from.left + 'px';
    chip.style.top = from.top + 'px';
    document.body.append(chip);
    const animation = chip.animate([{transform: 'translate(0,0)', opacity: .9},
      {transform: 'translate(' + (to.left - from.left) + 'px,' + (to.top - from.top) + 'px)', opacity: .12}],
      {duration: 520, easing: 'ease-in-out', fill: 'none'});
    animation.playbackRate = Number(traceNode('trace-speed').value);
    const flight = {node: chip, animation};
    session.flights.add(flight);
    animation.finished.catch(() => {}).then(() => {
      chip.remove();
      session.flights.delete(flight);
    });
  }
}

function traceStepStages(step) {
  const stages = [];
  if (step.substitution) stages.push(makeEquation(step.substitution, 'Substitute applied values', 'trace-substitution'));
  for (const [index, [label, equation]] of (step.transforms || []).entries()) {
    const style = step.target && index === step.transforms.length - 1 ? 'trace-transformation final-condition' : 'trace-transformation';
    const stage = makeEquation(equation, label, style);
    const link = document.createElement('a');
    link.href = '#trace-original-' + step.id;
    link.textContent = 'Starting equation';
    link.addEventListener('click', event => {
      event.preventDefault();
      focusTraceOrigin(traceNode('trace-original-' + step.id));
    });
    stage.append(link);
    stages.push(stage);
  }
  return stages;
}

function showTraceOutputs(session, step, view) {
  if (!step.outputs.length && !step.result) return;
  const output = document.createElement('div');
  output.className = 'trace-stage trace-output';
  const label = document.createElement('strong');
  label.className = 'trace-stage-title';
  label.textContent = step.target ? 'Contour result' : 'Calculated output';
  output.append(label);
  if (step.result) {
    const value = document.createElement('p');
    value.textContent = step.result;
    output.append(value);
  }
  for (const key of step.outputs) {
    const value = session.lesson.values[key];
    const summaryChip = makeTraceChip(value);
    summaryChip.dataset.output = key;
    view.summary.append(summaryChip);
    session.outputs.set(key, summaryChip);
    output.append(makeTraceChip({...value, text: value.result || value.text}, key));
  }
  view.body.append(output);
}

function updateTraceControls(session) {
  const last = session.lesson.steps.length;
  traceNode('trace-previous').disabled = !session.ready || session.index <= 0;
  traceNode('trace-next').disabled = !session.ready || session.completed || (session.busy && !session.paused);
  traceNode('trace-next').textContent = session.paused ? 'Resume step' : 'Next step';
  traceNode('trace-play').disabled = !session.ready || session.completed;
  traceNode('trace-show-all').disabled = !session.ready;
  traceNode('trace-play').hidden = session.autoplay;
  traceNode('trace-pause').hidden = !session.autoplay;
  traceNode('trace-jump').disabled = !session.ready;
  traceNode('trace-jump').value = Math.max(0, Math.min(session.index, last));
}

function pauseTraceStep(session) {
  if (!session || session.completed) return;
  session.autoplay = false;
  session.paused = session.busy;
  for (const flight of session.flights) flight.animation.pause();
  updateTraceControls(session);
  if (session.paused) setTraceProgress(session.index + 1, 'Paused · ' + traceStepTitle(session));
}

function resumeTraceStep(session) {
  session.paused = false;
  for (const flight of session.flights) flight.animation.play();
  setTraceProgress(session.index + 1, traceStepTitle(session));
  updateTraceControls(session);
}

function traceStepTitle(session) {
  return session.lesson.steps[session.index]?.title || 'Read the calculated plot';
}

async function runTrace(session, entering) {
  if (entering && !await traceWait(session, traceMotion.matches ? 20 : traceTiming.layout, false)) return;
  if (session.plotLayout) await session.plotLayout;
  if (traceSession !== session) return;
  session.ready = true;
  navigateTrace(session, 0);
}

function navigateTrace(session, index, animate = true, autoplay = false, showAll = false) {
  if (!session.ready || index < 0 || index > session.lesson.steps.length) return;
  const append = !showAll && index === session.index + 1 && !session.busy;
  stopTraceStep(session);
  const version = session.version;
  session.index = index;
  session.busy = true;
  session.autoplay = autoplay;
  session.paused = false;
  session.completed = false;
  updateTraceControls(session);
  setTraceProgress(index + 1, traceStepTitle(session));
  renderTracePosition(session, version, append, animate, showAll)
    .catch(error => { if (session.version === version) reportTraceError(session, error); });
}

async function renderTracePosition(session, version, append, animate, showAll) {
  const {steps} = session.lesson;
  const {index} = session;
  const active = () => traceSession === session && session.version === version;
  if (!append) {
    clearTraceCanvas();
    session.outputs.clear();
    for (const step of steps.slice(0, index)) {
      const card = insertTraceStep(session, step);
      if (showAll) delete card.card.dataset.autoOpen;
      card.body.append(...traceStepStages(step));
      showTraceOutputs(session, step, card);
    }
    await typesetTrace(traceNode('trace-canvas'));
    if (!active()) return;
  }
  if (index === steps.length) {
    clearTraceHighlight();
    const result = addPlotExplanation(session);
    if (animate && !await traceWait(session, traceTiming.condition)) return;
    const found = applyPlotEmphasis();
    result.textContent = found ? 'The selected ' + (session.target.kind === 'region' ? 'region is' : 'line is') +
      ' highlighted on the POPCON.' : 'The calculated mark is currently unavailable on the plot.';
    setTracePlotStatus(session, found ? 'Highlighted · ' + traceTargetText(session.target) : 'No rendered mark is available');
    setTraceProgress(index + 1, 'Complete');
    session.completed = true;
    session.autoplay = false;
    if (showAll) traceNode('trace-canvas').scrollTop = 0;
  } else {
    const step = steps[index];
    const sources = highlightTraceInputs(session, step.inputs);
    if (animate && sources.size && !await traceWait(session, traceTiming.highlight)) return;
    const view = insertTraceStep(session, step);
    await typesetTrace(view.card);
    if (!active() || (session.paused && !await traceWait(session, 0))) return;
    if (animate) {
      scrollPanelTo(traceNode('trace-canvas'), view.card);
      flyTraceInputs(session, sources, view.destinations);
      if (!await traceWait(session, traceTiming.equation)) return;
    }
    for (const stage of traceStepStages(step)) {
      view.body.append(stage);
      await typesetTrace(stage);
      if (!active() || (session.paused && !await traceWait(session, 0))) return;
      scrollPanelTo(traceNode('trace-canvas'), stage);
      if (animate && !await traceWait(session, traceTiming.substitution)) return;
    }
    showTraceOutputs(session, step, view);
    scrollPanelTo(traceNode('trace-canvas'), view.body.lastElementChild);
    if (animate && !await traceWait(session, step.target ? traceTiming.equation : traceTiming.output)) return;
    setTraceProgress(index + 1, traceStepTitle(session) + ' · ready');
  }
  session.busy = false;
  updateTraceControls(session);
  if (session.autoplay && !session.completed) navigateTrace(session, index + 1, true, true);
}

function reportTraceError(session, error) {
  if (traceSession !== session) return;
  setTraceProgress(Math.max(0, session.index + 1), 'Trace stopped');
  const message = document.createElement('p');
  message.className = 'notice';
  message.textContent = 'The derivation could not continue. ' + error.message;
  traceNode('trace-canvas').append(message);
  session.busy = false;
  session.autoplay = false;
  session.completed = true;
  updateTraceControls(session);
}

function focusTraceOrigin(element) {
  if (!element) return;
  for (let parent = element; parent; parent = parent.parentElement) {
    if (parent.tagName === 'DETAILS') parent.open = true;
  }
  document.querySelector('.chip-source-focus')?.classList.remove('chip-source-focus');
  element.classList.add('chip-source-focus');
  const focus = element.matches('summary, input, button, [tabindex]') ? element :
    element.querySelector('input') || element.querySelector('summary, button');
  focus?.focus({preventScroll: true});
  element.scrollIntoView({block: 'nearest', behavior: traceMotion.matches ? 'instant' : 'smooth'});
  setTimeout(() => element.classList.remove('chip-source-focus'), 1800);
}

function navigateTraceSource(key) {
  const session = traceSession;
  if (!session) return;
  if (session.autoplay || session.busy) pauseTraceStep(session);
  const value = session.lesson.values[key];
  if (value.kind === 'sweep') {
    const axis = document.querySelector(key === 'T' ? '#popcon .xtitle' : '#popcon .ytitle');
    axis?.classList.add('trace-axis-source');
    setTimeout(() => axis?.classList.remove('trace-axis-source'), 1800);
    focusTraceOrigin(document.querySelector('[data-step="axes"] > summary'));
    return;
  }
  const output = session.outputs.get(key);
  if (output) {
    const generatingCard = output.closest('details');
    generatingCard.open = true;
    focusTraceOrigin(generatingCard.querySelector('.trace-output [data-source="' + key + '"]'));
  } else if (value.selector) {
    let source = document.querySelector(value.selector);
    if (source?.classList.contains('constant-group')) {
      source.open = true;
      source = source.querySelector('summary');
    }
    focusTraceOrigin(source?.closest('.parameter-field') || source);
  } else if (key === 'level') {
    focusTraceOrigin(session.anchor);
  }
}

function setTracePlotStatus(session, label) {
  const status = traceNode('trace-plot-status');
  status.hidden = false;
  status.style.setProperty('--trace-target', session.target.color);
  status.textContent = label;
}

// Read two actual adjacent finite grid samples that bracket the level.
function findTraceCrossing(z, level) {
  for (let row = 0; row < z.length; row++) {
    for (let col = 0; col < z[row].length; col++) {
      const value = z[row][col];
      if (!Number.isFinite(value)) continue;
      for (const [r, c] of [[row, col + 1], [row + 1, col]]) {
        const other = z[r]?.[c];
        if (Number.isFinite(other) && value !== other &&
            Math.min(value, other) <= level && level <= Math.max(value, other)) {
          return [[row, col, value], [r, c, other]];
        }
      }
    }
  }
  return null;
}

function addPlotExplanation(session) {
  const {target, snapshot, lesson} = session;
  const canvas = traceNode('trace-canvas');
  const card = document.createElement('section');
  card.className = 'trace-card target';
  card.dataset.step = 'construction';
  const body = document.createElement('div');
  body.className = 'trace-step-body';
  const title = document.createElement('h3');
  const note = document.createElement('p');
  const grid = snapshot.grid;
  title.textContent = lesson.method === 'mask' ? 'Read the highlighted physical region' :
    lesson.method === 'explicit' ? 'From the analytical relationship to the displayed contour' : 'Extract a numerical grid contour';
  body.append(title, note);
  if (lesson.method === 'mask') {
    const count = target.mask.reduce((total, row) => total + row.filter(Boolean).length, 0);
    note.textContent = count.toLocaleString() + ' calculated cells belong to this Boolean mask. The highlighted shading is the actual region from the grid.';
  } else {
    const shape = grid.density_20.length + ' × ' + grid.temperature_keV.length;
    note.textContent = (lesson.method === 'explicit'
      ? 'The relationship above gives the analytical contour. The displayed line still comes from the calculated '
      : 'The backend evaluates this field on the ') + shape +
      ' density × temperature grid. Plotly interpolates crossings between neighboring samples while keeping missing values and separate branches.';
    const level = target.crossingLevel ?? target.level;
    const pair = findTraceCrossing(target.z, level);
    if (pair) {
      const samples = document.createElement('div');
      samples.className = 'trace-samples';
      const unit = target.sampleUnit ?? target.unit;
      for (const [index, [row, col, value]] of pair.entries()) {
        const point = document.createElement('span');
        point.textContent = 'T = ' + formatNumber(grid.temperature_keV[col]) + ' keV · n₂₀ = ' + formatNumber(grid.density_20[row]);
        const label = document.createElement('b');
        label.textContent = traceSampleNumber(value, level) + (unit ? ' ' + unit : '');
        point.prepend(label);
        if (index) samples.append(document.createTextNode('↔ ' + formatNumber(level) + ' ↔'));
        samples.append(point);
      }
      body.append(samples);
      const caption = document.createElement('p');
      caption.textContent = 'Two adjacent samples from the calculated field illustrate a crossing.';
      body.append(caption);
    }
  }
  const result = document.createElement('p');
  result.setAttribute('aria-live', 'polite');
  body.append(result);
  card.append(body);
  canvas.append(card);
  scrollPanelTo(canvas, card);
  return result;
}

function traceSampleNumber(value, level) {
  const formatted = formatNumber(value);
  if (value !== level && formatted === formatNumber(level)) return value.toPrecision(8);
  return formatted;
}
