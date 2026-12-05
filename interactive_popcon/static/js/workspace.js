/* Layout preferences and shared educational help. */
function layoutPreference(key, value) {
  try {
    if (value === undefined) return JSON.parse(localStorage.getItem(key));
    localStorage.setItem(key, JSON.stringify(value));
  } catch {
    // The interface still works when browser storage is unavailable.
  }
}

function setupWorkspace() {
  const workspace = document.querySelector('.workspace');
  const panels = [...workspace.querySelectorAll('.panel')];
  const dividers = [...workspace.querySelectorAll('.panel-divider')];
  const header = document.querySelector('.app-header');
  const button = document.getElementById('toggle-header');
  const restore = document.getElementById('restore-header');
  const minimum = [244, 286, 392]; // Match the desktop CSS tracks.
  let headerTimer;
  let automaticCollapsePending = false;

  function setHeader(collapsed) {
    header.hidden = collapsed;
    restore.hidden = !collapsed;
    button.setAttribute('aria-expanded', !collapsed);
  }

  function cancelHeaderTimer() {
    clearTimeout(headerTimer);
    automaticCollapsePending = false;
  }
  headerTimer = setTimeout(() => {
    if (workspace.classList.contains('tracing')) automaticCollapsePending = true;
    else setHeader(true);
  }, 10000);
  workspace.addEventListener('trace-exit', () => {
    if (automaticCollapsePending) setHeader(true);
    automaticCollapsePending = false;
  });
  button.addEventListener('click', () => {
    cancelHeaderTimer();
    setHeader(true);
    restore.focus({preventScroll: true});
  });
  restore.addEventListener('click', () => {
    cancelHeaderTimer();
    setHeader(false);
    button.focus({preventScroll: true});
  });

  function setWidths(widths) {
    const total = widths?.reduce((sum, width) => sum + width, 0);
    for (let i = 0; i < panels.length; i++) {
      const property = '--panel-' + i;
      if (total) workspace.style.setProperty(property, (100 * widths[i] / total) + 'fr');
      else workspace.style.removeProperty(property);
    }
  }

  function panelWidths() {
    return panels.map(panel => panel.getBoundingClientRect().width);
  }

  function updateDividers() {
    const widths = panelWidths();
    dividers.forEach((divider, index) => {
      const total = widths[index] + widths[index + 1];
      divider.setAttribute('aria-valuemin', Math.round(100 * minimum[index] / total));
      divider.setAttribute('aria-valuemax', Math.round(100 * (total - minimum[index + 1]) / total));
      divider.setAttribute('aria-valuenow', Math.round(100 * widths[index] / total));
      divider.setAttribute('aria-valuetext', Math.round(widths[index]) + ' pixels in the panel to the left');
    });
  }

  function resize(index, widths, offset) {
    const total = widths[index] + widths[index + 1];
    const left = Math.max(minimum[index], Math.min(total - minimum[index + 1], widths[index] + offset));
    const next = [...widths];
    next[index] = left;
    next[index + 1] = total - left;
    setWidths(next);
    updateDividers();
    return next;
  }

  const savedWidths = layoutPreference('popcon-widths');
  if (Array.isArray(savedWidths) && savedWidths.length === 3 && savedWidths.every(width => Number.isFinite(width) && width > 0)) setWidths(savedWidths);
  const resetGraphHeight = setupGraphDivider(workspace);
  document.getElementById('reset-layout').addEventListener('click', () => {
    setWidths(null);
    resetGraphHeight();
    cancelHeaderTimer();
    setHeader(false);
    layoutPreference('popcon-widths', null);
    updateDividers();
  });
  dividers.forEach((divider, index) => {
    let drag;
    divider.addEventListener('pointerdown', event => {
      if (event.button !== 0 || drag || workspace.classList.contains('tracing')) return;
      drag = {id: event.pointerId, x: event.clientX, widths: panelWidths()};
      divider.setPointerCapture(event.pointerId);
      workspace.classList.add('resizing');
      event.preventDefault();
    });
    divider.addEventListener('pointermove', event => {
      if (drag?.id === event.pointerId) resize(index, drag.widths, event.clientX - drag.x);
    });
    divider.addEventListener('lostpointercapture', () => {
      drag = null;
      workspace.classList.remove('resizing');
      layoutPreference('popcon-widths', panelWidths());
    });
    divider.addEventListener('keydown', event => {
      if (!['ArrowLeft', 'ArrowRight'].includes(event.key) || workspace.classList.contains('tracing')) return;
      event.preventDefault();
      const offset = (event.key === 'ArrowRight' ? 1 : -1) * (event.shiftKey ? 40 : 12);
      layoutPreference('popcon-widths', resize(index, panelWidths(), offset));
    });
  });
  new ResizeObserver(updateDividers).observe(workspace);
  new ResizeObserver(() => resizePlot()).observe(document.getElementById('popcon'));
}

function setupGraphDivider(workspace) {
  const graph = document.getElementById('popcon');
  const divider = document.getElementById('graph-divider');
  const preference = 'popcon-graph-height';
  const minimum = 300;
  const maximum = 900;
  let drag;
  function updateDivider() {
    const height = Math.round(graph.getBoundingClientRect().height);
    if (height) {
      divider.setAttribute('aria-valuenow', height);
      divider.setAttribute('aria-valuetext', height + ' pixels');
    }
  }
  function setHeight(height) {
    if (height === null) graph.style.removeProperty('--graph-height');
    else graph.style.setProperty('--graph-height', Math.max(minimum, Math.min(maximum, height)) + 'px');
    updateDivider();
  }
  function saveHeight() {
    layoutPreference(preference, Math.round(graph.getBoundingClientRect().height));
  }
  divider.setAttribute('aria-valuemin', minimum);
  divider.setAttribute('aria-valuemax', maximum);
  const saved = layoutPreference(preference);
  if (Number.isFinite(saved)) setHeight(saved);
  divider.addEventListener('pointerdown', event => {
    if (event.button !== 0 || drag || workspace.classList.contains('tracing')) return;
    drag = {id: event.pointerId, y: event.clientY, height: graph.getBoundingClientRect().height};
    divider.setPointerCapture(event.pointerId);
    event.preventDefault();
  });
  divider.addEventListener('pointermove', event => {
    if (drag?.id === event.pointerId) setHeight(drag.height + event.clientY - drag.y);
  });
  divider.addEventListener('lostpointercapture', () => {
    drag = null;
    saveHeight();
  });
  divider.addEventListener('keydown', event => {
    const direction = {ArrowUp: -1, ArrowDown: 1}[event.key];
    if (!direction || workspace.classList.contains('tracing')) return;
    event.preventDefault();
    setHeight(graph.getBoundingClientRect().height + direction * (event.shiftKey ? 50 : 20));
    saveHeight();
  });
  new ResizeObserver(updateDivider).observe(graph);
  return () => {
    setHeight(null);
    layoutPreference(preference, null);
  };
}

function addHelp(element, title, description) {
  const button = document.createElement('button');
  button.type = 'button';
  button.className = 'help-button';
  button.textContent = 'i';
  button.setAttribute('aria-label', 'About ' + title);
  button.setAttribute('aria-expanded', 'false');
  button.dataset.title = title;
  button.dataset.help = description;
  element.classList.add('has-help');
  element.append(button);
}

function setupHelp() {
  const bubble = document.getElementById('help-tooltip');
  let anchor, timer, pinned = false;

  function dismiss() {
    clearTimeout(timer);
    anchor?.removeAttribute('aria-describedby');
    anchor?.setAttribute('aria-expanded', 'false');
    bubble.hidden = true;
    anchor = null;
    pinned = false;
  }

  function position() {
    if (bubble.hidden) return;
    const rect = anchor.getBoundingClientRect();
    const panel = anchor.closest('.panel-scroll')?.getBoundingClientRect();
    if (!rect.width || rect.bottom < Math.max(0, panel?.top ?? 0) ||
        rect.top > Math.min(innerHeight, panel?.bottom ?? innerHeight)) return dismiss();
    const height = bubble.offsetHeight;
    const width = bubble.offsetWidth;
    const side = rect.right + width + 10 <= innerWidth;
    const left = side ? rect.right + 8 : rect.left - width - 8;
    const top = side || left >= 8 ? rect.top - 4 : rect.bottom + 8;
    bubble.style.left = Math.max(8, Math.min(innerWidth - width - 8, left)) + 'px';
    bubble.style.top = Math.max(8, Math.min(innerHeight - height - 8, top)) + 'px';
  }

  function show(button, hold = false) {
    dismiss();
    anchor = button;
    pinned = hold;
    const title = document.createElement('strong');
    title.textContent = button.dataset.title;
    bubble.replaceChildren(title, document.createTextNode(button.dataset.help));
    bubble.hidden = false;
    button.setAttribute('aria-describedby', bubble.id);
    button.setAttribute('aria-expanded', 'true');
    position();
  }

  document.addEventListener('pointerover', event => {
    const group = event.target.closest('.has-help');
    if (!group || group.contains(event.relatedTarget) || pinned || event.pointerType !== 'mouse') return;
    clearTimeout(timer);
    const button = group.querySelector('.help-button');
    timer = setTimeout(() => show(button), 500);
  });
  document.addEventListener('pointerout', event => {
    const group = event.target.closest('.has-help');
    if (!group || group.contains(event.relatedTarget) || pinned) return;
    clearTimeout(timer);
    if (anchor && group.contains(anchor) && document.activeElement !== anchor) dismiss();
  });
  document.addEventListener('focusin', event => {
    if (event.target.matches('.help-button') && event.target.matches(':focus-visible')) show(event.target);
    else if (anchor && event.target !== anchor) dismiss();
  });
  document.addEventListener('focusout', event => {
    if (event.target === anchor && !pinned) dismiss();
  });
  document.addEventListener('click', event => {
    const button = event.target.closest('.help-button');
    if (button === anchor && pinned) dismiss();
    else if (button) show(button, true);
    else dismiss();
  });
  document.addEventListener('keydown', event => {
    if (event.key === 'Escape' && !bubble.hidden) {
      event.preventDefault();
      dismiss();
    }
  });
  document.addEventListener('scroll', position, true);
  window.addEventListener('resize', position);
}
