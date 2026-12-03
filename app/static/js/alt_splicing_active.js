// Analysis Hub — "Your dataset's alternative splicing" dynamic panel (active_dataset-driven).
// Reuses ecdf()/baseLayout() from splicing_findings.js and the T/PLOT_CFG theme from instrument.js
// (this file is loaded after both in analysis_home.html).
'use strict';

const ALT_STATUS_MESSAGES = {
  no_active_dataset: 'No dataset is active yet.',
  not_precomputed: 'Not precomputed for this demo tissue yet.',
  no_gtf: 'This dataset was uploaded without a GTF/GFF — gene-level isoform grouping isn’t ' +
    'possible without it, so alternative-splicing patterns can’t be computed. Re-upload with a ' +
    'GTF to see this panel.',
  not_yet_computed: 'Still processing — this panel will populate once the upload pipeline finishes ' +
    '(refresh in a bit).',
};

async function loadAltSplicingActive() {
  const statusEl = document.getElementById('altSplicingStatus');
  let d;
  try {
    d = await (await fetch('/api/analysis/alt_splicing_active')).json();
  } catch (e) {
    statusEl.textContent = 'Failed to load.';
    return;
  }

  if (d.status !== 'ok') {
    statusEl.textContent = ALT_STATUS_MESSAGES[d.status] || d.status;
    return;
  }
  if (!d.n_pairs) {
    statusEl.textContent = 'No multi-isoform genes with a resolved canonical isoform were found in ' +
      'this dataset — nothing to compare yet.';
    return;
  }

  statusEl.textContent = `${d.n_pairs} canonical-anchored isoform pairs across ` +
    `${d.n_genes_multi_isoform_resolved} genes` +
    (d.source === 'demo' ? ` (demo: ${d.tissue})` : ' (your upload)') + '.';

  // ---- splice-size ECDF (same convention as the Tutorial reference plot) ----
  const e = ecdf(d.splice_fraction_values);
  const xmax = Math.max(...d.splice_fraction_values, 1);
  Plotly.newPlot('altSpliceSizePlot', [
    {x: e.x, y: e.y, mode: 'lines', name: `n=${d.splice_fraction_summary.n}`,
     line: {color: T.signal, width: 2, shape: 'hv'}},
  ], baseLayout({
    xaxis: {title: 'splice fraction (changed aa / protein length)', range: [0, xmax]},
    yaxis: {title: 'cumulative fraction', range: [0, 1]},
    shapes: [{type: 'line', x0: 0, x1: xmax, y0: .5, y1: .5, line: {color: T.dim, dash: 'dot', width: 1}}],
    showlegend: false,
  }), PLOT_CFG);
  document.getElementById('altSpliceSizeCap').innerHTML =
    `median=${d.splice_fraction_summary.median} mean=${d.splice_fraction_summary.mean} ` +
    `(${d.n_skipped_no_canonical} genes skipped: no resolved canonical; ` +
    `${d.n_skipped_missing_seq} isoforms skipped: sequence missing)`;

  // ---- microexon small-multiple (2 categories: micro vs non-micro) ----
  const cats = ['all_microexon', 'all_nonmicro'];
  const labels = cats.map(c => c.replace('_', ' '));
  const c = cats.map(k => d.microexon[k] || {n: 0});
  const domY = c.map(x => (x.frac_domain_changed || 0) * 100);
  const domErrPlus = c.map(x => x.frac_domain_changed_ci ? x.frac_domain_changed_ci[1] * 100 - (x.frac_domain_changed || 0) * 100 : 0);
  const domErrMinus = c.map(x => x.frac_domain_changed_ci ? (x.frac_domain_changed || 0) * 100 - x.frac_domain_changed_ci[0] * 100 : 0);

  Plotly.newPlot('altMicroexonPlot', [
    {x: labels, y: domY, type: 'bar', name: 'domain-changed %', marker: {color: T.trace},
     error_y: {type: 'data', symmetric: false, array: domErrPlus, arrayminus: domErrMinus, color: T.dim}},
  ], baseLayout({
    yaxis: {title: 'domain-changed %'},
    showlegend: false,
  }), PLOT_CFG);
  document.getElementById('altMicroexonCap').innerHTML =
    `microexon (1–9aa indel) pairs: n=${c[0].n} · non-microexon: n=${c[1].n}`;

  // ---- domain-direction (aligned vs decoupled), size-matched bins if enough pairs ----
  const dd = d.domain_direction;
  if (!dd) {
    document.getElementById('altDomainDirectionCap').textContent = 'no GTF — domain-direction unavailable';
    return;
  }
  if (dd.bins) {
    Plotly.newPlot('altDomainDirectionPlot', [
      {x: dd.bins.map(b => 'bin' + b.bin), y: dd.bins.map(b => b.aligned_rate), type: 'bar',
       name: 'aligned', marker: {color: T.signal}},
      {x: dd.bins.map(b => 'bin' + b.bin), y: dd.bins.map(b => b.decoupled_rate), type: 'bar',
       name: 'decoupled', marker: {color: T.dim}},
    ], baseLayout({
      yaxis: {title: 'severity_score&gt;0 rate', range: [0, 1]},
      barmode: 'group', legend: {orientation: 'h', y: -.2},
    }), PLOT_CFG);
    document.getElementById('altDomainDirectionCap').innerHTML =
      `aligned n=${dd.aligned_n} rate=${dd.aligned_rate} · decoupled n=${dd.decoupled_n} rate=${dd.decoupled_rate}`;
  } else if (dd.aligned_rate != null) {
    Plotly.newPlot('altDomainDirectionPlot', [
      {x: ['aligned', 'decoupled'], y: [dd.aligned_rate, dd.decoupled_rate], type: 'bar',
       marker: {color: [T.signal, T.dim]}},
    ], baseLayout({yaxis: {title: 'severity_score&gt;0 rate', range: [0, 1]}, showlegend: false}), PLOT_CFG);
    document.getElementById('altDomainDirectionCap').innerHTML =
      `aligned n=${dd.aligned_n} · decoupled n=${dd.decoupled_n} — ${dd.bins_note}`;
  } else {
    document.getElementById('altDomainDirectionCap').textContent =
      `aligned n=${dd.aligned_n} · decoupled n=${dd.decoupled_n} — ${dd.bins_note}`;
  }
}

if (document.getElementById('altSplicingBody')) loadAltSplicingActive();
