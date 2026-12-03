// Analysis Hub — 4개 alternative-splicing edit-size 발견 + GO stage-2 검증 시각화 (instrument.js 테마 공유).
'use strict';

function baseLayout(extra){
  return Object.assign({
    paper_bgcolor: 'transparent', plot_bgcolor: 'transparent',
    font: {family: MONO, color: T.txt, size: 11},
    margin: {l: 55, r: 20, t: 20, b: 45},
    xaxis: {gridcolor: T.grid, zerolinecolor: T.grid},
    yaxis: {gridcolor: T.grid, zerolinecolor: T.grid},
  }, extra || {});
}

async function loadDilution(){
  const d = await (await fetch('/api/splicing/dilution')).json();
  if(d.error){ document.getElementById('dilutionCap').textContent = d.error; return; }

  const synth = d.synthetic, real = d.real_slim;
  const curve = (fit, x0, x1) => {
    const xs = []; for(let i=0;i<=40;i++) xs.push(x0 * Math.pow(x1/x0, i/40));
    return {x: xs, y: xs.map(x => Math.exp(fit.a) * Math.pow(x, fit.b))};
  };
  const cSynth = curve(d.fit.synthetic, 0.005, 0.4);
  const cReal = curve(d.fit.real_slim, 0.005, 0.4);

  Plotly.newPlot('dilutionPlot', [
    {x: synth.map(r=>r.insert_frac), y: synth.map(r=>r.ratio), mode: 'markers', name: 'synthetic motif (515)',
     marker: {color: T.dim, size: 5, opacity: .55}, type: 'scatter'},
    {x: real.map(r=>r.insert_frac), y: real.map(r=>r.ratio), mode: 'markers', name: 'real SLiM (773)',
     marker: {color: T.signal, size: 5, opacity: .75}, type: 'scatter',
     text: real.map(r=>r.gene), hovertemplate: '%{text}<br>insert_frac=%{x:.3f}<br>ratio=%{y:.3f}<extra></extra>'},
    {x: cSynth.x, y: cSynth.y, mode: 'lines', name: 'synthetic fit', line: {color: T.dim, dash: 'dot', width: 1.5}},
    {x: cReal.x, y: cReal.y, mode: 'lines', name: 'real SLiM fit', line: {color: T.signal, width: 1.5}},
  ], baseLayout({
    xaxis: {title: 'insert_frac (edit size / full length)', type: 'log', gridcolor: T.grid},
    yaxis: {title: 'ratio = ‖pooled‖ / ‖editcore‖', type: 'log', gridcolor: T.grid},
    legend: {orientation: 'h', y: -.2},
  }), PLOT_CFG);
  document.getElementById('dilutionCap').innerHTML =
    `synthetic ratio≈exp(${d.fit.synthetic.a})·insert_frac^${d.fit.synthetic.b} (R²=${d.fit.synthetic.r2}) · ` +
    `real SLiM ratio≈exp(${d.fit.real_slim.a})·insert_frac^${d.fit.real_slim.b} (R²=${d.fit.real_slim.r2})`;
}

function ecdf(values){
  const sorted = values.slice().sort((a,b)=>a-b);
  const n = sorted.length;
  const y = sorted.map((_,i) => (i+1)/n);
  return {x: sorted, y};
}

async function loadSpliceSize(){
  const d = await (await fetch('/api/splicing/splice_size')).json();
  if(d.error){ document.getElementById('spliceSizeCap').textContent = d.error; return; }

  // ECDF — histogram overlap이 median 차이를 눈으로 확인하기 가장 어려운 포맷이라, 두 분포
  // 비교에 문헌에서 더 흔히 쓰는 누적분포(step line, y=0.5 교차점=median)로 교체.
  const eMuscle = ecdf(d.muscle);
  const eBrain = ecdf(d.brain);
  const mMuscle = d.summary.muscle.median, mBrain = d.summary.brain.median;

  Plotly.newPlot('spliceSizePlot', [
    {x: eMuscle.x, y: eMuscle.y, mode: 'lines', name: `muscle (n=${d.summary.muscle.n})`,
     line: {color: T.trace, width: 2, shape: 'hv'}},
    {x: eBrain.x, y: eBrain.y, mode: 'lines', name: `brain (n=${d.summary.brain.n})`,
     line: {color: T.signal, width: 2, shape: 'hv'}},
    // median 위치 표시 — y=0.5 교차점을 직접 마킹(히스토그램이었으면 안 보이던 것)
    {x: [mMuscle], y: [0.5], mode: 'markers', name: 'muscle median', showlegend: false,
     marker: {color: T.trace, size: 9, symbol: 'circle', line: {color: T.txtHi, width: 1}}},
    {x: [mBrain], y: [0.5], mode: 'markers', name: 'brain median', showlegend: false,
     marker: {color: T.signal, size: 9, symbol: 'circle', line: {color: T.txtHi, width: 1}}},
  ], baseLayout({
    xaxis: {title: 'splice fraction (changed aa / protein length)', range: [0, 3]},
    yaxis: {title: 'cumulative fraction', range: [0, 1]},
    shapes: [{type: 'line', x0: 0, x1: 3, y0: .5, y1: .5, line: {color: T.dim, dash: 'dot', width: 1}}],
    legend: {orientation: 'h', y: -.2},
  }), PLOT_CFG);
  document.getElementById('spliceSizeCap').innerHTML =
    `median muscle=${mMuscle.toFixed(3)} vs brain=${mBrain.toFixed(3)} ` +
    `(brain/muscle=${d.summary.brain_over_muscle_median.toFixed(2)}×, dotted line=median crossing at y=0.5) · ` +
    `MWU brain&gt;muscle p=${d.summary.mwu_brain_gt_muscle_p.toExponential(2)} (not significant)`;
}

async function loadMicroexon(){
  const d = await (await fetch('/api/splicing/microexon')).json();
  if(d.error){ document.getElementById('microexonCap').textContent = d.error; return; }

  // dual-y-axis grouped bar(안티패턴, 두 축이 뭘 비교하는지 헷갈림) 대신 지표별 small-multiple 2패널
  // + 계산 가능한 곳엔 전부 CI(에러바) — n=28 vs 9의 저검정력을 그림만 보고도 알 수 있게.
  const cats = ['all_microexon', 'all_nonmicro', 'isolated_microexon', 'isolated_nonmicro'];
  const labels = cats.map(c => c.replace('_', ' '));
  const c = cats.map(k => d.categories[k] || {});

  const spreadY = c.map(x => x.mean_spread);
  const spreadHasCI = c.map(x => Array.isArray(x.mean_spread_ci) && x.mean_spread_ci[0] != null);
  const spreadErrPlus = c.map((x,i) => spreadHasCI[i] ? x.mean_spread_ci[1] - x.mean_spread : 0);
  const spreadErrMinus = c.map((x,i) => spreadHasCI[i] ? x.mean_spread - x.mean_spread_ci[0] : 0);

  const domY = c.map(x => (x.frac_domain_changed || 0) * 100);
  const domErrPlus = c.map(x => (x.domain_changed_ci ? x.domain_changed_ci[1]*100 - (x.frac_domain_changed||0)*100 : 0));
  const domErrMinus = c.map(x => (x.domain_changed_ci ? (x.frac_domain_changed||0)*100 - x.domain_changed_ci[0]*100 : 0));

  Plotly.newPlot('microexonPlot', [
    {x: labels, y: spreadY, type: 'bar', name: 'mean ESM-2 spread (‖ΔZ‖)',
     marker: {color: T.signal}, xaxis: 'x', yaxis: 'y',
     error_y: {type: 'data', symmetric: false, array: spreadErrPlus, arrayminus: spreadErrMinus, color: T.dim},
     text: spreadHasCI.map(h => h ? '' : 'no CI (raw values not retained)'),
     textposition: 'outside', textfont: {size: 9, color: T.dim}},
    {x: labels, y: domY, type: 'bar', name: 'domain-changed %',
     marker: {color: T.trace}, xaxis: 'x2', yaxis: 'y2',
     error_y: {type: 'data', symmetric: false, array: domErrPlus, arrayminus: domErrMinus, color: T.dim}},
  ], baseLayout({
    grid: {rows: 1, columns: 2, pattern: 'independent'},
    xaxis: {title: 'mean spread', tickangle: -15},
    yaxis: {title: 'mean ESM-2 spread (‖ΔZ‖)'},
    xaxis2: {title: 'domain-changed %', tickangle: -15},
    yaxis2: {title: 'domain-changed %'},
    showlegend: false,
    margin: {l: 55, r: 20, t: 20, b: 75},
  }), PLOT_CFG);
  document.getElementById('microexonCap').innerHTML =
    `n_pairs=${d.n_pairs} (${d.n_novel_pairs} novel-involving) · isolated micro(n=${(d.categories.isolated_microexon||{}).n}) ` +
    `vs non(n=${(d.categories.isolated_nonmicro||{}).n}): density p=${d.isolated_density_micro_gt_p!=null?d.isolated_density_micro_gt_p.toFixed(3):'—'} ` +
    `(n.s.), domain p=${d.isolated_domain_micro_lt_p!=null?d.isolated_domain_micro_lt_p.toFixed(3):'—'} (n.s.) · ` +
    `left panel: isolated bars have no spread CI (only aggregate mean survives in the source file, not raw per-pair values) — ` +
    `right panel (domain%): Wilson CI computable for all 4 from n+count alone.`;
}

async function loadDomainDirection(){
  const d = await (await fetch('/api/splicing/domain_direction')).json();
  const tissues = ['muscle', 'brain'].filter(t => d[t] && !d[t].error);
  if(!tissues.length){ document.getElementById('domainDirectionCap').textContent = 'data unavailable'; return; }

  const traces = [];
  tissues.forEach((t, ti) => {
    const bins = d[t].bins;
    // bin별 gene-cluster bootstrap CI(aligned_rate_ci) — "brain은 모든 bin에서 살아남는다"는 주장을
    // 통합 size-matched CI 하나가 아니라 bin 단위로 직접 확인할 수 있게 에러바로 노출.
    const errPlus = bins.map(b => b.aligned_rate_ci ? b.aligned_rate_ci[1] - b.aligned_rate : 0);
    const errMinus = bins.map(b => b.aligned_rate_ci ? b.aligned_rate - b.aligned_rate_ci[0] : 0);
    traces.push({x: bins.map(b=>'bin'+b.bin), y: bins.map(b=>b.aligned_rate), type: 'bar',
      name: `${t} aligned`, marker: {color: ti===0?T.signal:T.trace}, xaxis: 'x'+(ti+1), yaxis: 'y'+(ti+1),
      error_y: {type: 'data', symmetric: false, array: errPlus, arrayminus: errMinus, color: T.dim, thickness: 1.3}});
    traces.push({x: bins.map(b=>'bin'+b.bin), y: bins.map(b=>b.decoupled_rate), type: 'bar',
      name: `${t} decoupled`, marker: {color: T.dim}, xaxis: 'x'+(ti+1), yaxis: 'y'+(ti+1)});
  });
  const layout = baseLayout({
    grid: {rows: 1, columns: tissues.length, pattern: 'independent'},
    barmode: 'group', legend: {orientation: 'h', y: -.2},
    yaxis: {title: 'aligned rate (severity_score&gt;0)', range: [0, 1]},
  });
  tissues.forEach((t, ti) => {
    layout['xaxis'+(ti===0?'':ti+1)] = {title: t, gridcolor: T.grid};
    if(ti>0) layout['yaxis'+(ti+1)] = {range: [0,1], gridcolor: T.grid};
  });
  Plotly.newPlot('domainDirectionPlot', traces, layout, PLOT_CFG);

  document.getElementById('domainDirectionCap').innerHTML = tissues.map(t => {
    const r = d[t];
    return `${t}: size-matched aligned rate=${r.size_matched_aligned_rate} ` +
      `[${r.size_matched_ci[0]},${r.size_matched_ci[1]}] (raw aligned=${r.raw_aligned_rate}, decoupled=${r.raw_decoupled_rate})`;
  }).join(' · ');
}

async function loadGoStage2(){
  const d = await (await fetch('/api/go/stage2_verify')).json();
  if(d.error || !d.terms.length){
    document.getElementById('goStage2Cap').textContent = d.error || 'no data yet';
    return;
  }
  // 낮은 AUPRC가 아래로, 높은 AUPRC가 위로 오도록 역순 배열(Plotly y축은 첫 항목이 하단부터 쌓임).
  const terms = d.terms.slice().reverse();
  const labels = terms.map(t => `${t.name} (${t.go})`);
  const auprc = terms.map(t => t.mlp_ensemble_auprc);
  const errPlus = terms.map(t => t.bootstrap_ci95[1] - t.mlp_ensemble_auprc);
  const errMinus = terms.map(t => t.mlp_ensemble_auprc - t.bootstrap_ci95[0]);
  const sizes = terms.map(t => 6 + 22 * Math.sqrt(t.n_pos_test / d3max(terms)));
  function d3max(arr){ return Math.max(...arr.map(t=>t.n_pos_test)); }

  Plotly.newPlot('goStage2Plot', [
    // null ceiling — 회색 tick, "이 회색 점을 넘어야 진짜 신호"
    {x: terms.map(t=>t.gene_perm_null_p97_5), y: labels, mode: 'markers', name: 'gene-perm null (p97.5)',
     marker: {color: T.dim, size: 9, symbol: 'line-ns-open', line: {width: 2, color: T.dim}},
     hovertemplate: 'null p97.5=%{x:.4f}<extra></extra>'},
    // 실제 AUPRC — 크기=n_pos, 색=validated/fail, 가로 에러바=gene-level bootstrap 95% CI
    {x: auprc, y: labels, mode: 'markers', name: 'MLP ensemble AUPRC',
     marker: {
       size: sizes,
       color: terms.map(t => t.validated ? T.ok : T.warn),
       line: {width: 1, color: T.txtHi},
     },
     error_x: {type: 'data', symmetric: false, array: errPlus, arrayminus: errMinus,
               color: T.dim, thickness: 1.2, width: 3},
     text: terms.map(t => `n_pos_test=${t.n_pos_test} (${t.n_pos_test_genes} genes) · base_rate=${t.base_rate_test.toFixed(4)} · stage-1 LR-CV=${t.lr_cv_auprc_stage1.toFixed(3)} · p=${t.gene_perm_p_value.toFixed(4)}`),
     hovertemplate: '%{y}<br>AUPRC=%{x:.4f}<br>%{text}<extra></extra>',
   },
  ], baseLayout({
    xaxis: {title: 'AUPRC (production 5-seed MLP ensemble, held-out muscle test set)', range: [0, 1]},
    yaxis: {automargin: true, tickfont: {size: 10}},
    height: Math.max(420, labels.length * 26 + 100),
    margin: {l: 230, r: 20, t: 10, b: 45},
    legend: {orientation: 'h', y: -.08},
    showlegend: true,
  }), PLOT_CFG);

  document.getElementById('goStage2Cap').innerHTML =
    `${d.n_validated}/${d.n_total} candidates VALIDATED so far (CI-lower &gt; gene-permutation-null p97.5) · ` +
    `dot size ∝ √(n_pos in held-out test set) · green=validated, red=fail`;
}

// 각 패널의 div 유무로 독립 판단 — dilution/spliceSize/microexon/domainDirection은 Tutorial
// §Alternative Splicing로 옮겨졌고(tutorial.js가 탭 활성화 시점에 호출), goStage2는 계속 Analysis
// Hub에 남아있어 하나의 공통 가드에 묶으면 안 된다.
if(document.getElementById('goStage2Plot')) loadGoStage2();
