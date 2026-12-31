/* BioLens frontend — upload, inspect, launch, monitor, explore, ask AI */
const state = {
  files: [],
  batchId: null,
  recommendation: null,
  runId: null,
  overview: null,
  pollTimer: null,
  activeResultTab: 0,
  workflows: {},
  models: [],
  historyFilter: '',
};

const $ = (id) => document.getElementById(id);
const esc = (s) => String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const fmtBytes = (n) => n > 1048576 ? (n/1048576).toFixed(2)+' MB' : n > 1024 ? (n/1024).toFixed(1)+' KB' : n+' B';

function toast(msg, ms=3600) {
  const el = $('toast'); el.textContent = msg; el.classList.remove('hidden');
  clearTimeout(el._t); el._t = setTimeout(() => el.classList.add('hidden'), ms);
}
async function api(url, opts) {
  const r = await fetch(url, opts);
  if (!r.ok) {
    let detail = await r.text();
    try { detail = JSON.parse(detail).detail || detail; } catch(_) {}
    throw new Error(typeof detail === 'string' ? detail : JSON.stringify(detail));
  }
  return r.json();
}
function setStep(n) {
  document.querySelectorAll('.step').forEach(el => {
    const s = Number(el.dataset.step);
    el.classList.toggle('active', s === n);
    el.classList.toggle('done', s < n);
  });
}
function showPanel(id) {
  ['panel-upload','panel-plan','panel-running','panel-results'].forEach(p => $(p).classList.add('hidden'));
  if (id) $(id).classList.remove('hidden');
}
function switchView(view) {
  document.querySelectorAll('.view').forEach(v => v.classList.toggle('active', v.id === 'view-' + view));
  document.querySelectorAll('.nav').forEach(n => n.classList.toggle('active', n.dataset.view === view));
  if (view === 'history') loadHistory();
  if (view === 'guide') renderGuide();
}

/* ---------- Health ---------- */
async function loadHealth() {
  try {
    const h = await api('/api/health');
    state.workflows = h.workflows || {};
    state.models = h.ollama?.models || [];
    const modelSel = $('llmModel');
    const current = modelSel.value;
    modelSel.innerHTML = '<option value="">Auto-detect (Qwen 4B preferred)</option>' +
      state.models.map(m => `<option value="${esc(m)}">${esc(m)}</option>`).join('');
    modelSel.value = state.models.includes(current) ? current : '';
    const o = $('chipOllama'), s = $('chipSnakemake'), r = $('chipR');
    o.textContent = h.ollama.available ? `◉ Qwen · ${(h.ollama.model||'').split(':')[0]}` : '○ Ollama offline';
    o.className = 'chip ' + (h.ollama.available ? 'ok' : 'off');
    s.textContent = h.tools.snakemake ? '◉ Snakemake' : '○ Snakemake missing';
    s.className = 'chip ' + (h.tools.snakemake ? 'ok' : 'off');
    r.textContent = h.tools.Rscript ? '◉ R available' : '○ R missing';
    r.className = 'chip ' + (h.tools.Rscript ? 'ok' : 'off');
    if (h.limits && h.limits.max_upload_bytes) {
      const gb = h.limits.max_upload_bytes / 1073741824;
      const label = gb >= 1 ? gb.toFixed(gb % 1 ? 1 : 0) + ' GB' : Math.round(h.limits.max_upload_bytes / 1048576) + ' MB';
      $('uploadHint').textContent = `Any format · gzip/zip auto-detected · up to ${label} per run`;
    }
    renderGuide();
  } catch (e) { toast('Backend health check failed: ' + e.message); }
}

/* ---------- Upload ---------- */
function addFiles(fileList) {
  for (const f of fileList) {
    if (!state.files.some(x => x.name === f.name && x.size === f.size)) state.files.push(f);
  }
  renderFiles();
}
function renderFiles() {
  const box = $('fileList');
  box.innerHTML = state.files.map((f, i) =>
    `<div class="file-row"><span class="fname">${esc(f.name)}</span>
     <span class="fsize">${fmtBytes(f.size)}</span>
     <button class="icon-btn" data-del="${i}" title="Remove">✕</button></div>`).join('');
  box.querySelectorAll('[data-del]').forEach(b => b.onclick = () => {
    state.files.splice(Number(b.dataset.del), 1); renderFiles();
  });
  $('btnInspect').disabled = !state.files.length;
  $('btnClearFiles').disabled = !state.files.length;
}
$('btnPick').onclick = () => $('fileInput').click();
$('fileInput').onchange = e => { addFiles(e.target.files); e.target.value = ''; };
$('dropzone').onclick = e => { if (e.target.tagName !== 'BUTTON') $('fileInput').click(); };
['dragenter','dragover'].forEach(ev => $('dropzone').addEventListener(ev, e => {
  e.preventDefault(); $('dropzone').classList.add('drag');
}));
['dragleave','drop'].forEach(ev => $('dropzone').addEventListener(ev, e => {
  e.preventDefault(); $('dropzone').classList.remove('drag');
}));
$('dropzone').addEventListener('drop', e => addFiles(e.dataTransfer.files));
$('btnClearFiles').onclick = () => { state.files = []; state.batchId = null; renderFiles(); };

$('btnInspect').onclick = async () => {
  const btn = $('btnInspect'); btn.disabled = true; btn.textContent = 'Inspecting files…';
  try {
    const fd = new FormData();
    state.files.forEach(f => fd.append('files', f));
    fd.append('consult_llm', $('consultLlm').checked ? 'true' : 'false');
    fd.append('llm_passes', $('llmPasses').value);
    fd.append('llm_model', $('llmModel').value);
    const res = await api('/api/inspect', { method:'POST', body: fd });
    state.batchId = res.batch_id;
    state.recommendation = res.recommendation;
    renderPlan(res.manifest, res.recommendation);
    showPanel('panel-plan'); setStep(2);
  } catch (e) { toast('Inspection failed: ' + e.message, 6000); }
  finally { btn.disabled = false; btn.textContent = 'Inspect & Recommend Workflow →'; }
};
$('btnBackUpload').onclick = () => { showPanel('panel-upload'); setStep(1); };

function renderPlan(manifest, rec) {
  const archiveNotes = manifest.archive_notes || [];
  $('detectedFiles').innerHTML =
    archiveNotes.map(n => `<div class="detected-card" style="grid-column:1/-1"><strong>Archive</strong>
       <div class="meta">${esc(n)}</div></div>`).join('') +
    manifest.files.map(f =>
    `<div class="detected-card"><strong>${esc(f.name)}</strong>
     <span class="tag ${esc(f.kind)}">${esc(f.kind)}</span>
     <div class="meta">${fmtBytes(f.size_bytes)}${f.n_records ? ' · '+f.n_records.toLocaleString()+' records' : ''}</div>
     ${(f.notes||[]).map(n => `<div class="meta">${esc(n)}</div>`).join('')}</div>`).join('');
  const badge = $('planBadge');
  badge.textContent = rec.source === 'deterministic_heuristic' ? 'Heuristic plan' : 'Qwen consensus (' + (rec.llm_passes||0) + ' passes)';
  badge.className = 'badge ' + (rec.llm_passes ? 'pass' : 'info');
  $('planBox').innerHTML =
    `<h3>Recommended: ${esc((state.workflows[rec.primary_workflow]||{}).name || rec.primary_workflow)}
     <span class="badge info">confidence ${rec.confidence ?? '—'}</span></h3>
     <p>${esc(rec.rationale)}</p>
     <p class="small muted" style="margin-top:6px">Applicable workflows detected: ${rec.workflows.map(w => esc(w)).join(', ')}</p>`;
  const sel = $('workflowSelect');
  sel.innerHTML = `<option value="auto">Auto (recommended: ${esc(rec.primary_workflow)})</option>` +
    Object.entries(state.workflows).map(([k,v]) => `<option value="${esc(k)}">${esc(v.name)} (${esc(k)})</option>`).join('');
  sel.value = 'auto';
  $('paramMinCount').value = rec.params?.min_count ?? 10;
  $('paramLfc').value = rec.params?.lfc_threshold ?? 1;
  const passes = Number(rec.llm_passes || 3);
  $('llmPasses').value = String(passes >= 5 ? 5 : passes <= 1 ? 1 : 3);
}

function llmOptions() {
  return {
    consult_llm: $('consultLlm').checked,
    llm_passes: Number($('llmPasses').value) || 3,
    llm_model: $('llmModel').value,
  };
}

$('btnLaunch').onclick = async () => {
  const btn = $('btnLaunch'); btn.disabled = true; btn.textContent = 'Launching…';
  try {
    const params = { min_count: Number($('paramMinCount').value)||0,
                     lfc_threshold: Number($('paramLfc').value)||0 };
    const g = $('paramGroups').value.trim();
    if (g) { try { params.groups = JSON.parse(g); } catch(_) { throw new Error('Group assignments must be valid JSON'); } }
    const res = await api('/api/runs', { method:'POST', headers:{'Content-Type':'application/json'},
      body: JSON.stringify({ batch_id: state.batchId, workflow: $('workflowSelect').value, params,
                             inspect_plan: state.recommendation, llm_options: llmOptions() }) });
    state.runId = res.run_id;
    showPanel('panel-running'); setStep(3);
    startPolling(res.run_id);
  } catch (e) { toast('Launch failed: ' + e.message, 6000); }
  finally { btn.disabled = false; btn.textContent = '▶ Launch Analysis Pipeline'; }
};

$('btnDemo').onclick = async () => {
  const btn = $('btnDemo'); btn.disabled = true;
  try {
    const kind = $('demoKind').value;
    const res = await api('/api/demo?kind=' + encodeURIComponent(kind), { method:'POST' });
    state.runId = res.run_id;
    state.recommendation = null;
    switchView('new'); showPanel('panel-running'); setStep(3);
    startPolling(res.run_id);
    toast('Demo dataset generated and pipeline launched');
  } catch (e) { toast('Demo failed: ' + e.message, 6000); }
  finally { btn.disabled = false; }
};

/* ---------- Polling & Monitor ---------- */
function startPolling(runId) {
  clearInterval(state.pollTimer);
  const fmtTime = (ts) => ts ? new Date(ts * 1000).toLocaleTimeString() : '';
  const tick = async () => {
    try {
      const st = await api(`/api/runs/${runId}/status`);
      $('progressBar').style.width = (st.progress || 5) + '%';
      $('runMessage').textContent = st.message || st.status;
      const hist = st.history || [];
      const analysisStages = [...new Set(hist.filter(h => h.stage?.startsWith('analysis:')).map(h => h.stage))];
      const configured = state.recommendation?.workflows || [];
      const nodes = ['ingest','plan',
        ...(analysisStages.length ? analysisStages : configured.map(w => 'analysis:' + w)),
        'interpret','report'];
      $('dagList').innerHTML = nodes.map(n => {
        const match = [...hist].reverse().find(h => h.stage === n || h.message?.includes(n.split(':')[0]));
        const stt = match ? match.status : (st.status === 'completed' ? 'done' : 'pending');
        return `<div class="dag-node ${stt === 'completed' ? 'done' : (stt === 'running' ? 'active' : '')}">
          <span class="st">${esc(stt)}</span><strong>${esc(n)}</strong></div>`;
      }).join('');
      $('stageTimeline').innerHTML = hist.map(h =>
        `<div class="timeline-row ${esc(h.status)}"><span class="dot"></span>
         <strong>${esc(h.stage)}</strong><span>${esc(h.message||'')}</span>
         <span class="ts">${fmtTime(h.ts)}</span></div>`).join('');
      if (st.status === 'completed' || st.status === 'failed') {
        clearInterval(state.pollTimer);
        const logs = await Promise.all(['snakemake.log', 'direct_run.log'].map(f =>
          fetch(`/api/runs/${runId}/files/${f}`).then(r => r.ok ? r.text() : '').catch(() => '')));
        $('logTail').textContent = logs.find(t => t.trim()) || 'No pipeline log available.';
        try {
          const engine = await api(`/api/runs/${runId}/files/engine.json`);
          $('engineBadge').textContent = engine.engine || 'local';
          $('engineBadge').className = 'badge ' + (engine.engine?.startsWith('snakemake') ? 'pass' : 'info');
        } catch(_) {}
        if (st.status === 'completed') {
          await loadOverview(runId);
          showPanel('panel-results'); setStep(4);
          loadHistory();
          toast('Analysis complete — comprehensive report ready');
        } else toast('Pipeline failed: ' + st.message, 8000);
      }
    } catch (e) { clearInterval(state.pollTimer); toast('Status polling error: ' + e.message); }
  };
  tick(); state.pollTimer = setInterval(tick, 1800);
}

async function loadOverview(runId) {
  state.overview = await api(`/api/runs/${runId}`);
  state.activeResultTab = 0;
  renderResults();
}

/* ---------- Results Dashboard ---------- */
function renderResults() {
  const ov = state.overview; if (!ov) return;
  const insight = ov.interpretation?.primary_insights || {};
  const results = (ov.results || []).filter(r => !r.error);
  const verdict = insight.quality_verdict || 'REVIEW';
  const primary = ov.plan?.primary_workflow || results[0]?.workflow;
  const container = $('panel-results');
  container.innerHTML = `
    <div class="card">
      <div class="card-head">
        <div><div class="eyebrow">COMPREHENSIVE REPORT · ${esc(ov.run_id)}</div>
             <h2>Analysis Results &amp; Insights</h2></div>
        <div class="downloads">
          <button class="btn btn-primary" id="dlPdf">⬇ Download PDF</button>
          <a class="btn btn-ghost" href="/api/runs/${esc(ov.run_id)}/files/report.html" target="_blank" rel="noopener">↗ Preview Report</a>
          <button class="btn btn-ghost" id="dlHtml">HTML</button>
          <button class="btn btn-ghost" id="dlZip">All files (ZIP)</button>
          <button class="btn btn-ghost" id="btnAsk">◈ Ask AI</button>
        </div>
      </div>
      <div class="kpis">
        <div class="kpi"><div class="label">QC Verdict</div><div class="value" style="color:${verdict==='PASS'?'#16a34a':verdict==='FAIL'?'#e11d48':'#d97706'}">${esc(verdict)}</div></div>
        <div class="kpi"><div class="label">Primary Workflow</div><div class="value" style="font-size:15px">${esc(primary)}</div></div>
        <div class="kpi"><div class="label">Workflows Run</div><div class="value">${results.length}</div></div>
        <div class="kpi"><div class="label">AI Model</div><div class="value" style="font-size:14px">${esc(ov.interpretation?.model || 'heuristic')}</div></div>
      </div>
      <div class="plan-box"><h3>Executive Summary</h3><p>${esc(insight.executive_summary || '')}</p></div>
      ${(insight.key_findings||[]).length ? `<h3 style="font-size:14px;color:#0f172a">Key Findings</h3>
        <ul class="clean">${insight.key_findings.map(f=>`<li>${esc(f)}</li>`).join('')}</ul>` : ''}
      ${insight.biological_interpretation ? `<h3 style="font-size:14px;color:#0f172a">Interpretation</h3>
        <p class="small">${esc(insight.biological_interpretation)}</p>` : ''}
    </div>
    <div class="card">
      <div class="card-head"><h2>Detailed Analytics</h2>
        <div class="tabs" id="resultTabs">
          ${results.map((r,i)=>`<button class="tab ${i===0?'active':''}" data-tab="${i}">${esc(r.title)}</button>`).join('')}
        </div></div>
      <div id="resultDetail"></div>
    </div>
    <div class="card" id="nextStepsCard"></div>
    <div class="card">
      <div class="card-head"><h2>Caveats &amp; Provenance</h2><span class="badge info">${esc(ov.engine?.engine||'local')}</span></div>
      <ul class="clean">${(insight.caveats_and_risks||[]).map(c=>`<li>${esc(c)}</li>`).join('')}</ul>
      <p class="small muted">Interpretation consensus: ${esc(insight.consensus||'n/a')} ·
         ${(ov.manifest?.files||[]).length} input files · SHA-256 checksums recorded in the report.</p>
    </div>`;
  $('dlPdf').onclick = () => window.location.href = `/api/runs/${ov.run_id}/download/pdf`;
  $('dlHtml').onclick = () => window.location.href = `/api/runs/${ov.run_id}/download/html`;
  $('dlZip').onclick = () => window.location.href = `/api/runs/${ov.run_id}/download/zip`;
  $('btnAsk').onclick = () => openChat();
  document.querySelectorAll('[data-tab]').forEach(b => b.onclick = () => {
    state.activeResultTab = Number(b.dataset.tab);
    document.querySelectorAll('[data-tab]').forEach(x => x.classList.toggle('active', x === b));
    renderResultDetail();
  });
  renderResultDetail();
  renderNextSteps(insight);
}

function renderResultDetail() {
  const r = (state.overview.results || []).filter(x => !x.error)[state.activeResultTab];
  if (!r) return;
  const rid = state.overview.run_id;
  let html = '';
  const wfInsight = state.overview.interpretation?.insights_by_workflow?.[r.workflow];
  if (wfInsight) {
    html += `<div class="plan-box"><h3>Workflow verdict: ${esc(wfInsight.quality_verdict || 'REVIEW')}
      <span class="badge info">${esc(wfInsight.consensus || 'deterministic')}</span></h3>
      <ul class="clean">${(wfInsight.key_findings || []).map(f => `<li>${esc(f)}</li>`).join('')}</ul></div>`;
  }
  if (r.runtime_seconds) html += `<p class="small muted">Completed in ${r.runtime_seconds}s · method: ${esc(r.metrics?.test_method || r.workflow)}</p>`;
  html += `<div class="kpis">${Object.entries(r.summary||{}).map(([k,v])=>
    `<div class="kpi"><div class="label">${esc(k)}</div><div class="value">${esc(v)}</div></div>`).join('')}</div>`;
  if ((r.quality_flags||[]).length) {
    html += `<h3 style="font-size:14px">Quality Control</h3><div class="table-scroll"><table>
      <thead><tr><th>Status</th><th>Check</th><th>Detail</th></tr></thead><tbody>
      ${r.quality_flags.map(f=>`<tr><td><span class="badge ${esc(f.severity)}">${esc(f.severity)}</span></td>
        <td><strong>${esc(f.check)}</strong></td><td style="white-space:normal">${esc(f.message)}</td></tr>`).join('')}
      </tbody></table></div>`;
  }
  if ((r.warnings||[]).length) html += `<div class="plan-box"><p>${r.warnings.map(esc).join('<br>')}</p></div>`;
  if ((r.figures||[]).length) {
    html += `<h3 style="font-size:14px">Figures</h3><div class="figures">${r.figures.map(f=>
      `<div class="figure-card" data-zoom="${rid}/files/${esc(f.path)}">
        <img src="/api/runs/${rid}/files/${esc(f.path)}" alt="${esc(f.title)}" loading="lazy">
        <h4>${esc(f.title)}</h4><p>${esc(f.caption||'')}</p></div>`).join('')}</div>`;
  }
  (r.tables||[]).forEach((t, ti) => {
    html += `<h3 style="font-size:14px;margin-top:18px">${esc(t.title)}
      <span class="small muted">(${t.n_total} rows)</span>
      <a class="btn btn-ghost btn-sm" style="float:right" href="/api/runs/${rid}/files/${esc(t.path)}" download>⬇ CSV</a></h3>
      <div class="table-scroll"><table><thead><tr>${t.columns.map(c=>`<th>${esc(c)}</th>`).join('')}</tr></thead>
      <tbody>${t.rows.map(row=>`<tr>${row.map(c=>`<td>${esc(c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>
      ${t.truncated ? `<p class="small muted">Showing first ${t.rows.length} of ${t.n_total} rows — download CSV for the full table.</p>` : ''}`;
  });
  $('resultDetail').innerHTML = html;
  document.querySelectorAll('[data-zoom]').forEach(el => el.onclick = () => {
    const d = document.createElement('div'); d.className = 'modal';
    d.innerHTML = `<img src="/api/runs/${el.dataset.zoom}">`;
    d.onclick = () => d.remove(); document.body.appendChild(d);
  });
}

function renderNextSteps(insight) {
  const el = $('nextStepsCard');
  el.innerHTML = `<div class="card-head"><h2>What To Do Next</h2>
    <span class="badge info">${(insight.recommended_next_steps||[]).length} prioritized recommendations</span></div>
    ${(insight.recommended_next_steps||[]).map(s=>`<div class="step-card ${esc(s.priority)}">
      <span class="badge ${s.priority==='high'?'fail':s.priority==='medium'?'warn':'info'}">${esc(s.priority)}</span>
      <strong style="margin-left:6px">${esc(s.action)}</strong>
      ${s.tool?`<code>${esc(s.tool)}</code>`:''}
      <div class="small muted" style="margin-top:5px">${esc(s.reason||'')}</div></div>`).join('')}`;
}

/* ---------- History ---------- */
async function loadHistory() {
  try {
    const h = await api('/api/runs');
    const q = (state.historyFilter || '').toLowerCase().trim();
    const filtered = q ? h.runs.filter(r =>
      [r.run_id, r.primary_workflow, r.status, r.message].some(v => String(v || '').toLowerCase().includes(q))
    ) : h.runs;
    $('recentRuns').innerHTML = h.runs.length ? h.runs.slice(0,10).map(r =>
      `<button class="run-item" data-run="${esc(r.run_id)}">
        <span class="rid">${esc(r.run_id)}</span>
        <span class="rmeta"><span>${esc(r.primary_workflow||'—')}</span>
        <span class="badge ${r.status==='completed'?'pass':r.status==='failed'?'fail':'info'}" style="padding:1px 6px">${esc(r.status)}</span></span>
      </button>`).join('') : '<div class="muted small">No runs yet.</div>';
    document.querySelectorAll('[data-run]').forEach(b => b.onclick = () => openRun(b.dataset.run));
    $('historyCard').innerHTML = filtered.length ? `<div class="table-scroll"><table>
      <thead><tr><th>Run ID</th><th>Status</th><th>Workflow</th><th>Files</th><th>Progress</th><th>Report</th></tr></thead>
      <tbody>${filtered.map(r=>`<tr><td><strong>${esc(r.run_id)}</strong></td>
        <td><span class="badge ${r.status==='completed'?'pass':r.status==='failed'?'fail':'info'}">${esc(r.status)}</span></td>
        <td>${esc(r.primary_workflow||'—')}</td><td>${r.n_files}</td><td>${r.progress||0}%</td>
        <td>${r.has_pdf?`<button class="btn btn-ghost btn-sm" data-open="${esc(r.run_id)}">Open</button>
          <a class="btn btn-primary btn-sm" href="/api/runs/${esc(r.run_id)}/download/pdf">PDF</a>`:'—'}</td></tr>`).join('')}
      </tbody></table></div>` : '<p class="muted">No matching runs. Upload files or click "Run Demo" to begin.</p>';
    document.querySelectorAll('[data-open]').forEach(b => b.onclick = () => openRun(b.dataset.open));
  } catch (e) { toast('Could not load history: ' + e.message); }
}
async function openRun(runId) {
  const st = await api(`/api/runs/${runId}/status`);
  state.runId = runId;
  switchView('new');
  if (st.status === 'completed') {
    await loadOverview(runId); showPanel('panel-results'); setStep(4);
  } else if (st.status === 'failed') {
    showPanel('panel-running'); setStep(3);
    $('runMessage').textContent = 'Failed: ' + st.message;
    $('progressBar').style.width = '100%';
  } else {
    showPanel('panel-running'); setStep(3); startPolling(runId);
  }
}

/* ---------- Guide ---------- */
function renderGuide() {
  $('guideGrid').innerHTML = Object.entries(state.workflows).map(([k,v]) =>
    `<div class="guide-card"><code>${esc(k)}</code><h3>${esc(v.name)}</h3>
     <p style="color:#0f172a">${esc(v.description)}</p>
     <p><strong>Input:</strong> ${esc(v.inputs)}</p></div>`).join('');
}

/* ---------- Chat ---------- */
function openChat() {
  $('chatDrawer').classList.remove('hidden');
  $('chatModel').textContent = state.overview?.interpretation?.model ? '· ' + state.overview.interpretation.model : '';
  $('chatInput').focus();
}
$('btnAsk').onclick = openChat;
$('btnCloseChat').onclick = () => $('chatDrawer').classList.add('hidden');
$('chatForm').onsubmit = async (e) => {
  e.preventDefault();
  const q = $('chatInput').value.trim(); if (!q || !state.runId) return;
  $('chatInput').value = '';
  const log = $('chatLog');
  log.insertAdjacentHTML('beforeend', `<div class="chat-msg user">${esc(q)}</div>`);
  log.insertAdjacentHTML('beforeend', '<div class="chat-msg bot">Thinking…</div>');
  log.scrollTop = log.scrollHeight;
  try {
    const ans = await api(`/api/runs/${state.runId}/ask`, {
      method:'POST', headers:{'Content-Type':'application/json'}, body: JSON.stringify({question:q})
    });
    const msgs = log.querySelectorAll('.chat-msg.bot');
    msgs[msgs.length-1].textContent = ans.answer;
  } catch (err) {
    const msgs = log.querySelectorAll('.chat-msg.bot');
    msgs[msgs.length-1].textContent = 'Error: ' + err.message;
  }
  log.scrollTop = log.scrollHeight;
};

/* ---------- Init ---------- */
document.querySelectorAll('.nav').forEach(b => b.onclick = () => {
  switchView(b.dataset.view); $('sidebar').classList.remove('open');
});
$('btnMenu').onclick = () => $('sidebar').classList.toggle('open');
$('historySearch').oninput = e => { state.historyFilter = e.target.value; loadHistory(); };
document.addEventListener('keydown', e => {
  if (e.key === 'Escape') {
    document.querySelectorAll('.modal').forEach(m => m.remove());
    $('chatDrawer').classList.add('hidden');
    $('sidebar').classList.remove('open');
  }
});
loadHealth(); loadHistory();
