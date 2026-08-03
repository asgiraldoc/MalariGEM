function switchTab(id) {
  document.querySelectorAll('.tab-panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.getElementById('tab-' + id).classList.add('active');
  event.target.classList.add('active');
  if (id === 'browser') checkBrowserReady();
  if (id === 'meta') {
    if (!window.META_LOADED && typeof loadMetaSummary === 'function') {
      window.META_LOADED = true;
      loadMetaSummary();
    } else {
      // re-fit charts that were drawn while the panel was hidden
      ['meta-chart-country','meta-chart-pop','meta-chart-year','meta-chart-qc'].forEach(d => {
        const el = document.getElementById(d);
        if (el && el.data) setTimeout(() => Plotly.Plots.resize(el), 30);
      });
    }
  }
}

function toggleEp(header) {
  header.nextElementSibling.classList.toggle('open');
}

// Currently selected data source ("local" / "cloud") from the header toggle.
// Appended as ?source= to every query so the server knows where to run it.
function currentSource() {
  const el = document.getElementById('data-source');
  return el ? el.value : 'local';
}

function onSourceChange() {
  // Source is read live by currentSource() on each query, so nothing to do here.
  // (Local and cloud return identical Pf8 data; the choice only affects where
  // the bytes are read from.)
}

// Enable the LD window/step/r² inputs only when LD pruning is On. When Off they
// are disabled (greyed + excluded from form validation), so a stale/odd value
// can never silently block the download.
function toggleLd(prefix) {
  const sel = document.getElementById(prefix + '-ldprune');
  if (!sel) return;
  const on = sel.value === 'true';
  ['-ldwindow', '-ldstep', '-ldr2'].forEach(s => {
    const el = document.getElementById(prefix + s);
    if (el) { el.disabled = !on; el.style.opacity = on ? '1' : '0.5'; }
  });
}

document.addEventListener('DOMContentLoaded', function() {
  toggleLd('fasta');
  toggleLd('vcf');
});

async function doExtract(e, type) {
  e.preventDefault();
  const btn = document.getElementById('btn-' + type);
  const out = document.getElementById('out-' + type);
  const region = document.getElementById(type + '-region').value.trim();
  const country = document.getElementById(type + '-country').value;
  const population = document.getElementById(type + '-population').value;
  const year = document.getElementById(type + '-year').value;
  const geoRegion = document.getElementById(type + '-region-geo').value;
  const qc = document.getElementById(type + '-qc').value;
  const samples = document.getElementById(type + '-samples').value.trim();
  const snponly = document.getElementById(type + '-snponly').value;
  const biallelic = document.getElementById(type + '-biallelic').value;
  const minmaf = document.getElementById(type + '-minmaf').value || '0';
  const maxmissing = document.getElementById(type + '-maxmissing').value || '1';
  const ldprune = document.getElementById(type + '-ldprune').value;
  const ldwindow = document.getElementById(type + '-ldwindow').value || '100';
  const ldstep = document.getElementById(type + '-ldstep').value || '20';
  const ldr2 = document.getElementById(type + '-ldr2').value || '0.1';
  const genePartEl = document.getElementById(type + '-gene-part');
  const genePart = genePartEl ? genePartEl.value : 'genomic';

  btn.classList.add('loading');
  out.classList.remove('visible');

  try {
    const params = new URLSearchParams({
      input_region: region,
      sample_ids: samples,
      country: country,
      population: population,
      year: year,
      region: geoRegion,
      qc_only: qc,
      gene_part: genePart,
      snp_only: snponly,
      biallelic_only: biallelic,
      min_maf: minmaf,
      max_missing: maxmissing,
      ld_prune: ldprune,
      ld_window: ldwindow,
      ld_step: ldstep,
      ld_r2: ldr2,
      source: currentSource(),
    });
    const resp = await fetch('/api/v1/' + type + '?' + params);
    if (!resp.ok) {
      const err = await resp.json();
      throw new Error(err.detail || 'Server error');
    }
    const blob = await resp.blob();
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    const disp = resp.headers.get('content-disposition');
    let fname = 'Pf8_' + country + '_' + region + '.' + type;
    if (disp) {
      const m = /filename=([^;\n]*)/.exec(disp);
      if (m) fname = m[1].replace(/['"]/g, '');
    }
    a.download = fname;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
    out.textContent = '✓ Downloaded ' + fname + ' (' + (blob.size / 1024).toFixed(1) + ' KB)';
    out.classList.add('visible');
  } catch (err) {
    out.textContent = '✗ Error: ' + err.message;
    out.classList.add('visible');
  } finally {
    btn.classList.remove('loading');
  }
}

let searchTimeout;
async function searchGenes() {
  const q = document.getElementById('gene-q').value.trim();
  const box = document.getElementById('gene-results');
  clearTimeout(searchTimeout);
  if (q.length < 2) { box.classList.remove('open'); return; }
  searchTimeout = setTimeout(async () => {
    try {
      const resp = await fetch('/api/v1/genes/search?q=' + encodeURIComponent(q) + '&limit=15');
      const data = await resp.json();
      if (!data.results.length) {
        box.innerHTML = '<div class="sr-item" style="color:var(--ink-4)">No matches found</div>';
      } else {
        box.innerHTML = data.results.map(r =>
          '<div class="sr-item" onclick="selectGene(\'' + r.id + '\')">' +
          '<span class="sr-name">' + r.name + '</span>' +
          '<span class="sr-id">' + r.id + '</span></div>'
        ).join('');
      }
      box.classList.add('open');
    } catch(e) { box.classList.remove('open'); }
  }, 250);
}

async function selectGene(gid) {
  document.getElementById('gene-results').classList.remove('open');
  const detail = document.getElementById('gene-detail');
  try {
    const resp = await fetch('/api/v1/genes/' + encodeURIComponent(gid));
    const d = await resp.json();
    detail.textContent =
      'Gene:   ' + d.input + '\n' +
      'Contig: ' + d.chrom + '\n' +
      'Start:  ' + d.start.toLocaleString() + '\n' +
      'End:    ' + d.end.toLocaleString() + '\n' +
      'Length: ' + d.length_bp.toLocaleString() + ' bp\n' +
      'Region: ' + d.region_string;
    detail.style.display = 'block';
  } catch(e) {
    detail.textContent = 'Error: ' + e.message;
    detail.style.display = 'block';
  }
}

document.addEventListener('click', e => {
  if (!e.target.closest('.search-box'))
    document.getElementById('gene-results').classList.remove('open');
});

let _igvBrowser = null;

async function checkBrowserReady() {
  try {
    const r = await fetch('/api/v1/browser/status');
    const d = await r.json();
    const el = document.getElementById('br-notready');
    if (el) el.style.display = (d.fasta_ready && d.gff3_ready) ? 'none' : 'block';
  } catch(e) {}
}

function brToggleLdParams() {
  const sel = document.getElementById('br-ldprune');
  const box = document.getElementById('br-ld-params');
  if (box) box.style.display = (sel && sel.value === 'true') ? '' : 'none';
}

function brToggleControls() {
  const body = document.getElementById('br-ctrl-body');
  const btn  = document.getElementById('br-toggle-btn');
  const hidden = body.style.display === 'none';
  body.style.display = hidden ? '' : 'none';
  btn.textContent = hidden ? '▼ hide' : '▶ show';
}

async function prepareBrowser() {
  const btn    = document.getElementById('btn-browser');
  const st     = document.getElementById('br-status');
  const region   = document.getElementById('br-region').value.trim();
  const samples  = document.getElementById('br-samples').value.trim();
  const pop    = document.getElementById('br-pop').value;
  const qc     = document.getElementById('br-qc').value;
  const maf    = document.getElementById('br-maf').value;
  const miss   = document.getElementById('br-miss').value;
  const maxv   = document.getElementById('br-maxv').value;
  const ldp    = document.getElementById('br-ldprune').value;
  const ldwin  = document.getElementById('br-ldwin').value;
  const ldstep = document.getElementById('br-ldstep').value;
  const ldr2   = document.getElementById('br-ldr2').value;

  if (!region) {
    st.style.display = 'block';
    st.innerHTML = '<span style="color:var(--err)">Enter a region or gene name.</span>';
    return;
  }

  btn.classList.add('loading');
  st.style.display = 'block';
  st.innerHTML = '<span style="color:var(--ink-3)">⏳ Resolving region · running PLINK2 filter…</span>';

  const p = new URLSearchParams({
    region, sample_ids: samples, population: pop, qc_only: qc,
    min_maf: maf, max_missing: miss,
    max_variants: maxv, ld_prune: ldp,
    ld_window: ldwin, ld_step: ldstep, ld_r2: ldr2,
    source: currentSource(),
  });

  try {
    const r = await fetch('/api/v1/browser/prepare?' + p.toString(), {method: 'POST'});
    const d = await r.json();
    if (!r.ok) throw new Error(d.detail || 'Server error ' + r.status);

    const resolved = d.region_resolved || region;
    if (d.cached) {
      st.innerHTML = '✓ Loaded from cache — ' + resolved;
    } else {
      st.innerHTML = '✓ Done in ' + d.elapsed_s + 's — '
        + (d.n_variants_plink2 || 0).toLocaleString() + ' variants'
        + ' · ' + (d.n_samples || 0).toLocaleString() + ' samples'
        + ' <span style="color:var(--ink-3);font-size:.82em">(' + resolved + ')</span>';
    }

    await _openIgv(d.vcf_file, resolved);

    const toggleBtn = document.getElementById('br-toggle-btn');
    if (toggleBtn) toggleBtn.style.display = 'inline-block';
  } catch(e) {
    st.innerHTML = '<span style="color:var(--err)">❌ ' + e.message + '</span>';
  } finally {
    btn.classList.remove('loading');
  }
}

async function _openIgv(vcfFile, locus) {
  const wrap = document.getElementById('br-igv-wrap');
  const div  = document.getElementById('br-igv');
  if (_igvBrowser) {
    try { igv.removeBrowser(_igvBrowser); } catch(e) {}
    div.innerHTML = '';
    _igvBrowser = null;
  }
  wrap.style.display = 'block';
  _igvBrowser = await igv.createBrowser(div, {
    locus: locus,
    reference: {
      id:       'Pf3D7',
      name:     'P. falciparum 3D7 v3',
      fastaURL: '/api/v1/browser/tracks/Pf3D7_v3.fasta',
      indexURL: '/api/v1/browser/tracks/Pf3D7_v3.fasta.fai',
    },
    tracks: [
      {
        type:        'annotation',
        format:      'gff3',
        url:         '/api/v1/browser/tracks/Pf3D7_v3_genes.gff3.gz',
        indexURL:    '/api/v1/browser/tracks/Pf3D7_v3_genes.gff3.gz.tbi',
        name:        'Genes (VEuPathDB)',
        displayMode: 'EXPANDED',
        color:       '#b91c1c',
        height:      100,
      },
      {
        type:     'variant',
        format:   'vcf',
        url:      '/api/v1/browser/tracks/' + vcfFile,
        indexURL: '/api/v1/browser/tracks/' + vcfFile + '.tbi',
        name:     'PLINK2 Filtered Variants',
        color:    '#b91c1c',
        height:   900,
      },
    ],
  });
}



let WF_LIST = [];
let WF_CURRENT = null;
let WF_LAST_DOWNLOAD = null;
let WF_FILES = {};

function wfReadFile(input) {
  const id = input.id;
  const status = document.getElementById(id + '_status');
  if (!input.files || !input.files.length) { WF_FILES[id] = ''; if (status) status.textContent = ''; return; }
  const file = input.files[0];
  const reader = new FileReader();
  reader.onload = e => {
    WF_FILES[id] = e.target.result || '';
    const n = (WF_FILES[id].match(/[^\s,]+/g) || []).length;
    if (status) status.textContent = file.name + ' (' + n + ' tokens)';
  };
  reader.readAsText(file);
}

async function loadAnalysisWorkflows() {
  try {
    const resp = await fetch('/api/v1/analysis/workflows');
    const data = await resp.json();
    WF_LIST = data.workflows || [];
  } catch (e) { WF_LIST = []; }
  renderWorkflowCards();
  if (WF_LIST.length) selectWorkflow(WF_LIST[0].name);
}

function renderWorkflowCards() {
  const wrap = document.getElementById('wf-cards');
  if (!WF_LIST.length) { wrap.innerHTML = '<p style="color:var(--ink-4)">No workflows available yet.</p>'; return; }
  wrap.innerHTML = WF_LIST.map(w =>
    '<div class="wf-card" data-name="' + w.name + '"><h4>' + w.label + '</h4><p>' + (w.description || '') + '</p></div>'
  ).join('');
  wrap.querySelectorAll('.wf-card').forEach(c =>
    c.addEventListener('click', () => selectWorkflow(c.dataset.name)));
}

function selectWorkflow(name) {
  WF_CURRENT = name;
  const w = WF_LIST.find(x => x.name === name);
  if (!w) return;
  document.querySelectorAll('.wf-card').forEach(c => c.classList.toggle('active', c.dataset.name === name));
  document.getElementById('wf-title').textContent = w.label;
  const badge = document.getElementById('wf-badge');
  badge.className = 'badge ' + (w.badge || 'badge-blue');
  badge.textContent = w.chart_kind;
  badge.style.display = 'inline-block';
  document.getElementById('wf-desc').textContent = w.description || '';
  renderWorkflowForm();
}

function fieldHtml(f) {
  const id = 'wf_' + f.name;
  const def = (f.default !== undefined && f.default !== null) ? f.default : '';
  let inp;
  if (f.type === 'select') {
    const oc = f.option_colors || {};
    inp = '<select class="f" id="' + id + '">' +
      (f.options || []).map(o => {
        const c = oc[o];
        const style = c ? ' style="color:' + c + '"' : '';
        const dot = c ? '\u25CF ' : '';
        return '<option value="' + o + '"' + (o == def ? ' selected' : '') + style + '>' + dot + o + '</option>';
      }).join('') + '</select>';
  } else if (f.type === 'bool') {
    inp = '<select class="f" id="' + id + '">' +
      '<option value="true"' + (def ? ' selected' : '') + '>Yes</option>' +
      '<option value="false"' + (!def ? ' selected' : '') + '>No</option></select>';
  } else if (f.type === 'int' || f.type === 'float') {
    inp = '<input class="f mono" id="' + id + '" type="number" value="' + def + '"' +
      (f.min != null ? ' min="' + f.min + '"' : '') +
      (f.max != null ? ' max="' + f.max + '"' : '') +
      (f.step != null ? ' step="' + f.step + '"' : '') + '>';
  } else if (f.type === 'file') {
    inp = '<input class="f" id="' + id + '" type="file" accept=".csv,.tsv,.txt" onchange="wfReadFile(this)">' +
      '<div class="field-hint" id="' + id + '_status"></div>';
  } else {
    inp = '<input class="f mono" id="' + id + '" value="' + def + '">';
  }
  return '<div class="field-group"><label class="field-label">' + f.label + '</label>' +
    inp + (f.hint ? '<div class="field-hint">' + f.hint + '</div>' : '') + '</div>';
}

function renderWorkflowForm() {
  const w = WF_LIST.find(x => x.name === WF_CURRENT);
  const form = document.getElementById('wf-form');
  if (!w) { form.innerHTML = ''; return; }
  const groups = (w.schema && w.schema.groups) || [];
  form.innerHTML = groups.map(g =>
    '<div class="wf-section"><div class="wf-section-title">' + g.title + '</div>' +
    '<div class="wf-grid">' + (g.fields || []).map(fieldHtml).join('') + '</div></div>'
  ).join('');
  document.getElementById('btn-run-wf').style.display = 'flex';
}

function readField(id, f) {
  if (f.type === 'file') return WF_FILES[id] || '';
  const el = document.getElementById(id);
  if (!el) return f.default;
  if (f.type === 'bool') return el.value === 'true';
  if (f.type === 'int') return parseInt(el.value, 10);
  if (f.type === 'float') return parseFloat(el.value);
  return el.value;
}

function collectInputs(w) {
  const out = {};
  ((w.schema && w.schema.groups) || []).forEach(g =>
    (g.fields || []).forEach(f => out[f.name] = readField('wf_' + f.name, f)));
  return out;
}

function renderMeta(meta) {
  const div = document.getElementById('wf-chips');
  if (!meta) { div.innerHTML = ''; return; }
  div.innerHTML = Object.entries(meta).map(([k, v]) => {
    const val = Array.isArray(v) ? ('[' + v.length + ']') : v;
    return '<span class="wf-chip">' + k.replace(/_/g, ' ') + ': <b>' + val + '</b></span>';
  }).join('');
}

async function runWorkflow() {
  const w = WF_LIST.find(x => x.name === WF_CURRENT);
  if (!w) return;
  const btn = document.getElementById('btn-run-wf');
  const status = document.getElementById('wf-status');
  btn.classList.add('loading');
  status.classList.remove('visible');
  try {
    const resp = await fetch('/api/v1/analysis/run/' + w.name + '?source=' + currentSource(), {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify(collectInputs(w))
    });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.detail || 'Server error');
    document.getElementById('wf-empty').style.display = 'none';
    if (data.chart && data.chart.data) {
      Plotly.newPlot('wf-chart', data.chart.data, data.chart.layout || {},
        { responsive: true, displaylogo: false });
      document.getElementById('wf-result-badge').style.display = 'inline-block';
    }
    renderMeta(data.meta);
    renderResultTable(data.table_preview || []);
    WF_LAST_DOWNLOAD = (data.download && data.download.content_b64) ? data.download : null;
    document.getElementById('btn-dl-wf').style.display = WF_LAST_DOWNLOAD ? 'flex' : 'none';
    status.textContent = '\u2713 Completed';
    status.classList.add('visible');
  } catch (err) {
    status.textContent = '\u2717 Error: ' + err.message;
    status.classList.add('visible');
  } finally {
    btn.classList.remove('loading');
  }
}

function renderResultTable(rows) {
  const div = document.getElementById('wf-table');
  if (!rows.length) { div.innerHTML = ''; return; }
  const cols = Object.keys(rows[0]);
  let h = '<table class="ctry-table"><tr>' +
    cols.map(c => '<th style="text-align:left;font-weight:600">' + c + '</th>').join('') + '</tr>';
  rows.forEach(r => {
    h += '<tr>' + cols.map(c => '<td>' + (r[c] != null ? r[c] : '') + '</td>').join('') + '</tr>';
  });
  div.innerHTML = h + '</table>';
}

function downloadWorkflowResult() {
  if (!WF_LAST_DOWNLOAD) return;
  const bin = atob(WF_LAST_DOWNLOAD.content_b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  const blob = new Blob([bytes], { type: WF_LAST_DOWNLOAD.mime || 'application/octet-stream' });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = WF_LAST_DOWNLOAD.filename || 'result.csv';
  document.body.appendChild(a);
  a.click();
  a.remove();
  URL.revokeObjectURL(url);
}

document.addEventListener('DOMContentLoaded', loadAnalysisWorkflows);


const META_POP_COLORS = {SA:'#fca5a5','AF-W':'#f87171','AF-C':'#ef4444','AF-NE':'#dc2626','AF-E':'#b91c1c','AS-S-E':'#991b1b','AS-S-FE':'#7f1d1d','AS-SE-W':'#450a0a','AS-SE-E':'#e11d48','OC-NG':'#9f1239'};
const META_POP_ORDER = ['SA','AF-W','AF-C','AF-NE','AF-E','AS-S-E','AS-S-FE','AS-SE-W','AS-SE-E','OC-NG'];
const META_DEFAULT_COLS = ['Sample','Country','Admin level 1','Population','Year','Study','QC pass','Sample was in Pf7'];
let META_SUMMARY = null, META_OFFSET = 0, META_LIMIT = 50, META_TOTAL = 0;

function metaMultiVal(id) {
  const sel = document.getElementById(id);
  if (!sel) return 'ALL';
  const vals = Array.from(sel.selectedOptions).map(o => o.value).filter(v => v && v !== 'ALL');
  return vals.length ? vals.join(',') : 'ALL';
}

function metaSelectedCols() {
  const sel = document.getElementById('meta-f-cols');
  const vals = sel ? Array.from(sel.selectedOptions).map(o => o.value) : [];
  return vals.length ? vals : META_DEFAULT_COLS;
}

function metaQuery() {
  const p = new URLSearchParams();
  p.set('country', metaMultiVal('meta-f-country'));
  p.set('population', metaMultiVal('meta-f-pop'));
  p.set('year', metaMultiVal('meta-f-year'));
  p.set('qc_only', document.getElementById('meta-f-qc').value);
  return p;
}

async function loadMetaSummary() {
  try {
    const r = await fetch('/api/v1/metadata/summary');
    META_SUMMARY = await r.json();
  } catch (e) { return; }
  const s = META_SUMMARY;
  document.getElementById('meta-n-countries').textContent = (s.countries || []).length;
  document.getElementById('meta-n-pops').textContent = (s.populations || []).length;
  document.getElementById('meta-qc-badge').textContent = (s.qc_pass || 0).toLocaleString() + ' QC pass';

  document.getElementById('meta-f-country').innerHTML =
    (s.countries || []).map(c => '<option value="' + c.Country + '">' + c.Country + ' (' + c.count + ')</option>').join('');
  const popOrder = META_POP_ORDER.filter(p => (s.populations || []).some(x => x.Population === p));
  const popCnt = Object.fromEntries((s.populations || []).map(x => [x.Population, x.count]));
  document.getElementById('meta-f-pop').innerHTML =
    popOrder.map(p => '<option value="' + p + '">' + p + ' (' + (popCnt[p] || 0) + ')</option>').join('');
  document.getElementById('meta-f-year').innerHTML =
    (s.years || []).map(y => '<option value="' + y.year + '">' + y.year + ' (' + y.count + ')</option>').join('');
  document.getElementById('meta-f-cols').innerHTML =
    (s.metadata_fields || []).map(f => '<option value="' + f + '"' + (META_DEFAULT_COLS.includes(f) ? ' selected' : '') + '>' + f + '</option>').join('');

  renderCountryChart(s.countries || []);
  renderPopChart(s.populations || []);
  renderYearChart(s.years || []);
  renderQcChart(s.qc_pass || 0, s.qc_fail || 0);
  renderReleaseChart(s.pf7_overlap || {});
  metaLoadTable(0);
}

function renderCountryChart(countries) {
  const data = [...countries].sort((a, b) => a.count - b.count);
  const h = Math.max(420, data.length * 17 + 60);
  Plotly.newPlot('meta-chart-country', [{
    type: 'bar', orientation: 'h',
    x: data.map(c => c.count), y: data.map(c => c.Country),
    marker: { color: '#b91c1c' },
    hovertemplate: '%{y}: %{x:,} samples<extra></extra>'
  }], { margin: { l: 10, r: 24, t: 10, b: 44 }, template: 'simple_white',
        xaxis: { title: { text: 'Samples' }, automargin: true },
        yaxis: { automargin: true, ticksuffix: '  ' }, height: h },
     { responsive: true, displaylogo: false });
}

function renderPopChart(pops) {
  const present = META_POP_ORDER.filter(p => pops.some(x => x.Population === p));
  const extra = pops.map(x => x.Population).filter(p => !META_POP_ORDER.includes(p));
  const cats = present.concat(extra);
  const cnt = Object.fromEntries(pops.map(x => [x.Population, x.count]));
  Plotly.newPlot('meta-chart-pop', [{
    type: 'bar', x: cats, y: cats.map(c => cnt[c] || 0),
    marker: { color: cats.map(c => META_POP_COLORS[c] || '#fca5a5') },
    hovertemplate: '%{x}: %{y:,} samples<extra></extra>'
  }], { margin: { l: 60, r: 20, t: 10, b: 70 }, template: 'simple_white',
        yaxis: { title: { text: 'Samples' }, automargin: true }, height: 420 },
     { responsive: true, displaylogo: false });
}

function renderYearChart(years) {
  Plotly.newPlot('meta-chart-year', [{
    type: 'bar', x: years.map(y => y.year), y: years.map(y => y.count),
    marker: { color: '#b91c1c' },
    hovertemplate: 'Year %{x}: %{y:,} samples<extra></extra>'
  }], { margin: { l: 60, r: 20, t: 10, b: 45 }, template: 'simple_white',
        xaxis: { title: { text: 'Collection year' } },
        yaxis: { title: { text: 'Samples' }, automargin: true }, height: 420 },
     { responsive: true, displaylogo: false });
}

function renderQcChart(pass, fail) {
  Plotly.newPlot('meta-chart-qc', [{
    type: 'pie', hole: 0.55, labels: ['QC pass', 'QC fail'], values: [pass, fail],
    marker: { colors: ['#b91c1c', '#fca5a5'] }, textinfo: 'label+percent'
  }], { margin: { t: 10, b: 10, l: 10, r: 10 }, template: 'simple_white', height: 340, showlegend: false },
     { responsive: true, displaylogo: false });
}

function renderReleaseChart(overlap) {
  const badge = document.getElementById('meta-rel-badge');
  if (!overlap || overlap.in_pf7 == null) {
    if (badge) badge.textContent = 'n/a';
    Plotly.newPlot('meta-chart-release', [], { height: 340 }, { responsive: true });
    return;
  }
  if (badge) badge.textContent = (overlap.new_in_pf8 || 0).toLocaleString() + ' new';
  Plotly.newPlot('meta-chart-release', [{
    type: 'pie', hole: 0.55, labels: ['In Pf7', 'New in Pf8'],
    values: [overlap.in_pf7, overlap.new_in_pf8],
    marker: { colors: ['#b91c1c', '#7f1d1d'] }, textinfo: 'label+percent'
  }], { margin: { t: 10, b: 10, l: 10, r: 10 }, template: 'simple_white', height: 340, showlegend: false },
     { responsive: true, displaylogo: false });
}

async function metaLoadTable(offset) {
  META_OFFSET = Math.max(0, offset);
  const q = metaQuery();
  q.set('limit', META_LIMIT);
  q.set('offset', META_OFFSET);
  q.set('fields', metaSelectedCols().join(','));
  try {
    const r = await fetch('/api/v1/metadata?' + q.toString());
    const d = await r.json();
    META_TOTAL = d.total || 0;
    const rows = d.data || [];
    const div = document.getElementById('meta-table');
    if (!rows.length) {
      div.innerHTML = '<p style="color:var(--ink-4);font-size:.85rem">No samples match these filters.</p>';
    } else {
      const cols = Object.keys(rows[0]);
      let h = '<table class="ctry-table"><tr>' +
        cols.map(c => '<th style="text-align:left;font-weight:600">' + c + '</th>').join('') + '</tr>';
      rows.forEach(rw => {
        h += '<tr>' + cols.map(c => '<td>' + (rw[c] !== null && rw[c] !== undefined ? rw[c] : '') + '</td>').join('') + '</tr>';
      });
      div.innerHTML = h + '</table>';
    }
    document.getElementById('meta-explorer-count').textContent = META_TOTAL.toLocaleString() + ' samples';
    const from = META_TOTAL ? META_OFFSET + 1 : 0;
    const to = Math.min(META_OFFSET + META_LIMIT, META_TOTAL);
    document.getElementById('meta-page-info').textContent = from + '–' + to + ' of ' + META_TOTAL.toLocaleString();
  } catch (e) {
    document.getElementById('meta-table').innerHTML = '<p style="color:var(--accent)">Error: ' + e.message + '</p>';
  }
}

function metaPage(dir) {
  const next = META_OFFSET + dir * META_LIMIT;
  if (next < 0 || next >= META_TOTAL) return;
  metaLoadTable(next);
}

function metaTriggerDownload(url) {
  const a = document.createElement('a');
  a.href = url; a.download = 'Pf8_samples.csv';
  document.body.appendChild(a); a.click(); a.remove();
}

function metaDownloadTable() {
  const q = metaQuery();
  q.set('fields', metaSelectedCols().join(','));
  metaTriggerDownload('/api/v1/metadata/export?' + q.toString());
}

function metaDownloadIds() {
  const q = metaQuery();
  q.set('fields', 'Sample');
  metaTriggerDownload('/api/v1/metadata/export?' + q.toString());
}

async function metaCopyIds() {
  const q = metaQuery();
  q.set('fields', 'Sample');
  const st = document.getElementById('meta-export-status');
  const box = document.getElementById('meta-ids-box');
  st.textContent = 'Fetching IDs…';
  let ids = [];
  try {
    const r = await fetch('/api/v1/metadata/export?' + q.toString());
    const txt = await r.text();
    ids = txt.split(/\r?\n/).slice(1).map(s => s.trim()).filter(Boolean);
  } catch (e) {
    st.textContent = 'Fetch failed: ' + e.message;
    return;
  }
  const joined = ids.join(',');
  // Always show the IDs so the user can copy manually if programmatic copy is blocked.
  box.value = joined;
  box.style.display = 'block';

  let copied = false;
  // navigator.clipboard only exists in secure contexts (HTTPS / localhost).
  if (navigator.clipboard && navigator.clipboard.writeText) {
    try { await navigator.clipboard.writeText(joined); copied = true; } catch (e) { copied = false; }
  }
  if (!copied) {
    // Legacy fallback that works over plain HTTP.
    try { box.focus(); box.select(); copied = document.execCommand('copy'); } catch (e) { copied = false; }
  }
  st.textContent = (copied ? 'Copied ' : 'Select the box below + Ctrl/Cmd-C — ')
    + ids.length.toLocaleString() + ' IDs';
}
