'use strict';

document.addEventListener('DOMContentLoaded', () => {
    const $ = (id) => document.getElementById(id);
    // Address of the application: '' at the root of the server, '/rictusempra' (for example) behind a
    // reverse proxy that serves it under a path (set by the server from X-Forwarded-Prefix).
    const BASE = (document.body.dataset.base || '').replace(/\/+$/, '');
    const url = (path) => `${BASE}/${path}`;
    const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (c) => ({
        '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'
    })[c]);
    const fmt = (v, d = 2) => (v === null || v === undefined || Number.isNaN(v)) ? '–' : Number(v).toFixed(d);
    const signed = (v, d = 2) => (v === null || v === undefined) ? '–' : (v >= 0 ? '+' : '') + Number(v).toFixed(d);

    const PH_COLOR = '#E41A1C';
    const OTHER = '#9A9A9A';
    const PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#7F3C8D',
        '#F0E442', '#3969AC', '#E73F74', '#11A579', '#F2B701', '#80BA5A', '#A5AA99'];
    const CHARGE_COLORS = { '-3': '#08306B', '-2': '#2171B5', '-1': '#6BAED6', '0': '#5E5E5E',
        '1': '#FC9272', '2': '#EF3B2C', '3': '#99000D' };
    const chargeColor = (q) => CHARGE_COLORS[String(Math.max(-3, Math.min(3, q)))];

    const state = {
        caps: null,
        mode: 'single',
        batchFile: null,
        job: null,
        jobAction: null,
        resultJob: null,     // job whose results are shown
        k: 0,                // result index within the job (batch: molecule index)
        S: null,             // summary of the shown result
        batch: null,
        ph: 7.4,
        selected: -1,
        focus: -1,
        pollTimer: null,
        viewer: null,
        mol3d: {},
        pocket: null,
        tab: 'species',
        top: 'molecule',
    };

    // ------------------------------------------------------------------ theme
    const themeIconLight = $('theme-icon-light');
    const themeIconDark = $('theme-icon-dark');
    const isLight = () => document.body.classList.contains('light-mode');

    function storedTheme() {
        try { return localStorage.getItem('rictusempra-theme'); } catch (e) { return null; }
    }

    function applyTheme(light, persist) {
        document.body.classList.toggle('light-mode', light);
        themeIconDark.style.display = light ? 'none' : 'block';
        themeIconLight.style.display = light ? 'block' : 'none';
        $('logo-img').src = light ? document.body.dataset.logoLight : document.body.dataset.logoDark;
        if (persist) {
            try { localStorage.setItem('rictusempra-theme', light ? 'light' : 'dark'); } catch (e) { /* private mode */ }
        }
        if (state.S) {
            renderCharts();
            renderNetwork();
        }
        if (state.viewer) {
            state.viewer.setBackgroundColor(viewerBackground(), 1);
            if (viewerVisible()) state.viewer.render();
        }
    }

    const viewerVisible = () => $('viewer3d').offsetParent !== null;

    function viewerBackground() {
        return isLight() ? '#ffffff' : '#14161b';
    }

    const saved = storedTheme();
    applyTheme(saved ? saved === 'light'
        : window.matchMedia && window.matchMedia('(prefers-color-scheme: light)').matches, false);
    $('theme-toggle').addEventListener('click', () => applyTheme(!isLight(), true));

    // ------------------------------------------------------------------ documentation tab
    let docsLoaded = false;
    function showView(view) {
        const docs = view === 'documentation';
        $('nav-calculator').classList.toggle('active', !docs);
        $('nav-documentation').classList.toggle('active', docs);
        $('calculator-view').style.display = docs ? 'none' : 'block';
        $('documentation-view').style.display = docs ? 'block' : 'none';
        document.querySelector('.container').classList.toggle('expanded', docs || !!state.S || !!state.batch);
        if (docs && !docsLoaded) {
            fetch(url('documentation')).then((r) => {
                if (!r.ok) throw new Error('Documentation file not found on the server.');
                return r.text();
            }).then((md) => {
                $('doc-content').innerHTML = marked.parse(md);
                docsLoaded = true;
            }).catch((e) => {
                $('doc-content').innerHTML = `<div class="doc-loading">${esc(e.message)}</div>`;
            });
        }
        if (!docs && state.S) setTimeout(resizeCharts, 50);
    }
    $('nav-calculator').addEventListener('click', () => showView('calculator'));
    $('nav-documentation').addEventListener('click', () => showView('documentation'));

    // ------------------------------------------------------------------ capabilities
    fetch(url('api/capabilities')).then((r) => r.json()).then((caps) => {
        state.caps = caps;
        if (!caps.xtb) {
            $('use_xtb').checked = false;
            $('use_xtb').disabled = true;
            $('xtb-field').classList.add('disabled');
            $('xtb-desc').textContent = 'The xtb executable was not found on the server (set RICTUSEMPRA_XTB or put xtb on the PATH).';
        }
        if (!caps.gnn) {
            $('use_gnn').checked = false;
            $('use_gnn').disabled = true;
            $('gnn-field').classList.add('disabled');
        }
    }).catch(() => { /* the form still works */ });

    // ------------------------------------------------------------------ form
    function showError(msg) {
        const box = $('error-message');
        box.textContent = msg;
        box.style.display = msg ? 'block' : 'none';
    }

    document.querySelectorAll('input[name="mode"]').forEach((el) => el.addEventListener('change', () => {
        state.mode = document.querySelector('input[name="mode"]:checked').value;
        const batch = state.mode === 'batch';
        $('single-zone').style.display = batch ? 'none' : 'block';
        $('batch-zone').style.display = batch ? 'block' : 'none';
        $('protein-section').style.display = batch ? 'none' : 'block';
        $('calc-btn-text').textContent = batch ? 'Run batch' : 'Calculate';
        showError('');
    }));

    document.querySelectorAll('.chip[data-smiles]').forEach((b) => b.addEventListener('click', () => {
        $('smiles').value = b.dataset.smiles;
        $('mol-name').value = b.dataset.name;
    }));

    $('smiles').addEventListener('keydown', (e) => { if (e.key === 'Enter') submit(); });
    $('smiles').addEventListener('input', () => { $('mol-name').value = ''; });

    $('cid-btn').addEventListener('click', async () => {
        const cid = parseInt($('cid').value, 10);
        if (!cid) return showError('Enter a PubChem CID.');
        $('cid-btn').disabled = true;
        try {
            const r = await fetch(url(`api/pubchem/${cid}`));
            const d = await r.json();
            if (!r.ok) throw new Error(d.error);
            $('smiles').value = d.smiles;
            $('mol-name').value = d.name;
            showError('');
        } catch (e) {
            showError(e.message);
        }
        $('cid-btn').disabled = false;
    });

    $('mol-file').addEventListener('change', async () => {
        const f = $('mol-file').files[0];
        if (!f) return;
        const fd = new FormData();
        fd.append('file', f);
        try {
            const r = await fetch(url('api/parse_molecule'), { method: 'POST', body: fd });
            const d = await r.json();
            if (!r.ok) throw new Error(d.error);
            $('smiles').value = d.smiles;
            $('mol-name').value = d.name;
            showError('');
        } catch (e) {
            showError(e.message);
        }
    });

    $('use_protein').addEventListener('change', () => {
        $('protein-fields').style.display = $('use_protein').checked ? 'block' : 'none';
    });

    $('pdb-file').addEventListener('change', async () => {
        const f = $('pdb-file').files[0];
        const sel = $('ligand');
        sel.innerHTML = '<option value="">reading…</option>';
        if (!f) return;
        const fd = new FormData();
        fd.append('file', f);
        try {
            const r = await fetch(url('api/ligands'), { method: 'POST', body: fd });
            const d = await r.json();
            if (!r.ok) throw new Error(d.error);
            sel.innerHTML = d.ligands.length
                ? d.ligands.map((l) => `<option value="${esc(l)}">${esc(l)}</option>`).join('')
                : '<option value="">no HETATM ligand: use a pose file</option>';
            $('pdb-info').textContent = `${d.n_atoms} protein atoms, ${d.ligands.length} HETATM ligand(s).`;
        } catch (e) {
            sel.innerHTML = '<option value="">could not read the PDB</option>';
            showError(e.message);
        }
    });

    // batch drop zone
    const dropZone = $('drop-zone');
    const BATCH_RE = /\.(sdf|sd|smi|txt|csv)$/i;
    function setBatchFile(file) {
        if (!file) return;
        if (!BATCH_RE.test(file.name)) {
            $('batch-file-name').textContent = 'Unsupported file: use .sdf, .smi, .txt or .csv';
            state.batchFile = null;
        } else {
            state.batchFile = file;
            $('batch-file-name').textContent = file.name;
            showError('');
        }
    }
    ['dragenter', 'dragover', 'dragleave', 'drop'].forEach((ev) => dropZone.addEventListener(ev, (e) => {
        e.preventDefault();
        e.stopPropagation();
    }));
    ['dragenter', 'dragover'].forEach((ev) => dropZone.addEventListener(ev, () => dropZone.classList.add('dragover')));
    ['dragleave', 'drop'].forEach((ev) => dropZone.addEventListener(ev, () => dropZone.classList.remove('dragover')));
    dropZone.addEventListener('drop', (e) => setBatchFile(e.dataTransfer.files[0]));
    dropZone.addEventListener('click', () => $('batch-file').click());
    dropZone.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') $('batch-file').click(); });
    $('batch-file').addEventListener('change', () => setBatchFile($('batch-file').files[0]));

    // ------------------------------------------------------------------ jobs
    const running = () => !!state.pollTimer;

    function collectOptions(fd) {
        fd.append('use_gnn', $('use_gnn').checked);
        fd.append('use_xtb', $('use_xtb').checked);
        fd.append('xtb_conformers', $('xtb_conformers').value);
        fd.append('max_tautomers', $('max_tautomers').value);
        fd.append('max_sites', $('max_sites').value);
        fd.append('keto_enol', $('keto_enol').checked);
        fd.append('use_propka', $('use_propka').checked);
        fd.append('env_ph', $('env_ph').value);
    }

    async function submit() {
        if (running()) return;
        showError('');
        const fd = new FormData();
        fd.append('action', state.mode);
        collectOptions(fd);
        if (state.mode === 'batch') {
            if (state.batchFile) fd.append('batch_file', state.batchFile);
            else fd.append('batch_text', $('batch-text').value);
        } else {
            fd.append('smiles', $('smiles').value.trim());
            fd.append('name', $('mol-name').value.trim());
            const prot = $('use_protein').checked;
            fd.append('use_protein', prot);
            if (prot) {
                if ($('pdb-file').files[0]) fd.append('pdb_file', $('pdb-file').files[0]);
                if ($('pose-file').files[0]) fd.append('pose_file', $('pose-file').files[0]);
                fd.append('ligand', $('ligand').value);
            }
        }
        $('calc-btn').disabled = true;
        $('calc-btn').classList.add('loading');
        try {
            const r = await fetch(url('api/jobs'), { method: 'POST', body: fd });
            const d = await r.json();
            if (!r.ok) throw new Error(d.error || 'The job could not be started.');
            state.job = d.job;
            state.jobAction = state.mode;
            $('job-panel').style.display = 'block';
            $('progress-bar').style.width = '0%';
            $('progress-text').textContent = state.mode === 'batch' ? 'Running the batch…' : 'Calculating…';
            $('log-box').textContent = '';
            state.pollTimer = setTimeout(poll, 300);
            history.replaceState(null, '', `?job=${d.job}`);
        } catch (e) {
            showError(e.message);
            $('calc-btn').disabled = false;
            $('calc-btn').classList.remove('loading');
        }
    }
    $('calc-btn').addEventListener('click', submit);

    async function poll() {
        let d;
        try {
            const r = await fetch(url(`api/jobs/${state.job}`));
            d = await r.json();
        } catch (e) {
            state.pollTimer = setTimeout(poll, 2000);
            return;
        }
        $('progress-bar').style.width = `${Math.round(100 * d.progress)}%`;
        if (d.message) $('progress-text').textContent = d.message + '…';
        const logBox = $('log-box');
        const atBottom = logBox.scrollTop + logBox.clientHeight >= logBox.scrollHeight - 20;
        logBox.textContent = d.log;
        if (atBottom) logBox.scrollTop = logBox.scrollHeight;
        if (d.state === 'running') {
            state.pollTimer = setTimeout(poll, 700);
            return;
        }
        state.pollTimer = null;
        $('calc-btn').disabled = false;
        $('calc-btn').classList.remove('loading');
        if (d.state === 'done') {
            $('progress-text').textContent = 'Done.';
            setTimeout(() => { if (!running()) $('job-panel').style.display = 'none'; }, 1200);
            showJob(state.job, d);
        } else if (d.state === 'cancelled') {
            $('progress-text').textContent = 'Cancelled.';
        } else {
            $('progress-text').textContent = 'Failed.';
            logBox.parentElement.open = true;
            showError(d.error || 'The calculation failed; see the log.');
        }
    }

    $('cancel-btn').addEventListener('click', async () => {
        if (!state.job || !running()) return;
        await fetch(url(`api/jobs/${state.job}/cancel`), { method: 'POST' });
    });

    function showJob(jobId, d) {
        state.resultJob = jobId;
        if (d.options && d.options.env_ph !== undefined && d.action === 'single' && d.summary && d.summary.in_protein) {
            state.ph = d.options.env_ph;
        }
        $('results').style.display = 'block';
        document.querySelector('.container').classList.add('expanded');
        if (d.action === 'batch') {
            state.batch = d.batch;
            $('batch-tabbar').style.display = 'flex';
            const first = d.batch.items.findIndex((it) => it.ok);
            renderBatch();
            switchTop('batch');
            if (first >= 0) loadResult(first, false);
        } else {
            state.batch = null;
            $('batch-tabbar').style.display = 'none';
            switchTop('molecule');
            showResult(0, d.summary);
        }
        $('results').scrollIntoView({ behavior: 'smooth', block: 'start' });
    }

    async function loadResult(k, show = true) {
        const r = await fetch(url(`api/jobs/${state.resultJob}/results/${k}`));
        if (!r.ok) return;
        showResult(k, await r.json());
        if (show) switchTop('molecule');
        renderBatchValues();
    }

    function switchTop(name) {
        state.top = name;
        document.querySelectorAll('#batch-tabbar .tab-btn').forEach((b) => b.classList.toggle('active', b.dataset.top === name));
        $('batch-pane').style.display = name === 'batch' ? 'block' : 'none';
        $('molecule-pane').style.display = name === 'molecule' ? 'block' : 'none';
        if (name === 'molecule') setTimeout(() => { resizeCharts(); applyPhToVisible(); }, 30);
    }
    document.querySelectorAll('#batch-tabbar .tab-btn').forEach((b) => b.addEventListener('click', () => switchTop(b.dataset.top)));

    // ------------------------------------------------------------------ pH helpers
    function phPos(ph) {
        const g = state.S.ph;
        const step = g[1] - g[0];
        const x = (ph - g[0]) / step;
        const i = Math.max(0, Math.min(g.length - 2, Math.floor(x)));
        return [i, Math.max(0, Math.min(1, x - i))];
    }
    function at(arr, ph = state.ph) {
        if (!arr) return null;
        const [i, f] = phPos(ph);
        return arr[i] * (1 - f) + arr[i + 1] * f;
    }
    function majorNode(ph = state.ph) {
        let best = -1, bv = -1;
        for (const n of state.S.nodes) {
            const v = at(n.pop, ph);
            if (v > bv) { bv = v; best = n.idx; }
        }
        return best;
    }
    const nodeById = (i) => state.S.nodes.find((n) => n.idx === i);
    const currentNode = () => (state.selected >= 0 ? state.selected : majorNode());

    // ------------------------------------------------------------------ results
    function showResult(k, S) {
        state.k = k;
        state.S = S;
        state.selected = -1;
        state.focus = -1;
        state.mol3d = {};
        state.pocket = null;
        $('ph-range').value = state.ph;
        $('ph-value').value = state.ph.toFixed(2);
        renderCharts();
        renderNetwork();
        renderTable();
        renderSitesTable();
        renderTautomerTable();
        renderProtein();
        renderNotes();
        updatePh(true);
    }

    function setPh(ph, source) {
        ph = Math.round(Math.max(0, Math.min(14, ph)) * 100) / 100;
        if (Math.abs(ph - state.ph) < 1e-9) return;
        state.ph = ph;
        if (source !== 'range') $('ph-range').value = ph;
        if (source !== 'value') $('ph-value').value = ph.toFixed(2);
        schedulePh();
    }

    let phFrame = null;
    function schedulePh() {
        if (phFrame) return;
        phFrame = requestAnimationFrame(() => {
            phFrame = null;
            updatePh(false);
        });
    }

    $('ph-range').addEventListener('input', () => setPh(parseFloat($('ph-range').value), 'range'));
    $('ph-value').addEventListener('change', () => {
        const v = parseFloat($('ph-value').value);
        if (!Number.isNaN(v)) setPh(v, 'value');
    });
    document.querySelectorAll('.chip[data-ph]').forEach((b) => b.addEventListener('click', () => setPh(parseFloat(b.dataset.ph))));

    function updatePh(force) {
        renderBatchValues();
        if (!state.S) return;
        const focus = currentNode();
        if (focus !== state.focus || force) {
            const changed = focus !== state.focus;
            state.focus = focus;
            if (changed && !force && $('spec-mode').value === 'bands') renderSpecies();
        }
        updateSummary();
        applyPhToVisible();
        updateNetwork();
        updateTableValues();
        updateTautomerTable();
        updateResidueCharges();
        updateDownloads();
        schedule3d();
    }

    // ------------------------------------------------------------------ summary card
    let svgTimer = null;
    function updateSummary() {
        const S = state.S;
        const node = currentNode();
        const n = nodeById(node);
        const isMajor = node === majorNode();
        $('sum-title').textContent = S.name;
        $('sum-env').textContent = `${S.in_protein ? 'in the protein binding site' : 'in water'} · ${S.methods.join(' + ')}`;
        $('sum-major').innerHTML = `<b>${esc(n.label)}</b><span class="badge">${isMajor ? '★ major' : 'selected'}</span>` +
            ` · charge ${signed(n.charge, 0)}<br><span class="mono">${esc(n.smiles)}</span>`;
        $('clear-sel').style.display = state.selected >= 0 ? 'inline-block' : 'none';
        $('m-pop').textContent = `${(100 * at(n.pop)).toFixed(1)}%`;
        $('m-pop-sub').textContent = `90%: ${(100 * at(n.lo)).toFixed(1)}–${(100 * at(n.hi)).toFixed(1)}%`;
        $('m-z').textContent = signed(at(S.mean_charge));
        $('m-pi').textContent = S.pI === null ? '—' : fmt(S.pI);
        $('m-logd').textContent = fmt(at(S.logd));
        $('m-logd-sub').textContent = `logP ${fmt(S.logp)}`;
        $('sum-macro').innerHTML = S.macro.length ? S.macro.map((m, j) => {
            const u = m.unc !== null ? ` ± ${fmt(m.unc)}` : '';
            const w = m.water !== null && S.in_protein
                ? ` <span class="muted">(water ${fmt(m.water)}, Δ ${signed(m.pka - m.water)})</span>` : '';
            return `pKa${j + 1} = <b>${fmt(m.pka)}</b>${u}${w}`;
        }).join('<br>') : 'no transitions';
        const st = S.stats;
        $('sum-info').textContent = `${st.n_nodes} microstates · ${st.n_tautomers} tautomer(s) · ${st.n_sites} sites · ` +
            `cycle inconsistency ${fmt(st.residual_rms)} log`;
        clearTimeout(svgTimer);
        const key = `${state.resultJob}/${state.k}/${node}/${state.ph.toFixed(1)}`;
        if ($('sum-mol').dataset.key !== key) {
            svgTimer = setTimeout(() => {
                $('sum-mol').dataset.key = key;
                $('sum-mol').innerHTML = `<img alt="${esc(n.label)}" src="${resultUrl(`svg/${node}?ph=${state.ph.toFixed(1)}&w=420&h=300`)}">`;
            }, $('sum-mol').dataset.key ? 120 : 0);
        }
    }
    $('clear-sel').addEventListener('click', () => select(-1));

    function select(i) {
        state.selected = i;
        state.focus = currentNode();
        renderSpecies();
        updatePh(false);
    }

    const resultUrl = (path) => url(`api/jobs/${state.resultJob}/results/${state.k}/${path}`);

    // ------------------------------------------------------------------ charts
    const css = (name) => getComputedStyle(document.body).getPropertyValue(name).trim();
    const svgButton = {
        name: 'Download SVG',
        icon: Plotly.Icons.disk,
        click: (gd) => Plotly.downloadImage(gd, { format: 'svg', filename: `${state.S ? state.S.name : 'chart'}_${gd.id.replace('chart-', '')}` }),
    };
    const PLOT_CONFIG = {
        displaylogo: false, responsive: true, displayModeBar: 'hover',
        modeBarButtonsToRemove: ['lasso2d', 'select2d', 'autoScale2d', 'toggleSpikelines', 'zoomIn2d',
            'zoomOut2d', 'pan2d', 'zoom2d', 'hoverClosestCartesian', 'hoverCompareCartesian', 'resetScale2d'],
        modeBarButtonsToAdd: [svgButton],
        toImageButtonOptions: { format: 'png', scale: 3 },
    };

    function axis(title, extra = {}) {
        return Object.assign({
            title: { text: title, standoff: 8 },
            gridcolor: css('--chart-grid'),
            linecolor: css('--chart-axis'),
            zerolinecolor: css('--chart-axis'),
            tickcolor: css('--chart-axis'),
            ticks: 'outside',
            ticklen: 4,
            automargin: true,
            fixedrange: true,
        }, extra);
    }

    function layout(yTitle, extra = {}) {
        const l = {
            paper_bgcolor: 'rgba(0,0,0,0)',
            plot_bgcolor: 'rgba(0,0,0,0)',
            font: { family: 'Inter, system-ui, sans-serif', size: 12, color: css('--chart-text') },
            margin: { l: 60, r: 18, t: 40, b: 46 },
            xaxis: axis('pH', Object.assign({ range: [0, 14], dtick: 1 }, extra.xaxis || {})),
            yaxis: axis(yTitle, extra.yaxis || {}),
            hoverlabel: { font: { family: 'Inter, system-ui, sans-serif' } },
            showlegend: true,
            legend: { orientation: 'h', x: 0, y: 1.02, yanchor: 'bottom', bgcolor: 'rgba(0,0,0,0)', font: { size: 11 } },
            dragmode: false,
        };
        const rest = Object.assign({}, extra);
        delete rest.xaxis;
        delete rest.yaxis;
        return Object.assign(l, rest);
    }

    function rgba(hex, a) {
        const h = hex.replace('#', '');
        const v = parseInt(h, 16);
        return `rgba(${(v >> 16) & 255},${(v >> 8) & 255},${v & 255},${a})`;
    }

    // Static decorations of each chart (pKa / pI lines) + the pH cursor, kept apart so moving
    // the cursor only re-lays out the shapes.
    const decor = {};
    function phDecor(id) {
        const base = decor[id] || { shapes: [], annotations: [] };
        const ph = state.ph;
        return {
            shapes: base.shapes.concat([{ type: 'line', xref: 'x', yref: 'paper', x0: ph, x1: ph, y0: 0, y1: 1,
                line: { color: PH_COLOR, width: 2, dash: 'dash' } }]),
            annotations: base.annotations.concat([{ xref: 'x', yref: 'paper', x: ph, y: 1, yanchor: 'bottom',
                text: `pH ${ph.toFixed(2)}`, showarrow: false, font: { color: PH_COLOR, size: 11 },
                xanchor: ph > 12 ? 'right' : (ph < 2 ? 'left' : 'center'),
                bgcolor: isLight() ? 'rgba(255,255,255,0.85)' : 'rgba(20,22,27,0.85)' }]),
        };
    }

    function vlineDecor(x, color, label, ypos, dash = 'dot') {
        return {
            shape: { type: 'line', xref: 'x', yref: 'paper', x0: x, x1: x, y0: 0, y1: 1, line: { color, width: 1.2, dash } },
            ann: label ? { xref: 'x', yref: 'paper', x, y: ypos, text: label, showarrow: false, xanchor: 'left', xshift: 3,
                font: { size: 10, color } } : null,
        };
    }

    const plotted = new Set();
    // Charts are drawn while the page widens (or in hidden tabs): follow their box size.
    const resizer = new ResizeObserver((entries) => {
        for (const e of entries) {
            if (e.target.offsetParent !== null && e.contentRect.width > 0) Plotly.Plots.resize(e.target);
        }
    });
    function plot(id, traces, lay) {
        Object.assign(lay, phDecor(id));
        Plotly.react(id, traces, lay, PLOT_CONFIG);
        if (!plotted.has(id)) resizer.observe($(id));
        plotted.add(id);
        attachPhDrag(id);
    }

    function resizeCharts() {
        for (const id of plotted) {
            const el = $(id);
            if (el && el.offsetParent !== null) Plotly.Plots.resize(el);
        }
    }

    function applyPhToVisible() {
        for (const id of plotted) {
            const el = $(id);
            if (el && el.offsetParent !== null) Plotly.relayout(el, phDecor(id));
        }
    }

    // Click or drag anywhere on a chart's plotting area moves the pH cursor (like the
    // draggable line of the desktop version).
    function attachPhDrag(id) {
        const el = $(id);
        if (el._phBound) return;
        el._phBound = true;
        let dragging = false;
        const toPh = (ev, strict) => {
            const fl = el._fullLayout;
            if (!fl || !fl.xaxis) return null;
            const xa = fl.xaxis, ya = fl.yaxis;
            const r = el.getBoundingClientRect();
            const px = ev.clientX - r.left - xa._offset;
            const py = ev.clientY - r.top - ya._offset;
            if (strict && (px < 0 || px > xa._length || py < 0 || py > ya._length)) return null;
            return xa.p2l(Math.max(0, Math.min(xa._length, px)));
        };
        el.addEventListener('pointerdown', (ev) => {
            if (ev.button !== 0 || ev.target.closest('.modebar') || ev.target.closest('.legend')) return;
            const x = toPh(ev, true);
            if (x === null) return;
            dragging = true;
            setPh(x);
        });
        window.addEventListener('pointermove', (ev) => {
            if (!dragging) return;
            const x = toPh(ev, false);
            if (x !== null) setPh(x);
        });
        window.addEventListener('pointerup', () => { dragging = false; });
        if (id === 'chart-species') {
            el.on('plotly_click', (ev) => {
                const pt = ev.points && ev.points[0];
                if (pt && pt.data.meta !== undefined && pt.data.meta >= 0) select(pt.data.meta);
            });
        }
    }

    function renderCharts() {
        renderSpecies();
        renderCharge();
        renderSites();
        renderTautomers();
        renderLogd();
    }

    function macroDecor() {
        const shapes = [], annotations = [];
        for (const m of state.S.macro) {
            if (m.pka === null || m.pka < 0 || m.pka > 14) continue;
            const d = vlineDecor(m.pka, css('--chart-muted') || '#888', m.pka.toFixed(2), 0.02);
            shapes.push(d.shape);
            annotations.push(Object.assign(d.ann, { yanchor: 'bottom', font: { size: 10, color: css('--text-muted') } }));
        }
        return { shapes, annotations };
    }

    function renderSpecies() {
        const S = state.S;
        if (!S) return;
        const mode = $('spec-mode').value;
        const top = Math.max(1, parseInt($('spec-top').value, 10) || 10);
        const x = S.ph;
        const shown = S.nodes.slice(0, top).filter((n) => Math.max(...n.pop) > 0.005);
        const shownIds = new Set(shown.map((n) => n.idx));
        const restNodes = S.nodes.filter((n) => !shownIds.has(n.idx));
        let rest = null;
        if (restNodes.length || S.others) {
            rest = x.map((_, k) => restNodes.reduce((s, n) => s + n.pop[k], 0) + (S.others ? S.others[k] : 0));
        }
        const nRest = restNodes.length + (S.n_others || 0);
        const name = (n) => `${n.label} (q=${n.charge >= 0 ? '+' : ''}${n.charge})`;
        const hover = (n) => `<b>${esc(n.label)}</b>  charge ${signed(n.charge, 0)}<br>pH %{x:.2f}: <b>%{y:.1f}%</b>` +
            `<br><span style="font-size:10px">${esc(n.smiles)}</span><extra></extra>`;
        const traces = [];
        if (mode === 'stacked') {
            const seq = shown.slice().sort((a, b) => (b.charge - a.charge) || (a.g - b.g));
            for (const n of seq) {
                traces.push({ x, y: n.pop.map((v) => 100 * v), name: name(n), meta: n.idx, type: 'scatter', mode: 'lines',
                    stackgroup: 'one', line: { color: n.color, width: 0.8 }, fillcolor: rgba(n.color, 0.68), hovertemplate: hover(n) });
            }
            if (rest && Math.max(...rest) > 0.0005) {
                traces.push({ x, y: rest.map((v) => 100 * v), name: `others (${nRest})`, meta: -1, type: 'scatter', mode: 'lines',
                    stackgroup: 'one', line: { color: OTHER, width: 0.8 }, fillcolor: rgba(OTHER, 0.5),
                    hovertemplate: 'others: %{y:.1f}%<extra></extra>' });
            }
        } else {
            const focus = state.selected >= 0 ? state.selected : currentNode();
            for (const n of shown) {
                if (mode === 'bands' && n.idx === focus) {
                    traces.push({ x, y: n.lo.map((v) => 100 * v), type: 'scatter', mode: 'lines', line: { width: 0 },
                        hoverinfo: 'skip', showlegend: false, meta: -1 });
                    traces.push({ x, y: n.hi.map((v) => 100 * v), type: 'scatter', mode: 'lines', line: { width: 0 },
                        fill: 'tonexty', fillcolor: rgba(n.color, 0.25), hoverinfo: 'skip', showlegend: false, meta: -1 });
                }
                traces.push({ x, y: n.pop.map((v) => 100 * v), name: name(n), meta: n.idx, type: 'scatter', mode: 'lines',
                    line: { color: n.color, width: n.idx === state.selected ? 4.5 : 2.4 }, hovertemplate: hover(n) });
            }
            if (rest && Math.max(...rest) > 0.005) {
                traces.push({ x, y: rest.map((v) => 100 * v), name: `others (${nRest})`, meta: -1, type: 'scatter', mode: 'lines',
                    line: { color: OTHER, width: 1.6, dash: 'dot' }, hovertemplate: 'others: %{y:.1f}%<extra></extra>' });
            }
        }
        decor['chart-species'] = macroDecor();
        plot('chart-species', traces, layout('Population (%)', { yaxis: { range: [0, 101] }, hovermode: 'closest' }));
    }
    $('spec-mode').addEventListener('change', renderSpecies);
    $('spec-top').addEventListener('change', renderSpecies);

    function renderCharge() {
        const S = state.S;
        const x = S.ph;
        const traces = Object.keys(S.charge).map(Number).sort((a, b) => b - a).map((q) => ({
            x, y: S.charge[q].map((v) => 100 * v), name: `z = ${q >= 0 ? '+' : ''}${q}`, type: 'scatter', mode: 'lines',
            line: { color: chargeColor(q), width: 2.6 }, hovertemplate: `z=${q >= 0 ? '+' : ''}${q}: %{y:.1f}%<extra></extra>`,
        }));
        const z = S.mean_charge;
        traces.push({ x, y: z, name: '⟨z⟩', yaxis: 'y2', type: 'scatter', mode: 'lines',
            line: { color: css('--chart-ink'), width: 2, dash: 'dashdot' }, hovertemplate: '⟨z⟩ = %{y:+.2f}<extra></extra>' });
        const zmin = Math.min(...z), zmax = Math.max(...z);
        const d = { shapes: [], annotations: [] };
        if (S.pI !== null) {
            const v = vlineDecor(S.pI, '#2CA02C', `pI ${S.pI.toFixed(2)}`, 0.9, 'solid');
            d.shapes.push(v.shape);
            d.annotations.push(v.ann);
        }
        decor['chart-charge'] = d;
        plot('chart-charge', traces, layout('Fraction per net charge (%)', {
            yaxis: { range: [0, 101] },
            yaxis2: axis('Mean charge ⟨z⟩', { overlaying: 'y', side: 'right', showgrid: false,
                range: [Math.min(zmin, -0.5) - 0.2, Math.max(zmax, 0.5) + 0.2] }),
            margin: { l: 60, r: 60, t: 40, b: 46 },
            hovermode: 'x unified',
        }));
    }

    function renderSites() {
        const S = state.S;
        const x = S.ph;
        const traces = [];
        for (const s of S.sites) {
            const lab = s.apparent !== null ? `${s.label}  pKa_app ${s.apparent.toFixed(2)}` : s.label;
            traces.push({ x, y: s.frac.map((v) => 100 * v), name: lab, type: 'scatter', mode: 'lines',
                line: { color: s.color, width: 2.6 }, hovertemplate: `${esc(s.label)}: %{y:.1f}% protonated<extra></extra>` });
            if (s.apparent !== null) {
                traces.push({ x, y: x.map((p) => 100 / (1 + Math.pow(10, p - s.apparent))), type: 'scatter', mode: 'lines',
                    line: { color: s.color, width: 1, dash: 'dash' }, showlegend: false, hoverinfo: 'skip' });
            }
        }
        decor['chart-sites'] = { shapes: [], annotations: [] };
        plot('chart-sites', traces, layout('Protonated fraction of the site (%)', { yaxis: { range: [0, 101] }, hovermode: 'x unified' }));
    }

    function renderTautomers() {
        const S = state.S;
        const traces = S.tautomers.map((t) => ({
            x: S.ph, y: t.frac.map((v) => 100 * v), name: t.label, type: 'scatter', mode: 'lines',
            line: { color: t.color, width: 2.6 }, hovertemplate: `${t.label}: %{y:.1f}%<extra></extra>`,
        }));
        decor['chart-tautomers'] = { shapes: [], annotations: [] };
        plot('chart-tautomers', traces, layout('Tautomer (% of the neutral forms)', { yaxis: { range: [0, 101] }, hovermode: 'x unified' }));
    }

    function renderLogd() {
        const S = state.S;
        const y = S.logd;
        const ymin = Math.min(Math.min(...y), S.logp - 1), ymax = S.logp + 0.5;
        decor['chart-logd'] = {
            shapes: [{ type: 'line', xref: 'paper', yref: 'y', x0: 0, x1: 1, y0: S.logp, y1: S.logp,
                line: { color: css('--text-muted'), width: 1, dash: 'dot' } }],
            annotations: [{ xref: 'paper', yref: 'y', x: 0.01, y: S.logp, yanchor: 'bottom', xanchor: 'left', showarrow: false,
                text: `logP ${S.logp.toFixed(2)}`, font: { size: 10, color: css('--text-muted') } }],
        };
        plot('chart-logd', [{ x: S.ph, y, type: 'scatter', mode: 'lines', name: 'logD', line: { color: '#1fb5c4', width: 2.6 },
            hovertemplate: 'pH %{x:.2f}: logD = %{y:.2f}<extra></extra>' }],
        layout('logD (octanol/water)', { yaxis: { range: [ymin - 0.1, ymax] }, showlegend: false, hovermode: 'x' }));
    }

    // ------------------------------------------------------------------ tabs
    function switchTab(name) {
        state.tab = name;
        document.querySelectorAll('#result-tabs .tab-btn').forEach((b) => b.classList.toggle('active', b.dataset.tab === name));
        document.querySelectorAll('#molecule-pane .tab-pane').forEach((p) => p.classList.toggle('active', p.id === `pane-${name}`));
        setTimeout(() => {
            resizeCharts();
            applyPhToVisible();
            if (name === 'network') fitNetwork();
            if (name === '3d') {
                ensureViewer();
                state.viewer.resize();
                show3d(true);
            }
        }, 30);
    }
    document.querySelectorAll('#result-tabs .tab-btn').forEach((b) => b.addEventListener('click', () => switchTab(b.dataset.tab)));

    // ------------------------------------------------------------------ network
    const net = { pos: {}, vb: null, full: null, svg: null };

    function renderNetwork() {
        const S = state.S;
        const box = $('network-box');
        if (!S) return;
        const cols = {};
        for (const n of S.nodes) (cols[S.max_h - n.n_h] = cols[S.max_h - n.n_h] || []).push(n);
        const dx = 150, dy = 92;
        net.pos = {};
        const maxRows = Math.max(...Object.values(cols).map((m) => m.length));
        let parts = [];
        const muted = css('--text-muted');
        const ink = css('--text-main');
        for (const [c, members] of Object.entries(cols)) {
            members.sort((a, b) => (a.charge - b.charge) || (a.g - b.g));
            members.forEach((n, r) => { net.pos[n.idx] = [c * dx, (r - (members.length - 1) / 2) * dy]; });
            parts.push(`<text x="${c * dx}" y="${-(maxRows / 2 + 0.6) * dy}" text-anchor="middle" font-size="13" font-weight="700" fill="${muted}">` +
                `${Number(c) ? `−${c} H⁺` : 'most protonated'}</text>`);
        }
        for (const e of S.edges) {
            const a = net.pos[e.i], b = net.pos[e.j];
            if (!a || !b) continue;
            const prot = e.kind === 'prot';
            parts.push(`<line x1="${a[0]}" y1="${a[1]}" x2="${b[0]}" y2="${b[1]}" stroke="${prot ? '#9AA5B1' : '#C77CFF'}" ` +
                `stroke-width="${prot ? 1.6 : 1.4}" ${prot ? '' : 'stroke-dasharray="6 4"'}/>`);
            if (prot && e.pka !== null) {
                const ni = nodeById(e.i), nj = nodeById(e.j);
                const [pa, pb] = ni.n_h >= nj.n_h ? [a, b] : [b, a];
                const mx = pa[0] + (pb[0] - pa[0]) * 0.3, my = pa[1] + (pb[1] - pa[1]) * 0.3;
                parts.push(`<text x="${mx}" y="${my - 6}" text-anchor="middle" font-size="11" fill="${muted}">${e.pka.toFixed(1)}</text>`);
            }
        }
        for (const n of S.nodes) {
            const [x, y] = net.pos[n.idx];
            parts.push(`<g class="nd" data-idx="${n.idx}"><circle cx="${x}" cy="${y}" r="10" fill="${n.color}" stroke="#fff" stroke-width="1.5">` +
                `<title></title></circle><text x="${x}" y="${y + 46}" text-anchor="middle" font-size="13" font-weight="700" fill="${ink}">${esc(n.label)}</text></g>`);
        }
        const xs = Object.values(net.pos).map((p) => p[0]), ys = Object.values(net.pos).map((p) => p[1]);
        const x0 = Math.min(...xs) - 80, x1 = Math.max(...xs) + 80;
        const y0 = Math.min(-(maxRows / 2 + 0.6) * dy - 30, Math.min(...ys) - 60), y1 = Math.max(...ys) + 70;
        net.full = [x0, y0, x1 - x0, y1 - y0];
        net.vb = net.full.slice();
        box.innerHTML = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="${net.vb.join(' ')}" preserveAspectRatio="xMidYMid meet">${parts.join('')}</svg>`;
        net.svg = box.querySelector('svg');
        net.svg.querySelectorAll('.nd').forEach((g) => g.addEventListener('click', (ev) => {
            ev.stopPropagation();
            select(parseInt(g.dataset.idx, 10));
        }));
        updateNetwork();
    }

    function fitNetwork() {
        if (!net.svg) return;
        net.vb = net.full.slice();
        net.svg.setAttribute('viewBox', net.vb.join(' '));
    }

    function updateNetwork() {
        if (!net.svg || !state.S) return;
        const sel = state.selected;
        const ink = css('--text-main');
        net.svg.querySelectorAll('.nd').forEach((g) => {
            const i = parseInt(g.dataset.idx, 10);
            const n = nodeById(i);
            const p = Math.max(0, at(n.pop));
            const c = g.querySelector('circle');
            c.setAttribute('r', (7 + 28 * Math.sqrt(p)).toFixed(1));
            c.setAttribute('fill-opacity', p > 0.01 ? 1 : 0.35);
            c.setAttribute('stroke', i === sel ? ink : '#ffffff');
            c.setAttribute('stroke-width', i === sel ? 3 : 1.5);
            c.querySelector('title').textContent = `${n.label}  q=${signed(n.charge, 0)}  ${(100 * p).toFixed(1)}% @ pH ${state.ph.toFixed(2)}\n${n.smiles}`;
        });
    }

    (function networkPanZoom() {
        const box = $('network-box');
        let drag = null;
        box.addEventListener('wheel', (ev) => {
            if (!net.svg) return;
            ev.preventDefault();
            const f = ev.deltaY < 0 ? 1 / 1.15 : 1.15;
            const r = box.getBoundingClientRect();
            const s = Math.max(net.vb[2] / r.width, net.vb[3] / r.height);
            const ox = net.vb[0] + (net.vb[2] - r.width * s) / 2, oy = net.vb[1] + (net.vb[3] - r.height * s) / 2;
            const mx = ox + (ev.clientX - r.left) * s, my = oy + (ev.clientY - r.top) * s;
            net.vb = [mx - (mx - net.vb[0]) * f, my - (my - net.vb[1]) * f, net.vb[2] * f, net.vb[3] * f];
            net.svg.setAttribute('viewBox', net.vb.join(' '));
        }, { passive: false });
        box.addEventListener('pointerdown', (ev) => {
            if (!net.svg || ev.target.closest('.nd')) return;
            drag = { x: ev.clientX, y: ev.clientY, vb: net.vb.slice() };
            box.setPointerCapture(ev.pointerId);
        });
        box.addEventListener('pointermove', (ev) => {
            if (!drag) return;
            const r = box.getBoundingClientRect();
            const s = Math.max(drag.vb[2] / r.width, drag.vb[3] / r.height);
            net.vb = [drag.vb[0] - (ev.clientX - drag.x) * s, drag.vb[1] - (ev.clientY - drag.y) * s, drag.vb[2], drag.vb[3]];
            net.svg.setAttribute('viewBox', net.vb.join(' '));
        });
        box.addEventListener('pointerup', () => { drag = null; });
        box.addEventListener('dblclick', fitNetwork);
    })();

    // ------------------------------------------------------------------ microstate table
    function renderTable() {
        const S = state.S;
        const rows = S.nodes.map((n) => `<tr data-idx="${n.idx}">` +
            `<td><span class="swatch" style="background:${n.color}"></span></td>` +
            `<td><b>${esc(n.label)}</b></td>` +
            `<td><img class="thumb" loading="lazy" alt="${esc(n.label)}" src="${resultUrl(`svg/${n.idx}?w=170&h=120`)}"></td>` +
            `<td class="mono smiles-cell">${esc(n.smiles)}</td>` +
            `<td class="num">${signed(n.charge, 0)}</td><td class="num">${n.n_h}</td><td class="num">${fmt(n.g)}</td>` +
            `<td class="num pct"></td><td class="num ci"></td><td>${esc(n.tautomers)}</td></tr>`).join('');
        $('ms-table').innerHTML = '<thead><tr><th></th><th>Microstate</th><th>Structure</th><th>SMILES</th>' +
            '<th class="num">Charge</th><th class="num">nH</th><th class="num">G (log₁₀)</th>' +
            '<th class="num" id="ms-pct-head">% at pH</th><th class="num">90% interval</th><th>Tautomer</th></tr></thead>' +
            `<tbody>${rows}</tbody>`;
        $('ms-table').querySelectorAll('tbody tr').forEach((tr) => tr.addEventListener('click', () => select(parseInt(tr.dataset.idx, 10))));
    }

    function updateTableValues() {
        const major = majorNode();
        $('ms-pct-head').textContent = `% at pH ${state.ph.toFixed(2)}`;
        $('ms-table').querySelectorAll('tbody tr').forEach((tr) => {
            const i = parseInt(tr.dataset.idx, 10);
            const n = nodeById(i);
            tr.querySelector('.pct').textContent = (100 * at(n.pop)).toFixed(2);
            tr.querySelector('.ci').textContent = `${(100 * at(n.lo)).toFixed(1)}–${(100 * at(n.hi)).toFixed(1)}`;
            tr.classList.toggle('major', i === major);
            tr.classList.toggle('selected', i === state.selected);
        });
    }

    // ------------------------------------------------------------------ sites / tautomers tables
    function renderSitesTable() {
        const S = state.S;
        const prot = S.in_protein;
        let head = '<th>Site</th><th>Type</th><th class="num">Apparent pKa</th><th class="num">Intrinsic μ (T1)</th>';
        if (prot) head += '<th class="num">Apparent pKa (water)</th><th class="num">ΔpKa environment</th><th>Source</th>';
        const rows = S.sites.map((s) => {
            let r = `<td><span class="swatch" style="background:${s.color}"></span> ${esc(s.label)}</td>` +
                `<td>${s.kind === 'acid' ? 'acid' : 'base'}</td>` +
                `<td class="num">${s.apparent !== null ? fmt(s.apparent) : 'outside 0–14'}</td><td class="num">${fmt(s.mu)}</td>`;
            if (prot) {
                const e = s.env;
                r += `<td class="num">${fmt(s.water_apparent)}</td><td class="num">${e ? signed(e.total) : '–'}</td>` +
                    `<td>${e ? `${esc(e.source)}: desolvation ${signed(e.desolv)}, Coulomb ${signed(e.coulomb)}, H-bond ${signed(e.hbond)}, burial ${fmt(e.burial)}` : ''}</td>`;
            }
            return `<tr>${r}</tr>`;
        }).join('');
        $('sites-table').innerHTML = `<thead><tr>${head}</tr></thead><tbody>${rows || '<tr><td colspan="7">No titratable site.</td></tr>'}</tbody>`;
    }

    function renderTautomerTable() {
        const S = state.S;
        $('tautomers-table').innerHTML = '<thead><tr><th>Tautomer</th><th>SMILES</th><th class="num" id="taut-pct-head">%</th></tr></thead><tbody>' +
            S.tautomers.map((t) => `<tr data-t="${t.t}"><td><span class="swatch" style="background:${t.color}"></span> ${t.label}</td>` +
                `<td class="mono smiles-cell">${esc(t.smiles)}</td><td class="num pct"></td></tr>`).join('') + '</tbody>';
    }

    function updateTautomerTable() {
        const S = state.S;
        $('taut-pct-head').textContent = `% of neutral at pH ${state.ph.toFixed(2)}`;
        $('tautomers-table').querySelectorAll('tbody tr').forEach((tr) => {
            const t = S.tautomers.find((x) => x.t === parseInt(tr.dataset.t, 10));
            tr.querySelector('.pct').textContent = (100 * at(t.frac)).toFixed(1);
        });
    }

    // ------------------------------------------------------------------ protein tab
    function renderProtein() {
        const S = state.S;
        $('protein-empty').style.display = S.in_protein ? 'none' : 'block';
        $('protein-content').style.display = S.in_protein ? 'block' : 'none';
        if (!S.in_protein) return;
        $('env-table').innerHTML = '<thead><tr><th>Site</th><th class="num">ΔpKa total</th><th>Source</th><th class="num">Burial</th>' +
            '<th class="num">Desolvation</th><th class="num">Coulomb</th><th class="num">H-bond</th><th>Contacts</th></tr></thead><tbody>' +
            S.envs.map((e) => `<tr><td>${esc(e.label)}</td><td class="num">${signed(e.total)}</td><td>${esc(e.source)}</td>` +
                `<td class="num">${fmt(e.burial)}</td><td class="num">${signed(e.desolv)}</td><td class="num">${signed(e.coulomb)}</td>` +
                `<td class="num">${signed(e.hbond)}</td><td>${esc(e.contacts.join('; '))}</td></tr>`).join('') + '</tbody>';
        $('res-table').innerHTML = S.residues.length
            ? '<thead><tr><th>Residue</th><th class="num">pKa</th><th class="num">Model pKa</th><th class="num">Δ</th>' +
              '<th class="num">Distance to ligand (Å)</th><th class="num" id="res-q-head">Charge</th></tr></thead><tbody>' +
              S.residues.map((g, j) => `<tr data-j="${j}"><td>${esc(g.res)}</td><td class="num">${fmt(g.pka)}</td><td class="num">${fmt(g.model)}</td>` +
                `<td class="num">${signed(g.pka - g.model)}</td><td class="num">${fmt(g.dist, 1)}</td><td class="num q"></td></tr>`).join('') + '</tbody>'
            : '<tbody><tr><td>PROPKA was not run (or failed); see the notes in Downloads.</td></tr></tbody>';
    }

    function updateResidueCharges() {
        const S = state.S;
        if (!S.in_protein || !S.residues.length) return;
        const ph = state.ph;
        $('res-q-head').textContent = `Charge at pH ${ph.toFixed(1)}`;
        $('res-table').querySelectorAll('tbody tr').forEach((tr) => {
            const g = S.residues[parseInt(tr.dataset.j, 10)];
            const q = g.acid ? -1 / (1 + Math.pow(10, g.pka - ph)) : 1 / (1 + Math.pow(10, ph - g.pka));
            tr.querySelector('.q').textContent = signed(q);
        });
    }

    // ------------------------------------------------------------------ 3D
    function ensureViewer() {
        if (state.viewer) return;
        state.viewer = $3Dmol.createViewer($('viewer3d'), { backgroundColor: viewerBackground() });
    }

    let t3d = null;
    function schedule3d() {
        if (state.tab !== '3d' || state.top !== 'molecule') return;
        clearTimeout(t3d);
        t3d = setTimeout(() => show3d(false), 150);
    }

    let shown3d = null;
    async function show3d(force) {
        if (!state.S) return;
        ensureViewer();
        const S = state.S;
        const i = currentNode();
        const n = nodeById(i);
        const label = `${n.label}  q=${signed(n.charge, 0)}  ${(100 * at(n.pop)).toFixed(1)}% at pH ${state.ph.toFixed(2)}`;
        $('viewer-label').textContent = label + (S.in_protein ? ' · ligand microstate at its pose; pocket residues within 4.5 Å as sticks' : '');
        const key = `${state.resultJob}/${state.k}/${i}`;
        if (!force && shown3d === key) return;
        shown3d = key;
        $('viewer-msg').style.display = 'flex';
        $('viewer-msg').textContent = 'Loading…';
        try {
            if (!state.mol3d[i]) {
                const r = await fetch(resultUrl(`mol3d/${i}`));
                state.mol3d[i] = await r.text();
            }
            const sdf = state.mol3d[i];
            if (shown3d !== key) return;
            const v = state.viewer;
            v.clear();
            if (S.in_protein) {
                if (!state.pocket) state.pocket = await (await fetch(resultUrl('pocket'))).json();
                const p = v.addModel(state.pocket.pdb, 'pdb');
                p.setStyle({}, { cartoon: { color: '#B8C4D6', opacity: 0.55 } });
                for (const r of state.pocket.pocket) {
                    p.setStyle({ chain: r[0], resi: r[1] }, { cartoon: { color: '#B8C4D6', opacity: 0.55 }, stick: { radius: 0.13, colorscheme: 'Jmol' } });
                    v.addLabel(r[2], { fontSize: 10, fontColor: isLight() ? '#333' : '#ddd', backgroundOpacity: 0.0, inFront: true },
                        { chain: r[0], resi: r[1], atom: 'CA' });
                }
                const l = v.addModel(sdf, 'sdf');
                l.setStyle({}, { stick: { radius: 0.22, colorscheme: 'greenCarbon' } });
                v.zoomTo({ model: l });
                v.zoom(0.55);
            } else {
                v.addModel(sdf, 'sdf');
                v.setStyle({}, { stick: { radius: 0.17, colorscheme: 'Jmol' }, sphere: { scale: 0.22, colorscheme: 'Jmol' } });
                v.zoomTo();
            }
            v.render();
            $('viewer-msg').style.display = sdf ? 'none' : 'flex';
            if (!sdf) $('viewer-msg').textContent = 'No 3D structure could be embedded for this microstate.';
        } catch (e) {
            $('viewer-msg').textContent = `Could not load the 3D structure (${e.message}).`;
        }
    }

    // ------------------------------------------------------------------ downloads + notes
    function updateDownloads() {
        const ph = state.ph.toFixed(2);
        $('dl-sdf').href = resultUrl(`microstates.sdf?ph=${ph}&min_pop=${$('sdf-minpop').value || 10}`);
        $('dl-sweep').href = resultUrl('sweep.csv?step=0.1');
        $('dl-table').href = resultUrl(`microstates.csv?ph=${ph}`);
        $('dl-complex').href = resultUrl(`complex.pdb?ph=${ph}`);
        $('dl-complex').classList.toggle('disabled', !state.S.in_protein);
        $('dl-sdf').textContent = `Download SDF (pH ${state.ph.toFixed(1)})`;
        $('dl-table').textContent = `Download CSV (pH ${state.ph.toFixed(1)})`;
        $('dl-complex').textContent = `Download PDB (pH ${state.ph.toFixed(1)})`;
    }
    $('sdf-minpop').addEventListener('input', () => state.S && updateDownloads());

    function renderNotes() {
        const S = state.S;
        const st = S.stats;
        const items = [];
        items.push(`<strong>Methods:</strong> ${esc(S.methods.join(' + '))}${S.in_protein ? ` · ligand ${esc(S.complex ? S.complex.ligand : '')}` : ''}.`);
        items.push(`<strong>Network:</strong> ${st.n_nodes} microstates (${st.n_shown} with ≥ 0.01 % at some pH), ${st.n_edges} edges, ` +
            `${st.n_tautomers} tautomer famil${st.n_tautomers === 1 ? 'y' : 'ies'}, ${st.n_sites} titratable sites; cycle inconsistency of the inputs ${fmt(st.residual_rms)} log units.`);
        items.push(`<strong>Timings:</strong> ${Object.entries(S.timings).map(([k, v]) => `${esc(k)} ${fmt(v, 1)} s`).join(', ')}.`);
        for (const n of S.notes) items.push(`⚠ ${esc(n)}`);
        const cal = state.caps && state.caps.calibration;
        if (cal) items.push(`<strong>xTB calibration:</strong> ${esc(Object.entries(cal).map(([k, v]) => `${k} = ${v}`).join('; '))}.`);
        $('notes').innerHTML = items.map((x) => `<li>${x}</li>`).join('');
    }

    // ------------------------------------------------------------------ batch
    function renderBatch() {
        const B = state.batch;
        const ok = B.items.filter((it) => it.ok).length;
        $('batch-count').textContent = `${B.items.length} molecules · ${ok} calculated` + (ok < B.items.length ? ` · ${B.items.length - ok} failed` : '');
        $('batch-table').innerHTML = '<thead><tr><th>Name</th><th>SMILES</th><th>Major microspecies</th><th class="num" id="b-pct-head">%</th>' +
            '<th class="num">z</th><th>Macro pKa (0–14)</th><th class="num">pI</th><th class="num">logD</th></tr></thead><tbody>' +
            B.items.map((it, k) => it.ok
                ? `<tr data-k="${k}" style="cursor:pointer"><td><b>${esc(it.name)}</b></td><td class="mono smiles-cell">${esc(it.smiles)}</td>` +
                  '<td class="mono smiles-cell major"></td><td class="num pct"></td><td class="num z"></td>' +
                  `<td>${it.macro.map((v) => fmt(v)).join(', ') || '–'}</td><td class="num">${fmt(it.pI)}</td><td class="num logd"></td></tr>`
                : `<tr class="err" data-k="${k}"><td><b>${esc(it.name)}</b></td><td class="mono smiles-cell">${esc(it.smiles)}</td>` +
                  `<td colspan="6">error: ${esc(it.error)}</td></tr>`).join('') + '</tbody>';
        $('batch-table').querySelectorAll('tbody tr:not(.err)').forEach((tr) => tr.addEventListener('click', () => loadResult(parseInt(tr.dataset.k, 10))));
        renderBatchValues();
    }

    function renderBatchValues() {
        const B = state.batch;
        if (!B || !B.ph) return;
        const g = B.ph;
        const j = Math.max(0, Math.min(g.length - 1, Math.round((state.ph - g[0]) / (g[1] - g[0]))));
        $('b-pct-head').textContent = `% at pH ${g[j].toFixed(1)}`;
        $('batch-table').querySelectorAll('tbody tr:not(.err)').forEach((tr) => {
            const k = parseInt(tr.dataset.k, 10);
            const it = B.items[k];
            tr.querySelector('.major').textContent = it.major_smiles[String(it.major[j])];
            tr.querySelector('.pct').textContent = (100 * it.major_pop[j]).toFixed(1);
            tr.querySelector('.z').textContent = signed(it.mean_charge[j]);
            tr.querySelector('.logd').textContent = fmt(it.logd[j]);
            tr.classList.toggle('current', state.S && k === state.k);
        });
        const ph = state.ph.toFixed(2);
        const minPop = $('batch-minpop').value || 10;
        $('batch-sdf-btn').href = url(`api/jobs/${state.resultJob}/batch.sdf?ph=${ph}&min_pop=${minPop}`);
        $('batch-csv-btn').href = url(`api/jobs/${state.resultJob}/batch.csv?ph=${ph}`);
    }
    $('batch-minpop').addEventListener('input', renderBatchValues);

    window.addEventListener('resize', () => {
        if (state.viewer && viewerVisible()) { state.viewer.resize(); state.viewer.render(); }
    });

    // Reopen the results of a job from the address bar (?job=<id>), e.g. after a reload.
    const params = new URLSearchParams(window.location.search);
    const linked = params.get('job');
    if (linked && /^[0-9a-f]{12}$/.test(linked)) {
        fetch(url(`api/jobs/${linked}`)).then((r) => (r.ok ? r.json() : null)).then((d) => {
            if (!d) return;
            state.job = linked;
            if (d.state === 'running') {
                $('job-panel').style.display = 'block';
                $('calc-btn').disabled = true;
                $('calc-btn').classList.add('loading');
                state.pollTimer = setTimeout(poll, 200);
            } else if (d.state === 'done') {
                showJob(linked, d);
            }
        });
    }
});
