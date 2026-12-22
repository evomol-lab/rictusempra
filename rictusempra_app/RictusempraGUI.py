"""Rictusempra 2 - web interface (Flask).

Port of the desktop (Qt) interface with the same functions: single molecule or
batch, GNN and GFN2-xTB layers, protein-pocket context, interactive pH cursor
over every view, and SDF / CSV / PDB exports. The calculation code
(rictusempra/core, predict, protein, pipeline.py) is shared with the desktop
version; this file only adds the web layer.

Every calculation runs in its own subprocess and job directory, so it can be
followed (progress + log) and cancelled from the browser.

    python RictusempraGUI.py                       # http://127.0.0.1:5070
    RICTUSEMPRA_HOST=0.0.0.0 python RictusempraGUI.py   # all interfaces (containers)
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import urllib.request
import uuid
from functools import lru_cache

from flask import Flask, Response, abort, jsonify, render_template, request, send_file, send_from_directory
from werkzeug.middleware.proxy_fix import ProxyFix
from werkzeug.utils import secure_filename

FROZEN = getattr(sys, 'frozen', False)
APP_ROOT = sys._MEIPASS if FROZEN else os.path.dirname(os.path.abspath(__file__))
if APP_ROOT not in sys.path:
    sys.path.insert(0, APP_ROOT)

app = Flask(__name__, template_folder=os.path.join(APP_ROOT, 'templates'),
            static_folder=os.path.join(APP_ROOT, 'static'))
app.config['MAX_CONTENT_LENGTH'] = 100 * 1024 * 1024
# Behind a reverse proxy that serves Rictusempra under a path (e.g. /rictusempra/), the proxy
# sends that path in X-Forwarded-Prefix: every URL of the page is then built with it. Without a
# proxy the headers are absent and nothing changes.
app.wsgi_app = ProxyFix(app.wsgi_app, x_for=1, x_proto=1, x_host=1, x_prefix=1)

JOBS_DIR = os.environ.get('RICTUSEMPRA_JOBS_DIR', os.path.abspath('rictusempra_jobs'))
os.makedirs(JOBS_DIR, exist_ok=True)
RETENTION_DAYS = float(os.environ.get('RICTUSEMPRA_JOB_RETENTION_DAYS', '0'))   # 0 keeps every job

JOB_ID = re.compile(r'^[0-9a-f]{12}$')
MOL_EXT = ('.sdf', '.sd', '.mol', '.mol2', '.smi', '.txt')
POSE_EXT = ('.sdf', '.sd', '.mol', '.mol2', '.pdb')
PDB_EXT = ('.pdb', '.ent')
BATCH_EXT = ('.sdf', '.sd', '.smi', '.txt', '.csv')
PROCS = {}   # job id -> subprocess.Popen
_LOCK = threading.Lock()


def job_dir(job_id):
    if not JOB_ID.match(job_id or ''):
        abort(404)
    path = os.path.join(JOBS_DIR, job_id)
    if not os.path.isdir(path):
        abort(404)
    return path


def purge_old_jobs():
    if RETENTION_DAYS <= 0:
        return
    limit = time.time() - RETENTION_DAYS * 86400
    for name in os.listdir(JOBS_DIR):
        path = os.path.join(JOBS_DIR, name)
        if JOB_ID.match(name) and os.path.isdir(path) and os.path.getmtime(path) < limit:
            shutil.rmtree(path, ignore_errors=True)


def save_upload(storage, dest_dir, allowed, what):
    name = secure_filename(storage.filename or '')
    if not name or not name.lower().endswith(allowed):
        raise ValueError(f'{what}: use one of {", ".join(allowed)}.')
    path = os.path.join(dest_dir, name)
    storage.save(path)
    return path


def number(form, key, cast, default, lo, hi):
    raw = form.get(key, '')
    if raw in ('', None):
        return default
    try:
        value = cast(raw)
    except ValueError:
        raise ValueError(f'Invalid value for {key}: {raw}')
    if not lo <= value <= hi:
        raise ValueError(f'{key} must be between {lo} and {hi}.')
    return value


def flag(form, key, default=False):
    v = form.get(key)
    return default if v is None else v in ('true', 'on', '1')


def options(form):
    return {'use_gnn': flag(form, 'use_gnn', True), 'use_xtb': flag(form, 'use_xtb'),
            'xtb_conformers': number(form, 'xtb_conformers', int, 8, 1, 50),
            'max_tautomers': number(form, 'max_tautomers', int, 6, 1, 20),
            'max_sites': number(form, 'max_sites', int, 8, 1, 12),
            'keto_enol': flag(form, 'keto_enol'), 'use_propka': flag(form, 'use_propka', True),
            'env_ph': number(form, 'env_ph', float, 7.4, 0, 14)}


def ph_arg():
    try:
        return min(14.0, max(0.0, float(request.args.get('ph', 7.4))))
    except ValueError:
        abort(400)


def pubchem_smiles(cid):
    url = (f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/'
           'IsomericSMILES,SMILES,CanonicalSMILES/JSON')
    with urllib.request.urlopen(url, timeout=15) as r:
        props = json.loads(r.read().decode())['PropertyTable']['Properties'][0]
    return props.get('IsomericSMILES') or props.get('SMILES') or props.get('CanonicalSMILES')


def safe_name(s):
    return re.sub(r'[^A-Za-z0-9._-]+', '_', s or 'molecule').strip('_')[:60] or 'molecule'


# ---------------------------------------------------------------- pages
@app.route('/')
def index():
    return render_template('index.html')


@app.route('/documentation')
def documentation():
    path = os.path.join(APP_ROOT, 'DOCUMENTATION.md')
    if os.path.exists(path):
        return send_file(path, mimetype='text/markdown')
    return 'Documentation not found', 404


@app.route('/vendor/3Dmol-min.js')
def vendor_3dmol():
    # 3Dmol.js ships with the desktop version (gui/assets), so the 3D viewer works offline. The
    # container image has no Qt interface and keeps the file in static/vendor/ instead.
    for folder in (os.path.join(APP_ROOT, 'static', 'vendor'), os.path.join(APP_ROOT, 'rictusempra', 'gui', 'assets')):
        if os.path.exists(os.path.join(folder, '3Dmol-min.js')):
            return send_from_directory(folder, '3Dmol-min.js', mimetype='application/javascript')
    abort(404)


# ---------------------------------------------------------------- input helpers
@app.route('/api/capabilities')
def capabilities():
    from rictusempra import __version__, pipeline
    from rictusempra.predict import gnn, xtb
    cal = pipeline.calibration()
    return jsonify({'version': __version__, 'gnn': gnn.available(), 'gnn_error': gnn.IMPORT_ERROR,
                    'xtb': xtb.available(), 'calibration': cal.meta if cal else None})


@app.route('/api/pubchem/<int:cid>')
def pubchem(cid):
    try:
        smi = pubchem_smiles(cid)
    except Exception as exc:
        return jsonify({'error': f'PubChem lookup failed: {exc}'}), 400
    if not smi:
        return jsonify({'error': 'PubChem returned no SMILES for this CID.'}), 400
    return jsonify({'smiles': smi, 'name': f'CID {cid}'})


@app.route('/api/parse_molecule', methods=['POST'])
def parse_molecule():
    """SMILES and name from an uploaded SDF/MOL/MOL2/SMI file (fills the form)."""
    if 'file' not in request.files:
        return jsonify({'error': 'No file uploaded.'}), 400
    from rdkit import Chem
    from rictusempra.protein import environment as env
    with tempfile.TemporaryDirectory(prefix='rict_') as td:
        try:
            path = save_upload(request.files['file'], td, MOL_EXT, 'Molecule file')
            stem = os.path.splitext(os.path.basename(path))[0]
            if path.lower().endswith(('.smi', '.txt')):
                with open(path, errors='replace') as fh:
                    line = next((l for l in fh if l.strip() and not l.startswith('#')), '')
                parts = line.split(None, 1)
                if not parts or Chem.MolFromSmiles(parts[0]) is None:
                    raise ValueError('The first line of the file is not a valid SMILES.')
                return jsonify({'smiles': parts[0], 'name': parts[1].strip() if len(parts) > 1 else stem})
            m = env.ligand_from_file(path)
            nm = m.GetProp('_Name').strip() if m.HasProp('_Name') else ''
            return jsonify({'smiles': Chem.MolToSmiles(m), 'name': nm or stem})
        except Exception as exc:
            return jsonify({'error': f'Could not read the molecule: {exc}'}), 400


@app.route('/api/ligands', methods=['POST'])
def ligands():
    """HETATM ligands (RES:CHAIN:NUM) of an uploaded PDB, for the ligand menu."""
    if 'file' not in request.files:
        return jsonify({'error': 'No file uploaded.'}), 400
    from rictusempra.protein import environment as env
    text = request.files['file'].read().decode(errors='replace')
    atoms = env.parse_pdb(text)
    return jsonify({'ligands': env.list_ligands(atoms),
                    'n_atoms': sum(1 for a in atoms if a.record == 'ATOM')})


# ---------------------------------------------------------------- jobs
@app.route('/api/jobs', methods=['POST'])
def submit():
    form = request.form
    action = 'batch' if form.get('action') == 'batch' else 'single'
    job_id = uuid.uuid4().hex[:12]
    path = os.path.join(JOBS_DIR, job_id)
    inputs = os.path.join(path, 'input')
    os.makedirs(inputs)
    spec = {'id': job_id, 'created': time.time(), 'action': action}
    try:
        spec['options'] = options(form)
        if action == 'batch':
            if 'batch_file' in request.files and request.files['batch_file'].filename:
                f = save_upload(request.files['batch_file'], inputs, BATCH_EXT, 'Molecule list')
            elif form.get('batch_text', '').strip():
                f = os.path.join(inputs, 'pasted.smi')
                with open(f, 'w') as fh:
                    fh.write(form['batch_text'])
            else:
                raise ValueError('Upload a molecule list (SDF, SMI or CSV) or paste SMILES lines.')
            spec['batch_file'] = os.path.basename(f)
            spec['name'] = os.path.splitext(spec['batch_file'])[0]
        else:
            from rdkit import Chem
            smiles = form.get('smiles', '').strip()
            spec['smiles'] = smiles
            spec['name'] = form.get('name', '').strip()[:120]
            if flag(form, 'use_protein'):
                if 'pdb_file' not in request.files or not request.files['pdb_file'].filename:
                    raise ValueError('Protein context: upload the complex (or receptor) PDB file.')
                pdb = save_upload(request.files['pdb_file'], inputs, PDB_EXT, 'Protein structure')
                prot = {'pdb': os.path.basename(pdb), 'ligand': form.get('ligand', '').strip() or None,
                        'pose': None}
                if 'pose_file' in request.files and request.files['pose_file'].filename:
                    pose = save_upload(request.files['pose_file'], inputs, POSE_EXT, 'Ligand pose')
                    prot['pose'] = os.path.basename(pose)
                if smiles and Chem.MolFromSmiles(smiles) is None:
                    raise ValueError('The template SMILES is not valid.')
                spec['protein'] = prot
            else:
                if not smiles or Chem.MolFromSmiles(smiles) is None:
                    raise ValueError('Enter a valid SMILES.')
                spec['protein'] = None
    except ValueError as exc:
        shutil.rmtree(path, ignore_errors=True)
        return jsonify({'error': str(exc)}), 400
    with open(os.path.join(path, 'job.json'), 'w') as fh:
        json.dump(spec, fh)

    if FROZEN:
        cmd = [sys.executable, '--run-job', path]
    else:
        cmd = [sys.executable, '-W', 'ignore', os.path.join(APP_ROOT, 'RictusempraGUI.py'), '--run-job', path]
    log = open(os.path.join(path, 'run.log'), 'w')
    env = dict(os.environ, PYTHONUNBUFFERED='1', PYTHONPATH=APP_ROOT + os.pathsep + os.environ.get('PYTHONPATH', ''))
    with _LOCK:
        PROCS[job_id] = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=path, env=env)
    log.close()
    return jsonify({'job': job_id})


@app.route('/api/jobs/<job_id>')
def job_status(job_id):
    path = job_dir(job_id)
    proc = PROCS.get(job_id)
    status_file = os.path.join(path, 'status.json')
    state, error = 'running', None
    if os.path.exists(status_file):
        with open(status_file) as fh:
            st = json.load(fh)
        state, error = st['state'], st.get('error')
    elif proc is None or proc.poll() is not None:
        if os.path.exists(os.path.join(path, 'cancelled')):
            state = 'cancelled'
        else:
            state, error = 'failed', 'The calculation stopped unexpectedly (see the log).'
    lines, prog, message = [], 0.0, ''
    log_path = os.path.join(path, 'run.log')
    if os.path.exists(log_path):
        with open(log_path, errors='replace') as fh:
            for line in fh:
                if line.startswith('@@progress'):
                    parts = line.split(maxsplit=2)
                    prog = float(parts[1])
                    message = parts[2].strip() if len(parts) > 2 else ''
                    lines.append(f'▶ {message}')
                elif ('Warning' not in line and not line.startswith('  warnings.warn')
                      and 'protein_precheck()' not in line):   # PROPKA lists every incomplete residue
                    lines.append(line.rstrip('\n'))
    with open(os.path.join(path, 'job.json')) as fh:
        spec = json.load(fh)
    out = {'state': state, 'error': error, 'progress': prog, 'message': message, 'action': spec['action'],
           'options': spec.get('options'), 'log': '\n'.join(lines[-400:])}
    if state == 'done':
        if spec['action'] == 'batch':
            with open(os.path.join(path, 'batch.json')) as fh:
                out['batch'] = json.load(fh)
        else:
            with open(os.path.join(path, 'results', '0.json')) as fh:
                out['summary'] = json.load(fh)
    return jsonify(out)


@app.route('/api/jobs/<job_id>/cancel', methods=['POST'])
def cancel(job_id):
    path = job_dir(job_id)
    proc = PROCS.get(job_id)
    if proc and proc.poll() is None:
        open(os.path.join(path, 'cancelled'), 'w').close()
        proc.terminate()
        try:
            proc.wait(timeout=10)
        except subprocess.TimeoutExpired:
            proc.kill()
    return jsonify({'state': 'cancelled'})


# ---------------------------------------------------------------- results
def result_path(job_id, k):
    path = job_dir(job_id)
    if not os.path.exists(os.path.join(path, 'results', f'{k}.pkl')):
        abort(404)
    return path


@lru_cache(maxsize=16)
def _result(path, k, mtime):
    from rictusempra import web
    return web.load_result(path, k)


def result(job_id, k):
    path = result_path(job_id, k)
    return _result(path, k, os.path.getmtime(os.path.join(path, 'results', f'{k}.pkl')))


@app.route('/api/jobs/<job_id>/results/<int:k>')
def result_summary(job_id, k):
    path = result_path(job_id, k)
    return send_file(os.path.join(path, 'results', f'{k}.json'), mimetype='application/json')


@app.route('/api/jobs/<job_id>/results/<int:k>/svg/<int:node>')
def svg(job_id, k, node):
    from rictusempra import web
    res = result(job_id, k)
    if not 0 <= node < len(res.net.nodes):
        abort(404)
    w = min(900, max(80, request.args.get('w', 360, type=int)))
    h = min(700, max(60, request.args.get('h', 280, type=int)))
    ph = ph_arg() if 'ph' in request.args else None
    resp = Response(web.node_svg(res, node, ph, w, h), mimetype='image/svg+xml')
    resp.headers['Cache-Control'] = 'max-age=86400'
    return resp


@app.route('/api/jobs/<job_id>/results/<int:k>/mol3d/<int:node>')
def mol3d(job_id, k, node):
    from rictusempra import web
    path = result_path(job_id, k)
    res = result(job_id, k)
    if not 0 <= node < len(res.net.nodes):
        abort(404)
    cache = os.path.join(path, 'results', f'{k}_3d_{node}.mol')
    if not os.path.exists(cache):
        with open(cache, 'w') as fh:
            fh.write(web.node_molblock(res, node))
    return send_file(cache, mimetype='chemical/x-mdl-molfile')


@app.route('/api/jobs/<job_id>/results/<int:k>/pocket')
def pocket(job_id, k):
    from rictusempra import web
    res = result(job_id, k)
    if getattr(res, '_complex', None) is None:
        return jsonify({'error': 'This result was not calculated in a protein.'}), 404
    return jsonify(web.pocket_view(res))


@app.route('/api/jobs/<job_id>/results/<int:k>/microstates.sdf')
def export_sdf(job_id, k):
    from rictusempra import web
    res = result(job_id, k)
    ph = ph_arg()
    min_pop = min(100.0, max(0.0, request.args.get('min_pop', 10.0, type=float)))
    text, _ = web.sdf_text([res], ph, min_pop)
    return Response(text, mimetype='chemical/x-mdl-sdfile', headers={
        'Content-Disposition': f'attachment; filename="{safe_name(res.name)}_pH{ph:.1f}.sdf"'})


@app.route('/api/jobs/<job_id>/results/<int:k>/sweep.csv')
def export_sweep(job_id, k):
    res = result(job_id, k)
    step = min(1.0, max(0.05, request.args.get('step', 0.1, type=float)))
    text = res.thermo.sweep_table(step).to_csv(index=False)
    return Response(text, mimetype='text/csv', headers={
        'Content-Disposition': f'attachment; filename="{safe_name(res.name)}_sweep.csv"'})


@app.route('/api/jobs/<job_id>/results/<int:k>/microstates.csv')
def export_table(job_id, k):
    from rictusempra import web
    res = result(job_id, k)
    ph = ph_arg()
    return Response(web.microstates_csv(res, ph), mimetype='text/csv', headers={
        'Content-Disposition': f'attachment; filename="{safe_name(res.name)}_microstates_pH{ph:.1f}.csv"'})


@app.route('/api/jobs/<job_id>/results/<int:k>/complex.pdb')
def export_complex(job_id, k):
    from rictusempra import web
    res = result(job_id, k)
    if getattr(res, '_complex', None) is None:
        return jsonify({'error': 'Calculate with the protein context first.'}), 400
    ph = ph_arg()
    text, msg = web.complex_pdb(res, ph)
    return Response(text, mimetype='chemical/x-pdb', headers={
        'Content-Disposition': f'attachment; filename="{safe_name(res.name)}_complex_pH{ph:.1f}.pdb"',
        'X-Rictusempra-Message': msg.encode('ascii', 'replace').decode()})


def batch_results(job_id):
    path = job_dir(job_id)
    with open(os.path.join(path, 'batch.json')) as fh:
        items = json.load(fh)['items']
    return [result(job_id, k) for k, it in enumerate(items) if it['ok']]


@app.route('/api/jobs/<job_id>/batch.sdf')
def export_batch_sdf(job_id):
    from rictusempra import web
    ph = ph_arg()
    min_pop = min(100.0, max(0.0, request.args.get('min_pop', 10.0, type=float)))
    text, _ = web.sdf_text(batch_results(job_id), ph, min_pop)
    return Response(text, mimetype='chemical/x-mdl-sdfile', headers={
        'Content-Disposition': f'attachment; filename="batch_pH{ph:.1f}.sdf"'})


@app.route('/api/jobs/<job_id>/batch.csv')
def export_batch_csv(job_id):
    import csv
    import io
    import numpy as np
    path = job_dir(job_id)
    with open(os.path.join(path, 'batch.json')) as fh:
        items = json.load(fh)['items']
    ph = ph_arg()
    out = io.StringIO()
    wr = csv.writer(out)
    wr.writerow(['name', 'smiles', 'major_microstate', f'percent_pH_{ph:.2f}', 'mean_charge', 'macro_pka',
                 'pI', 'logD', 'error'])
    for k, it in enumerate(items):
        if not it['ok']:
            wr.writerow([it['name'], it['smiles'], '', '', '', '', '', '', it['error']])
            continue
        th = result(job_id, k).thermo
        res = result(job_id, k)
        p = th.populations_at(ph)
        i = int(np.argmax(p))
        kk = int(np.clip(np.searchsorted(th.ph, ph), 0, len(th.ph) - 1))
        pI = th.isoelectric_point()
        wr.writerow([it['name'], it['smiles'], res.net.nodes[i].smiles, f'{p[i] * 100:.2f}',
                     f'{th.mean_charge()[kk]:+.3f}',
                     ' '.join(f'{pk:.2f}' for _, pk in th.macro_pkas() if 0 <= pk <= 14),
                     f'{pI:.2f}' if pI is not None else '', f'{th.logd(res.logp)[kk]:.3f}', ''])
    return Response(out.getvalue(), mimetype='text/csv', headers={
        'Content-Disposition': f'attachment; filename="batch_pH{ph:.1f}.csv"'})


def main():
    if len(sys.argv) > 2 and sys.argv[1] == '--run-job':
        from rictusempra import web
        sys.exit(web.run_job(sys.argv[2]))
    purge_old_jobs()
    # pkasolver configures the root logger when it is imported: keep Werkzeug's request log on
    # its own handler so every request is not printed twice.
    import logging
    logging.getLogger('werkzeug').propagate = False
    host = os.environ.get('RICTUSEMPRA_HOST', '127.0.0.1')
    port = int(os.environ.get('RICTUSEMPRA_PORT', '5070'))
    url = f'http://{"127.0.0.1" if host == "0.0.0.0" else host}:{port}/'
    print(f'Rictusempra: open {url} in your browser (Ctrl+C to stop).')
    print(f'Jobs are stored in {JOBS_DIR}')
    if FROZEN or '--browser' in sys.argv:
        import webbrowser
        threading.Timer(1.25, lambda: webbrowser.open_new(url)).start()
    # Debug mode stays off: Werkzeug's interactive debugger would let anyone who
    # reaches the port run code.
    app.run(host=host, port=port, debug=False, threaded=True)


if __name__ == '__main__':
    main()
