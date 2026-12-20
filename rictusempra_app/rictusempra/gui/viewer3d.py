"""Offline 3D viewer (3Dmol.js bundled, rendered by QtWebEngine)."""
from __future__ import annotations

import json
from pathlib import Path

from PySide6.QtCore import QUrl
from PySide6.QtWebEngineCore import QWebEngineSettings
from PySide6.QtWebEngineWidgets import QWebEngineView

ASSETS = Path(__file__).resolve().parent / "assets"

_HTML = """<!doctype html><html><head><meta charset="utf-8">
<script src="3Dmol-min.js"></script>
<style>html,body{margin:0;height:100%;overflow:hidden;background:#fff;font-family:Segoe UI,sans-serif}
#v{width:100%;height:100%;position:relative}
#lbl{position:absolute;left:10px;top:8px;z-index:10;font-size:12px;color:#333;background:rgba(255,255,255,.8);padding:3px 6px;border-radius:4px}</style>
</head><body><div id="lbl"></div><div id="v"></div>
<script>
var viewer = $3Dmol.createViewer('v', {backgroundColor:'white'});
function showLigand(sdf, label){
  viewer.clear(); viewer.addModel(sdf,'sdf');
  viewer.setStyle({}, {stick:{radius:0.17, colorscheme:'Jmol'}, sphere:{scale:0.22, colorscheme:'Jmol'}});
  labelCharges(); viewer.zoomTo(); viewer.render(); document.getElementById('lbl').innerText = label||'';
}
function labelCharges(){
  var atoms = viewer.selectedAtoms({});
  atoms.forEach(function(a){ if(a.properties && a.properties.charge){} });
}
function showComplex(pdb, sdf, label, pocket){
  viewer.clear();
  var p = viewer.addModel(pdb,'pdb');
  p.setStyle({}, {cartoon:{color:'#B8C4D6', opacity:0.55}});
  pocket.forEach(function(r){
    var sel = {chain:r[0], resi:r[1]};
    p.setStyle(sel, {cartoon:{color:'#B8C4D6', opacity:0.55}, stick:{radius:0.13, colorscheme:'Jmol'}});
    viewer.addLabel(r[2], {fontSize:10, fontColor:'#333', backgroundOpacity:0.0, inFront:true}, {chain:r[0], resi:r[1], atom:'CA'});
  });
  var l = viewer.addModel(sdf,'sdf');
  l.setStyle({}, {stick:{radius:0.22, colorscheme:'greenCarbon'}});
  viewer.zoomTo({model:l}); viewer.zoom(0.55); viewer.render();
  document.getElementById('lbl').innerText = label||'';
}
</script></body></html>"""


class Viewer3D(QWebEngineView):
    def __init__(self, parent=None):
        super().__init__(parent)
        s = self.settings()
        s.setAttribute(QWebEngineSettings.LocalContentCanAccessFileUrls, True)
        s.setAttribute(QWebEngineSettings.LocalContentCanAccessRemoteUrls, False)
        self._ready = False
        self._pending = None
        self.loadFinished.connect(self._loaded)
        self.setHtml(_HTML, QUrl.fromLocalFile(str(ASSETS) + "/"))

    def _loaded(self, ok):
        self._ready = ok
        if self._pending:
            self.page().runJavaScript(self._pending)
            self._pending = None

    def _run(self, js):
        if self._ready:
            self.page().runJavaScript(js)
        else:
            self._pending = js

    def show_ligand(self, sdf: str, label: str = ""):
        self._run(f"showLigand({json.dumps(sdf)}, {json.dumps(label)});")

    def show_complex(self, pdb: str, sdf: str, label: str = "", pocket: list | None = None):
        """pocket: [(chain, resnum, 'GLU353'), ...] shown as sticks + labels."""
        self._run(f"showComplex({json.dumps(pdb)}, {json.dumps(sdf)}, {json.dumps(label)}, {json.dumps(pocket or [])});")
