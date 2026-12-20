"""Markdown manuscript -> .docx using the original manuscript as style template, then repair the package
(pandoc drops the template's ttf/png content types, which makes Word reject the file)."""
import re
import shutil
import subprocess
import sys
import zipfile

md, ref, out = sys.argv[1:4]
subprocess.run(["quarto", "pandoc", md, "-f", "markdown", "-t", "docx", f"--reference-doc={ref}", "-o", out], check=True)
zin = zipfile.ZipFile(out)
doc = zin.read("word/document.xml").decode()
rels = zin.read("word/_rels/document.xml.rels").decode()
unused = [rid for rid, t in re.findall(r'Id="(rId\d+)" Target="(media/[^"]+)"', rels) if f'r:embed="{rid}"' not in doc]
drop = set()
for rid in unused:
    m = re.search(rf'<Relationship Id="{rid}" Target="(media/[^"]+)"[^>]*/>', rels)
    if m:
        drop.add(m.group(1)); rels = rels.replace(m.group(0), "")
tmp = out + ".tmp"
with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zo:
    for it in zin.infolist():
        n = it.filename
        if n.endswith("/") or n[5:] in drop:
            continue
        data = zin.read(n)
        if n == "word/_rels/document.xml.rels":
            data = rels.encode()
        elif n == "[Content_Types].xml":
            s = data.decode()
            for ext, ct in (("ttf", "application/x-font-ttf"), ("png", "image/png")):
                if f'Extension="{ext}"' not in s:
                    s = s.replace("<Default ", f'<Default Extension="{ext}" ContentType="{ct}"/><Default ', 1)
            for t in drop:
                s = re.sub(rf'<Override PartName="/word/{re.escape(t)}"[^>]*/>', "", s)
            data = s.encode()
        elif n == "word/document.xml":
            def fix(m):
                t = re.sub(r'(w:\w+)="(-?\d+)\.\d+"', lambda k: f'{k.group(1)}="{round(float(k.group(2)))}"', m.group(0))
                return t if "w:gutter" in t else t.replace("<w:pgMar ", '<w:pgMar w:gutter="0" ', 1)
            data = re.sub(r"<w:pgMar [^>]*/>", fix, doc).encode()
        zo.writestr(n, data)
zin.close()
shutil.move(tmp, out)
print("wrote", out, "dropped", len(drop), "template images")
