#!/usr/bin/env python3
"""Builds docs/index.html, the browser version of VisionC, as one self-contained page.

    pip install ziglang==0.17.1        (the compiler; WebAssembly output)
    python3 src/web/build.py

src/visionc.c is compiled as it is. The only change is the size of the output buffer (64 KB -> 1 KB), so that the page can
draw how many bytes each part of the sequence takes; the compressed files do not depend on it."""
import base64, os, subprocess, sys, tempfile
B = os.path.dirname(os.path.abspath(__file__)); K = os.path.dirname(os.path.dirname(B))
oku = lambda *p: open(os.path.join(*p), 'rb').read()
kod = oku(K, 'src', 'visionc.c').decode('utf-8'); eski = '#define HKB (1 << 16)'
assert kod.count(eski) == 1
with tempfile.TemporaryDirectory() as g:
    c, w = os.path.join(g, 'visionc.c'), os.path.join(g, 'visionc.wasm')
    open(c, 'w', encoding='utf-8', newline='\n').write(kod.replace(eski, '#define HKB (1 << 10)'))
    subprocess.run([sys.executable, '-m', 'ziglang', 'cc', '-target', 'wasm32-wasi-musl', '-O3', '-s', '-D_WASI_EMULATED_MMAN', '-lwasi-emulated-mman',
                    '-Wl,-z,stack-size=8388608', '-o', w, c, os.path.join(B, 'stub.c')], check=True)
    wasm = oku(w)
b64 = lambda b: base64.b64encode(b).decode()
s = oku(B, 'page.html').decode('utf-8'); isci = oku(B, 'worker.js').decode('utf-8'); assert '</script' not in isci
for ad, d in (('FONT1', b64(oku(B, 'font-latin.woff2'))), ('FONT2', b64(oku(B, 'font-turkish.woff2'))), ('WASM', b64(wasm)), ('EXAMPLE', b64(oku(B, 'example.bin'))), ('WORKER', isci)):
    assert s.count('@@%s@@' % ad) == 1; s = s.replace('@@%s@@' % ad, d)
os.makedirs(os.path.join(K, 'docs'), exist_ok=True)
open(os.path.join(K, 'docs', 'index.html'), 'w', encoding='utf-8', newline='\n').write(s); open(os.path.join(K, 'docs', '.nojekyll'), 'w').close()
print('docs/index.html: %d bytes (WebAssembly %d)' % (len(s.encode()), len(wasm)))
