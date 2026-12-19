#!/usr/bin/env python3
# prep.py <genome.fa(.gz)> <outdir>: tokens (0..3), soft-mask, chromosome table, and the benchmark sequence file (ACGT text). Low memory (one chromosome at a time).
import sys, os, subprocess, hashlib, numpy as np
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
fa = src
if src.endswith(".gz"):
    fa = os.path.join(out, "g.fa")
    if not os.path.exists(fa): subprocess.check_call("gzip -dc '%s' > '%s.tmp' && mv '%s.tmp' '%s'" % (src, fa, fa, fa), shell=True)
raw = np.memmap(fa, dtype=np.uint8, mode="r"); n = len(raw); CH = 1 << 26
gt = np.concatenate([a + np.flatnonzero(np.asarray(raw[a:min(a + CH, n)]) == 62) for a in range(0, n, CH)])
lut = np.full(256, 255, np.uint8)
for i, c in enumerate(b"ACGT"): lut[c] = i; lut[c + 32] = i
asc = np.frombuffer(b"ACGT", dtype=np.uint8)
fs = open(os.path.join(out, "seq.u8"), "wb"); fm = open(os.path.join(out, "mask.u8"), "wb"); fh = open(os.path.join(out, "HS.seq"), "wb"); ft = open(os.path.join(out, "chrom.tsv"), "w")
off = 0; h = hashlib.sha256(); nmask = 0; ngc = 0
for k, g in enumerate(gt):
    g = int(g); head = np.asarray(raw[g:min(g + 4096, n)]); e = g + int(np.flatnonzero(head == 10)[0]); name = head[1:e - g].tobytes().decode().split()[0]
    end = int(gt[k + 1]) if k + 1 < len(gt) else n
    body = np.asarray(raw[e + 1:end]); body = body[(body != 10) & (body != 13)]
    tok = lut[body]; bad = int((tok == 255).sum())
    assert bad == 0, "non-ACGT symbols in %s: %d (annotation coordinates would shift)" % (name, bad)
    tok.tofile(fs); m = (body >= 97).astype(np.uint8); m.tofile(fm); t = asc[tok]; t.tofile(fh); h.update(t.tobytes())
    nmask += int(m.sum()); ngc += int(((tok == 1) | (tok == 2)).sum())
    ft.write("%s\t%d\t%d\n" % (name, len(tok), off)); off += len(tok)
for f in (fs, fm, fh, ft): f.close()
print("bases %d  chromosomes %d  soft-masked %.4f  GC %.4f  HS.seq sha256 %s" % (off, len(gt), nmask / off, ngc / off, h.hexdigest()))
