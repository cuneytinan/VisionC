/* VisionC tarayıcı işçisi: visionc.c'nin WebAssembly derlemesini çalıştırır.
 * Program dosya okuyup yazdığını sanır; aşağıdaki küçük WASI katmanı girdiyi seçilen dosyadan parça parça okur,
 * çıktıyı bellekte 1 MB'lık sayfalarda tutar. Ağ kullanılmaz. */
'use strict';
const SAYFA = 1 << 20, OKU = 1 << 22, KUTU = 1024;
const oku = new FileReaderSync(), enc = new TextEncoder(), dec = new TextDecoder();
const BAZ = new Uint8Array(256); for (const c of 'ACGTacgt') BAZ[c.charCodeAt(0)] = 1;

class Bellek {                                  /* yazılabilir dosya: 1 MB'lık sayfalar */
  constructor() { this.s = []; this.n = 0; }
  yaz(p, a) { let i = 0; while (i < a.length) { const k = Math.floor(p / SAYFA), o = p % SAYFA, m = Math.min(SAYFA - o, a.length - i);
      while (this.s.length <= k) this.s.push(new Uint8Array(SAYFA));
      this.s[k].set(a.subarray(i, i + m), o); i += m; p += m; } if (p > this.n) this.n = p; }
  oku(p, h) { let i = 0; const son = Math.min(h.length, Math.max(0, this.n - p)); while (i < son) { const k = Math.floor(p / SAYFA), o = p % SAYFA, m = Math.min(SAYFA - o, son - i);
      h.set(this.s[k].subarray(o, o + m), i); i += m; p += m; } return i; }
  blob() { const t = Math.floor(this.n / SAYFA), k = this.n % SAYFA; return new Blob(this.s.slice(0, t).concat(k ? [this.s[t].subarray(0, k)] : []), { type: 'application/octet-stream' }); }
}
class Girdi {                                   /* yalnız okunur dosya: 4 MB'lık pencere; baz sayımı ilk geçişte */
  constructor(b, say) { this.b = b; this.n = b.size; this.w = new Uint8Array(0); this.wp = 0; this.ileri = 0; this.kutu = say ? new Float64Array(KUTU) : null; }
  oku(p, h) { let i = 0; while (i < h.length && p < this.n) {
      if (p < this.wp || p >= this.wp + this.w.length) { this.wp = p; this.w = new Uint8Array(oku.readAsArrayBuffer(this.b.slice(p, p + OKU))); if (!this.w.length) break; this.say(); }
      const o = p - this.wp, m = Math.min(h.length - i, this.w.length - o); h.set(this.w.subarray(o, o + m), i); i += m; p += m; } return i; }
  say() { if (!this.kutu || this.wp !== this.ileri) return; const w = this.w, k = this.kutu, n = this.n; let p = 0;
      while (p < w.length) { const b = Math.min(KUTU - 1, Math.floor((this.wp + p) * KUTU / n)); const son = Math.min(w.length, Math.max(p + 1, Math.ceil((b + 1) * n / KUTU) - this.wp)); let t = 0;
        for (; p < son; p++) t += BAZ[w[p]]; k[b] += t; }
      this.ileri = this.wp + w.length; }
}

let modul = null;
async function calis(args, dosyalar, satir) {
  let mem; const dv = () => new DataView(mem.buffer), u8 = () => new Uint8Array(mem.buffer);
  const fds = new Map(); let sira = 4, cikti = '', kalan = ''; const hatalar = [];
  const ad = (p, n) => dec.decode(u8().slice(p, p + n)).replace(/^[./]+/, '');
  const argv = ['visionc', ...args].map(a => enc.encode(a + '\0'));
  const vek = (v, n, f) => { const d = dv(); let t = 0; for (let i = 0; i < n; i++) { const a = d.getUint32(v + 8 * i, true), l = d.getUint32(v + 8 * i + 4, true); if (!l) continue; const m = f(u8().subarray(a, a + l)); t += m; if (m < l) break; } return t; };
  const w = {
    args_sizes_get: (c, b) => { dv().setUint32(c, argv.length, true); dv().setUint32(b, argv.reduce((t, a) => t + a.length, 0), true); return 0; },
    args_get: (p, b) => { for (const a of argv) { dv().setUint32(p, b, true); u8().set(a, b); p += 4; b += a.length; } return 0; },
    environ_sizes_get: (c, b) => { dv().setUint32(c, 0, true); dv().setUint32(b, 0, true); return 0; },
    environ_get: () => 0,
    clock_time_get: (k, _, p) => { dv().setBigUint64(p, BigInt(Math.round((k ? performance.now() : Date.now()) * 1e6)), true); return 0; },
    fd_prestat_get: (fd, p) => { if (fd !== 3) return 8; dv().setUint32(p, 0, true); dv().setUint32(p + 4, 1, true); return 0; },
    fd_prestat_dir_name: (fd, p) => { u8()[p] = 47; return 0; },
    fd_fdstat_get: (fd, p) => { u8().fill(0, p, p + 24); dv().setUint8(p, fd === 3 ? 3 : 4); dv().setBigUint64(p + 8, 0xFFFFFFFFFFFFFFFFn, true); dv().setBigUint64(p + 16, 0xFFFFFFFFFFFFFFFFn, true); return 0; },
    fd_fdstat_set_flags: () => 0,
    path_open: (d, df, p, n, of, r1, r2, ff, o) => { const a = ad(p, n); let f = dosyalar.get(a);
      if (!f || of & 8) { if (!f && !(of & 1)) return 44; f = new Bellek(); dosyalar.set(a, f); }
      fds.set(sira, { f, k: 0 }); dv().setUint32(o, sira++, true); return 0; },
    fd_close: fd => fds.delete(fd) ? 0 : 8,
    fd_seek: (fd, o, nereden, p) => { const h = fds.get(fd); if (!h) return 70; const k = Number(o) + (nereden === 1 ? h.k : nereden === 2 ? h.f.n : 0); if (k < 0) return 28; h.k = k; dv().setBigUint64(p, BigInt(k), true); return 0; },
    fd_read: (fd, v, n, p) => { const h = fds.get(fd); if (!h) return 8; const t = vek(v, n, a => { const m = h.f.oku(h.k, a); h.k += m; return m; }); dv().setUint32(p, t, true); return 0; },
    fd_write: (fd, v, n, p) => { const h = fds.get(fd); if (fd > 2 && !h) return 8;
      const t = vek(v, n, a => { if (fd > 2) { h.f.yaz(h.k, a); h.k += a.length; } else { const x = dec.decode(a.slice()); if (fd === 1) cikti += x; else { const s = (kalan + x).split('\n'); kalan = s.pop(); for (const l of s) if (!satir(l)) hatalar.push(l); } } return a.length; });
      dv().setUint32(p, t, true); return 0; },
    path_rename: (d, p, n, d2, p2, n2) => { const a = ad(p, n), f = dosyalar.get(a); if (!f) return 44; dosyalar.delete(a); dosyalar.set(ad(p2, n2), f); return 0; },
    path_unlink_file: (d, p, n) => dosyalar.delete(ad(p, n)) ? 0 : 44,
    path_remove_directory: () => 44,
    proc_exit: k => { throw { cikis: k }; },
  };
  const inst = await WebAssembly.instantiate(modul, { wasi_snapshot_preview1: w }); mem = inst.exports.memory;
  let kod = 0; const t0 = performance.now();
  try { inst.exports._start(); } catch (e) { if (e && typeof e === 'object' && 'cikis' in e) kod = e.cikis; else { kod = -1; hatalar.push(String(e && e.message || e)); } }
  if (kalan) hatalar.push(kalan);
  const r = {}; for (const m of cikti.matchAll(/(\w+)=(\S+)/g)) r[m[1]] = m[2];
  return { kod, r, hata: hatalar.join('\n').slice(-600), sn: (performance.now() - t0) / 1000, bellek: mem.buffer.byteLength };
}

/* Sıkıştırırken program her binde birde "out <bayt> ... i=<baz>" yazar. Aradaki bayt farkı, o baz aralığının maliyetidir;
 * baz sırası, ilk okumada sayılan bazlarla dosyadaki yerine çevrilir (N bölgeleri ve başlıklar yer tutar, baz tutmaz). */
function izleyici(girdi, gonder) {
  const mal = new Float32Array(KUTU); let n = 0, i0 = 0, b0 = 0, son = 0, kb = 0, once = 0;
  const yay = (i1, bayt) => { const k = girdi.kutu, top = i1 - i0; if (top <= 0) return; let i = i0;
    while (i < i1 && kb < KUTU) { const bitis = once + k[kb], m = Math.min(i1, bitis) - i; if (m > 0) { mal[kb] += bayt * m / top; i += m; } if (bitis <= i1) { once = bitis; kb++; } else break; }
    i0 = i1; };
  const satir = l => { let m;
    if ((m = /^VisionC .*?, (\d+) bases/.exec(l))) { n = +m[1]; return true; }
    if (/^ +(stream|trial) /.test(l) || !l.trim()) return true;
    if (!(m = /^(de)?compressing +([\d.]+)%/.exec(l))) return false;
    const o = / out (\d+) bytes i=(\d+)/.exec(l); if (o && girdi.kutu) { const b = +o[1], i = +o[2]; if (!b0) b0 = b; else if (b > b0) { yay(i, b - b0); b0 = b; } }
    const t = performance.now(); if (t - son > 90) { son = t; gonder({ tur: 'ilerleme', oran: +m[2] / 100, yer: kb / KUTU, mal: girdi.kutu ? mal.slice() : null }); }
    return true; };
  const bitir = boy => { if (girdi.kutu && b0 && boy > b0 && n > i0) yay(n, boy - b0); let t = 0; for (const x of mal) t += x; if (t > 0) for (let k = 0; k < KUTU; k++) mal[k] *= boy / t; return t > 0 ? mal : null; };
  return { satir, bitir };
}

onmessage = async ({ data: d }) => {
  try {
    if (d.wasm) { modul = await WebAssembly.compile(d.wasm); postMessage({ tur: 'hazir' }); return; }
    const kip = d.is === 'sikistir' ? 'c' : 'd', g = new Girdi(d.dosya, kip === 'c'), iz = izleyici(g, postMessage);
    const dosyalar = new Map([['g', g]]);
    const s = await calis(kip === 'c' ? ['c', '-' + d.seviye, 'g', 'c'] : ['d', 'g', 'c'], dosyalar, iz.satir);
    const c = dosyalar.get('c'), y = { tur: 'bitti', is: d.is, kod: s.kod, r: s.r, hata: s.hata, sn: s.sn, bellek: s.bellek };
    if (s.kod === 0 && c) {
      if (d.is === 'dogrula') { const a = new Girdi(d.asil, false), x = new Uint8Array(SAYFA); let ayni = c.n === a.n;
        for (let p = 0, k = 0; ayni && p < c.n; p += SAYFA, k++) { const m = a.oku(p, x), z = c.s[k]; for (let i = 0; i < m; i++) if (x[i] !== z[i]) { ayni = false; break; } }
        y.ayni = ayni; y.boy = a.n; }
      else { y.boy = c.n; if (kip === 'c') y.mal = iz.bitir(c.n); y.blob = c.blob(); }
    } else if (s.kod === 0) y.kod = -1;
    postMessage(y);
  } catch (e) { postMessage({ tur: 'bitti', is: d.is, kod: -1, r: {}, hata: String(e && e.message || e) }); }
};
