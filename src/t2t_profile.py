#!/usr/bin/env python3
"""T2T kitinin bölge bölge maliyet kayıtlarını karşılaştırır: iki araç genomun neresinde ayrışıyor?

Kullanım: python3 src/t2t_profile.py [kit_t2t/results] [--pencere 10]     (pencere: M baz)

Okunanlar (kit 6 yazar): profile/visionc*_c.log ya da profile/visionc_<sürüm>_<seviye>.csv  (VisionC: baz, o ana dek yazılan bayt)
                         profile/jarvis3.csv  (JARVIS3: 5 sn'de bir okuma konumu ve çıktı boyu)
                         chromosomes.txt     (kromozom, başlangıç, baz)
Çıktı: kromozom başına bayt ve bit/baz (iki araç ve fark), ardından farkın en büyük olduğu pencereler.
Not: JARVIS3 girdiyi tamponla okur ve çıktıyı tamponla yazar; konum hatası ~100 bin baz, kromozom ölçeğinde önemsiz.
Ön işleme başlık harflerini de aldığı için (kromozom başına 2 baz) sınırlar birkaç on baz kayıktır.
"""
import os, re, sys


def vc_oku(p):
    t = open(p, errors='replace').read()
    if p.endswith('.csv'):
        return [tuple(map(int, l.split(','))) for l in t.split('\n')[1:] if l]
    return [(int(i), int(b)) for b, i in re.findall(r'(?:cikti|out) (\d+) (?:bayt|bytes) i=(\d+)', t)]


def j_oku(p):
    r = []
    for l in open(p).read().split('\n')[1:]:
        if l:
            _, baz, bayt = l.split(',')
            r.append((int(baz), int(bayt)))
    return r


def kum(tab, x):
    """x. baza dek yazılan bayt (doğrusal ara değer); kayıt o noktaya ulaşmadıysa None."""
    o = (0, 0)
    for i, b in tab:
        if i >= x:
            return o[1] + (b - o[1]) * (x - o[0]) / (i - o[0]) if i > o[0] else b
        o = (i, b)
    return None


def main():
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    d = a[0] if a else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'kit_t2t', 'sonuc')
    pen = 10
    if '--pencere' in sys.argv:
        pen = float(sys.argv[sys.argv.index('--pencere') + 1])
    P = os.path.join(d, 'profile')
    if not os.path.isdir(P): P = os.path.join(d, 'profil')      # 0.18 öncesi kit çıktıları
    araclar = {}
    dosyalar = sorted(os.listdir(P))
    csv_var = any(re.fullmatch(r'visionc_.*\.csv', f) for f in dosyalar)      # iş bitince kit günlükten csv çıkarır; varsa o okunur
    for f in dosyalar:
        yol = os.path.join(P, f)
        if re.fullmatch(r'visionc_.*\.csv', f) or (not csv_var and re.fullmatch(r'visionc\d_c\.log', f)):
            t = vc_oku(yol)
            if t:
                araclar['VisionC ' + f.replace('_c.log', '').replace('.csv', '').replace('visionc_', '').replace('visionc', '-')] = t
        elif f == 'jarvis3.csv':
            t = j_oku(yol)
            if t:
                araclar['JARVIS3'] = t
    if not araclar:
        print('profil kaydı yok:', P)
        return 1
    adlar = sorted(araclar, key=lambda k: k == 'JARVIS3')      # VisionC önce: fark = VisionC - JARVIS3
    krom = []
    kp = os.path.join(d, 'chromosomes.txt')
    if not os.path.exists(kp): kp = os.path.join(d, 'kromozomlar.txt')   # 0.18 öncesi kit çıktıları
    if os.path.exists(kp):
        for l in open(kp).read().split('\n')[1:]:
            s = l.split('\t')
            if len(s) == 3 and s[1].isdigit():
                krom.append((s[0], int(s[1]), int(s[2])))
    son = {k: v[-1][0] for k, v in araclar.items()}
    print('kayıtların ulaştığı konum (M baz): ' + ' · '.join(f'{k} {v / 1e6:.0f}' for k, v in son.items()))
    bas = f"{'bölge':<8}{'M baz':>8}" + ''.join(f'{k[:16]:>18}' for k in adlar)
    if len(adlar) == 2:
        bas += f"{'fark (bayt)':>14}{'fark %':>9}"
    print('\n' + bas)

    def satir(ad, x0, x1):
        # kayıt bölgenin sonuna birkaç adım kala bitiyorsa (binde birlik örnekleme) bölge kaydın bittiği yere kadar alınır
        son_ortak = min(son.values())
        if x1 > son_ortak >= x0 + 0.9 * (x1 - x0):
            x1 = son_ortak
        v = []
        for k in adlar:
            b0, b1 = kum(araclar[k], x0), kum(araclar[k], x1)
            v.append(None if b0 is None or b1 is None else b1 - b0)
        s = f'{ad:<8}{(x1 - x0) / 1e6:8.1f}' + ''.join(f'{"-":>18}' if b is None else f'{8 * b / (x1 - x0):18.4f}' for b in v)
        if len(adlar) == 2 and None not in v:
            s += f'{v[0] - v[1]:14.0f}{100 * (v[0] - v[1]) / v[1]:+9.2f}'
        return s, v

    for ad, x0, n in krom:
        print(satir(ad, x0, x0 + n)[0])
    N = min(son.values())
    print(satir('ortak', 0, N)[0])
    if len(adlar) == 2:
        w = pen * 1e6
        fark = []
        x = 0
        while x + w <= N:
            _, v = satir('', x, x + w)
            if None not in v:
                fark.append((v[0] - v[1], x, v))
            x += w
        fark.sort()
        print(f'\n{adlar[0]} en çok geride kaldığı {pen:g} M bazlık pencereler (bit/baz; fark = {adlar[0]} - {adlar[1]}, bayt):')
        for f_, x, v in fark[::-1][:12]:
            kr = next((k for k, x0, n in krom if x0 <= x < x0 + n), '?')
            print(f'  {x / 1e6:7.0f}-{(x + w) / 1e6:<7.0f} {kr:<6} {8 * v[0] / w:8.4f} {8 * v[1] / w:8.4f} {f_:+12.0f}')
        print(f'{adlar[0]} en çok önde olduğu pencereler:')
        for f_, x, v in fark[:8]:
            kr = next((k for k, x0, n in krom if x0 <= x < x0 + n), '?')
            print(f'  {x / 1e6:7.0f}-{(x + w) / 1e6:<7.0f} {kr:<6} {8 * v[0] / w:8.4f} {8 * v[1] / w:8.4f} {f_:+12.0f}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
