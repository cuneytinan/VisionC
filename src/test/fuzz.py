"""VisionC bulanık testi (fuzz): rastgele FASTA benzeri / ikili dosyalar ve bozulmuş .vc dosyaları.

1) Gidiş-dönüş: her üretilen dosya sıkıştırılıp açılır, bayt bayt aynı olmalı. Sıkıştırma seçenekleri de rastgeledir
   (seviye, model bileşenlerinin alanları, hızlı çekirdeğin açık ayarları): başlıktaki ayar bloğunun bütün yolları
   ve bozuk hâlleri denenir.
2) Bozuk dosya: geçerli .vc dosyalarının baytları değiştirilir / kesilir / sonuna çöp eklenir. Açıcı ya 1 ya 2 ile
   çıkmalı; 0 ile çıktıysa çıktı özgün dosyayla aynı olmalı. Çökme (sinyal) ya da temizleyici iletisi hatadır.
Kullanım: python3 fuzz.py visionc_ikilisi [adet=500] [tohum=1]
"""
import os
import random
import subprocess
import sys
import tempfile

ikili = os.path.abspath(sys.argv[1])
adet = int(sys.argv[2]) if len(sys.argv) > 2 else 500
tohum = int(sys.argv[3]) if len(sys.argv) > 3 else 1
rng = random.Random(tohum)
IUPAC = 'RYKMSWBDHVN'


def satirlar(s, rng):
    """Bir dizi parçasını rastgele satır düzeniyle böl."""
    w = rng.choice([1, 7, 50, 60, 61, 70, 80, 100, 1000, 10 ** 9])
    out = [s[i:i + w] for i in range(0, len(s), w)] or ['']
    if rng.random() < 0.1:                      # düzensiz satırlar
        out = []
        i = 0
        while i < len(s):
            k = rng.randint(0, 120)
            out.append(s[i:i + k])
            i += k
    if rng.random() < 0.15:
        out += [''] * rng.randint(1, 3)          # sonda boş satırlar
    return out


def dizi(rng, n):
    parca = []
    while sum(map(len, parca)) < n:
        r = rng.random()
        k = rng.randint(1, 400)
        if r < 0.6:
            parca.append(''.join(rng.choice('ACGT') for _ in range(k)))
        elif r < 0.75:
            parca.append(''.join(rng.choice('acgt') for _ in range(k)))
        elif r < 0.85:
            parca.append(rng.choice('Nn') * k)
        elif r < 0.95:
            parca.append(''.join(rng.choice(IUPAC + IUPAC.lower()) for _ in range(rng.randint(1, 5))))
        else:
            parca.append(''.join(chr(rng.randint(0, 255)) for _ in range(rng.randint(1, 4))))
    return ''.join(parca)[:n]


def fasta(rng):
    kayit = []
    for _ in range(rng.choice([0, 1, 1, 2, 3, 10])):
        bas = '>' + ''.join(rng.choice('abcXYZ0123456789 |_:.') for _ in range(rng.randint(0, 60)))
        kayit.append(bas)
        kayit += satirlar(dizi(rng, rng.choice([0, 1, 5, 100, 3000, 20000])), rng)
    if rng.random() < 0.2:
        kayit = satirlar(dizi(rng, rng.randint(0, 5000)), rng) + kayit   # başlıksız başlangıç
    son = rng.random()
    crlf = rng.random() < 0.3
    karisik = rng.random() < 0.15
    out = []
    for s in kayit:
        e = '\r\n' if (crlf ^ (karisik and rng.random() < 0.5)) else '\n'
        out.append(s + e)
    t = ''.join(out)
    if son < 0.3 and t:                           # son satır sonu yok
        t = t[:-2] if t.endswith('\r\n') else t[:-1]
    return t.encode('latin-1')


def ozel(rng):
    secenek = [
        b'', b'\n', b'\r', b'\r\n', b'>', b'>\n', b'>\r\n>\n', b'\r>x\n', b'ACGT\r', b'ACGT\r\r\n', b'\n\n\nACGT',
        b'>a\n>b\n>c', b'N' * 5000, b'n' * 3 + b'A', b'>x\nACGT\n\n\n>y\nacgtNNNN\r\n',
        bytes(rng.randint(0, 255) for _ in range(rng.randint(1, 3000))),
        bytes(rng.choice(b'ACGT\n') for _ in range(rng.randint(1, 3000))),
        bytes(rng.choice(b'ACGTacgtNn>\r\n -') for _ in range(rng.randint(1, 3000))),
        ''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(4000)).encode(),   # protein
    ]
    return rng.choice(secenek)


def kos(*a, ortam=None):
    return subprocess.run([ikili, *a], capture_output=True, env=dict(os.environ, **ortam) if ortam else None)


def secenek(rng):
    """Rastgele sıkıştırma seçenekleri: (argümanlar, ortam değişkenleri)."""
    a, e = [], {}
    sv = None
    if rng.random() < 0.3:
        sv = rng.choice([0, 1, 2, 3, 4, 5])
    elif rng.random() < 0.3:
        sv = rng.choice([0, 1, 2, 3])                                 # 2 bit ve hızlı çekirdek yolları sık sınansın
    if sv is not None:
        a.append('-' + str(sv))
    elif rng.random() < 0.85:
        a.append('-5')                                                # 0.16'dan beri bayraksız = -2; ana model yolu eskisi gibi sık sınansın
    if sv in (1, 2, 3) and rng.random() < 0.6:                        # hızlı çekirdeğin açık ayar alanları (başlıkta kimlik 0; güçlü çekirdekte 6)
        e['DNACM_HCM'] = ','.join(str(rng.choice([1, 2, 3, 5, 8, 10, 13, 16, 24, 32])) for _ in range(rng.randint(1, 4)))
        e['DNACM_HHB'] = str(rng.randint(12, 16))
        e['DNACM_HNP'] = str(rng.randint(0, 8))
        rk = rng.randint(8, 32)
        dw = rng.randint(1, 32)
        e['DNACM_HRK'] = str(rk)
        e['DNACM_HIB'] = str(rng.randint(12, 16))
        e['DNACM_HVT'] = str(rng.randint(1, 32))
        e['DNACM_HDW'] = str(dw)
        e['DNACM_HDT'] = str(rng.randint(0, dw))
        e['DNACM_HRC'] = str(rng.randint(0, 1))
        e['DNACM_HXCM'] = str(rng.randint(0, 1))
        e['DNACM_HAGAC'] = str(rng.randint(0, 2))
        e['DNACM_HLIM'] = str(rng.randint(1, 15))
        e['DNACM_HCL'] = str(rng.choice([0, 1, 24, 100, 2047]))
        e['DNACM_HMSH'] = str(rng.randint(8, 24))
        e['DNACM_HSMR'] = str(rng.randint(1, 12))
        if int(e['DNACM_HNP']) > 0 and rk <= 30 and rng.random() < 0.5:   # + tohum deseni (kimlik 4); ağırlık = tohum k
            ac = rng.randint(rk + 1, 32)
            ic = [1] * (rk - 2) + [0] * (ac - rk); rng.shuffle(ic)
            e['DNACM_HSP'] = '1' + ''.join(map(str, ic)) + '1'
        if sv == 3 or rng.random() < 0.3:                             # güçlü çekirdeğin alanları (kimlik 6): yuva, ek bayraklar, SSE bağlamı
            e['DNACM_HNP'] = str(rng.randint(1, 16))
            if 'DNACM_HSP' in e and int(e['DNACM_HNP']) == 0: del e['DNACM_HSP']
            if rng.random() < 0.8: e['DNACM_HS'] = str(rng.choice([1, 2, 3, 4, 5, 8, 16]))
            if rng.random() < 0.8: e['DNACM_HEK'] = str(rng.randint(0, 31))
            if rng.random() < 0.5: e['DNACM_HSSEB'] = str(rng.randint(2, 8))
            if 'DNACM_HS' not in e and 'DNACM_HEK' not in e and 'DNACM_HSSEB' not in e and sv != 3: e['DNACM_HS'] = '4'
    elif sv == 3 and rng.random() < 0.5:                              # seviye 3'ün varsayılanı + elle desen / ek bayraklar
        if rng.random() < 0.5:
            ac = rng.randint(13, 32)
            ic = [1] * 10 + [0] * (ac - 12); rng.shuffle(ic)
            e['DNACM_HSP'] = '0' if rng.random() < 0.2 else '1' + ''.join(map(str, ic)) + '1'
        if rng.random() < 0.5: e['DNACM_HEK'] = str(rng.randint(0, 31))
    elif sv == 2 and rng.random() < 0.5:                              # seviye 2'nin varsayılanı + tohum deseni (kimlik 3); ağırlık 12
        if rng.random() < 0.2:
            e['DNACM_HSP'] = '0'
        else:
            ac = rng.randint(13, 32)
            ic = [1] * 10 + [0] * (ac - 12); rng.shuffle(ic)
            e['DNACM_HSP'] = '1' + ''.join(map(str, ic)) + '1'
    if rng.random() < 0.1:
        a += ['-M', rng.choice(['1.2G', '1300M', '1500000000'])]   # bellek bütçesi yolu (T2T kiti bunu kullanır)
    if rng.random() < 0.3:
        e['DNACM_OZ'] = str(rng.randint(0, 2047))                       # 512 = düzeltme tablosu, 1024 = kodon modeli
        e['DNACM_YER'] = str(rng.choice([1, 2]))
        e['DNACM_YR'] = ','.join(str(rng.randint(0, 15)) for _ in range(5))
        for ad in ('DNACM_HAR', 'DNACM_HAR2', 'DNACM_GCR'):
            e[ad] = str(rng.randint(1, 15))
        for ad in ('DNACM_HAE', 'DNACM_HAE2', 'DNACM_GCE'):
            e[ad] = ','.join(map(str, sorted(rng.randint(0, 65536) for _ in range(3))))
    if rng.random() < 0.4:                                              # doğrulamalı aday alanları (biçim 7) ve tohum ayarları
        e['DNACM_DGVT'] = str(rng.choice([0, 1, 12, 16, 18, 20, 22, 26, 32]))
        e['DNACM_DGNT'] = str(rng.randint(0, 8))
        e['DNACM_DGM0'] = str(rng.randint(0, 32))
        e['DNACM_DGGAMQ'] = str(rng.choice([0, 1000, 19660, 65536, 262144]))
        e['DNACM_DGLMAXQ'] = str(rng.choice([0, -65536, -300000, -6531176]))
        if rng.random() < 0.5:
            e['DNACM_K2'] = str(rng.choice([0, 12, 14, 16, 20, 24]))
        if rng.random() < 0.5:
            e['DNACM_RK'] = str(rng.randint(8, 14))
            e['DNACM_R1B'] = str(rng.choice([16, 17, 18]))
            e['DNACM_S11'] = str(rng.choice([1, 4, 16, 32]))
        if rng.random() < 0.6:                                          # tohum deseni (biçim 7): bitişik ya da rastgele aralıklı
            if rng.random() < 0.2:
                e['DNACM_SP'] = '0'
            else:
                ag = rng.randint(8, 14); ac = rng.randint(ag + 1, 32)
                ic = [1] * (ag - 2) + [0] * (ac - ag); rng.shuffle(ic)
                e['DNACM_SP'] = '1' + ''.join(map(str, ic)) + '1'           # RK = 1 sayısı (DNACM_RK'yi ezer)
                e['DNACM_R1B'] = str(rng.choice([16, 17, 18, 20]))
    return a, e


def temizleyici(r):
    e = r.stderr.decode('latin-1')
    return 'Sanitizer' in e or 'runtime error' in e


hata = 0
gecerli = []
with tempfile.TemporaryDirectory() as d:
    g, v, o = (os.path.join(d, x) for x in ('g', 'g.vc', 'o'))
    for i in range(adet):
        veri = fasta(rng) if rng.random() < 0.75 else ozel(rng)
        with open(g, 'wb') as f:
            f.write(veri)
        sa, se = secenek(rng)
        r = kos('c', '-q', *sa, g, v, ortam=se)
        if r.returncode != 0 or temizleyici(r):
            print('SIKISTIRMA HATASI', i, sa, se, r.returncode, r.stderr[-300:])
            hata += 1
            continue
        r = kos('d', '-q', v, o)
        if r.returncode != 0 or temizleyici(r) or open(o, 'rb').read() != veri:
            print('GIDIS-DONUS HATASI', i, sa, se, r.returncode, r.stderr[-300:])
            with open(os.path.join(os.path.dirname(ikili), f'bulanik_hata_{tohum}_{i}.bin'), 'wb') as f:
                f.write(veri)
            hata += 1
            continue
        if len(gecerli) < 40 and rng.random() < 0.2:
            gecerli.append((veri, open(v, 'rb').read()))
    bozuk = 0
    for veri, paket in gecerli:
        for _ in range(15):
            p = bytearray(paket)
            t = rng.random()
            if t < 0.5 and p:
                for _ in range(rng.randint(1, 3)):
                    p[rng.randrange(len(p))] = rng.randrange(256)
            elif t < 0.75:
                p = p[:rng.randrange(len(p) + 1)]
            else:
                p += bytes(rng.randrange(256) for _ in range(rng.randint(1, 50)))
            with open(v, 'wb') as f:
                f.write(p)
            if os.path.exists(o):
                os.remove(o)
            r = kos('d', '-q', v, o)
            bozuk += 1
            if temizleyici(r) or r.returncode not in (0, 1, 2) or r.returncode < 0:
                print('BOZUK DOSYADA COKME', r.returncode, r.stderr[-300:])
                hata += 1
            elif r.returncode == 0 and open(o, 'rb').read() != veri:
                print('BOZUK DOSYA YANLIS ACILDI VE FARK EDILMEDI')
                hata += 1
            elif r.returncode != 0 and os.path.exists(o):
                print('HATALI ACMADA CIKTI DOSYASI KALDI')
                hata += 1
print(f'bulanik: {adet} gidis-donus, {bozuk} bozuk dosya; hata {hata}')
sys.exit(1 if hata else 0)
