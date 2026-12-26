VisionC seviye tablosu kiti
===========================

Ne yapar: VisionC'nin (0.20) bütün seviyelerini (0-5) bütün veri setlerinde koşar. Her ölçüm: sıkıştır, aç, özgün diziyle bayt bayt
karşılaştır; süre ve tepe bellek kaydedilir. Ayrıca chr21'de seviye 4 ve 5 için bellek ızgarası (-M 1G, 2G, 4G).

Veri (kendisi indirir, sha256 ile doğrular):
  - src/download_data.sh: insan chr21, chr20, chr22; fare chr19; güve mitokondrisi; E. coli; dış veriler (bakteriler, plazmit,
    SARS-CoV-2, maya, kivi). Sabit git commit'leri.
  - src/download_extra_data.sh: sinek genomu (Drosophila melanogaster, UCSC dm6) ve DNAcorpus (Pratas ve Pinho, 2018; 15 dizi).
  - T2T-CHM13 v2.0 bütün genom: T2T kitinin hazırladığı ~/visionc_t2t/HS.seq varsa o kullanılır, yoksa indirilir.

Başlatma: LEVEL_TABLE.bat'a çift tıklayın. Kesilirse yeniden başlatın: biten ölçümler atlanır.
Süre: yaklaşık 23 saat (bütün genom ~18 saat: seviye 4 ~6 saat, seviye 5 ~11 saat ve ~11 GB bellek; 0.18 ölçümüne göre. 0.19 ve 0.20'de seviye 4 ve 5 belirgin biçimde daha kısa sürer; yeni toplam süre henüz ölçülmedi). Bilgisayar şarjda olsun, uyku kapalı olsun.
Ölçüm sırasında ağır iş yapmayın; açık tarayıcı sekmeleri sorun değil (süreler yaklaşık kabul edilir, bayt sayıları etkilenmez).

Sonuç: results/LEVEL_TABLE.txt (okunur tablo), results/level_table.csv (bütün satırlar), results/machine.txt, results/data.txt,
       results/log.txt. İlerleme: results/PROGRESS.txt.

Ortam değişkenleri (isteğe bağlı): VC_SEVIYE="0 1 2 3 4 5", VC_T2T=0 (bütün genomu atla), VC_BELLEK=0 (ızgarayı atla),
VC_VERI="mito ecoli" (yalnız bu veriler), VC_TABLO_IS=çalışma klasörü (varsayılan ~/visionc_tablo; ~25 GB boş yer gerekir).

Bütün genom, seviye 5 (GENOME_LEVEL5.bat)
-----------------------------------------
Bütün insan genomunu en iyi oran seviyesiyle (-5) iki kez ölçer: önce -M 13700000000 (13,7 GB bütçe), sonra -M'siz.
0.17'den beri -M'siz ölçümde 2^31 bazdan uzun dizide doğrudan tohum dizini de açılır (~11,3 GiB); -M verilince açılmaz.
Bu yüzden iki dosya farklıdır, -M'siz olan küçüktür (her ölçüm yaklaşık 11-12 saat).
Her ölçüm sıkıştır + aç + özgün diziyle karşılaştır. WSL'de ~11-13 GB bellek kullanır (.wslconfig sınırı en az 16 GB).
Not: -M'de G ve M ikili birimlerdir (13.7G = 13,7 x 2^30 bayt = 14,7 GB); 13,7 GB için bayt olarak yazın.
Ölçüm işaretleri sürüme bağlıdır: kit yeni bir VisionC sürümüyle önceki ölçümleri atlamaz, sonuç tablosu yalnız
o sürümün satırlarını gösterir (level_table.csv hepsini tutar).
