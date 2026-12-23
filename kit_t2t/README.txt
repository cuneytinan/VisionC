VisionC T2T kiti (kit sürümü 7: VisionC 0.14, dört ayrı iş)
JARVIS3'ün T2T sonucunu (Run56: 1,384 bit/baz) kendi bilgisayarında tekrar üretir ve VisionC'yi
JARVIS3'ün tepe belleğiyle aynı bütçede çalıştırır (VisionC önce koşarsa Run56'nın yayımlanan 13,7 GB'ı,
JARVIS3 önce koşmuşsa onun bu makinede ölçülen tepe belleği). Bütçe gerçek bellek kullanımını kapsar:
dizi, paketli kopyası ve bütün tablolar (VisionC planı yazdırır; gerçek tepe bellek planın altında kalır).
Gereken: Windows + WSL2, 32 GB RAM (JARVIS3 Run56 ~13,7 GB kullanır), C: sürücüsünde 12 GB boş yer.

0) Önce istersen SPEED_TEST.bat (ilk sefer ~15-25 dk: kurulum + ~1 GB indirme + ön işleme + iki araç
   T2T'de 2,5'er dk). Bu makinede bütün kitin kaç saat süreceğini results\SPEED_ESTIMATE.txt'ye yazar.
   Kurulum, indirme ve ön işleme saklanır; ardından START.bat bunları tekrar yapmaz.
1) İşler ayrı ayrı (önerilen sıra; her biri bitince pencere durur, sonrakine sen karar verirsin):
     1_VISIONC_COMPRESS.bat   VisionC -7 ile sıkıştırma
     2_VISIONC_DECOMPRESS.bat         VisionC açma + özgün diziyle bayt bayt karşılaştırma
     3_JARVIS3_COMPRESS.bat   JARVIS3 (Run56 ayarları) ile sıkıştırma
     4_JARVIS3_DECOMPRESS.bat         JARVIS3 açma + karşılaştırma (yalnız JARVIS3'ün doğrulaması ve açma süresi için)
     5_COMPRESS_BOTH.bat   1. ve 3. iş arka arkaya: önce VisionC, sonra JARVIS3 sıkıştırır (gece boyu bırakmak için)
   Biten iş tekrar çalıştırılırsa atlanır; bir iş, gerektirdiği önceki işi (ör. açma için sıkıştırma) önce yapar.
   Hepsini arka arkaya koşturmak için START.bat (aynı sıra).
   START.bat ya da bir iş dosyası ilk kez çalışınca:
   - WSL2 Ubuntu yoksa kurulumu başlatır (yönetici izni ister). Sonra bilgisayarı yeniden
     başlat, açılan Ubuntu penceresinde kullanıcı adı/şifre belirle, START.bat'a tekrar tıkla.
   - %UserProfile%\.wslconfig yoksa WSL bellek sınırını 24 GB yapar (varsayılan 16 GB)
     ve WSL'i bir kez kapatıp açar (açık WSL/Docker varsa kapanır). Dosya varsa dokunmaz;
     o durumda içindeki memory= değeri en az 16 GB olmalı.
2) İlk çalışmada betik önce: Ubuntu paketlerini kurar (Ubuntu şifren sorulur), JARVIS3'ün Mayıs 2024
   sürümünü ve VisionC'yi derler, 3 MB yapay dizide ikisini test eder, T2T'yi indirir, Run56 ile aynı
   ön işlemeyi yapar (hız testi bunları yaptıysa tekrarlanmaz). İşlerin süresi (kaba tahmin; gerçeğini
   hız testi ve ilerleme satırları verir):
     VisionC -7 sıkıştırma          ~6 saat (varsayılan seviye; 8 çekirdekli bir dizüstünde 0.13 ile 5 sa 41 dk ölçüldü)
     VisionC -7 açma                ~6 saat
     JARVIS3 sıkıştırma             ~7 saat (aynı dizüstünde 6 sa 53 dk ölçüldü; yayımlanan: 641 dk, i7-6700)
     JARVIS3 açma                   ~7 saat
   Uzun adımlarda dakikada bir ilerleme satırı çıkar: yüzde, hız, adımın kalan süresi ve bitiş saati, kalan
   bütün işlerin tahmini bitişi (aynısı results\PROGRESS.txt'de). Her adım bitince sonuç dosyası güncellenir; istediğin yerde durdurabilirsin.
   En yüksek oran seviyesi (-9) de istenirse Ubuntu'da:  VC_SEVIYE="7 9" bash t2t.sh hepsi  (seviyeler 0-9)
   (-9 her yönde -7'nin ~2 katı sürer; T2T parçasında kazancı yalnız %0,06 ölçüldü.)
3) Pencereyi kapatma; bilgisayar uykuya geçmesin (Ayarlar > Sistem > Güç > Uyku: Hiçbir zaman).
   Kapanırsa aynı iş dosyasını tekrar çalıştır: biten adımları atlar, yarım kalanı baştan yapar.
   Kitin VisionC'si değişmişse (eski kit sürümü çalıştırıldıysa): VisionC yeniden derlenip test edilir; önceki sürümün
   VisionC sonuçları Ubuntu'daki iş klasöründe onceki_<sürüm> klasörüne taşınır, VisionC işleri yeni sürümle yeniden
   koşar (raporda önceki sürümün satırı da durur). JARVIS3 ve veri adımları korunur.

Hızlı seviyeler (-1, -2): FAST_LEVELS.bat, kitin hazırladığı diziyi VisionC'nin hızlı seviyeleriyle sıkıştırır, açar,
karşılaştırır ve büyük girdi için birkaç dizin ayarını dener (yaklaşık 30-45 dk); sonuç results\T2T_FAST.txt.
Bunun için src\visionc.c'yi ayrı bir ikili olarak derler; kitin kendi ikilisine ve işlerine dokunmaz. Kitin bir işi
koşarken çalışmaz: önce o iş bitmeli.

Güvenlik: kit yalnız bu bilgisayarın WSL'inde çalışır; başta "Çalıştığı yer: <bilgisayar adı>" yazar. SSH ile bağlı
olunan uzak bir makinede (WSL değilse ya da SSH bağlantısı içindeyse) çalışmaz, durur.

Sonuçlar: bu klasörde results\T2T_RESULT.txt (her büyük adımdan sonra güncellenir).
Bölge bölge maliyet: results\profile\ (VisionC: binde bir noktada o ana dek yazılan bayt; JARVIS3: 5 saniyede bir okuma
konumu ve çıktı boyu) ve results\chromosomes.txt (kromozom sınırları). İki aracın genomun hangi bölgesinde ayrıştığını gösterir.
İlerleme: results\PROGRESS.txt (dakikada bir), günlük: results\log.txt.
PowerShell'den: bu klasörde  .\1_VISIONC_COMPRESS.bat  (ya da .\SPEED_TEST.bat, .\START.bat)
Ubuntu (WSL) içinden: cd /mnt/c/Users/<kullanıcı>/Downloads/VisionC/kit_t2t  ve  bash t2t.sh vc_c
   (işler: vc_c, vc_d, jarvis_c, jarvis_d; sikistir = vc_c + jarvis_c; hepsi; hiz)
İndirilenler: Ubuntu paketleri (build-essential git seqtk wget python3), JARVIS3 kaynak kodu
(github.com/cobilab/jarvis3), chm13v2.0.fa.gz (~1 GB, T2T resmi deposu
s3-us-west-2.amazonaws.com/human-pangenomics, Run56 betiğindeki adres).
