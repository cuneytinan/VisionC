#!/usr/bin/env bash
# Deney verilerini SABİT sürümleriyle (git commit) indirir, ACGT akışına çevirir, sha256 ile doğrular.
# Veri zip'e konmaz; bu betik her zaman aynı baytları üretir.
#
# Kullanım:  bash src/download_data.sh [hedef_klasör]        (varsayılan: ./data)
# Gerekenler: git, python3, sha256sum, GitHub erişimi
set -euo pipefail

KOD="$(cd "$(dirname "$0")" && pwd)"
HEDEF="${1:-data}"
mkdir -p "$HEDEF/kaynak"
HEDEF="$(cd "$HEDEF" && pwd)"

# getpin <repo_url> <commit> <klasör> <dosya1> [dosya2 ...]
# Depoyu klonlamadan, yalnızca istenen dosyaları o commit'ten çeker.
getpin () {
  local url=$1 commit=$2 dir=$3; shift 3
  if [ ! -d "$dir/.git" ]; then
    git init -q "$dir"
    git -C "$dir" remote add origin "$url"
  fi
  git -C "$dir" config core.sparseCheckout true
  printf '%s\n' "$@" > "$dir/.git/info/sparse-checkout"
  git -C "$dir" fetch -q --depth 1 --filter=blob:none origin "$commit"
  git -C "$dir" checkout -q -f FETCH_HEAD
}

echo "1/3 nf-core/test-datasets (insan chr21, chr20, chr22; fare chr19; güve mitokondrisi; dış veriler: bakteriler, plazmit, virüs, maya, kivi)"
getpin https://github.com/nf-core/test-datasets.git e5a49a97da999f18313b24727683506f89ddce37 \
  "$HEDEF/kaynak/nfcore" \
  /data/genomics/homo_sapiens/genome/chr21/sequence/genome.fasta \
  /data/genomics/eukaryotes/deilephila_porcellus/mito/MW539688.1.fasta \
  /data/genomics/homo_sapiens/riboseq_expression/Homo_sapiens.GRCh38.dna.chromosome.20.fa.gz \
  /data/genomics/mus_musculus/genome/chr19.fa.gz \
  /data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz \
  /data/genomics/prokaryotes/haemophilus_influenzae/genome/genome.fna.gz \
  /data/genomics/prokaryotes/candidatus_portiera_aleyrodidarum/genome/genome.fasta \
  /data/genomics/prokaryotes/plasmids/pUTI89/pUTI89.fna.gz \
  /data/genomics/sarscov2/genome/genome.fasta \
  /data/genomics/eukaryotes/saccharomyces_cerevisiae/genome/genome.fa \
  /data/genomics/eukaryotes/actinidia_chinensis/genome/chr1/genome.fasta.gz \
  /data/genomics/homo_sapiens/genome/chr22_chr22_KI270734v1_random/sequence/genome.fa.gz

echo "2/3 Canterbury büyük derlemi kopyası (E. coli)"
getpin https://github.com/nabcouwer/large.git d1473c2cec648fe68d38756ec15900e21861e9c4 \
  "$HEDEF/kaynak/canterbury" /E.coli

echo "3/3 ACGT akışına çevirme"
NF="$HEDEF/kaynak/nfcore/data/genomics"
python3 -I "$KOD/prep.py" "$NF/homo_sapiens/genome/chr21/sequence/genome.fasta" "$HEDEF/chr21.seq"
python3 -I "$KOD/prep.py" "$HEDEF/kaynak/canterbury/E.coli" "$HEDEF/ecoli.seq"
python3 -I "$KOD/prep.py" "$NF/eukaryotes/deilephila_porcellus/mito/MW539688.1.fasta" "$HEDEF/mito.seq"
python3 -I "$KOD/prep.py" "$NF/homo_sapiens/riboseq_expression/Homo_sapiens.GRCh38.dna.chromosome.20.fa.gz" "$HEDEF/chr20.seq"
python3 -I "$KOD/prep.py" "$NF/mus_musculus/genome/chr19.fa.gz" "$HEDEF/mm_chr19.seq"
# dış veriler (geliştirmede kullanılmadı; seviye tablosu ve dış doğrulama için)
python3 -I "$KOD/prep.py" "$NF/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz" "$HEDEF/b_fragilis.seq"
python3 -I "$KOD/prep.py" "$NF/prokaryotes/haemophilus_influenzae/genome/genome.fna.gz" "$HEDEF/h_influenzae.seq"
python3 -I "$KOD/prep.py" "$NF/prokaryotes/candidatus_portiera_aleyrodidarum/genome/genome.fasta" "$HEDEF/portiera.seq"
python3 -I "$KOD/prep.py" "$NF/prokaryotes/plasmids/pUTI89/pUTI89.fna.gz" "$HEDEF/plazmit_pUTI89.seq"
python3 -I "$KOD/prep.py" "$NF/sarscov2/genome/genome.fasta" "$HEDEF/sarscov2.seq"
python3 -I "$KOD/prep.py" "$NF/eukaryotes/saccharomyces_cerevisiae/genome/genome.fa" "$HEDEF/maya_chrI.seq"
python3 -I "$KOD/prep.py" "$NF/eukaryotes/actinidia_chinensis/genome/chr1/genome.fasta.gz" "$HEDEF/kivi_chr1.seq"
python3 -I "$KOD/prep.py" "$NF/homo_sapiens/genome/chr22_chr22_KI270734v1_random/sequence/genome.fa.gz" "$HEDEF/insan_chr22.seq"
# geliştirme dilimi: chr21 ACGT akışında 1.000.000. bazdan başlayan 5.000.000 baz
head -c 6000000 "$HEDEF/chr21.seq" | tail -c 5000000 > "$HEDEF/chr21_5M.seq"
# AYAR dilimi (parametreler yalnız burada ayarlanır): chr20 akışında 30.000.000. bazdan başlayan 8.000.000 baz
head -c 38000000 "$HEDEF/chr20.seq" | tail -c 8000000 > "$HEDEF/chr20_8M.seq"
# keşif örneği: chr21 akışında, random.Random(20261207) ile seçilen 10.402.220. bazdan başlayan 1.000.000 baz
head -c 11402220 "$HEDEF/chr21.seq" | tail -c 1000000 > "$HEDEF/chr21_1M_rnd.seq"

echo "Doğrulama (sha256):"
cd "$HEDEF"
sha256sum -c <<'EOF'
634829fe7eba3074f481818a448f7e504e19bdcb992d3388aad4de034739e0b2  kaynak/nfcore/data/genomics/homo_sapiens/genome/chr21/sequence/genome.fasta
727a34894a35651696b7d3592ba7ab382003f762f68d625e24179d2380a04f28  kaynak/nfcore/data/genomics/eukaryotes/deilephila_porcellus/mito/MW539688.1.fasta
9125dfd87315961ef4286f3856098069e050cc3a2abe65735fe43e69d1996f40  kaynak/canterbury/E.coli
eeab359a0e89ecc09237dbd8f1ededd0dffef331ee844ba1220810c4a3288c9b  chr21.seq
f984f7f2235ebda01b53e14cec5dbc663cdbead804cd95d43dd5237a507c1212  ecoli.seq
efde32a2203338637715309af22822d0eb55fec477f41b5c52310dc49c4f3475  mito.seq
cfd835c1109ba2ef1477e9cfac88307a44fb6f488089134458f22a705d598dc4  chr21_5M.seq
1b8cd336cc563d36595fc4148956fbafceb6441f6d8003ff2a78d7e31765d10c  kaynak/nfcore/data/genomics/homo_sapiens/riboseq_expression/Homo_sapiens.GRCh38.dna.chromosome.20.fa.gz
aa64f5018981c0cb1463ce1bbc33ed86317d25aa611abde34fe52ed068975ada  kaynak/nfcore/data/genomics/mus_musculus/genome/chr19.fa.gz
51aff5c5699e5b67ec8c1b42a3eb85ef4b23c28f70b2976832eef73fe7d24061  chr20.seq
dabee770db71f9577e16b17b18f3aace8feebb995d48ba3f05fc64cf64c674cd  mm_chr19.seq
7d7165507282fb651c217cf8fc6e5dbebea74bf10227b57a7ab2488c45f22295  chr20_8M.seq
7afb2d8b8760509dc90a21f9c59a97adb407a6700519010b54428577975f916a  chr21_1M_rnd.seq
983b00ab06545493d620ae8f3e2ae960a45e41b7e9072c57206e259747a43f57  kaynak/nfcore/data/genomics/prokaryotes/bacteroides_fragilis/genome/genome.fna.gz
f4ad6cf38445caf90f4eaa3503cee7515d497f3670112493ab9e8fe1ceba15be  kaynak/nfcore/data/genomics/prokaryotes/haemophilus_influenzae/genome/genome.fna.gz
daba6e7d3db1ab2907d50a71e12cc78ac2ac5f0ea2dc223d0c7e4f454b6651ac  kaynak/nfcore/data/genomics/prokaryotes/candidatus_portiera_aleyrodidarum/genome/genome.fasta
a942f95ed12289fe6e30abe7d75626ea5bb266df76bff74b9c1ad67ece9e7379  kaynak/nfcore/data/genomics/prokaryotes/plasmids/pUTI89/pUTI89.fna.gz
1833c8720be7a62a4f132beefb68d2cbc32c3e20bd85a8939dba178850ba1ba4  kaynak/nfcore/data/genomics/sarscov2/genome/genome.fasta
df70973809f672aa58a414fef3f01e0e465bf26f10159174a616b0dee2d458e1  kaynak/nfcore/data/genomics/eukaryotes/saccharomyces_cerevisiae/genome/genome.fa
2b0acfe77a8dd80a84b18c0b1fd7f8bec4d7deee390989282bd1fbb78b6a4d40  kaynak/nfcore/data/genomics/eukaryotes/actinidia_chinensis/genome/chr1/genome.fasta.gz
75b95824f3565dcdc6f81e09fd4742fb3b76d25c03263e2d8aac6d67c63a3f0f  kaynak/nfcore/data/genomics/homo_sapiens/genome/chr22_chr22_KI270734v1_random/sequence/genome.fa.gz
4d5ec0b981bebcbe6629f4dc23c294089cc8247ddd01d8bdb74d4b16ac3d56c5  b_fragilis.seq
678ef12c0f47ff480451b85c16e1b7a96f4ea192478c77e5cc7da9175ae339ff  h_influenzae.seq
220acd26ff47a55eeb8f6952367f53cac84da43cbc2e44826558841c6e027246  portiera.seq
4966cccce7f09029ffcdd712418d8aa844d452b206eab563a295997726f65b15  plazmit_pUTI89.seq
a2b20227b6e0915e7e7cc5ae8eeb066ff5f9be3b6aa383662cda2e2314cb771d  sarscov2.seq
3c5c06b2ccb802798265a543cc6511d954a0a64a522c3f6af05be0553d6f0a62  maya_chrI.seq
e0125c4706ec3558ea2734e742e61bffeeec0ded0e427b614966e55820e9b168  kivi_chr1.seq
652b97352df10b25c434d2a72158b274c84826bf5df468ee517abbf167395a13  insan_chr22.seq
EOF
echo "Hazır: $HEDEF"
