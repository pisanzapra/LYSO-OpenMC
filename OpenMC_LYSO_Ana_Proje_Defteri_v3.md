# OpenMC LYSO 24×24 Dedektör Dizisi — Ana Proje Defteri

**Sürüm:** 3.0  
**Son güncelleme:** 22 Aralık 2026  
**Proje:** ITU Nükleer Araştırmalar — 511 keV gama ışınları altında LYSO dizisinde enerji depolanması  
**Yazılım:** OpenMC 0.16.0 / Python / Ubuntu 22.04 / Conda ortamı `openmc-env`

> Bu belge, önceki teknik notların yerine geçen kapsamlı ana proje kaydıdır. Eski sonuçları silmez; geçersiz veya yalnızca ön test niteliğindeki koşuları ayrıca işaretler. Yeni sonuçlar geldikçe bu belge güncellenmelidir.

### v3 değişiklik özeti (22 Aralık 2026)

v2 dosyası (`OpenMC_LYSO_Ana_Proje_Defteri_v2.md`) değiştirilmeden saklanmıştır. v3'te:

1. **Sayısal doğrulama:** v2'deki bütün sayılar statepoint dosyalarından yeniden hesaplandı; hepsi birebir tuttu. CSV'ler statepoint'lerle hücre hücre aynı.
2. **Seed bulgusu:** Eski koşuların hepsi OpenMC varsayılanı `seed = 1` ile koşulmuştu. 100k koşusu 1M'in, point 1M koşusu 10M'in alt kümesidir; guard-ring ve referans koşusu korelasyonludur. Bağımsızlık varsayan σ tabanlı karşılaştırmalar (§6.1, §7.4–7.6) bağımsız seed'li yeni koşularla yenilendi.
3. **Yeniden üretim:** Ortak model kodu (`Verification_v3/lyso_model.py`) eski statepoint'leri bit düzeyinde (bağıl fark ≤ 5·10⁻¹⁶) yeniden üretti; fizik varsayımları değişmedi.
4. **Guard-ring yorumu düzeltildi:** Guard kristalleri de aydınlatıldığında kenar düşüşü büyük ölçüde kaybolur. Kenar düşüşü, dizinin değil **aydınlatılan alanın** sınırından kaynaklanır (§7.8). v2'deki “yalnızca sonlu dizi sınırına bağlanamaz” sonucu yerine bu sonuç kullanılmalıdır.
5. **Dosya düzeni:** §9 gerçek dosya konumlarıyla düzeltildi; yanlış adlandırılmış ve kopya dosyalar işaretlendi.

---

## 1. Projenin amacı ve araştırma soruları

Bu çalışmanın amacı, 511 keV gama fotonlarının 24×24 LYSO sintilatör kristali dizisi içindeki taşınımını ve kristallerde bıraktığı enerjiyi OpenMC Monte Carlo parçacık taşınım kodu ile incelemektir.

Ana sorular:

1. Uniform paralel (flood-field) foton aydınlatması altında 576 kristalde enerji depolanması nasıl dağılır?
2. İzotropik noktasal kaynak kullanıldığında merkez-kenar dağılımı nasıl değişir?
3. Kaynak geometrisi enerji depolanmasının uzaysal şeklini nasıl etkiler?
4. Monte Carlo geçmiş sayısı arttıkça istatistiksel belirsizlik nasıl değişir?
5. Sonlu 24×24 dizinin kenarındaki olası geometrik etki, çevreye ek kristaller eklenerek (guard ring) değişiyor mu?

### Kapsam dışında bırakılanlar

Mevcut OpenMC modeli aşağıdakileri doğrudan hesaplamaz:

- Optik sintilasyon fotonlarının üretimi ve taşınımı,
- ESR reflektör ve optik yüzey davranışı,
- Işık kılavuzu,
- SiPM mikrohücreleri, foton algılama verimi ve doygunluk,
- Elektronik gürültü, yükselteç ve şekillendirme,
- Anger logic / konum rekonstrüksiyonu,
- Pulse-height (darbe yüksekliği) spektrumu ve enerji çözünürlüğü,
- Tungsten kolimatör.

Dolayısıyla bu çalışma bir **gama taşınımı ve hücre bazında enerji depolanması** çalışmasıdır; optik veya elektronik dedektör cevabı simülasyonu değildir.

> Not (v3): Pulse-height spektrumları (Cs-137, Na-22, Geant4 kıyası) ayrı bir aşamada `Energy_Spectra/` klasöründe çalışılmış ve sunumu hazırlanmıştır. O aşama bu defterin kapsamı dışındadır; bu defterdeki sonuçlar yalnızca `heating` tally'sine aittir.

---

## 2. Fiziksel model ve geometri

### 2.1 Ana dedektör

| Özellik | Değer |
|---|---:|
| Kristal sayısı | 24×24 = 576 |
| Bir kristalin boyutu | 1.8 × 1.8 × 6 mm³ |
| Bir kristalin OpenMC boyutu | 0.18 × 0.18 × 0.60 cm³ |
| Dizi genişliği | 43.2 × 43.2 mm² |
| Dizi merkezi | (0, 0) |
| X ve Y sınırları | −21.6 mm … +21.6 mm |
| Kristal z aralığı | 0 … 6 mm |
| Kristal malzemesi | LYSO |
| Yoğunluk | 7.1 g/cm³ |

Kristaller ayrı OpenMC `Cell` nesneleridir. Böylece her kristal için ayrı `heating` tally alınabilir. Mevcut ana modelde kristaller doğrudan bitişiktir; aralarında ESR veya hava boşluğu modellenmemiştir.

Dizi genişliği:

\[
W=Np
\]

Burada \(N=24\), kristal adımı/boyutu \(p=1.8\ \mathrm{mm}\). Dolayısıyla:

\[
W=24\times1.8=43.2\ \mathrm{mm}
\]

Yarı genişlik:

\[
a=\frac{W}{2}=21.6\ \mathrm{mm}=2.16\ \mathrm{cm}
\]

### 2.2 Kristal koordinatları

Python kodunda uzunluklar cm cinsindedir. Genel olarak satır `row`, sütun `col` için:

\[
x_0=-\frac{Np}{2}+col\cdot p,\qquad x_1=x_0+p
\]

\[
y_0=-\frac{Np}{2}+row\cdot p,\qquad y_1=y_0+p
\]

Kristal merkezi:

\[
x_c=-\frac{Np}{2}+(col+\frac12)p
\]

\[
y_c=-\frac{Np}{2}+(row+\frac12)p
\]

CSV çıktısındaki konumlar mm cinsine çevrilir. İlk satır/sütunun merkezi yaklaşık (−20.7, −20.7) mm'dir.

### 2.3 LYSO malzemesi

Kodda kullanılan yoğunluk ve kütle kesirleri:

| Element | Kütle kesri |
|---|---:|
| Lu | 0.7144 |
| Y | 0.0403 |
| Si | 0.0637 |
| O | 0.1816 |
| Toplam | 1.0000 |

Yoğunluk:

\[
\rho=7.1\ \mathrm{g/cm^3}
\]

Bu değerler Ce katkısı ihmal edilerek nominal Lu/Y oranına dayalı yaklaşık LYSO bileşimidir. Üretici sertifikasıyla doğrulanmış gerçek kristal bileşimi gibi sunulmamalıdır.

Kütle kesri tanımı:

\[
w_i=\frac{m_i}{\sum_j m_j}
\]

Burada \(m_i\), karışımdaki i elementinin kütlesidir. OpenMC'de `percent_type="wo"` kullanılması, verilen sayıların ağırlık/kütle kesri olarak yorumlanmasını sağlar.

---

## 3. Kaynak geometrileri

İki kaynak konfigürasyonu karşılaştırılır. Her iki durumda da foton enerjisi 511 keV'dir. Bu enerji Na-22 pozitron yok oluşu ile ilişkili 511 keV fotonları temsil eder. Model, Na-22 bozunma zincirini ve iki fotonlu eşzamanlı emisyonu ayrıntılı biçimde simüle etmez; monoenerjetik 511 keV foton kaynağı kullanır.

### 3.1 Uniform flood-field — paralel kaynak

- Kaynak ince bir kutu/düzlem içinde, yaklaşık \(z=-5\ \mathrm{cm}\).
- X-Y alanı ana 24×24 dizinin alanını kapsar: −2.16 … +2.16 cm.
- Yön: +Z, yani `(0, 0, 1)`.
- Enerji: 511 keV.
- Kaynak parçacıkları X-Y alanında uniform örneklenir.

Bu, **uniform paralel foton aydınlatmasıdır**. Merkezde Gaussian tepe beklenmez. İdeal durumda yaklaşık uniform aydınlatma beklenir; kristal etkileşimleri, ikincil elektron taşınımı, sonlu geometri ve Monte Carlo istatistiği küçük farklılıklar oluşturabilir.

Kaynak kutusunun ince z kalınlığı (örneğin −5.001 ile −4.999 cm) pratikte düzlemsel kaynak örneklemesi sağlar.

### 3.2 Point source — izotropik noktasal kaynak

- Konum: \((0,0,-5\ \mathrm{cm})\).
- Yön: izotropik, tüm katı açıya.
- Enerji: 511 keV.
- Fotonların yalnızca bir bölümü kristal dizisine doğru ilerler.

Bu nedenle kaynak parçacığı başına tally, flood-field koşusundan çok daha küçüktür. Bu iki kaynak türünün mutlak `eV/source particle` değerleri doğrudan aynı aydınlatma koşuluymuş gibi karşılaştırılmamalıdır.

### 3.3 Noktasal kaynağın ideal geometrik fluence denklemi

Kaynak-düzlem mesafesi \(d\), kaynak ekseninden radyal uzaklık \(r\) ise ideal noktasal izotropik kaynaktan düzleme gelen akı/fluence için:

\[
\Phi(r)\propto\frac{d}{(d^2+r^2)^{3/2}}
\]

Bu ifade geometrik katı açı/projeksiyon faktöründen gelir. Gaussian fonksiyon değildir. Gerçek kristal tally'si bu ideal ifadeyle birebir aynı olmak zorunda değildir; foton etkileşimleri, kristal hacmi, ikincil elektronlar ve sonlu hücre boyutları da rol oynar.

---

## 4. OpenMC Python model kodu — bölüm bölüm ne yapıyor?

Bu bölüm, `lyso_array_511keV_1M.py` flood-field modelinin ve guard-ring varyantının temel kod bloklarını açıklar.

### 4.1 `import openmc`

```python
import openmc
```

OpenMC Python API'sini içe aktarır. Geometri, malzeme, kaynak, ayarlar, tally ve model nesneleri bu kütüphane ile oluşturulur.

### 4.2 Malzeme tanımı

```python
lyso = openmc.Material(name="LYSO")
lyso.add_element("Lu", 0.7144, percent_type="wo")
lyso.add_element("Y", 0.0403, percent_type="wo")
lyso.add_element("Si", 0.0637, percent_type="wo")
lyso.add_element("O", 0.1816, percent_type="wo")
lyso.set_density("g/cm3", 7.1)
materials = openmc.Materials([lyso])
```

- `Material`: yeni bir malzeme tanımlar.
- `add_element`: malzemenin elementlerini ekler.
- `percent_type="wo"`: değerlerin ağırlık/kütle kesri olduğunu belirtir.
- `set_density`: yoğunluğu g/cm³ cinsinden ayarlar.
- `Materials`: modelde kullanılacak malzemeleri koleksiyon hâline getirir.

### 4.3 Geometri parametreleri ve döngüler

```python
N = 24
pixel_size = 0.18
crystal_height = 0.60

array_width = N * pixel_size
half_width = array_width / 2
```

- `N`: bir kenardaki kristal sayısı.
- `pixel_size`: kristalin X ve Y boyutu, cm.
- `crystal_height`: Z boyutu, cm.
- `array_width`: tüm dizinin kenar uzunluğu.
- `half_width`: dizinin merkezden kenara uzaklığı.

```python
z_bottom = openmc.ZPlane(z0=0.0)
z_top = openmc.ZPlane(z0=crystal_height)
```

Kristalin alt ve üst yüzeylerini tanımlayan düzlemlerdir.

```python
for row in range(N):
    for col in range(N):
        ...
```

İç içe iki döngü 24×24 ayrı kristal hücresi üretir. Her döngü adımında X/Y sınır düzlemleri ve hücre bölgesi oluşturulur.

```python
region = (
    +x_min & -x_max &
    +y_min & -y_max &
    +z_bottom & -z_top
)
```

OpenMC yüzey işaretleri önemlidir:
- `+x_min`: x, alt X düzleminin pozitif tarafında.
- `-x_max`: x, üst X düzleminin negatif tarafında.
- `&`: mantıksal VE / kesişim.
- Aynı işlem Y ve Z için uygulanır.

Böylece dikdörtgen prizma biçimindeki kristal hacmi tanımlanır.

```python
cell = openmc.Cell(name=..., fill=lyso, region=region)
```

Bir geometri hücresi oluşturur; bu hücre LYSO ile doldurulur ve tanımlanan hacmi kaplar. `crystal_cells` listesi tüm kristal hücrelerini saklar.

### 4.4 Dizi zarfı ve dünya hücresi

`array_region`, bütün kristal dizisini çevreleyen tek bir geometrik zarfı tanımlar. Dünya hücresi:

```python
world_cell = openmc.Cell(
    name="World",
    fill=None,
    region=world_region & ~array_region
)
```

- `fill=None`: boş/void bölge.
- `~array_region`: dizi zarfının dışında kalan bölge.
- `world_region`: dış dünya sınırları.

Dış X/Y/Z düzlemlerinde `boundary_type="vacuum"` kullanılır. Vakum sınırına ulaşan parçacık sistemden çıkar. Bu sınırdaki kaçış, dedektör verimiyle aynı şey değildir.

```python
geometry = openmc.Geometry(crystal_cells + [world_cell])
```

Kristaller ve dünya hücresi bir geometri nesnesinde birleştirilir.

### 4.5 Kaynak tanımı

Uniform flood-field örneği:

```python
source = openmc.IndependentSource(
    space=openmc.stats.Box(
        lower_left=(-2.16, -2.16, -5.001),
        upper_right=(2.16, 2.16, -4.999)
    ),
    angle=openmc.stats.Monodirectional((0, 0, 1)),
    energy=openmc.stats.Discrete([511e3], [1.0]),
    particle="photon"
)
```

- `IndependentSource`: kaynak parçacıklarının dağılımını tanımlar.
- `Box`: kaynak konumlarını verilen kutu içinde uniform örnekler.
- `lower_left`, `upper_right`: kutunun alt/üst köşeleri, cm.
- `Monodirectional((0,0,1))`: bütün fotonlar +Z yönünde ilerler.
- `Discrete([511e3],[1.0])`: 511,000 eV enerjili fotonun olasılığı 1.
- `particle="photon"`: birincil parçacık fotondur.

Point-source modelinde uzaysal dağılım bir nokta, yön dağılımı izotropik olarak tanımlanır.

### 4.6 Simülasyon ayarları

```python
settings = openmc.Settings()
settings.run_mode = "fixed source"
settings.batches = 100
settings.particles = 10000
settings.photon_transport = True
settings.source = source
```

- `fixed source`: tanımlı kaynak dağılımından parçacık başlatır.
- `batches`: batch sayısı.
- `particles`: batch başına kaynak geçmişi.
- Toplam kaynak geçmişi:

\[
N_{\mathrm{histories}}=N_{\mathrm{batches}}\times N_{\mathrm{particles/batch}}
\]

Örneğin:

\[
100\times10\,000=1\,000\,000
\]

- `photon_transport=True`: foton taşınımını etkinleştirir. OpenMC'nin fizik modelleri kapsamında ikincil parçacık üretimi/taşınımı da enerji depolanmasına katkıda bulunabilir.
- `source`: yukarıda tanımlanan kaynağı ayarlara bağlar.

### 4.7 Tally — her kristalde enerji depolanması

```python
tally = openmc.Tally(name="LYSO Array Energy Deposition")
tally.filters = [openmc.CellFilter(crystal_cells)]
tally.scores = ["heating"]
tallies = openmc.Tallies([tally])
```

- `Tally`: skorlanacak fiziksel büyüklüğü tanımlar.
- `CellFilter`: tally'yi hücrelere ayırır; her kristal ayrı sonuç verir.
- `heating`: OpenMC'nin hücredeki enerji birikimi/ısıtma skorudur.
- `Tallies`: tally nesnelerini koleksiyon hâline getirir.

**Çok önemli:** `heating` sonucu eV/source particle'dır. Bu:
- Kristale giren foton başına enerji değildir.
- Yalnızca etkileşmiş foton başına koşullu enerji değildir.
- Pulse-height spektrumu veya fotopeak değildir.
- Sintilasyon ışığı foton sayısı değildir.
- SiPM sinyal genliği değildir.

`eV/source particle`, tüm kaynak geçmişleri üzerinden normalize edilmiş ortalama tally değeridir.

### 4.8 Modeli birleştirme, plot ve çalıştırma

```python
model = openmc.Model(
    geometry=geometry,
    materials=materials,
    settings=settings,
    tallies=tallies
)
```

Geometri, malzeme, ayar ve tally tanımlarını tek modelde birleştirir.

`openmc.Plot()` nesneleri XY ve XZ kesitlerini görselleştirmek için kullanılır. `basis`, kesit düzlemini; `origin`, kesitin merkezini; `width`, görüntülenen fiziksel alanı; `pixels`, görüntü çözünürlüğünü; `color_by="cell"` hücreleri renklendirmeyi belirler.

```python
model.plot_geometry()
model.run()
```

İlk satır geometri görsellerini üretir. İkinci satır OpenMC simülasyonunu başlatır. Koşu sonunda `statepoint.100.h5` gibi dosya tally sonuçlarını ve simülasyon durumunu saklar.

### 4.9 Statepoint dosyasından sonuç okuma

Tipik analiz:

```python
sp = openmc.StatePoint("statepoint.100.h5")
tally = sp.get_tally(name="LYSO Array Energy Deposition")

means = tally.mean.ravel()
stds = tally.std_dev.ravel()
```

- `StatePoint`: bitmiş koşunun HDF5 sonuç dosyasını açar.
- `get_tally`: isimle tally'yi bulur.
- `mean`: her hücrenin ortalama skorunu verir.
- `std_dev`: ortalama skorun istatistiksel standart belirsizliğini verir.
- `ravel()`: sonuç dizisini tek boyutlu listeye dönüştürür.

CSV'ye satır/sütun, x/y konumu, mean, std_dev ve bağıl belirsizlik yazılır. CSV, grafik ve sonradan karşılaştırma için pratik ara çıktıdır; asıl ham Monte Carlo sonucu statepoint dosyasında saklanır.

---

## 5. Analizde kullanılan denklemler ve tanımlar

### 5.1 Kristal başına bağıl istatistiksel belirsizlik

\[
R_i(\%)=100\frac{\sigma_i}{|\bar E_i|}
\]

- \(\bar E_i\): i'inci kristalin ortalama heating tally'si.
- \(\sigma_i\): bu ortalamanın standart belirsizliği (`std_dev`).
- \(R_i\): yüzde bağıl belirsizlik.

Bu belirsizlik Monte Carlo örneklemesinden gelir; kristal üretim toleransı değildir.

### 5.2 Toplam enerji depolanması

\[
E_{\mathrm{total}}=\sum_{i=1}^{N}\bar E_i
\]

Ana 24×24 dizide \(N=576\). Kristal hücreleri hacmi çakışmadan bölüştüğü için hücre skorları toplanarak dizi genelindeki kaynak parçacığı başına enerji depolanması elde edilir.

### 5.3 Kristaller arası uzaysal ortalama

\[
\bar E=\frac{1}{N}\sum_{i=1}^{N}E_i
\]

Buradaki \(E_i\), kristal i için tally ortalamasıdır.

### 5.4 Uzaysal örnek standart sapması

\[
s_E=\sqrt{\frac{1}{N-1}\sum_{i=1}^{N}(E_i-\bar E)^2}
\]

Bu, kristal ortalamalarının uzaysal yayılımını ölçer.

### 5.5 Değişim katsayısı (Coefficient of Variation, CV)

\[
CV(\%)=100\frac{s_E}{\bar E}
\]

CV, kristaller arası gözlenen değişkenliği ortalamaya göre ifade eder. Hem gerçek uzaysal değişimi hem de tally istatistik gürültüsünü içerir. Tek başına fiziksel düzensizlik kanıtı değildir.

### 5.6 Yaklaşık gürültü-düzeltilmiş CV

Ön incelemede kullanılan yaklaşık tanısal yaklaşım:

\[
s_{\mathrm{phys}}^2\approx
\max\left(s_E^2-\frac{1}{N}\sum_i\sigma_i^2,0\right)
\]

\[
CV_{\mathrm{corr}}(\%)\approx100\frac{s_{\mathrm{phys}}}{\bar E}
\]

Bu basit düzeltme kristaller arası kovaryansı ve tüm örnekleme ayrıntılarını hesaba katmaz. Kesin fiziksel uniformluk ölçümü gibi sunulmamalıdır; yalnızca yaklaşık tanısal göstergedir.

### 5.7 Kaynak enerjisine göre toplam tally oranı

\[
f_E(\%)=100\frac{E_{\mathrm{total}}}{E_\gamma}
\]

511 keV için \(E_\gamma=511\,000\ \mathrm{eV}\). Bu oran toplam dizi tally'sinin kaynak enerjisine oranıdır. Dedeksiyon verimi, foton yakalama olasılığı, fotopeak verimi veya SiPM verimi değildir.

### 5.8 Monte Carlo belirsizliğinin geçmiş sayısıyla ölçeklenmesi

\[
\sigma_{\mathrm{rel}}\propto\frac{1}{\sqrt{N_{\mathrm{histories}}}}
\]

Geçmiş sayısı 10 kat artarsa beklenen bağıl belirsizlik yaklaşık:

\[
R_{10M}\approx\frac{R_{1M}}{\sqrt{10}}
\]

Bu yaklaşık ölçeklenmedir; kesin eşitlik değildir.

### 5.9 Normalize enerji haritası

Farklı kaynak geometrilerinin **şekillerini** karşılaştırmak için her harita kendi ortalamasına bölünür:

\[
E_{\mathrm{norm},i}=\frac{E_i}{\bar E}
\]

- 1: kendi simülasyon ortalamasına eşit.
- 1'den büyük: kendi ortalamasının üstünde.
- 1'den küçük: kendi ortalamasının altında.

Bu normalizasyon mutlak enerji farkını ortadan kaldırır; yalnızca uzaysal şekil karşılaştırılır.

### 5.10 Radyal uzaklık ve radyal bin

Her kristal merkezi için:

\[
r_i=\sqrt{x_i^2+y_i^2}
\]

Kristaller \(0\!-\!5\), \(5\!-\!10\), … mm gibi radyal aralıklara ayrılır. Her aralıktaki kristallerin ortalama enerjisi hesaplanır ve istenirse tüm haritanın ortalamasına bölünerek normalize edilir.

Radyal profil, merkezden dışarı doğru sistematik eğilim olup olmadığını gösterir. Binlerdeki kristal sayıları eşit değildir; tabloda bin başına hücre sayısı da verilmelidir.

### 5.11 İki koşunun hücre bazında farkı

\[
\Delta_i(\%)=100\frac{E_{i,\mathrm{new}}-E_{i,\mathrm{old}}}{E_{i,\mathrm{old}}}
\]

Bu ifade her kristalin yeni koşuda ne kadar değiştiğini gösterir.

İki bağımsız koşunun farkı için yaklaşık birleşik standart belirsizlik:

\[
\sigma_{\Delta,i}=\sqrt{\sigma_{i,\mathrm{old}}^2+
\sigma_{i,\mathrm{new}}^2}
\]

\[
Z_i=\frac{E_{i,\mathrm{new}}-E_{i,\mathrm{old}}}{\sigma_{\Delta,i}}
\]

Bu formül bağımsız belirsizlik varsayar. Aynı rastgele sayı dizisi veya korelasyon söz konusuysa kovaryans terimi de gerekir; dolayısıyla bağımsızlık varsayımı belirtilmeden kesin anlamlılık testi denmemelidir.

**v3 kuralı:** \(Z_i\) testi yalnızca **farklı seed'li** koşular arasında kullanılır. Aynı modelin bağımsız iki kopyası için beklenen: \(\mathrm{std}(Z)\approx1\), \(\chi^2/\mathrm{dof}=\overline{Z^2}\approx1\), 576 hücrede \(|Z|>2\) için ≈ 26, \(|Z|>3\) için ≈ 1.6 hücre. Aynı seed'li (eşleşik) koşularda yalnızca farkın büyüklüğü raporlanır; gürültü düzeyi, aynı farkın ikinci bir seed çiftiyle tekrarlanmasıyla değerlendirilir.

### 5.12 Leakage fraction

OpenMC terminalinin raporladığı leakage fraction, parçacıkların dış vakum sınırından kaçışıyla ilişkili global bir parçacık sayısı ölçüsüdür. Enerji depolanmasının tümleyeni değildir. Örneğin leakage 0.78 ise “enerjinin %22'si depolandı” denemez. Leakage, dedektör algılama verimi değildir.

---

## 6. Simülasyon koşuları ve sayısal sonuçlar

### 6.1 Flood-field 100k ve 1M yakınsama kontrolü

| Büyüklük | 100k | 1M |
|---|---:|---:|
| Kaynak geçmişi | 100,000 | 1,000,000 |
| Dizi toplam tally | 138,759.046 | 138,481.444 eV/source |
| Kristal ortalaması | 240.901 | 240.419 eV/source |

Toplam tally'nin göreli değişimi:

\[
100\frac{138481.444-138759.046}{138759.046}
\approx-0.20006\%
\]

Ek karşılaştırma: ortalama mutlak kristal farkı 21.766 eV/source; RMS farkı 27.397 eV/source; ortalama mutlak farkın birleşik standart belirsizliğe oranı 0.735; 2 birleşik sigma üzerindeki kristal 22/576, 3 birleşik sigma üzerindeki kristal 1/576.

> **v3 düzeltmesi:** Bu iki koşu aynı seed (1) ile koşulmuştur; 100k koşusu 1M koşusunun ilk 10 batch'idir. Koşular bağımsız olmadığından yukarıdaki σ tabanlı ifadeler (0.735, 22/576, 1/576) anlamlılık testi olarak kullanılmamalıdır.

Bağımsız tekrar (v3, `flood_100k_s3` → eski 1M):

| Büyüklük | Değer |
|---|---:|
| Toplam tally farkı | −0.036 % (z = −0.06) |
| std(Z) | 1.102 |
| χ²/dof | 1.214 |
| \(|Z|>2\) / \(|Z|>3\) | 47 / 8 (beklenen ≈ 26 / 1.6) |

100k koşusunun yalnızca 10 batch'ten oluşması nedeniyle `std_dev` tahmini kabadır ve gerçek belirsizliği olduğundan küçük gösterir; bu nedenle χ²/dof 1'in üstündedir. 1M koşularında bu sorun yoktur (bkz. §6.2).

Yorum: Toplam tally 100k'dan 1M'e geçişte oldukça az değişmiştir. Bu, toplam skorun kararlılığı için olumlu bir göstergedir; her hücre haritasının tamamen yakınsadığını ispatlamaz.

### 6.2 Uniform flood-field 1M — ana referans

Ayarlar: 100 batch × 10,000 parçacık = 1,000,000 geçmiş. 511 keV, +Z paralel, 24×24 kaynak alanı.

| Parametre | Sonuç |
|---|---:|
| Toplam tally | 138,481.4438 eV/source |
| Kristal ortalaması | 240.4192 eV/source |
| Minimum | 203.0563 eV/source |
| Maksimum | 274.1552 eV/source |
| Uzaysal SD | 11.833 eV/source |
| CV | 4.92% |
| Ortalama bağıl belirsizlik | 3.9725% |
| Medyan bağıl belirsizlik | 3.9728% |
| Bağıl belirsizlik aralığı | 3.0797–4.9175% |
| Ortalama tally std_dev | 9.536 eV/source |
| Yaklaşık düzeltilmiş CV | 2.90–2.91% |
| Leakage fraction | 0.77788 ± 0.00036 |

Yorum: Harita yaklaşık uniform davranır; hafif radyal azalma görülür. Yaklaşık düzeltilmiş CV yalnızca tanısal bir tahmindir.

**Bağımsız kopya (v3, `flood_1M_s2`, seed 2):** ortalama 240.2414 eV/source, CV %4.880, ortalama bağıl belirsizlik %3.997, leakage 0.77793 ± 0.00045. Seed 1 ile karşılaştırma: toplam farkı −0.074 % (z = −0.31), std(Z) = 1.007, χ²/dof = 1.013, \(|Z|>2\): 28, \(|Z|>3\): 3. Bu değerler beklenenle uyumludur; 1M koşularının `std_dev` değerleri güvenilirdir.

**İç-dış fark belirsizliği:** İç (r < 10 mm) ile dış (r ≥ 20 mm) bölge farkı seed 1'de 5.73, seed 2'de 4.75 yüzde puandır (her biri yaklaşık ± 0.50). Raporda **≈ 5 ± 0.5 yüzde puan** olarak verilmelidir. Dış halkadaki (r = 25–30 mm) normalize değer ise iki seed'de de 0.940 ± 0.006 / 0.941 ± 0.006'dır; yani ≈ %6'lık kenar düşüşü istatistik gürültünün çok üstündedir.

Flood-field radyal profil (her koşunun kendi genel ortalamasına normalize):

| r (mm) | Normalize ortalama |
|---|---:|
| 0–5 | 1.0252 |
| 5–10 | 1.0225 |
| 10–15 | 1.0179 |
| 15–20 | 1.0108 |
| 20–25 | 0.9731 |
| 25–30 | 0.9400 |

### 6.3 Point source 1M — ilk istatistik koşusu

Ayarlar: 100 batch × 10,000 = 1M geçmiş; izotropik kaynak (0,0,−5 cm), 511 keV.

| Parametre | Sonuç |
|---|---:|
| Toplam tally | 6,590.273 eV/source |
| Kristal ortalaması | 11.441 eV/source |
| Minimum / maksimum | 5.107 / 20.109 eV/source |
| Uzaysal CV | 20.65% |
| Ortalama bağıl belirsizlik | 18.54% |
| Medyan bağıl belirsizlik | 18.23% |
| Bağıl belirsizlik aralığı | 13.66–29.27% |
| Leakage fraction | 0.98947 ± 0.00010 |

Yorum: 1M point-source haritası ayrıntılı uzaysal profil için yüksek istatistik gürültüsü taşır. Bu nedenle 10M koşusu yapılmıştır.

> **v3 notu:** Bu sonucu üreten 1M betiği diskte yoktur; `Point_Source_511keV/lyso_array_point_source_511keV_1M.py` adlı dosya aslında `batches = 1000` (10M) içerir. Sonuç, `Verification_v3/run_case.py point_1M_s1` ile bit düzeyinde yeniden üretilmiştir. Ayrıca bu koşu seed 1 ile yapıldığından 10M koşusunun ilk 1M geçmişidir.

### 6.4 Point source 10M — analiz için ana sonuç

Ayarlar: 1000 batch × 10,000 = 10M geçmiş. 511 keV izotropik kaynak, (0,0,−5 cm).

| Parametre | Sonuç |
|---|---:|
| Toplam tally | 6,613.1527 eV/source |
| Kristal ortalaması | 11.4812 eV/source |
| Minimum | 7.9208 eV/source |
| Maksimum | 14.3058 eV/source |
| Uzaysal SD | 1.1648 eV/source |
| CV | 10.1453% |
| Ortalama bağıl belirsizlik | 5.7903% |
| Medyan bağıl belirsizlik | 5.7361% |
| Bağıl belirsizlik aralığı | 5.0981–7.3213% |
| Leakage fraction | 0.9894087 ± 0.00003 |

1M'den 10M'e geçerken ortalama bağıl belirsizlik %18.54'ten %5.79'a düşmüştür. Beklenen yaklaşık değer:

\[
18.54\%/\sqrt{10}\approx5.86\%
\]

Gözlenen %5.79, \(1/\sqrt N\) ölçeklenmesiyle uyumludur.

**Bağımsız kontrol (v3, `point_1M_s2` → 10M):** toplam farkı +1.61 % (z = 2.00), std(Z) = 1.040, χ²/dof = 1.110, \(|Z|>3\): 7. 1M point-source koşusunun belirsizliği biraz eksik tahmin edilmektedir (seyrek etkileşim olayları); 10M sonucu ana sonuç olarak kalmalıdır.

Point-source radyal ortalama değerleri:

| r (mm) | Ortalama (eV/source) | İlk bin değerine göre |
|---|---:|---:|
| 0–5 | 12.9815 | 1.000 |
| 5–10 | 12.6247 | 0.9725 |
| 10–15 | 12.2457 | 0.9433 |
| 15–20 | 11.4834 | 0.8846 |
| 20–25 | 10.5027 | 0.8091 |
| 25–30 | 9.7416 | 0.7504 |

Point-source radyal profil merkezden dışarı doğru belirgin biçimde azalır. Bu, noktasal kaynağın geometrik aydınlatma davranışıyla uyumludur; ancak ideal fluence denklemiyle tam özdeşlik beklenmez.

### 6.5 Flood-field ve point-source karşılaştırmasının doğru yöntemi

| Parametre | Uniform flood 1M | Point source 10M |
|---|---:|---:|
| Kristal ortalaması | 240.419 eV/source | 11.481 eV/source |
| Uzaysal SD | 11.833 | 1.165 eV/source |
| CV | 4.92% | 10.15% |
| Ortalama bağıl belirsizlik | 3.97% | 5.79% |

Mutlak ortalamalar doğrudan kıyaslanmamalıdır. Kaynak parçacığı başına enerji farkının temel nedeni kaynak geometrisinin farklı olmasıdır: flood-field'de her kaynak geçmişi dizinin izdüşüm alanına gönderilirken izotropik noktasal kaynakta yalnızca küçük bir katı açı diziyi keser.

Kaynakların **uzaysal şekillerini** kıyaslamak için her haritayı kendi ortalamasına bölmek gerekir:

\[
E_{\mathrm{norm},i}=E_i/\bar E
\]

Flood-field daha uniform, point-source daha belirgin merkezden kenara azalan profil gösterir.

---

## 7. Guard-ring kontrol çalışması

### 7.1 Neden yapıldı?

Flood-field ana haritasında dış kristallerde hafif radyal azalma gözlendi. Bunun sonlu 24×24 kristal dizisinin fiziksel kenarından kaynaklanıp kaynaklanmadığını test etmek için çevreye ek kristaller kondu.

### 7.2 Geometri

- Toplam geometri: 28×28 = 784 LYSO kristali.
- Tally alınan merkez: 24×24 = 576 kristal.
- Dış guard ring: 784 − 576 = 208 kristal.
- Kalınlık: her kenarda 2 kristal.
- Kristal boyutları, malzeme, yoğunluk ve yükseklik aynı.
- Dizi genişliği: \(28\times1.8=50.4\ \mathrm{mm}\).
- Tally merkezi orijinde kalan eski 43.2×43.2 mm² alandır.

Kod mantığı:

```python
N = 28
N_tally = 24
guard = (N - N_tally) // 2  # 2

tally_cells = [
    crystal_cells[row * N + col]
    for row in range(guard, guard + N_tally)
    for col in range(guard, guard + N_tally)
]
tally.filters = [openmc.CellFilter(tally_cells)]
```

`crystal_cells` satır satır oluşturulduğundan `row*N+col` ilgili hücreyi bulur. `range(2,26)` merkez 24 indeksini seçer; guard ring hücreleri geometride bulunur ama merkez tally'sine dahil edilmez.

### 7.3 Kaynak alanı kontrolü — önemli metodolojik düzeltme

İlk guard-ring koşusunda kaynak alanı da 28×28 geometriye genişletilmişti (±2.52 cm). Bu durumda kaynak alanı büyüdüğü için birim alana düşen kaynak yoğunluğu azaldı; dolayısıyla elde edilen ilk guard-ring ortalaması yaklaşık 179.877 eV/source idi.

**Bu ilk koşu, eski flood-field referansıyla mutlak `eV/source` karşılaştırması için uygun değildir.**

> **v3 düzeltmesi:** Bu koşunun dosyaları diskte yoktur, ancak `Verification_v3/runs/guardwide_1M_s1` ile yeniden üretilmiştir (ortalama 179.877 eV/source, v2'deki değerle aynı). Mutlak karşılaştırma için uygun değildir; ama **normalize profil (şekil) karşılaştırması için doğru testtir**, çünkü guard kristallerini de aydınlatır. Sonuçlar §7.8'dedir.

Adil karşılaştırma için ikinci koşuda:
- Geometri 28×28 olarak bırakıldı.
- Kaynak alanı eski 24×24 alanına geri getirildi: −2.16 … +2.16 cm.
- Enerji 511 keV ve +Z yönü korundu.
- 1M geçmiş kullanıldı.
- Yalnızca merkez 24×24 kristal tally edildi.

### 7.4 Nihai guard-ring sonuçları — sabit kaynak alanı

| Parametre | Eski 24×24 | 28×28 geometri / merkez 24×24 tally |
|---|---:|---:|
| Ortalama | 240.4192 | 240.5572 eV/source |
| Minimum | 203.0563 | 204.2928 eV/source |
| Maksimum | 274.1552 | 274.1552 eV/source |
| Uzaysal SD | 11.8330 | 11.6849 eV/source |
| CV | 4.92% | 4.8574% |
| Ortalama bağıl belirsizlik | 3.9725% | 3.9705% |
| Leakage fraction | 0.77788 ± 0.00036 | 0.76845 ± 0.00036 |

> **v3 notu:** Bu iki koşu aynı seed'i (1) kullanır; merkez 576 hücrenin 357'si makine hassasiyetinde (bağıl fark < 10⁻¹²) aynıdır. Maksimumun iki koşuda da 274.1552 çıkması bundandır. Bağımsız kopya (`guard_1M_s2`, seed 2): ortalama 240.3714, CV %4.815, leakage 0.76870 ± 0.00048.

Ortalama enerji değişimi yaklaşık:

\[
100\frac{240.5572-240.4192}{240.4192}\approx0.057\%
\]

### 7.5 Guard-ring radyal profil karşılaştırması

| r (mm) | Eski 24×24 | Guard ring |
|---|---:|---:|
| 0–5 | 1.0252 | 1.0246 |
| 5–10 | 1.0225 | 1.0220 |
| 10–15 | 1.0179 | 1.0173 |
| 15–20 | 1.0108 | 1.0103 |
| 20–25 | 0.9731 | 0.9741 |
| 25–30 | 0.9400 | 0.9417 |

İç bölge (r<10 mm) ile dış bölge (r≥20 mm) karşılaştırması:

| Ölçü | Eski | Guard ring |
|---|---:|---:|
| İç bölge normalize ortalama | 1.0232 | 1.0226 |
| Dış bölge normalize ortalama | 0.9659 | 0.9670 |
| İç-dış fark | 5.73 yüzde puan | 5.56 yüzde puan |

Hücre bazında:
- Ortalama signed değişim: +0.0608%.
- Ortalama mutlak hücre değişimi: 0.0645%.
- En büyük artış: +0.7776%.
- En büyük azalış: −0.0800%.

Seed 2 çifti (`flood_1M_s2` → `guard_1M_s2`) aynı tabloyu tekrarlar: toplam +0.0541 %, ortalama mutlak hücre değişimi %0.0600, iç-dış fark 4.75 → 4.59 yüzde puan (Δ = −0.16; seed 1'de Δ = −0.17). Yani guard-ring etkisi küçük ama iki seed'de tutarlıdır.

### 7.6 Guard-ring sonucunun yorumu

Guard ring eklenmesi (kaynak alanı aynı kalırken) merkez 24×24 bölgenin enerji haritasını çok az değiştirmiştir. Normalize radyal profiller neredeyse üst üste gelmektedir. İç-dış fark yaklaşık 0.16 yüzde puan azalmıştır; değişim küçüktür ama iki seed'de tutarlıdır.

> **v3 düzeltmesi:** v2'de bu sonuçtan “radyal düşüş yalnızca sonlu dizi sınırına bağlanamaz” çıkarımı yapılmıştı. Bu çıkarım bu testle desteklenmez. Bu kurguda kaynak yalnızca merkez 24×24 alanını aydınlattığı için guard kristallerine birincil foton gelmez; kenar kristallerinin aydınlatılmış komşulardan alacağı saçılma katkısı eksik kalır. Test yalnızca “komşu malzemenin varlığı” etkisini ölçer. Kenar düşüşünün nedenini ayırt eden test §7.8'deki genişletilmiş kaynaklı koşudur.

Rapor için güvenli ifade (bu test için): **“Kaynak alanı sabit tutularak eklenen guard ring, merkez 24×24 enerji dağılımını belirgin biçimde değiştirmemiştir.”**

### 7.7 Guard-ring terminal çıktısı

Nihai (kaynak alanı eski boyutta) koşu:
- Simülasyon süresi: yaklaşık 8.01 s.
- Toplam geçen süre: yaklaşık 9.17 s.
- Aktif hız: yaklaşık 124,899 parçacık/s.
- Leakage fraction: 0.76845 ± 0.00036.
- Statepoint: `statepoint.100.h5`.
- CSV: `guard_ring_24x24_results.csv`.

### 7.8 Guard-ring şekil testi — guard kristalleri de aydınlatılmış (v3)

**Amaç:** Flood haritasındaki kenar düşüşünün, dizinin fiziksel sınırından mı yoksa aydınlatılan alanın sınırından mı kaynaklandığını ayırt etmek.

**Kurgu:** 28×28 geometri, merkez 24×24 tally, 511 keV, +Z paralel kaynak, 1M geçmiş; kaynak alanı **±2.52 cm** (28×28 dizinin tamamı). Malzeme, kristal boyutu ve diğer bütün varsayımlar aynı. Seed 1 ve seed 2 ile iki bağımsız koşu (`guardwide_1M_s1`, `guardwide_1M_s2`).

**Normalizasyon:** Kaynak alanı farklı olduğundan mutlak değerler iki yolla karşılaştırılır:
- Şekil: her harita kendi ortalamasına bölünür (§5.9).
- Birim fluence: geniş kaynak değerleri alan oranıyla çarpılır:

\[
\frac{A_{\text{geniş}}}{A_{\text{dar}}}=\left(\frac{5.04}{4.32}\right)^2=1.3611
\]

| Koşu | Seed | Ham ortalama | Birim fluence ortalaması | Kenar halkası / ort. | İç − dış (yp) | Leakage |
|---|---:|---:|---:|---:|---:|---:|
| Flood 24×24 | 1 | 240.419 | 240.42 ± 0.40 | 0.9393 ± 0.0041 | 5.73 ± 0.50 | 0.77788 |
| Flood 24×24 | 2 | 240.241 | 240.24 ± 0.40 | 0.9399 ± 0.0041 | 4.75 ± 0.50 | 0.77793 |
| Guard, dar kaynak | 1 | 240.557 | 240.56 ± 0.40 | 0.9417 ± 0.0041 | 5.56 ± 0.50 | 0.76845 |
| Guard, dar kaynak | 2 | 240.371 | 240.37 ± 0.40 | 0.9423 ± 0.0041 | 4.59 ± 0.50 | 0.76870 |
| **Guard, geniş kaynak** | 1 | 179.877 | 244.83 ± 0.47 | **0.9878 ± 0.0047** | **1.52 ± 0.58** | 0.77597 |
| **Guard, geniş kaynak** | 2 | 179.456 | 244.26 ± 0.47 | **0.9904 ± 0.0048** | **0.24 ± 0.58** | 0.77637 |

Radyal profil (kendi ortalamasına normalize):

| r (mm) | n | Flood s1 | Flood s2 | Guard dar s1 | Guard dar s2 | Guard geniş s1 | Guard geniş s2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0–5 | 24 | 1.0252 | 1.0284 | 1.0246 | 1.0279 | 1.0110 | 1.0099 |
| 5–10 | 72 | 1.0225 | 1.0097 | 1.0220 | 1.0092 | 1.0032 | 0.9930 |
| 10–15 | 120 | 1.0179 | 1.0253 | 1.0173 | 1.0247 | 1.0036 | 1.0028 |
| 15–20 | 176 | 1.0108 | 1.0096 | 1.0103 | 1.0091 | 1.0053 | 1.0050 |
| 20–25 | 144 | 0.9731 | 0.9740 | 0.9741 | 0.9749 | 0.9923 | 0.9968 |
| 25–30 | 40 | 0.9400 | 0.9411 | 0.9417 | 0.9429 | 0.9813 | 0.9876 |

Birim fluence'ta hücre bazında (bağımsız seed çiftleri, örn. flood s1 → geniş s2): kenar kristalleri **+%7.1**, merkez (r < 10 mm) ±%1 içinde; toplam +%1.6–1.9 (z ≈ 6–7). Aynı seed çiftlerinde (dar → geniş guard): kenar +%6.75 / +%6.81, merkez +%0.04 / −%0.05.

**Yorum:** Guard kristalleri de aydınlatıldığında merkez 24×24 bölgenin kenar kristalleri birim fluence başına yaklaşık %7 artar, merkez kristaller değişmez. İç-dış fark ≈ 5 yüzde puandan ≈ 0.2–1.5 yüzde puana iner. Dolayısıyla flood haritasındaki ≈ %6'lık kenar düşüşü büyük ölçüde **aydınlatılan alanın sınırından** kaynaklanır: bir kristal, aydınlatılmış komşularından saçılan fotonlardan da enerji alır; aydınlatılan alanın kenarında bu katkı eksik kalır. Küçük bir kalıntı (≈ 1 yp düzeyi) istatistik içinde tam sıfırdan ayırt edilememektedir.

Grafikler: `Verification_v3/analysis/guardwide/radial_shape.png`, sunum için `Verification_v3/analysis/presentation/guardring_radial_tr.png`.

---

## 8. Bilimsel yorum ve raporlama kuralları

### Doğru yorumlar

- Uniform paralel kaynakta yaklaşık uniform enerji depolanması beklenir; Gaussian merkez tepesi beklenmez.
- İzotropik noktasal kaynakta merkezden kenara azalan bir profil beklenebilir.
- Point-source ve flood-field mutlak `eV/source` değerleri aynı kaynak geometrisi olmadığından doğrudan verim kıyaslaması değildir.
- Flood haritasındaki kenar düşüşü büyük ölçüde aydınlatılan alanın sınırından kaynaklanır; guard kristalleri de aydınlatıldığında düşüş ≈ %6'dan ≈ %1–2'ye iner (§7.8).
- Aynı seed'li koşular bağımsız değildir; σ tabanlı anlamlılık yalnız farklı seed'li koşular için verilir.
- Monte Carlo belirsizliği, fiziksel kristal farklılığı değildir.
- Leakage bir parçacık kaçış ölçüsüdür; enerji depolanma oranı veya algılama verimi değildir.

### Kaçınılacak ifadeler

- “Kristal başına 511 keV enerji bırakıldı.”
- “Heating tally fotopeak verdi.”
- “Leakage %77.8, dedektör verimi %22.2 demektir.”
- “Enerji haritası SiPM ışık çıkışını gösteriyor.”
- “Guard ring kenar etkisini tamamen ortadan kaldırdı.”
- “Guard-ring testi, radyal düşüşün sonlu dizi sınırından kaynaklanmadığını gösterdi.” (v2 ifadesi; §7.8 ile geçersiz)
- “100k ile 1M arasında 22/576 hücre 2σ dışında” gibi aynı seed'li koşulara dayalı anlamlılık ifadeleri.
- “Nominal LYSO bileşimi üreticinin kesin bileşimidir.”

Tercih edilen terimler:
- Kaynak parçacığı başına ortalama enerji depolanması,
- Hücre bazında `heating` tally,
- Göreli istatistiksel belirsizlik,
- Uzaysal değişim katsayısı (CV),
- Uniform paralel foton aydınlatması,
- İzotropik noktasal kaynak,
- Parçacık kaçış oranı (leakage fraction).

---

## 9. Çalışma klasörleri ve dosya düzeni

Ana proje kökü:

`~/Projects/OpenMC/ITU/First_Sim/`

Kaynak karşılaştırma klasörü:

`~/Projects/OpenMC/ITU/First_Sim/Source_Comparison/`

Önemli alt klasörler (v3'te gerçek konumlarla düzeltildi):
- `LYSO_Array/` — **flood-field ana koşusu**: `statepoint.100.h5` (1M), `statepoint.10.h5` (100k), `model.xml`, `energy_deposition_1M.csv`.
  - Dikkat: `energy_map.csv`, `uncertainty_map.csv`, `energy_heatmap.png`, `uncertainty_heatmap.png` **100k** sonucudur (`analyze_array.py` → `statepoint.10.h5`), 1M değildir.
- `Source_Comparison/Uniform_Flood_511keV/` — yalnızca `LYSO_Array` CSV/PNG/betik kopyaları; statepoint yoktur.
- `Source_Comparison/Point_Source_511keV/1M/` — point 1M statepoint'i. İçindeki `_1M.py` betiği aslında 10M'dir (batches = 1000).
- `Source_Comparison/Point_Source_511keV/10M/` — point 10M ana sonucu, analiz betiği ve CSV.
- `Source_Comparison/Point_Source_511keV/statepoint.1000.h5` — 4 Aralık 10M koşusu; `10M/` ile sonuç olarak aynı (kopya).
- `Source_Comparison/Guard_Ring_Test/` — 28×28 geometri, dar kaynak, merkez 24×24 tally (seed 1).
- `Verification_v3/` — **v3 doğrulama klasörü**: ortak model (`lyso_model.py`), koşu kaydı (`run_case.py`), analizler (`analyze_v3.py`, `analyze_guardwide.py`, `make_presentation_figs.py`), koşular (`runs/`), sonuçlar (`analysis/`). Ayrıntılar `Verification_v3/README.md` içinde.
- `Energy_Spectra/` — pulse-height aşaması (bu defterin kapsamı dışında).

Önemli dosyalar:
- `lyso_array_511keV_1M.py`
- `lyso_array_point_source_511keV_10M.py`
- `lyso_array_guard_ring.py`
- `statepoint.100.h5` veya `statepoint.1000.h5`
- `energy_deposition_1M.csv`
- `guard_ring_24x24_results.csv`

Statepoint sayısal sonuçların ana kaynağıdır. Python scripti geometri, kaynak, ayar ve tally tanımlarını doğrulamak içindir. PNG haritalar görsel inceleme; CSV ise sayısal karşılaştırma içindir.

v3 koşuları ve analizi:

```bash
cd ~/Projects/OpenMC/ITU/First_Sim/Verification_v3
omc
python run_case.py --list
python run_case.py <ad>          # runs/<ad> doluysa çalışmaz, üzerine yazmaz
python analyze_v3.py
python analyze_guardwide.py
python make_presentation_figs.py
omc-exit
```

Yeni koşularda `settings.seed` her zaman açıkça ayarlanmalı ve kaydedilmelidir.

### Terminal çalışma alışkanlığı

Conda ortamını kullanmadan önce:

```bash
cd ~/Projects/OpenMC/ITU/First_Sim/Source_Comparison
omc
```

Her komut bloğu gerekli çalışma dizinine `cd` ile başlamalıdır. Kullanıcının `omc` ve `omc-exit` yardımcı komutları ortamı açıp kapatmak için tercih edilir. Ubuntu'da sistem Python komutu `python` olmayabilir; OpenMC ortamı aktifken `python` kullanılabilir, değilse `python3` gerekir.

---

## 10. Proje durumu ve önerilen nihai anlatı

Şu ana kadar proje hedefi için yeterli, birbirini tamamlayan üç analiz grubu vardır:

1. **Uniform flood-field:** 24×24 dizide yaklaşık uniform aydınlatma altındaki enerji depolanması ve belirsizlik.
2. **Point source:** İzotropik 511 keV kaynağın oluşturduğu merkez-kenar uzaysal değişim; 10M koşusu ile daha iyi istatistik.
3. **Guard-ring kontrolü:** Kaynak alanı sabitken eklenen kristaller profili değiştirmez; guard kristalleri de aydınlatıldığında kenar düşüşü büyük ölçüde kaybolur.
4. **İstatistik doğrulaması (v3):** Bağımsız seed'li tekrarlar, 1M koşularının belirsizlik tahminlerinin güvenilir olduğunu gösterir (χ²/dof ≈ 1.01).

Önerilen ana sonuç cümlesi (v3):

“OpenMC simülasyonları, 511 keV uniform paralel aydınlatma altında 24×24 LYSO dizisinde yaklaşık uniform bir enerji depolanma dağılımı göstermiştir (uzaysal CV ≈ %4.9). Kenar kristallerinde gözlenen ≈ %6'lık düşüş, aydınlatılan alanın sınırından kaynaklanmaktadır: guard kristalleri de aydınlatıldığında merkez 24×24 bölgede iç-dış fark ≈ 5 yüzde puandan 1.5 yüzde puanın altına inmiştir. İzotropik noktasal kaynakta ise geometrik aydınlatma nedeniyle merkezden dışarı doğru belirgin biçimde azalan bir profil gözlenmiştir (iç-dış fark ≈ 21 yüzde puan).”

Rapor 6–8 sayfa, sunum yaklaşık 10 dakika hedefiyle sade tutulmalıdır. Sunum PowerPoint değil, kullanıcının tercihi doğrultusunda Reveal.js HTML slaytları olacaktır.

---

## 11. Açık kalan / ileride doğrulanabilecek noktalar

- ~~Guard-ring ve eski koşunun aynı/bağımsız rastgele sayı akışı kullanıp kullanmadığı~~ — **v3'te çözüldü:** eski koşuların hepsi seed = 1; bağımsız karşılaştırmalar seed 2 ve 3 ile yapıldı (§6, §7).
- Kenar düşüşünde ≈ 1 yp düzeyinde bir kalıntı olup olmadığı, istenirse daha çok geçmişle (ör. 10M geniş kaynaklı guard ring) netleştirilebilir; proje sonucu için gerekli değildir.
- LYSO bileşimi üretici verisiyle doğrulanırsa malzeme tanımı güncellenebilir; şu an yaklaşık nominal bileşimdir.
- ESR/optik yüzeyler eklenmedikçe optik ışık toplama hakkında çıkarım yapılmamalı.
- Na-22 bozunma şeması yerine monoenerjetik 511 keV foton kaynağı kullanıldığı yöntem bölümünde açıkça yazılmalı.
- Point-source ve flood-field mutlak tally değerleri doğrudan verim kıyası olarak sunulmamalı.
- İstenirse aynı geçmiş sayısı ve aynı kaynak koşuluyla daha fazla yakınsama/istatistik kontrolü yapılabilir; ancak proje kapsamını gereksiz yere büyütmek zorunlu değildir.

**Belge sonu — 22 Aralık 2026 (v3)**
