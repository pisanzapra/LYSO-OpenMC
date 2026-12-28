# Verification_v3 — doğrulama ve düzeltme klasörü (22 Aralık 2026)

Bu klasördeki hiçbir dosya eski dosyaların üzerine yazmaz. Eski klasörler olduğu gibi duruyor;
aşağıdaki tablo hangi eski dosyanın ne olduğunu kayda geçiriyor.

## Fizik değişmedi
`lyso_model.py`, eski üç betiğin (flood, point, guard ring) birebir ortak hâlidir.
Aynı malzeme, geometri, kaynak ve `heating` tally kullanılır. Tek ek şey açık `settings.seed` ayarıdır.
Kanıt: seed=1 ile v3 koşuları, eski üç statepoint'i makine hassasiyetinde (bağıl fark ≤5e-16) yeniden üretti.

## Klasör yapısı
| Yol | İçerik |
|---|---|
| `lyso_model.py` | Ortak model (flood / point, 24×24 veya 28×28 + merkez 24×24 tally) |
| `run_case.py` | Koşu kaydı; her koşu `runs/<ad>/` içinde çalışır, statepoint varsa durur |
| `analyze_v3.py` | Eski ve yeni statepoint'leri okur, sonuçları `analysis/` içine yazar |
| `runs/<ad>/` | statepoint, summary, model.xml, tallies.out, run_info.json (seed dahil) |
| `analysis/report_v3.txt` | Sayısal rapor |
| `analysis/summary_v3.json` | Tüm özet büyüklükler |
| `analysis/csv/` | Koşu başına hücre CSV'leri (r ve normalize değer dahil) |
| `analysis/plots/` | Enerji ve bağıl belirsizlik haritaları, radyal profil grafikleri |

## Koşular
| Ad | Kaynak | Geometri | Geçmiş | Seed | Amaç |
|---|---|---|---:|---:|---|
| flood_1M_s1 | flood | 24×24 | 1M | 1 | Eski LYSO_Array/statepoint.100.h5 yeniden üretimi |
| guard_1M_s1 | flood | 28×28 | 1M | 1 | Eski Guard_Ring_Test yeniden üretimi |
| point_1M_s1 | point | 24×24 | 1M | 1 | Eski 1M point sonucunun betiği (eski betik kayıptı) |
| flood_100k_s3 | flood | 24×24 | 100k | 3 | Bağımsız 100k ↔ 1M yakınsama |
| flood_1M_s2 | flood | 24×24 | 1M | 2 | Bağımsız kopya, std_dev doğrulaması |
| guard_1M_s2 | flood | 28×28 | 1M | 2 | Referanstan bağımsız guard ring |
| point_1M_s2 | point | 24×24 | 1M | 2 | 10M (seed=1) koşusundan bağımsız 1M |
| guardwide_1M_s1 | flood ±2.52 cm | 28×28 | 1M | 1 | Guard-ring şekil testi (kayıp ilk guard koşusunu da yeniden üretir: ort. 179.877) |
| guardwide_1M_s2 | flood ±2.52 cm | 28×28 | 1M | 2 | Guard-ring şekil testi, bağımsız seed |

Guard-ring şekil testi analizi: `python analyze_guardwide.py` → `analysis/guardwide/`.
Sonuç: guard kristalleri de aydınlatılınca merkez 24×24 kenar kristalleri birim fluence başına
yaklaşık %7 artar, merkez değişmez; iç-dış fark ~5 yp'den ~0.2–1.5 yp'ye iner.
Yani flood haritasındaki kenar düşüşü büyük ölçüde **aydınlatılan alanın sınırından**
(komşu kristallerden gelen saçılma katkısının eksikliği) kaynaklanır.

## Eski dosyaların durumu (dokunulmadı)
| Eski dosya | Durum |
|---|---|
| Tüm eski statepoint'ler | seed=1 (varsayılan) ile koşulmuş. 100k, 1M'in alt kümesi; point 1M, 10M'in alt kümesi; guard ve referans korelasyonlu |
| `LYSO_Array/statepoint.100.h5` | Flood 1M ana referansı (belgede Uniform_Flood_511keV olarak geçiyor) |
| `Source_Comparison/Uniform_Flood_511keV/` | Yalnız CSV/PNG/betik kopyaları; statepoint yok |
| `LYSO_Array/energy_map.csv`, `uncertainty_map.csv`, `energy_heatmap.png`, `uncertainty_heatmap.png` | 100k (statepoint.10.h5) sonucu, 1M değil |
| `Point_Source_511keV/lyso_array_point_source_511keV_1M.py` ve `1M/` kopyası | Adı yanıltıcı: batches=1000, yani 10M betiği. 1M için `run_case.py point_1M_s1` kullanın |
| `Point_Source_511keV/statepoint.1000.h5` | 4 Aralık 10M koşusu; `10M/` ile sonuç olarak aynı (kopya) |
| İlk guard ring koşusu (±2.52 cm kaynak) | Diskte yok |
| `Energy_Spectra/` | Pulse-height çalışması; proje defteri v2 kapsamı dışında, bu doğrulamaya dahil değil |

## Yeniden çalıştırma
```bash
cd ~/Projects/OpenMC/ITU/First_Sim/Verification_v3
omc
python run_case.py --list
python run_case.py <ad>        # runs/<ad> zaten doluysa durur
python analyze_v3.py
```

## Belge ve sunum
- Proje defteri v3: `../OpenMC_LYSO_Ana_Proje_Defteri_v3.md` (v2 değiştirilmedi).
- Sunum grafiği: `python make_presentation_figs.py` → `analysis/presentation/guardring_radial_tr.png`;
  bu dosya sunum klasörüne kopyalandı (sunumun 4. slaytı).
