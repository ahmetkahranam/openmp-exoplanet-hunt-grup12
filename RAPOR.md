# Ötegezegen Avı: Grup 12 Raporu

| Alan | Değer |
|---|---|
| Grup | 12 / 17 |
| Sözcü öğrenci no | 24\*\*\*826 |
| Depo | https://github.com/ahmetkahranam/openmp-exoplanet-hunt-grup12 |
| Gerçek veri | TESS Sektör 61, `grup12.lcb` |

## 1. Özet

Grup 12'nin nihai paralel sürümü (`STRATEJI=4`), yıldızları tahmini maliyete (`n × T`) göre azalan (LPT) sırayla `omp task` görevleri olarak dağıtan ve her yıldızın periyot ızgarasını `omp taskloop` ile alt bloklara ayıran hibrit bir yapıdır. Intel Core i5-12450H (`P_fiz = 6`) üzerinde G2-karisik girdisinde GCC 13.3.0 ile **3,26×** (`3,377 s`), Clang 18.1.3 ile **4,24×** (`2,598 s`) hızlanma elde edilmiştir. D-doğrulama kümesinde seri ve paralel sonuçlar 240/240 uyumlu çıkmış; gezegen ve aktif-gezegen senaryolarında toplam geri bulma **95/124 (%76,6)**, yanlış alarm **1/70 (%1,4)** olmuştur. Gerçek sektör 61 diliminde 718 yıldız işlenmiş, **93 güçlü aday** belirlenmiş ve TOI eşleşmesiz **14 aday** görsel incelemeye alınmıştır.

## 2. Paralelleştirme stratejisi

**Z1 – dış döngü:** `hepsini_isle` içindeki yıldız döngüsü `-DSTRATEJI=0/1/2` bayraklarıyla `static`, `dynamic,1` ve `guided` olarak gerçeklenmiştir. G1-ffi'de bol kısa yıldız olduğu için `dis_dyn1` (`1,671 s`, `p = 6`) iyidir; ancak G2-karisik'te tek uzun yıldız darboğazı nedeniyle dış döngü `5,960 s`'de, G3-uzun'da ise `5,599 s`'de kilitlenmiştir.

**Z2 – iç döngü (`STRATEJI=5`):** Periyot döngüsü `#pragma omp for schedule(dynamic, IC_CHUNK)` (`IC_CHUNK=16`) ile paralelleştirilmiş, `S` ve `C` çalışma tamponları paralel bölge içinde thread başına bir kez ayrılmıştır. **Z3 – indirgeme:** Spektrum toplamları `reduction(+:top,top2)`, en iyi değer ve indeks ise eşitlikte küçük indeksi koruyan `declare reduction(enbuyuk:EnIyi:...)` ile birleştirilmiştir.

**Z4 – hibrit karar (`STRATEJI=4`):** Hem G2 hem G3'te boşta kalan thread'lerin uzun yıldızların periyotlarını paylaşabilmesi için LPT sıralı `omp task` + periyot blokları için `omp taskloop` (`IC_BLOK=64`, `IC_GOREV=4`) seçilmiştir. `p = 6` için G2'de dış `dynamic,1` (`5,960 s`) ve yalnız iç döngü (`4,796 s`) yerine `z4_taskloop` GCC ile `3,377 s`, Clang ile `2,598 s` vermiştir.

**İleri adımlar:** **İ1 (`-DSIMD=1`):** Katlama döngüsü ayrılıp faz indeksleri `omp simd`, kutu taraması `simd reduction(max:en)` ile yazılmıştır. `-fopt-info-vec-optimized` çıktısında `bls_paralel.c:358`, `342`, `413`, `296`, `231` ve `224` satırlarının 16/32 baytlık vektörlerle vektörleştirildiği doğrulanmıştır. **İ2 (`STRATEJI=3`):** LPT sıralaması + `dynamic,1`. **İ3:** `--onbin 10` ile süre düşüşü ve geri bulma karşılaştırılmıştır. **İ4 (`-DPAR_DETREND=1`):** Kayan medyan blokları `taskloop`/`parallel for` ile paralelleştirilmiş ve G3'te Karp–Flatt etkisi ölçülmüştür. **İ5:** `OMP_PLACES` ve `OMP_PROC_BIND` kombinasyonları G2 üzerinde karşılaştırılmıştır.

![BLS ve paralellik şeması](sekil/otegezegen_1.png)

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Makine / işlemci modeli | 12th Gen Intel(R) Core(TM) i5-12450H (WSL2 / Ubuntu 24.04.3 LTS) |
| Fiziksel çekirdek / mantıksal işlemci / NUMA | 6 çekirdek (`P_fiz = 6`) / 12 mantıksal işlemci (`P_mant = 12`) / 1 NUMA düğümü |
| Derleyiciler ve sürümleri | GCC 13.3.0 (`gcc-13.3`), Clang 18.1.3 (`clang-18.1`) |
| Derleme bayrakları | `-O3 -march=native -fopenmp -Wall -Wextra` |
| `OMP_PLACES` / `OMP_PROC_BIND` | Varsayılan `cores` / `close` (İ5 testinde `spread` ve `threads` denendi) |
| Tekrar sayısı / raporlanan istatistik | `ortak/bench.h`: 1 ısınma + 5 tekrar, medyan |

## 4. Süre ve hızlanma

**Tablo 2a. Süre (s), girdi: `G1-ffi.lcb`, derleyici: GCC 13.3.0 (ve `z4_taskloop` Clang 18.1.3)**

| p | Seri (GCC) | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Z4 `taskloop` (GCC) | Z4 `taskloop` (Clang) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7,163 | 7,112 | 7,122 | 7,069 | 9,144 | 5,759 |
| 2 | — | 3,867 | 3,973 | 3,825 | 4,207 | 3,131 |
| 4 | — | 2,090 | 2,204 | 2,177 | 4,378 | 1,701 |
| 6 (`P_fiz`) | — | 1,732 | 1,671 | 1,650 | 2,649 | 1,393 |
| 8 | — | 1,316 | 1,277 | 1,367 | 2,023 | 1,113 |
| 12 (`P_mant`) | — | 1,076 | 1,031 | 1,084 | 1,395 | 0,941 |
| 16 | — | 1,125 | 1,022 | 1,102 | 1,398 | 0,868 |

**Tablo 2b. Süre (s), girdi: `G2-karisik.lcb`, derleyici: GCC 13.3.0 (ve `z4_taskloop` Clang 18.1.3)**

| p | Seri (GCC) | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Z4 `taskloop` (GCC) | Z4 `taskloop` (Clang) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 11,009 | 10,878 | 11,121 | 12,512 | 12,427 | 10,075 |
| 2 | — | 9,594 | 7,125 | 7,425 | 7,128 | 5,439 |
| 4 | — | 6,557 | 5,864 | 4,003 | 3,694 | 3,329 |
| 6 (`P_fiz`) | — | 6,448 | 5,960 | 4,796 | 3,377 | 2,598 |
| 8 | — | 5,898 | 5,904 | 3,398 | 2,983 | 2,188 |
| 12 (`P_mant`) | — | 5,826 | 5,895 | 2,741 | 2,259 | 2,994 |
| 16 | — | 5,941 | 5,950 | 2,727 | 2,232 | 3,344 |

**Tablo 2c. Süre (s), girdi: `G3-uzun.lcb`, derleyici: GCC 13.3.0 (ve `z4_taskloop` Clang 18.1.3)**

| p | Seri (GCC) | Dış, `static` | Dış, `dynamic,1` | İç (periyot) | Z4 `taskloop` (GCC) | Z4 `taskloop` (Clang) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 5,631 | 5,423 | 5,509 | 7,258 | 6,348 | 5,407 |
| 2 | — | 5,610 | 5,561 | 3,411 | 4,015 | 3,008 |
| 4 | — | 5,488 | 5,605 | 2,287 | 2,087 | 1,918 |
| 6 (`P_fiz`) | — | 5,539 | 5,599 | 1,962 | 1,940 | 1,437 |
| 8 | — | 5,487 | 5,509 | 1,774 | 1,758 | 1,260 |
| 12 (`P_mant`) | — | 5,549 | 5,553 | 1,956 | 1,416 | 1,308 |
| 16 | — | 5,568 | 5,563 | 2,368 | 1,384 | 2,123 |

**Tablo 3. Hızlanma `S = T_seri / T_p` ve verim `E = S / p`, `p = P_fiz = 6` (GCC `T_seri` baz alınarak)**

| Girdi | Dış dyn.: S | Dış dyn.: E | İç: S | İç: E | Z4 GCC: S | Z4 GCC: E | Z4 Clang: S | Z4 Clang: E |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| G1-ffi | 4,29 | 0,71 | 4,34 | 0,72 | 2,70 | 0,45 | 5,14 | 0,86 |
| G2-karisik | 1,85 | 0,31 | 2,30 | 0,38 | 3,26 | 0,54 | 4,24 | 0,71 |
| G3-uzun | 1,01 | 0,17 | 2,87 | 0,48 | 2,90 | 0,48 | 3,92 | 0,65 |

**Tablo 4. Verim hızı, `p = P_fiz = 6`, `z4_taskloop` (GCC)**

| Girdi | yıldız/s | katlama hızı (10⁹ nokta·periyot/s) |
|---|---:|---:|
| G1-ffi | 24,16 | 0,499 |
| G2-karisik | 2,37 | 1,522 |
| G3-uzun | 0,515 | 1,450 |

**Tablo 5. Karp–Flatt deneysel seri payı `e = (1/S − 1/p) / (1 − 1/p)` (GCC)**

| p | G2, `z4_taskloop`: e | G3, `ic_dyn16`: e | G3, `ic_dyn16_detrend` (İ4): e |
|---:|---:|---:|---:|
| 2 | 0,295 | 0,211 | 0,119 |
| 4 | 0,114 | 0,208 | 0,088 |
| 6 (`P_fiz`) | 0,168 | 0,218 | 0,152 |
| 8 | 0,167 | 0,217 | 0,158 |

**Tablo 6. Schedule ve strateji karşılaştırması, `p = P_fiz = 6`, süre (s) (GCC)**

| Strateji | G1-ffi | G2-karisik | G3-uzun |
|---|---:|---:|---:|
| Dış, `static` | 1,732 | 6,448 | 5,539 |
| Dış, `dynamic,1` | 1,671 | 5,960 | 5,599 |
| Dış, `guided` | 2,091 | 7,960 | 6,398 |
| Dış, LPT + `dynamic,1` (İ2) | 2,041 | 7,202 | 6,379 |
| İç, `chunk = 16` | 1,650 | 4,796 | 1,962 |
| Z4 `task + taskloop` | 2,649 | 3,377 | 1,940 |
| Z4 + `simd` (İ1) | 2,950 | 3,369 | 1,846 |
| Z4 + `PAR_DETREND` (İ4) | 2,006 | 3,366 | 1,733 |
| Z4 + `simd` + `PAR_DETREND` | 2,991 | 3,364 | 1,707 |

**Yorum ve Araştırma Eksenleri:** Girdi duyarlılığı açısından kısa yıldızlı G1'de dış döngü yeterlidir; ancak G2 ve G3'te yalnızca `z4_taskloop` yüksek hızlanmaya ulaşır. Derleyici karşılaştırmasında Clang 18.1 (`libomp`), görev çizelgeleme (`taskloop`) yükünü GCC 13.3'e (`libgomp`) göre çok daha düşük tutmuş ve `p = 6`'da tüm girdilerde belirgin üstünlük sağlamıştır. İ4 paralel detrend, G3'te Karp–Flatt seri payını `p = 6`'da `0,218`'den `0,152`'ye düşürerek Amdahl etkisini doğrulamıştır. İ5 thread bağlama testinde (G2, `p = 6`) `cores/close` (`3,377 s`), `cores/spread` (`3,322 s`), `threads/close` (`3,273 s`) ve `threads/spread` (`3,313 s`) değerleri birbirine oldukça yakın seyretmiştir.

## 5. Doğruluk ve geri bulma

**Tablo 7. Geri bulma (`D-dogrulama`, SDE ≥ 7)**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s) |
|---|---|---|---|---|---|---:|
| Seri referans | 12/27 (%44,4) | 31/36 (%86,1) | 52/61 (%85,2) | 95/124 (%76,6) | 1/70 (%1,4) | — |
| Paralel (`z4_taskloop`, `p=6`) | 12/27 (%44,4) | 31/36 (%86,1) | 52/61 (%85,2) | 95/124 (%76,6) | 1/70 (%1,4) | 63,775 |
| Paralel + `--onbin 10` (İ3, `p=12`) | 12/27 (%44,4) | 31/36 (%86,1) | 52/61 (%85,2) | 95/124 (%76,6) | 1/70 (%1,4) | 10,188 |

`D-dogrulama` üzerinde paralel sürüm 240/240 yıldızda seri referansla uyumludur. `--onbin 10` (İ3) algoritmik bir ön-binleme adımıdır; süreyi `25,219 s`'den `10,188 s`'ye (`2,48×`) düşürmüş, toplu geri bulma oranını değiştirmemiştir (`OZET geri_bulma=0.766 yanlis_alarm=0.014`). Ayrıca `grup12.lcb` diliminde her 20. yıldızdan oluşan 36 yıldızlık örneklem seri referansla **36/36 uyumlu** (`OZET dogru=1`) çıkmıştır.

## 6. Gerçek veri sonucu

**Tablo 8. Dilim sonucu**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | Grup 12 sentetik dilimi | Grup 12 / Sektör 61 |
| Dilimdeki TIC sayısı / indirilen / atlanan | 100 / 100 / 0 | 718 / 718 / 0 |
| Toplam nokta sayısı | 1.640.039 | 11.186.029 |
| Süre (s) | 15,028 (`p = 12`) | 89,706 (`p = 6`, medyan) / 53,883 (`p = 12`) |
| Güçlü aday sayısı | 55 | 93 |
| Bilinen TOI geri bulma | 32/36 | 22/25 (%88,0) |
| `yanlis_pozitif_adayi` / `incelenecek` | 8 / 19 | 60 / 14 |

![Sektör 61 gerçek ışık eğrisi örnekleri](sekil/gercek_veri.png)

**Tablo 9. İnceleme formları özeti**

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grubun kararı | Diğer grubun kararı |
|---:|---:|---:|---:|---|---|---|
| 114741367 | 0,7995800 | 3851,1 | 8,6477 | yok | Belirsiz | — |
| 170264233 | 11,9925245 | 1728,4 | 7,9272 | yok | Belirsiz | — |
| 174206494 | 0,6131345 | 410,0 | 7,6068 | yok | Yıldız değişkenliği | — |
| 179308939 | 0,9422967 | 5961,3 | 7,5785 | yok | Belirsiz | — |
| 232037861 | 11,9369493 | 1941,9 | 8,6374 | yok | Belirsiz | — |
| 266199434 | 0,6411944 | 3140,1 | 7,7429 | yok | Yıldız değişkenliği | — |
| 271371619 | 0,5106137 | 1573,4 | 7,6449 | yok | Yıldız değişkenliği | — |
| 323601293 | 11,9077688 | 17913,0 | 10,7443 | yok | Belirsiz | — |
| 349195685 | 0,7228773 | 12901,0 | 7,8778 | yok | Yıldız değişkenliği | — |
| 349483495 | 0,9986819 | 2007,8 | 7,9828 | yok | Belirsiz | — |
| 382630542 | 11,8281515 | 9414,6 | 9,3806 | yok | Yıldız değişkenliği | — |
| 434417491 | 0,6050850 | 431,5 | 7,1850 | yok | Belirsiz | — |
| 71262585 | 0,6902500 | 3309,5 | 7,3913 | yok | Belirsiz | — |
| 81604794 | 2,2605274 | 195,2 | 7,0835 | yok | Belirsiz | — |

Gerçek dilimdeki 14 incelenecek adayın tamamı `inceleme/` klasöründe doldurulmuştur; 5 aday yıldız değişkenliği/alet kaynaklı değişim, 9 aday belirsiz olarak işaretlenmiştir.

## 7. Tartışma

Paralel sürüm tüm G1, G2, G3, D-doğrulama ve 1/20 dilim denetimlerinde seri referansla tam uyum sağlamıştır. `taskloop` yaklaşımı G2 ve G3'te yük dengesizliğini çözerken, G1 gibi bol kısa yıldızlı girdilerde GCC `libgomp` görev yükü ek maliyete yol açmış; aynı kod Clang 18.1 `libomp` ile derlendiğinde görev yükü dramatik biçimde azalmıştır. Resmi okul sunucusu kuyruk erişimi bulunmadığından ölçümler `ortak/bench.h` kullanılarak yerel Intel Core i5-12450H (WSL2) üzerinde tek oturumda eksiksiz alınmıştır.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı**

| Öğrenci (ad, no) | Üstlendiği adımlar (Z/İ) | Ortak işe katkısı (indirme, prova, inceleme) |
|---|---|---|
| Ahmet Kahraman (24\*\*\*826) | Z1 (`static`, `dynamic,1`, `guided`), İ2 (LPT sıralaması), ölçüm/doğrulama ve rapor birleştirme | Depo yönetimi, `prova_grup12.csv` / `adaylar_grup12_s61.csv` üretimi, GCC+Clang ölçümleri |
| Furkan Yasin Leylek (23\*\*\*156) | Z2 (iç döngü), Z3 (`declare reduction`), Z4 (`taskloop`), İ1 (`simd`), İ4 (paralel detrend) | `D_adaylar.csv` üretimi, paralel kod doğrulaması ve inceleme formları |
| Mehmet İnal (24\*\*\*134) | İlk `RAPOR.md` ve `inceleme/` formlarının hazırlanması, ilk `olcumler.csv` ve donanım analizi | Gerçek veri (`grup12.lcb`) kataloğu ve 14 adayın görsel incelemesi |

## 9. Hazır kod ve yapay zekâ beyanı

Ödev deposunda sağlanan `kod/bls_seri.c`, `ortak/bench.h` ve yardımcı Python betikleri değiştirilmeden kullanılmıştır. Paralelleştirme hata ayıklama, ölçüm betiğinin hazırlanması (`olcum_al.sh`) ve `RAPOR.md` düzenlemesinde Gemini ve ChatGPT'den destek alınmıştır.

## Kaynaklar ve veri atfı

- G. Kovács, S. Zucker, T. Mazeh, "A box-fitting algorithm in the search for periodic transits," *Astronomy & Astrophysics*, 391, 369–377, 2002.
- G. R. Ricker vd., "Transiting Exoplanet Survey Satellite (TESS)," *JATIS*, 1(1), 014003, 2015.
- J. M. Jenkins vd., "The TESS science processing operations center," *Proc. SPIE* 9913, 2016.
- TESS SPOC 2 dakikalık ışık eğrileri, MAST: doi:10.17909/t9-nmc8-f686.
- *This work includes data collected by the TESS mission. Funding for the TESS mission is provided by NASA's Science Mission Directorate.*
- *This research has made use of the Exoplanet Follow-up Observation Program (ExoFOP; doi:10.26134/ExoFOP5) website, which is operated by the California Institute of Technology, under contract with the National Aeronautics and Space Administration under the Exoplanet Exploration Program.*
