# Ötegezegen Avı: Grup 12 Raporu

| Alan | Değer |
|---|---|
| Grup | 12 / 17 |
| Sözcü öğrenci no | 24060826 |
| Depo | https://github.com/ahmetkahranam/openmp-exoplanet-hunt-grup12 |
| Gerçek veri | TESS Sektör 61, `kod/grup12.lcb` |

## 1. Özet

Grup 12'nin son paralel sürümü yıldızlar üzerinde `schedule(dynamic)` ile dış paralellik, her yıldızın periyot ızgarasında thread-özel tamponlarla iç paralellik ve OpenMP indirgemeleri kullanmaktadır. G2-karisik girdisinde sekiz iş parçacıklı son strateji 3,378 s sürmüş; 18,861 s seri referansa göre 5,58× hızlanma ve %69,8 verim sağlamıştır. D-doğrulama kümesinde seri ve paralel sonuçlar aynı aday ölçümlerini üretmiş; gezegen ve aktif-gezegen senaryolarında toplam geri bulma 95/124 (%76,6), yanlış alarm 1/70 (%1,4) olmuştur. Gerçek sektör diliminde 718 yıldız işlenmiş, 93 güçlü aday belirlenmiş ve bunların 14'ü grupça görsel incelemeye alınmıştır; incelemelerde gezegen adayı olarak önerilen nesne bulunmamıştır.

## 2. Paralelleştirme stratejisi

**Z1 – dış döngü:** `hepsini_isle` içindeki yıldız döngüsü `parallel for schedule(dynamic)` ile dağıtılmıştır. G1, G2 ve gerçek dilim için ayrıca `static`, `dynamic,1` ve `guided` çıktıları üretilmiştir. Gerçek dilimdeki tek koşu süreleri sırasıyla 108,995 s, 107,536 s, 110,516 s ve 109,428 s'dir. `dynamic` için varsayılan chunk boyu 1 olduğundan `dynamic` ile `dynamic,1` arasındaki küçük fark ölçüm oynaklığı olarak değerlendirilmiştir.

**Z2 – iç döngü:** Bir yıldızın periyot döngüsü paralel bölge içinde `schedule(dynamic)` ile dağıtılmıştır. `S` ve `C` çalışma tamponları her thread için bir kez ayrılmıştır. **Z3 – indirgeme:** Spektrum toplamları `reduction(+:top,top2)`, en iyi değer ve indeks ise eşitlikte küçük indeksi koruyan `declare reduction(eniyi_max:...)` ile birleştirilmiştir.

**Z4 – son karar:** İç içe paralellik seçilmiştir; dış yıldız döngüsü ile iç periyot döngüsü birlikte çalıştırıldığında çalışma zamanı için `OMP_MAX_ACTIVE_LEVELS=2` gerekir. G2'de dış döngü ölçümü 11,595 s iken iç içe son koşu 3,378 s'ye; tek yıldızlı G3'te dış döngü 11,158 s iken iç periyot koşusu yaklaşık 2,05 s'ye inmiştir. G1'de çok sayıda kısa yıldız bulunduğundan dış paralellik zaten yeterlidir; iç içe çalıştırma ek kazanç sağlamamıştır.

**İleri adımlar:** İ1 kapsamında faz/kutu indeksleri `omp simd` ile hesaplanmış, kutu taramasında `simd reduction(max:...)` kullanılmıştır. İ2 için LPT sıralaması ayrı `dis-dongu-z4` dalında denenmiştir; son dalda yer almamakta ve karşılaştırılabilir süre kaydı bulunmamaktadır. İ3 `--onbin 10` ile ölçülmüştür; bu işlem algoritmik sonucu değiştirdiğinden ana sonuç olarak kullanılmamıştır. İ4 (detrend paralelleştirmesi) uygulanmamış, İ5 (thread bağlama/topoloji) için `OMP_PLACES` ve `OMP_PROC_BIND` deneyi yapılmamıştır. `taskloop` sürümü son kodda bulunmamaktadır.

![BLS ve paralellik şeması](sekil/otegezegen_1.png)

## 3. Ölçüm ortamı

**Tablo 1. Ölçüm ortamı**

| Alan | Değer |
|---|---|
| Makine / işlemci | MacBook Air, Apple M1 |
| Çekirdekler | 8 CPU çekirdeği: 4 performans + 4 verimlilik; 8 mantıksal işlemci; SMT yok |
| NUMA / frekans | Tek SoC bellek alanı; NUMA düğümü yok; anlık frekans kaydedilmedi |
| Derleyici | GCC 16.2.0; Clang ölçümü yok |
| Bayraklar | `-O3 -march=native -fopenmp -Wall -Wextra` |
| `OMP_PLACES` / `OMP_PROC_BIND` | Ayarlanmamış (`-`); nested koşulda `OMP_MAX_ACTIVE_LEVELS=2` kullanıldı |
| Ölçüm istatistiği | `bench.h`: 1 ısınma + 5 tekrar, medyan; p ölçekleme süreleri tek koşu |
| Ölçüm yeri | Yerel M1 dizüstü bilgisayar; resmî sunucu kuyruğu ölçümü arşivde yok |

## 4. Süre ve hızlanma

**Tablo 2. Seri ve son strateji süreleri (s).** Seri süreleri sırasıyla G1/G2/G3 için 8,439 / 18,861 / 10,230 s'dir. Paralel p ölçekleme süreleri tek koşudur.

| Girdi | p | Seri | Son strateji (Z4) |
|---|---:|---:|---:|
| G1-ffi | 1 | 8,439 | 8,808 |
| G1-ffi | 2 | 8,439 | 2,571 |
| G1-ffi | 4 | 8,439 | 1,676 |
| G1-ffi | 8 = P_fiz = P_mant | 8,439 | 1,678 |
| G1-ffi | 16* | 8,439 | 1,617 |
| G2-karisik | 1 | 18,861 | 20,439 |
| G2-karisik | 2 | 18,861 | 7,158 |
| G2-karisik | 4 | 18,861 | 4,055 |
| G2-karisik | 8 = P_fiz = P_mant | 18,861 | 3,378 |
| G2-karisik | 16* | 18,861 | 11,583 |
| G3-uzun | 1 | 10,230 | 11,142 |
| G3-uzun | 2 | 10,230 | 5,914 |
| G3-uzun | 4 | 10,230 | 3,191 |
| G3-uzun | 8 = P_fiz = P_mant | 10,230 | 2,056 |
| G3-uzun | 16* | 10,230 | 11,169 |

* p=16 koşuları `OMP_MAX_ACTIVE_LEVELS=1` ile alınmıştır; p=8 iç içe koşularıyla aynı çalışma zamanı ayarı değildir ve sekiz çekirdekli M1 üzerinde aşırı abonelik oluşturur. `P_fiz=P_mant=8` olduğundan son iki satır ayrı donanım düzeyleri değildir.

**Tablo 3. p=8 için hızlanma ve verim.** Hızlanma `S=T_seri/T_p`, verim `E=S/8`.

| Girdi | Dış dinamik S | Dış dinamik E | İç periyot S | İç periyot E | Son strateji S | Son strateji E |
|---|---:|---:|---:|---:|---:|---:|
| G1-ffi | 5,21 | 0,651 | — | — | 5,03 | 0,629 |
| G2-karisik | 1,63 | 0,203 | — | — | 5,58 | 0,698 |
| G3-uzun | 0,92 | 0,115 | 5,00 | 0,625 | 4,98 | 0,622 |

Dış dinamik süreleri `sonuc/olcumler.csv` içindeki p=8 ölçümlerinden; son strateji süreleri p ölçekleme koşularından alınmıştır. G1 ve G2 için yalnız iç paralellik süresi ayrı olarak kaydedilmemiştir.

**Tablo 4. p=8 son strateji verim hızı.** Katlama hızı, CSV'deki `Σ(n_kullanilan × n_periyot) / süre` hesabıdır.

| Girdi | Yıldız/s | Katlama hızı (10⁹ nokta·periyot/s) |
|---|---:|---:|
| G1-ffi | 38,14 | 0,788 |
| G2-karisik | 2,37 | 1,522 |
| G3-uzun | 0,486 | 1,368 |

**Tablo 5. Karp–Flatt deneysel seri payı.** `e=(1/S−1/p)/(1−1/p)`.

| p | G2 son strateji | G3 iç periyot | G3 iç + paralel detrend (İ4) |
|---:|---:|---:|---:|
| 2 | -0,241 | 0,156 | uygulanmadı |
| 4 | -0,047 | 0,083 | uygulanmadı |
| 8 = P_fiz | 0,062 | 0,087 | uygulanmadı |

G2'nin p=2 ve p=4 değerlerindeki negatif `e`, ölçülen hızlanmanın ideal p sınırını aşmasıyla oluşur; negatif bir fiziksel seri payı olarak yorumlanmamalıdır. Önbellek etkileri ve tek koşulu sürelerin oynaklığı olası nedenlerdir.

**Tablo 6. Gerçek sektör 61 üzerinde strateji karşılaştırması, p=8 (tek koşu, saniye).** G1/G2/G3'e özgü bütün strateji süreleri arşivlenmediği için bu tabloda mevcut gerçek-dilim ölçümleri gösterilmiştir.

| Strateji | Süre (s) |
|---|---:|
| Dış `static` | 108,995 |
| Dış `dynamic` | 107,536 |
| Dış `dynamic,1` | 110,516 |
| Dış `guided` | 109,428 |
| İç periyot tek başına | 150,425 |
| İç içe paralellik | 125,397 |
| İç içe + SIMD | 125,292 |
| LPT + `dynamic,1` (İ2) | süre kaydı yok |
| `task` + `taskloop` | son kodda uygulanmadı |

Gerçek dilimde 718 yıldız bulunduğundan dış paralellik, yalnız iç paralellikten daha hızlıdır. İç içe paralellik G2 ve G3 gibi az sayıda/uzun yıldızlı sentetik girdilerde yararlı olmuş; gerçek dilimdeki bol yıldızlı iş yükünde ek paralellik yönetimi maliyeti getirmiştir. `bench.h` ile kaydedilen gerçek-dilim medyanı ayrıca 141,593603 s'dir; bu değer yukarıdaki tek koşu strateji karşılaştırmalarıyla aynı ölçüm serisi değildir.

## 5. Doğruluk ve geri bulma

**Tablo 7. D-doğrulama, SDE ≥ 7. S/N aralıkları gezegen + aktif-gezegen enjeksiyonlarını birlikte içerir.**

| Sürüm | S/N 5–10 | S/N 10–15 | S/N 15–25 | Tümü | Yanlış alarm | Süre (s), p=8 |
|---|---:|---:|---:|---:|---:|---:|
| Seri referans | 12/27 (44,4%) | 31/36 (86,1%) | 52/61 (85,2%) | 95/124 (76,6%) | 1/70 (1,4%) | 299,997* |
| Paralel son strateji | 12/27 (44,4%) | 31/36 (86,1%) | 52/61 (85,2%) | 95/124 (76,6%) | 1/70 (1,4%) | 57,489949** |
| Paralel + `--onbin 10` | 12/27 (44,4%) | 31/36 (86,1%) | 52/61 (85,2%) | 95/124 (76,6%) | 1/70 (1,4%) | 15,626* |

* Tek koşu. ** `bench.h` 1 ısınma + 5 tekrar medyanı. Seri ve normal paralel CSV'leri 240 yıldız için okunduğunda ölçüm değerleri eşittir. `--onbin 10` aynı toplu geri bulma oranlarını vermiş olsa da 240 satırın 126'sında aday ölçümleri değişmiştir; bu nedenle seri referansla birebir eşdeğer değildir. Normal gezegen senaryosunda geri bulma 86/101 (%85,1), aktif-gezegen senaryosunda 9/23 (%39,1)'dir.

## 6. Gerçek veri sonucu

**Tablo 8. Sentetik prova ve gerçek sektör sonucu.**

| Alan | Sentetik prova | Gerçek sektör |
|---|---|---|
| Grup / sektör | Grup 12 sentetik dilimi | Grup 12 / Sektör 61 |
| Yıldız / TIC sayısı | 100 | 718 |
| Paket noktası | 1.640.039 | 11.186.029 |
| Süre, p=8 | kayıt yok | 141,593603 s (medyan) |
| Güçlü aday | 55 | 93 |
| TOI / geri bulma | 43/47 normal gezegen; aktif gezegen 0/7 | değerlendirme betiğine göre 22/25 (%88) |
| Yanlış pozitif / inceleme | 1/32 sinyalsiz yanlış alarm | 60 yanlış-pozitif adayı / 14 incelenecek |

Gerçek dilimin TIC listesinde 718 benzersiz kayıt vardır ve `.lcb` paketi de 718 yıldız içerir; listelenen hedeflerden atlanan kayıt görülmemiştir. Katalogda 25 TIC için periyot/harmonik eşleşme (22 doğrudan, 3 harmonik) bulunur. Bununla birlikte `katalog_birlestir.py` geri-bulma özeti, çok gezegenli TIC'lerde ilk TOI periyodunu esas aldığı için 22/25 raporlamaktadır. Güçlü aday ölçütü `SDE≥7`, `S/N≥7` ve en az iki geçiştir; 93 güçlü adayın 19'u TOI eşleşmeli, 60'ı yanlış-pozitif adayı ve 14'ü incelemeye ayrılmıştır.

![Sektör 61 gerçek ışık eğrisi örnekleri](sekil/gercek_veri.png)

**Tablo 9. İnceleme formları özeti.** Otomatik bayraklar bu 14 kayıtta boştur; diğer grup kararları depoda bulunmadığından `—` bırakılmıştır.

| TIC | Periyot (g) | Derinlik (ppm) | SDE | Bayraklar | Grup 12 kararı | Diğer grup |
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

14 formun son kontrolünde 5 nesne yıldız değişkenliği/alet kaynaklı değişim, 9 nesne belirsiz olarak bırakılmıştır. Gezegen adayı veya kesin örten çift kararı verilmemiştir. ExoFOP komşu yıldız incelemesi ve hedef-piksel merkez kayması testi yapılmamıştır; bu nedenle formlar kesin doğrulama değil, ön eleme niteliğindedir.

## 7. Tartışma

D-doğrulamada normal paralel sürümün seri referansla ölçüm bazında eşleşmesi, OpenMP iş bölümünün sayısal sonucu bozmadığını göstermektedir. Buna karşılık 10 dakikalık önceden binleme çalışma süresini düşürse de 126 yıldızın çıktı ölçümlerini değiştirmiştir; hız kazanımı paralel hızlanmadan ayrı bir algoritmik değişiklik olarak ele alınmalıdır. p=16 sonuçlarının G2 ve G3'te belirgin biçimde kötüleşmesi, sekiz çekirdekli M1 üzerinde aşırı abonelikle uyumludur. Gerçek dilimde 14 adayın hiçbiri gezegen olarak önerilmemiştir; komşu yıldız ve centroid kontrolleri tamamlanmadan adaylar bildirilmemelidir.

Ölçümlerin tamamı yerel Apple M1 bilgisayarında alınmıştır; ödev yönergesindeki sunucu kuyruğu ölçümü, GCC/Clang karşılaştırması, `OMP_PLACES`/`OMP_PROC_BIND` topoloji deneyi ve paralel detrend ölçümü bu arşivde yoktur. p ölçekleme ve bazı strateji süreleri tek koşudur; küçük farklar kesin üstünlük kanıtı sayılmamalıdır.

## 8. Görev dağılımı

**Tablo 10. Görev dağılımı.** İsim ve görevler, depo commit geçmişi ile aday formlarındaki ortak inceleyici kaydından çıkarılmıştır; bireysel öğrenci numarası kaydedilmeyen üyeler için numara uydurulmamıştır.

| Öğrenci (ad, no) | Üstlendiği adımlar | Ortak işe katkısı |
|---|---|---|
| Mehmet İnal (24061134) | Dış yıldız döngüsü, SIMD (I1), p ölçekleme ve ölçüm incelemesi | Gerçek veri kataloğu ve 14 aday formunun ortak incelemesi |
| Ahmet Kahraman (24060826) | Z1 schedule karşılaştırmaları ve ayrı dalda LPT (İ2) denemesi | Kod/strateji denemeleri ve aday formlarının ortak incelemesi |
| Furkan Yasin Leylek (23060156) | Bireysel kod commit'i arşivde görünmüyor; ayrı kod görevi atanmamıştır | 14 aday formunda ortak inceleyici olarak yer alır |

## 9. Hazır kod ve yapay zekâ beyanı

Ödev deposunda sağlanan seri BLS referansı, ortak ölçüm düzeneği ve veri üretim/katalog araçları kullanılmıştır; `ortak/bench.h` değiştirilmemiştir. Bu raporun metin düzenlemesi, mevcut ölçüm ve katalog çıktılarının raporlaştırılması ve aday formlarının tutarlılık kontrolünde ChatGPT'den destek alınmıştır.

## Kaynaklar ve veri atfı

- G. Kovács, S. Zucker, T. Mazeh, “A box-fitting algorithm in the search for periodic transits,” *Astronomy & Astrophysics*, 391, 369–377, 2002.
- G. R. Ricker vd., “Transiting Exoplanet Survey Satellite (TESS),” *JATIS*, 1(1), 014003, 2015.
- J. M. Jenkins vd., “The TESS science processing operations center,” *Proc. SPIE* 9913, 2016.
- TESS SPOC 2 dakikalık ışık eğrileri, MAST, doi:10.17909/t9-nmc8-f686.
- ExoFOP-TESS, doi:10.26134/ExoFOP5.

*This work includes data collected by the TESS mission. Funding for the TESS mission is provided by NASA's Science Mission Directorate.*
