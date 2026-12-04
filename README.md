# Türkiye Sistemik ve Varoluşsal Risk Simülasyonu

**Canlı Uygulama:** [https://mserman90.github.io/turkiye-risk-simulasyonu/](https://mserman90.github.io/turkiye-risk-simulasyonu/)  
**Model Türü:** Ayrık Zamanlı Deterministik Sistem Dinamiği (System Dynamics) + Stokastik Monte Carlo Belirsizlik Bandı ($N = 40$, P10–P90)

---

## 1. Özet ve Amaç

Bu simülasyon; Türkiye'nin kritik altyapı, ekoloji ve sosyo-ekonomik sistemlerini birbirine bağlı **5 ana durum değişkeni** üzerinden modelleyen bir **çok katmanlı kaskat kriz (cascading risk)** karar destek aracıdır. Tekil şokların (Marmara depremi, hidrolojik kuraklık, enerji arz kesintisi, bölgesel sıcaklık anomalisi) sistemler arası geri besleme döngüleriyle nasıl bileşik (compound) bir krize dönüştüğünü ve yapısal politika müdahalelerinin bu yayılımı nasıl sönümlediğini 365 günlük zaman ufku üzerinde inceler.

---

## 2. Matematiksel Formülasyon

Model, her ayrık zaman adımında ($\Delta t = 1\text{ gün}$, $t \in [0, 365]$) beş düğümün normalize stres seviyesini $S_i(t) \in [0, 100]$ günceller:

$$\frac{dS_i}{dt} = \alpha_i \cdot E_i(t) + \sum_{j \neq i} \left[ W_{ji} \cdot (1 - M_{ji}) \cdot \max\big(0, S_j(t) - \theta_j\big) \right] - \rho_i \cdot S_i(t)$$

Burada:
- **$E_i(t)$ (Dışsal Şok Girdisi):** Marmara sismik büyüklüğü ($M_w$), hidrolojik kuraklık şiddeti ($\%$), enerji arz/şebeke kesintisi ($\%$) ve bölgesel sıcaklık anomalisi ($+^\circ\text{C}$).
- **$\theta_j = 22$ (Devrilme Eşiği / Tipping Point):** Kaynak düğümdeki stres $\%22$ eşiğini aştığında komşu düğümlere kaskat şok transferi başlar.
- **$W_{ji}$ (Kaskat Yayılım Katsayısı):** $j$ düğümünden $i$ düğümüne aktarılan şokun göreli şiddeti.
- **$M_{ji}$ (Politika Sönümleme Faktörü):** Aktifleştirilen stratejik müdahalenin ilgili kenar üzerindeki azaltım oranı.
- **$\rho_i$ (Doğal Toparlanma / Adaptasyon Hızı):** Sistemin kendi kendini onarma ve kurumsal müdahale kapasitesi.

### 2.1. Ulusal Dayanıklılık Endeksi ve Bileşik Kriz Cezası

Bileşik Ulusal Dayanıklılık Endeksi ($R(t)$), alt sistemlerin ağırlıklı stres ortalaması ile eşzamanlı kritik sistem sayısına bağlı doğrusal olmayan kaskat cezasının birleşimidir:

$$R(t) = \text{clamp}\Big(100 - \bar{S}(t) - P_{\text{cascade}}(t),\ 2,\ 99\Big)$$

- **Ağırlıklı Ortalama Stres:** $\bar{S}(t) = 0.15 S_{\text{seismic}} + 0.15 S_{\text{climate}} + 0.22 S_{\text{energy}} + 0.23 S_{\text{water}} + 0.25 S_{\text{socio}}$
- **Kaskat Kilitlenme Cezası ($P_{\text{cascade}}$):** Aynı anda 3 veya daha fazla düğüm $S_i(t) > 55$ kritik eşiğini aşarsa, her ek kritik düğüm için $+5.5$ puan ek ceza uygulanır.

### 2.2. Monte Carlo Belirsizlik Bandı (P10–P90)

Deterministik temel yörüngeye ek olarak, kaskat ağırlıkları ve toparlanma hızları üzerinde $\pm\%14$ parametre belirsizliği tanımlanarak **40 stokastik koşu** ($N = 40$) gerçekleştirilir. Zaman serisi grafiğinde *Ulusal Dayanıklılık* eğrisinin etrafındaki gölgeli yeşil alan **P10–P90 güven aralığını** temsil eder.

---

## 3. Kaskat Etkileşim Ağı ve Ağırlık Matrisi ($W_{ji}$)

| Kaynak Düğüm ($j$) | Hedef Düğüm ($i$) | Katsayı ($W_{ji}$) | Sönümleyici Politika ($M_{ji}$) | Fiziksel / Ekonomik Mekanizma |
| :--- | :--- | :---: | :--- | :--- |
| Sismik Şok (Marmara) | Enerji & Şebeke | `0.68` | Mikro Şebekeler (`-45%`) | Trafo merkezleri ve iletim hatlarında fiziksel hasar |
| Sismik Şok (Marmara) | Sosyo-Ekonomi | `0.75` | Sanayi Desantralizasyonu (`-50%`) | Sanayi üretimi ve liman/finans düğümlerinin kilitlenmesi |
| Sismik Şok (Marmara) | Hidroloji & Tarım | `0.38` | Stratejik Su Rezervi (`-35%`) | Ana isale hatları, baraj gövdeleri ve arıtma hasarı |
| İklim & Kuraklık | Hidroloji & Tarım | `0.72` | Basınçlı Sulama (`-42%`) | Evapotranspirasyon artışı, baraj doluluk ve rekolte kaybı |
| İklim & Kuraklık | Enerji & Şebeke | `0.42` | Mikro Şebekeler (`-40%`) | HES üretim düşüşü ve yaz soğutma pik yük artışı |
| Enerji & Şebeke | Hidroloji & Tarım | `0.48` | Mikro Şebekeler (`-45%`) | Tarımsal sulama pompaları ve arıtma tesislerinin durması |
| Enerji & Şebeke | Sosyo-Ekonomi | `0.64` | Mikro Şebekeler (`-45%`) | Sanayi, telekomünikasyon ve finansal ödeme kesintileri |
| Hidroloji & Tarım | Sosyo-Ekonomi | `0.66` | Stratejik Su Rezervi (`-35%`) | Gıda enflasyonu, zorunlu iklim göçü ve sosyal baskı |
| Hidroloji & Tarım | Enerji & Şebeke | `0.32` | Basınçlı Sulama (`-30%`) | Termik santral soğutma suyu kısıtı ve HES kapasite kaybı |
| Sosyo-Ekonomi | Enerji & Şebeke | `0.25` | Sanayi Desantralizasyonu (`-35%`) | Şebeke bakım/onarım finansmanı ve yakıt tedarik aksaması |

---

## 4. Fiziksel Birim Eşlemeleri

Üst gösterge kartlarında yer alan 0–100 arası normalize indeksler, karar vericiler için yaklaşık fiziksel büyüklüklere eşlenmiştir:
- **Gıda & Su Güvenliği:** Baraj doluluk ve tarımsal su yeterlilik oranı (`~%... Baraj`)
- **Enerji Sürekliliği:** Ulusal puant talep (~52 GW referans) üzerinden tahmini güç açığı (`~... GW Açık`)
- **Ekonomik Kapasite:** Azami %38 daralma bandı üzerinden tahmini GSYİH kaybı (`~-%... GSYİH`)
- **İç Göç & Kriz Baskısı:** Marmara ve etkilenen havzalardaki ~14.5M risk altındaki nüfus ölçeği üzerinden yerinden edilme projeksiyonu (`~...M Kişi`)

---

## 5. Kullanım Kılavuzu

> **Bu Uygulama Ne İşinize Yarar?**  
> Deprem, kuraklık, elektrik kesintisi veya pahalılık gibi büyük sorunlar tek başına kalmaz; biri diğerini tetikler. Örneğin büyük bir deprem olursa elektrik kesilir, elektrik kesilince sular akmaz ve iş yerleri durur. Bu uygulama, böyle bir felaket yaşanmadan önce *"Eğer şu olursa, ardından ne olur?"* sorusunu görmenizi ve alınacak önlemlerin zararı ne kadar azaltacağını önceden test etmenizi sağlar.

1. **Hazır Senaryolar, Canlı Veri & 7 Şok Kaydırıcısı:** Sol taraftaki **12 Hazır Kriz Senaryosu**'ndan birini tek tıkla seçebilir veya **Canlı Veri Çek** ile bugünkü gerçek deprem (USGS), hava durumu/AQI (Open-Meteo) ve döviz kuru (USD/TRY) verilerini Bayesci güncelleme ile yükleyebilirsiniz. 7 kaydırıcı ile deprem, kuraklık, enerji, sıcaklık, **Küresel Şok**, **Siber & Telekom** ve **Yurtiçi Finansal Şok** değerlerini ayarlayabilirsiniz.
2. **Önlemler, Gecikme & Tatbikat Modu:** **7 Stratejik Önlem**den istediklerinizi işaretleyip zararı ne kadar azalttığını görebilir, **Müdahale Gecikmesi (`Policy Lag`)** ile geç kalmanın etkisini test edebilirsiniz. **Tatbikat Modu** ile en fazla 3 önlem seçilebilen rol yapma tatbikatı başlatabilir, **CaSUS / Delphi** paneliyle 4 disiplinin uzman puanlarını birleştirebilirsiniz.
3. **Kayan Şerit, Grafik, 81 İl & Bankacılık Stres Testi:** Sağdan sola kayan şeritten olayları, altındaki grafikten 1 yıllık gidişatı (Halton QMC P10–P90 bandı ve CVaR %95 ile) ve **81 İl Haritası**'ndan maruziyet ağırlıklı il risklerini izleyebilirsiniz. **Leontief I-O** ve **CSE Bankacılık Stres Testi (CAR, LCR, NPL, TCMB/TMSF)** panelleriyle sektörel ve finansal etkileri görebilirsiniz.
4. **Oynatma, Backtesting, Paylaşım & İndirme:** **Oynat / Devam Et** (veya `Space` tuşu) ile zamanı başlatıp `0.25x – 5x` arası hızlandırabilir; grafik veya kayan olay şeridine **tıklayarak** istediğiniz güne atlayabilirsiniz. **Backtesting** ile 6 tarihsel kriz, özel CSV veya **MCMC JSON** (`calibration_mcmc.py`) üzerinden OOS RMSE/MAE doğrulaması yapabilir, **Paylaş** ile senaryoyu link olarak kopyalayabilir, **CSV** ile indirebilirsiniz.

### Örnek Kullanım Senaryoları
- **Senaryo A ("Bugün Risk Ne Durumda?"):** *Canlı Veri Çek* düğmesine basın → *Oynat* tuşuna basıp *81 İl Haritası*'ndaki renk değişimlerini izleyin.
- **Senaryo B ("Önlemler Ne Kadar İşe Yarar?"):** *Büyük Marmara Kaskadı*'nı seçin → *Merkeziyetsiz Mikro Şebekeler* kutucuğunu işaretleyin → *Müdahale Gecikmesi*'ni `30. Gün` yapıp geç kalmanın etkisini grafikte görün.
- **Senaryo C ("Senaryoyu Paylaş"):** Üstteki *Paylaş* düğmesine tıklayıp kopyalanan linki gönderin veya *CSV* ile tüm verileri indirin.
- **Senaryo D ("Kuraklık Çiftçiyi ve Gıdayı Nasıl Etkiler?"):** *İç Anadolu / Konya* senaryosunu seçin → *81 İl Haritası* ve *Leontief I-O (Tarım & Gıda)* kaybını inceleyin → *Tarımsal Basınçlı Sulama* ile farkı görün.
- **Senaryo E ("Siber Saldırıda Bankalar Dayanır mı?"):** *Siber Saldırı & Blackout* senaryosunu seçin → *CSE Bankacılık Stres Testi (CAR, LCR, NPL)* panelini kontrol edin → *Siber Savunma & Finansal Tampon* ile test edin.
- **Senaryo F ("Kurum İçi Tatbikat & Doğrulama"):** *Tatbikat Modu*'nu açıp rolünüzü seçin ve 3 önlem hakkınızı kullanın → *CaSUS / Delphi* paneline uzman puanlarını girin → *Backtesting* ile RMSE/MAE doğrulaması yapın.

---

## 6. Bilimsel Kapsam ve Sınırlılıklar

- **Kavramsal Kalibrasyon:** Kaskat ağırlık katsayıları ($W_{ji}$) ve toparlanma hızları; AFAD (2018), IPCC (2021) ve kritik altyapı literatüründeki (Rinaldi vd., 2001; Lenton vd., 2008; Sterman, 2000) nedensellik yönleriyle uyumlu, ancak doğrudan ampirik regresyonla kalibre edilmemiş **temsili (stylized)** parametrelerdir.
- **Kullanım Amacı:** Bu uygulama kesin bir nokta tahmin (forecasting) aracı değil; çoklu kriz dinamiklerini ve politika müdahalelerinin göreceli etkisini test etmeye yönelik **eğitsel ve analitik bir *what-if* simülasyonudur**.

---

## 7. Kaynakça

- Afet ve Acil Durum Yönetimi Başkanlığı. (2018). *Türkiye deprem tehlike haritası*. T.C. İçişleri Bakanlığı.
- Basel Committee on Banking Supervision. (2011). *Basel III: A global regulatory framework for more resilient banks and banking systems*. Bank for International Settlements.
- Haimes, Y. Y., & Jiang, P. (2001). Leontief-based model of risk in complex interconnected infrastructures. *Journal of Infrastructure Systems*, *7*(1), 1–12.
- Intergovernmental Panel on Climate Change. (2021). *Climate change 2021: The physical science basis. Contribution of Working Group I to the Sixth Assessment Report of the Intergovernmental Panel on Climate Change*. Cambridge University Press. https://doi.org/10.1017/9781009157896
- Lenton, T. M., Held, H., Kriegler, E., Hall, J. W., Lucht, W., Rahmstorf, S., & Schellnhuber, H. J. (2008). Tipping elements in the Earth's climate system. *Proceedings of the National Academy of Sciences*, *105*(6), 1786–1793. https://doi.org/10.1073/pnas.0705414105
- Leontief, W. (1986). *Input-output economics* (2nd ed.). Oxford University Press.
- Rinaldi, S. M., Peerenboom, J. P., & Kelly, T. K. (2001). Identifying, understanding, and analyzing critical infrastructure interdependencies. *IEEE Control Systems Magazine*, *21*(6), 11–25. https://doi.org/10.1109/37.969131
- Sterman, J. D. (2000). *Business dynamics: Systems thinking and modeling for a complex world*. Irwin/McGraw-Hill.

---

## 8. Yasal Uyarılar ve Sorumluluk Reddi

1. **Bilimsel ve Eğitsel Amaç:** Bu uygulama yalnızca akademik araştırma, eğitim ve senaryo analizi (*what-if*) amacıyla hazırlanmış deneysel bir karar destek aracıdır. Kesin bir gelecek tahmini, resmi afet uyarısı veya yatırım/finansal tavsiye niteliği taşımaz.
2. **Veri ve Model Sınırlılıkları:** Modeldeki katsayılar, Leontief Girdi-Çıktı matrisi, CSE bankacılık stres testi göstergeleri ve 81 il maruziyet ağırlıkları analitik yaklaşımlardır. Canlı API verileri üçüncü taraf açık kaynaklardan (USGS, Open-Meteo, open.er-api.com) çekilir; kesintisizlik veya mutlak doğruluk garanti edilmez.
3. **Sorumluluk Reddi:** Uygulamanın çıktılarından doğabilecek doğrudan veya dolaylı hiçbir maddi, finansal, kurumsal ya da operasyonel karardan geliştirici veya katkıda bulunanlar sorumlu tutulamaz. Resmi kararlar için AFAD, Kandilli, TCMB, BDDK, DSİ ve TEİAŞ gibi yetkili kurumların verileri esas alınmalıdır.
