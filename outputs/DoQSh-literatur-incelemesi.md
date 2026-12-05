# DoQSh için literatür incelemesi
**4 Aralık 2026 · Mevcut QSAR/QSPR modellerinin bağımsız denetimi**

## Araştırma sorusu ve kısa yanıt

Bir araştırmacı yayımlanmış bir modeli, kullanılan veriyi ve bildirilen tahminleri teslim ettiğinde, hangi bilimsel iddialar otomatik olarak sınanabilir? Hangi durumlarda veri kökeni, deney koşulları veya uzman görüşü gerekir?

En iyi belgelenmiş ihtiyaç, yayımlanmış sonuçların bağımsız incelemeye elverişli hale getirilmesidir. En yakın öncüller yalnızca yeni model eğiten yazılımlar değildir. QsarDB arşivlenmiş modelleri çalıştırır, XternalValidationPlus dış tahminlerden performans ölçer, ROBERT doğrulama testleri ve rapor sunar. 2026 tarihli bir görüş yazısı doğrudan çalıştırılabilir veri sözleşmeleri ve sızıntı denetimleri önermektedir. Dolayısıyla DoQSh için yenilik iddiası ancak karşılaştırmalı deneyle savunulabilir. Önerilen araştırma ürünü, başka ekiplerin hazırladığı modellerde tahmin uyuşmazlıklarını ve veri bağımlılıklarını satır düzeyinde bulup bulmadığı ölçülmüş bir denetleyicidir. [1–5, 10, 16]

## Tarama nasıl yapıldı?

Consensus’ta iki anlamsal sorgu çalıştırıldı. Her biri 20 sıralanmış sonuç verdi. İki listenin toplamı 40 sonuç gösterimidir; benzersiz çalışma sayısı değildir. Dokuz seçilmiş kaydın ayrıntılı bibliyografik kaydı ve özeti alındı. Bunlara ek olarak yayıncılar, PubMed/PMC’deki özgün makale kayıtları, OECD ve ECHA belgeleri ile araç geliştiricilerinin dokümantasyonu web aramasıyla araştırıldı. Arama dizeleri ve Consensus kimlikleri eşlik eden JSON dosyasındadır.

Öncelik, deneysel karşılaştırma içeren QSAR/QSPR araştırmalarına, yayımlanmış modellerde raporlama kalitesini doğrudan ölçen çalışmalara, düzenleyici birincil belgelere ve işlevi üreticisinden doğrulanabilen yazılımlara verildi. Yalnız yeni bir hedef için yüksek skor bildiren çalışmalar ana senteze alınmadı. Araç dokümantasyonu bir özelliğin tanımlandığını gösterir; bağımsız başarım karşılaştırması sayılmaz. Görüş yazısı, düzenleyici rehber ve ampirik çalışma aşağıda ayrı yorumlanmıştır.

Bu, tek değerlendiricili ve amaçlı bir kapsam taramasıdır. Bütün kayıtlar tam metin olarak incelenmedi. Ön kayıt, iki bağımsız hakem, kapsamlı atıf zinciri taraması veya metaanaliz yapılmadı. Dolayısıyla “benzer yazılım hiç yok” sonucuna ulaşılamaz.

## 1. Yeniden üretilebilirlik sorunu ne kadar büyük?

Piir ve arkadaşları 79 endpoint’i kapsayan 1.533 makaleyi teknik belgeleme açısından inceledi. Yalnız %42,5’i potansiyel olarak yeniden üretilebilir bulundu. Oran, çalışmadaki fizikokimyasal özelliklerde %39, insan sağlığı endpoint’lerinde %30 ve çevresel kaderde %56 idi. Bunlar araştırmacıların tek tek çalıştırıp doğruladığı modellerin oranları veya bugünkü bütün QSAR yayınlarının prevalansı değildir. Değerlendirilen şey, yeniden kurmayı mümkün kılacak bilginin yayımlanmasıydı. En güçlü ürün gerekçemiz bu ayrımdır: dosyaların yeterliliğini raporlamak ile hesabı fiilen tekrar etmek ayrı sonuçlardır. [1]

Çalışmanın baktığı beş bilgi sınıfı kimyasal yapılar, deneysel yanıtlar, tanımlayıcı değerleri, matematiksel model ve tahminlerdir. DoQSh bunlara kayıt kimliği, veri bölmesi, birim/dönüşüm, ön işleme sırası, yazılım sürümü ve sayısal tolerans ekleyebilir. Daha değerli çıktı “başarısız” demek yerine ilk eksik bağımlılığı belirtmektir. Örneğin, tanımlayıcı matrisiyle denklem eşleşirken SMILES’tan hesaplanan değerler eşleşmiyorsa arama alanı moleküler temsile kadar daralır. Bu son öneri bizim mühendislik çıkarımımızdır. [1, 2]

## 2. Veri sızıntısını ne zaman söyleyebiliriz?

Aynı molekülün eğitim ve testte bulunması, “yeni moleküle genelleme” iddiasıyla doğrudan ilgilidir. Aynı deney serisinden farklı moleküller gelmesi daha zayıf bir bulgudur. Aynı iskeleti paylaşmak ise bazı uygulamalarda amaçlanan kullanımın kendisidir. Wallach ve Heifets ligand sınıflandırma benchmark’larında eğitim-doğrulama benzerliğinin değerlendirmeyi etkileyebildiğini gösterdi. Sonuçları her fizikokimyasal regresyon görevine aynen aktarılamaz. DataSAIL benzerlik ve tabakalaşmayı dikkate alarak bölme oluşturur. DoQSh’un sonradan teslim edilmiş bölmeyi incelemesi bundan farklı bir araştırma sorusudur. [6, 7]

Mansouri ve arkadaşlarının QSAR-ready iş akışı tuz giderme, tautomer standardizasyonu ve belirli gösterimlerde stereokimyanın kaldırılması gibi kararların tekrarlanabilir şekilde yürütülebildiğini gösterir. Denetimde bu dönüşümler asıl yapının üstüne yazılmamalıdır. Öneri: tam izomerik eşleşme, aynı ana bileşik, tautomer ailesi, yüksek yapısal benzerlik ve ortak kaynak ayrı sütunlar olsun. Hangi kuralın hangi iki kaydı eşlediği saklansın. Örneğin farklı tuz formlarının çözünürlük ölçümlerini tek deney gibi birleştirmek endpoint’i değiştirebilir. [8, 10]

Kör nokta: Test verisinin özellik seçimi, normalizasyon veya hiperparametre ayarında kullanılıp kullanılmadığı kayıtlı katsayılardan tek başına anlaşılamaz. Eğitim kodu, kat indeksleri ve ön işleme kaydı sunulmadıysa bu madde “değerlendirilemedi” kalmalıdır. Aynı şekilde ortak makale kimliği farklı assay’leri, farklı makaleler ise kopyalanmış aynı ölçümü barındırabilir. Kaynak denetimi belge kimliğini başlangıç kanıtı kabul etmelidir. [9, 10]

## 3. İskelet bölmesi, zaman bölmesi ve dış geçerlilik

Sheridan, test bileşiklerinin seçim şeklinin ileriye dönük tahmin gücünü olduğundan yüksek veya düşük gösterebileceğini inceledi. Landrum ve arkadaşları 130’dan fazla ilaç kimyası projesinin erken/geç bileşikleri arasındaki farkları kullanarak simüle zaman bölmeleri geliştirdi ve 99 açık veri kümesi sundu. Bunlar seri içinde ilerleyen ilaç geliştirme projeleri için güçlü dayanaklardır; her regresyon için zaman bölmesini zorunlu kılmaz. [11, 12]

Li ve Sun’ın beş veri kümesinde yaptığı 2026 çalışmasında, en küçük veri kümesinde iç test R²’si rastgele tohumlar arasında 0,453–0,783, sabit dış kümede 0,633–0,672 aralığında değişti. Bu, tek seçilmiş bölmede görülen kazancın ne kadar yanıltıcı olabileceğini gösterir. Aynı makaledeki koşulların dışına taşan bir evrensel sıralama çıkarılamaz. DoQSh kullanıcıdan önce hedefi almalıdır: bilinen seri içindeki bir sonraki analog mu, yeni iskelet mi, başka laboratuvar mı, gelecekteki proje mi? Sonra mevcut bölmenin bu hedefe neden uygun veya yetersiz olduğunu açıklamalıdır. [13]

Scaffold split yapılmadığında otomatik eksi puan verilmemeli. Halka içermeyen yapıların nasıl işlendiği, birkaç büyük iskeletin katları domine edip etmediği, eğitim/test en yakın komşu benzerliği ve performansın her alt kümede kaç ölçüme dayandığı birlikte raporlanmalı. Uygulama amacına göre katı bir bölme gereğinden karamsar da olabilir. [11–13]

## 4. Metrikler, negatif kontroller ve belirsizlik

**Tahmin tekrarının ölçütü.** Referans dosya iki ondalıklıysa mutlak toleransı buna göre önceden belirtmek gerekir. Aynı değerlendirilebilir kayıtlar üzerindeki skorlar, eksik tahmin sayısı, en büyük mutlak fark ve başarısız kayıtlar birlikte verilmelidir. DoQSh’un Walters örneği bu kontrol için uygundur. Yüksek korelasyon, sabit bir ofseti veya yanlış hedef birimini tek başına dışlamaz. Tolerans içindeki her satırın sayılması doğrudan bu soruyu yanıtlar.

**Dış tahmin başarımı.** İç doğrulama skoru dış başarının yerine geçmez. Golbraikh ve Tropsha bu ayrımı erken dönemde ortaya koydu. DoQSh’ta R²’nin formülü, MAE/RMSE’nin birimi, hedef dağılımı, n, eksik kayıtlar ve referans tahminci açık olsun. İki modeli aynı moleküllerde karşılaştırırken farkın eşleştirilmiş belirsizliği raporlansın. Aynı seri veya aynı kaynaktan gelen kayıtlar bağımlıysa molekül bazlı bootstrap aralığı dar kalabilir. Kaynak sayısı çok küçük olduğunda nicel aralığın güvenilirliğini ayrıca tartışmak gerekir. [14]

**Y-randomization.** Rücker ve arkadaşları testin temelini, yanıtı permüte edip özgün model geliştirme prosedürünü yeniden uygulamak olarak tanımlar. Tanımlayıcı seçimi gerçek modelde varsa permütasyonlarda bunun atlanması farklı bir soruyu sınar. Sabit tahmin sütunuyla ölçülen y’yi karıştırmak da bütün eğitim hattının yeniden sınanması değildir. DoQSh, sağlanan eğitim hattının hangi aşamalarını tekrarladığını ve tekrar sayısını kaydetmelidir. Başarılı negatif kontrol gizli sızıntının yokluğunu kanıtlamaz. [15]

**Uygulanabilirlik alanı ve kalibrasyon.** Molekülün eğitim verisine yakınlığı, tek bir tahminin hata aralığı ve bütün test kümesinin RMSE güven aralığı ayrı niceliklerdir. Hirschfeld ve arkadaşları moleküler özellik tahmininde farklı belirsizlik yaklaşımlarını ampirik olarak değerlendirdi. Merck’in puqsar kütüphanesi ve ProQSAR zaten belirsizlik/konformal yöntemler sunuyor. DoQSh’a en anlamlı katkı, araştırmacının teslim ettiği %90 aralığın dış veride hangi oranda ölçümü içerdiğini ve bunun için ne kadar genişlediğini hesaplamaktır. Kullanılan kalibrasyon kayıtları testten ayrılmış mı, düşük kapsama belirli bir seride mi toplanmış, az kayıt nedeniyle sonuç kararsız mı? Bunlar doğrudan denetim sorularıdır. [3, 17, 18]

**Açıklama ve mekanizma.** McCloskey ve arkadaşlarının bilinen bağlanma mantığıyla yaptığı deneyler, yüksek tahmin başarısıyla alakasız korelasyonlara dayanmanın birlikte görülebileceğini gösterir. Çalışma bütün SHAP uygulamalarını sınamaz. Buradan çıkan daha dar ders, bir özellik-atıf grafiğinin mekanistik doğrulama sayılamayacağıdır. SHAP çıktısının örnekleri, arka plan dağılımı, özellik sürümü ve modelle eşleşmesi denetlenebilir; biyolojik yoruma ayrıca kanıt gerekir. [19]

## 5. Rekabet ve en yakın öncüller

| Kaynak | Doğrulanmış örtüşme | DoQSh için dürüst karşılaştırma |
|---|---|---|
| QsarDB [2] | Yayımlanmış modellerin arşivlenmesi, yeniden kullanımı, tahmin ve analiz | Aynı arşivlenmiş modeli yeniden çalıştırıp dış tahmin farklarını ve eksik girdileri yan yana göster. Sadece yeniden çalıştırma yeni değildir. |
| ProQSAR [3] | Bölme, ön işleme, modelleme, uygulanabilirlik alanı, konformal kalibrasyon, sürümlü model paketi ve rapor | ProQSAR’ın ürettiği bir modeli bağımsız girdi olarak denetlemeyi dene. Yalnızca özellik listeleri üzerinden üstünlük ilan etme. |
| ROBERT [4] | VERIFY kontrolleri, karıştırılmış yanıt, referans modeller, yorum ve otomatik rapor | Aynı kusurlu veri paketlerinde hangi alarmı hangi satır için ürettiğini, hangi girdileri istediğini ölç. |
| XternalValidationPlus [5] | Dış doğrulama ölçütleri ve MAE temelli değerlendirme | Denklemi tekrar çalıştırmadan yalnızca tahmin dosyasıyla yapılabilen denetimler için doğrudan karşılaştırıcıdır. |
| QSAR-ready [8] ve DataSAIL [7] | Kimyasal standardizasyon ve benzerliği dikkate alan bölme | Girdi işlemenin ve bölme üretmenin zaten mevcut çözümleri var. DoQSh, teslim edilmiş bölmedeki sorunları ölçmekte uzmanlaşabilir. |
| puqsar [17] | QSAR tahmin belirsizliği ve konformal tahmin | Yeni bir aralık algoritması yerine mevcut aralıkların bağımsız kapsama ve genişlik denetimi denenebilir. |
| MoleculeACE [20] | Üçüncü taraf modellerin aktivite uçurumlarındaki başarısını ölçme | Üçüncü taraf model değerlendirmesi de başlı başına yeni değil. Aktivite uçurumu tanısı biyolojik aktivite görevlerinde tamamlayıcıdır. |
| OPERA [21] | Açık modeller, uygulama alanı ve dokümantasyon | Yeni bir endpoint ve model ailesinde taşınabilirlik sınaması için aday; tanımlayıcı uyumu önce kontrol edilmeli. |

Nael ve arkadaşlarının 2026 tarihli makalesi en önemli kavramsal öncüldür. Kimyasal işlem kuralları, endpoint, ölçüm birleştirme, bölmeler ve sızıntı tanılarının çalıştırılabilir veri sözleşmelerinde tanımlanmasını önerir. Bu yayın bir görüş/öneri niteliğindedir. Önerinin varlığı DoQSh’un gereksiz olduğunu göstermez; aynı fikri ilk kez önerdiğimiz iddiasını zayıflatır. Karşılaştırmadaki boş kutulara “rakipte yok” yazmadan önce sürüm sabitleyip uygulamalı test yapmak gerekir. [10]

## 6. OECD ilkelerine nasıl bağlanmalı?

OECD QAF ikinci baskı model, tekil tahmin ve birden çok tahminden elde edilen sonucu farklı düzeylerde değerlendirir. QMRF model, QPRF tahmin, QRRF birden çok tahmine dayanan sonuç içindir. Beş model ilkesi tanımlı endpoint, açık algoritma, tanımlı uygulanabilirlik alanı, uygun uyum/sağlamlık/tahmin ölçüleri ve mümkünse mekanistik yorumdur. ECHA da bağımsız değerlendirmeye elverecek dokümantasyonu vurgular. DoQSh’un kendi raporu düzenleyici uygunluk belgesi değildir. [9, 22]

Önerilen arayüzde her bulguya dört alan eklenebilir: hangi iddia incelendi, hangi girdi kullanıldı, hangi işlem uygulandı, ne doğrulanamadı? Örneğin “kaynaklar farklı” sonucu beyan edilen kimliklere dayanırken “CSV ile model tahmini 0,005 içinde eşleşti” doğrudan hesaplanmıştır. “Ölçüm protokolleri biyolojik olarak eşdeğer” ise uzman kararı gerektirir. Bunları tek yeşil tik altında toplamak denetimin değerini azaltır.

## 7. DoQSh için araştırma tasarımı

**Birincil soru:** Araştırmacının önceden bilmediği veri ve model kusurları sunulduğunda, DoQSh doğru neden ve kayıtları ne sıklıkta buluyor? Birincil birim model paketi; kayıt düzeyindeki hatalar ayrıca skorlanmalı. Aynı paketin yüz varyantı yüz bağımsız model sayılmamalı.

1. **Kapsamı sabitle.** Başlangıç paneline çözünürlük dışından bir fizikokimyasal görev ve farklı bir model ailesi ekle. Sonraki aşamada assay ve kaynak bağımlılığını sınamak için iyi belgelenmiş bir biyolojik aktivite regresyonu seç. Açık bir benchmark geliştirmede, ayrı model paketleri kör değerlendirmede kullanılsın.
2. **Kusurları üçüncü kişi yerleştirsin.** Temiz paketler, değişmiş birim veya log tabanı, satır kayması, eşdeğer SMILES, tuz formu, eksik tahmin, yanlış özellik sırası ve unutulmuş ölçekleme ayrı senaryolar olsun. Eşdeğerlik ve “hata” etiketi endpoint’e göre önceden tanımlansın.
3. **Sıfırdan kurulum ve veri kaybını ölç.** Doküman dışında yardım almadan rapor üretebilen kullanıcı oranı, gereken el müdahalesi, tamamlanma süresi, dışlanan kayıtlar ve işlenemeyen model biçimleri kaydedilsin. Desteklenmeyen modeli yanlış biçimde “temiz” saymak ağır hata kabul edilsin.
4. **Adil karşılaştırıcı seç.** Tahmin-metrik görevi için basit bir bağımsız betik ve XternalValidationPlus; yapı işlemede QSAR-ready; bütünleşik kontrollerde ROBERT veya ProQSAR. Aynı girdiyi alamayan araca başarısızlık yazma. Karşılaştırılabilir görevlerin paydasını göster.
5. **Başarıyı önceden tanımla.** Kusur ailesine göre yakalama oranı, temiz paketlerde yanlış alarm oranı, hatalı kaydın doğru yerelleştirilmesi, nedene doğru açıklama ve “karar verilemez” oranı. Referans satırlarının yuvarlama toleransını sonuçlara bakmadan belirle.
6. **Negatif bulguları yayımla.** Aynı kaynak kimliğinin meşru olduğu örnekler, iskelet örtüşmesinin hedeflenen kullanım olduğu örnekler ve birbirine çok benzeyen ama ölçümü farklı bileşikler yer alsın. Algılanamayan veri kökeni ve bilimsel belirsizlik raporun parçası olsun.

**Mevcut pilotun yeri.** Walters–ESOL ve bizim Ridge koşusu, 56 dış referansın yeniden üretilebildiğini ve yapay kusur içeren kopyaların yakalandığını gösterdi. Bu oturumda yeniden ölçüm yapılmadı. İki model aynı endpoint’e ve basit doğrusal temsile dayanıyor. Dolayısıyla bu çalışma makalede teknik örnek olarak kullanılabilir; farklı model ailelerinde duyarlılık, yanlış alarm veya bağımsız kullanılabilirlik tahmini olarak kullanılamaz.

## Kaynaklar

1. Piir ve ark. (2018). [Best Practices for QSAR Model Reporting](https://pmc.ncbi.nlm.nih.gov/articles/PMC6371683/). 1.533 makalelik ampirik belge incelemesi.
2. Ruusmann, Sild ve Maran (2015). [QSAR DataBank repository](https://doi.org/10.1186/s13321-015-0082-6). Model deposu ve mimarisi.
3. Phan ve ark. (2026). [ProQSAR](https://doi.org/10.1186/s13321-026-01175-9). Araç ve kendi benchmark değerlendirmesi.
4. Dalmau ve Alegre-Requena. [ROBERT dokümantasyonu ve özgün yayın bilgisi](https://robert.readthedocs.io/en/latest/), [VERIFY/CheckML kontrolleri](https://robert.readthedocs.io/en/latest/Report/score.html).
5. DTC Laboratory. [XternalValidationPlus ve diğer QSAR araçlarının geliştirici açıklamaları](https://teqip.jdvu.ac.in/QSAR_Tools/DTCLab/).
6. Wallach ve Heifets (2018). [Most Ligand-Based Classification Benchmarks Reward Memorization Rather than Generalization](https://pubmed.ncbi.nlm.nih.gov/29698607/).
7. Joeres ve ark. (2025). [Data splitting to avoid information leakage with DataSAIL](https://doi.org/10.1038/s41467-025-58606-8). Yayıncı sayfası 2026 ek bildirimini de listeler.
8. Mansouri ve ark. (2024). [Free and open-source QSAR-ready workflow](https://doi.org/10.1186/s13321-024-00814-3).
9. OECD (2024). [(Q)SAR Assessment Framework, ikinci baskı](https://doi.org/10.1787/bbdac345-en).
10. Nael, Alakonda ve Elokely (2026). [Defining the Data set Defines the QSAR Claim](https://doi.org/10.1021/acs.jcim.6c00514). Veri sözleşmesi önerisi.
11. Sheridan (2013). [Time-split cross-validation as a method for estimating the goodness of prospective prediction](https://doi.org/10.1021/ci400084k).
12. Landrum ve ark. (2023). [SIMPD](https://doi.org/10.1186/s13321-023-00787-9).
13. Li ve Sun (2026). [Toward More Trustworthy QSAR](https://doi.org/10.1021/acs.jcim.5c02465).
14. Golbraikh ve Tropsha (2002). [Beware of q²!](https://pubmed.ncbi.nlm.nih.gov/11858635/).
15. Rücker ve ark. (2007). [y-Randomization and its variants in QSPR/QSAR](https://doi.org/10.1021/ci700157b).
16. [ROBERT VERIFY modülünün belgelenmiş giriş ve testleri](https://robert.readthedocs.io/en/latest/Modules/verify.html). Kaynak 4 ile aynı projeye ait dokümantasyon; bağımsız çalışma değildir.
17. Merck. [puqsar yöntemleri ve ilgili özgün yayınlar](https://merck.github.io/puqsar/).
18. Hirschfeld ve ark. (2020). [Uncertainty Quantification Using Neural Networks for Molecular Property Prediction](https://doi.org/10.1021/acs.jcim.0c00502).
19. McCloskey ve ark. (2019). [Using attribution to decode binding mechanism in neural network models for chemistry](https://doi.org/10.1073/pnas.1820657116).
20. van Tilborg, Alenicheva ve Grisoni (2022). [Exposing the Limitations of Molecular Machine Learning with Activity Cliffs](https://pmc.ncbi.nlm.nih.gov/articles/PMC9749029/), [MoleculeACE yazılımı](https://github.com/molML/MoleculeACE).
21. Mansouri ve ark. (2018). [OPERA models for predicting physicochemical properties and environmental fate endpoints](https://doi.org/10.1186/s13321-018-0263-1).
22. ECHA. [QSAR models ve bağımsız değerlendirme için belgeleme](https://echa.europa.eu/support/registration/how-to-avoid-unnecessary-testing-on-animals/qsar-models).
