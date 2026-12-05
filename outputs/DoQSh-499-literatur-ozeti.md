# QSAR modellerine ne zaman güvenebiliriz?

**DoQSh için literatür özeti · 5 Aralık 2026 · Gönderilen 499 kaydın taraması**

Bir QSAR modeli molekülün yapısından ölçülebilen bir özelliği veya biyolojik etkinliği tahmin eder. Bu literatürün ortak sorusu, yayımlanan başarı değerinin yeni moleküllerde ne anlama geldiğidir. Çalışmalar üç ayrı kanıt gerektiriyor. Önce modelin yayımlanan sonucu eldeki dosyalarla yeniden üretilebilmeli. Ardından değerlendirmede kullanılan moleküllerin gelecekteki kullanım koşullarını ne kadar temsil ettiği gösterilmeli. Son olarak tek bir tahminin hangi koşullarda güvenilir olduğu incelenmeli. Bir model ilk sınamayı geçip diğer ikisinde başarısız olabilir. [R0135](https://pmc.ncbi.nlm.nih.gov/articles/PMC11150475/) · [R0110](https://pubs.rsc.org/en/content/articlehtml/2023/dd/d2dd00146b) · [R0373](https://pmc.ncbi.nlm.nih.gov/articles/PMC13417885/)

## Gönderilen liste nasıl okundu?

499 kaydın tamamı başlık düzeyinde tarandı. Dosyadaki özet alanlarının tamamı 300 karakter ve ardından bir kesme işareti (…) içeriyor. Ayrıntılı sentez için doğrudan bir denetim sorusunu deneyle inceleyen, yayımlanmış bir sonucu yeniden değerlendiren veya karşılaştırılabilir bir yazılım sunan **14 kayıt** seçildi. Bu 14 çalışma için yayıncı, PubMed veya açık makale kaydındaki özet, bulgu ya da yöntem bölümleri kontrol edildi. Sayısal örnekler bu kaynaklardan alındı. Dosya dışından kullanılan yöntem belgeleri ayrıca belirtildi.

| Dosya hakkında | Bulgular |
|---|---|
| Yayın yılları | 1987–2026. Dosya yılına göre 2026’da 134, 2025’te 79 kayıt var. |
| Tanımlayıcılar | 318 kayıtta DOI, 214 kayıtta PMID var. Bunlar örtüşen gruplar. Boş olmayan DOI, PMID, URL veya normalleştirilmiş başlıkta birebir tekrar bulunmadı. Farklı başlıkla yayımlanmış sürümler kalmış olabilir. |
| Ön baskılar | 274 kayıt dosyada ön baskı olarak etiketli. Bu sayı güncel yayın statüsünü göstermiyor. Örneğin DIONYSUS dosyada 2022 arXiv kaydı, kullanılan dergi makalesi ise 2023 tarihli. [R0110](https://pubs.rsc.org/en/content/articlehtml/2023/dd/d2dd00146b) |
| Kaynak ve konu çeşitliliği | 50 kaydın kaynak alanında Consensus geçiyor. Listede PubMed, Europe PMC ve arXiv kayıtları da var. QSAR uygulamalarının yanında moleküler üretim, kuantum kimyası, genel yapay zekâ ve insan hareketi tanıma çalışmaları yer alıyor. |
| Tarama kararları | 78 tamamlayıcı aday · 89 kapsam dışı · 318 ana senteze seçilmedi · 14 çekirdek. Her kaydın kararı ve bağlantısı eşlik eden CSV dosyasında. |

Bu, kullanıcının sağladığı listeye dayalı tematik bir derlemedir. İlk aramanın sorguları ve eleme geçmişi bilinmiyor. İkinci bağımsız değerlendirici, tüm makaleler için tam metin incelemesi veya standart yanlılık puanlaması yok. Farklı hedefler ve ölçütler birleştirilerek ortak bir etki büyüklüğü hesaplanmadı. Çekirdek dışındaki bir kaydın elenmesi, bilimsel kalitesine ilişkin hüküm anlamına gelmez.

## 1. Test kümesi hangi kullanım senaryosunu temsil ediyor?

MoleculeNet, 17 veri koleksiyonunda görevle birlikte bölme yöntemini ve başarı ölçütünü tanımlayarak karşılaştırma için ortak bir zemin kurdu. CARA bunun ötesinde pratik bir ayrım gösterdi. Geniş bir kütüphanede yeni etkin bileşik aramak ile bilinen bir kimyasal serinin üyelerini iyileştirmek farklı deneylerdir. İkinci durumda eğitim ve testte birbirine benzeyen moleküller bulunması gerçek kullanımı temsil edebilir. İlk durumda aynı benzerlik, yeni bir kimyasal iskelete geçiş becerisinin abartılmasına yol açabilir. [R0155](https://pubs.rsc.org/en/content/articlehtml/2018/sc/c7sc02664a) · [R0135](https://pmc.ncbi.nlm.nih.gov/articles/PMC11150475/)

DataSAIL, molekül benzerliğini veri bölme işleminin içine alıyor. İlaç–hedef çiftlerinde hem bileşik hem hedef tarafındaki benzerlik hesaba katılabiliyor. Araştırmacılar bazı testlerde benzerlik azaldıkça puanların düştüğünü gösteriyor ve seçilen benzerlik tanımının kullanım amacına uyması gerektiğini vurguluyor. Birbirine benzeyen bileşikler görmek bu nedenle tek başına veri sızıntısını kanıtlamaz. Aynı deneysel kaydın iki kümede bulunması ile ayrı fakat yakın analogların iki kümeye dağılması raporda ayrı bulgulardır. [R0317](https://www.nature.com/articles/s41467-025-58606-8)

Li ve Sun’un beş veri kümesindeki karşılaştırması daha zor bir bölmenin de otomatik üstünlük sağlamadığını gösteriyor. En küçük veri kümesinde farklı rastgele tohumlarla iç test R² değeri **0,453–0,783**, sabit dış kümedeki R² ise **0,633–0,672** aralığındaydı. Daha eski bir QSAR/QSPR çalışmasında dış Q², bölme seçimine RMSEP’den daha duyarlı bulundu. İki bulgu birlikte okunduğunda tek bir bölmede elde edilen puanın yanına dış testin kaynağını, tekrarlar arası değişimi ve özgün birimdeki hatayı koymanın değeri görülüyor. Bu aralıklar örnek çalışmaya özgüdür. [R0375](https://pubs.acs.org/doi/10.1021/acs.jcim.5c02465) · [R0014](https://link.springer.com/article/10.1007/s11224-011-9757-4)

## 2. İyi görünen bir doğrulama hangi hataları gizleyebilir?

Hawkins ve arkadaşları, hidroksil radikali reaksiyon hızları üzerinde, model kurarken yapılan bazı işlemleri çapraz doğrulamanın her turunda yinelememenin yanlılık oluşturduğunu gösterdi. Krstajic ve arkadaşları model seçimi ile performans ölçümünü ayıran tekrarlı iç içe çapraz doğrulamayı inceledi. Örneğin tanımlayıcılar tüm veriyle seçildikten sonra yalnızca regresyonu her katta yeniden kurmak, dışarıda bırakılan ölçümlerin özellik seçimine katkısını ortadan kaldırmaz. [R0050](https://pubmed.ncbi.nlm.nih.gov/18853300/) · [R0066](https://pmc.ncbi.nlm.nih.gov/articles/PMC3994246/)

Yayımlanmış geniş bir biyoaktivite karşılaştırmasının yeniden analizinde bunun kadar önemli bir raporlama sorunu görülüyor. Bir deneyin test katlarından birinde yalnızca iki aktif ve bir inaktif bileşik vardı. Böyle bir katta ROC-AUC sadece 0, 0,5 veya 1 olabilir. Kat ortalamasını çok basamaklı bir sayı olarak vermek bu belirsizliği gizler. **DoQSh için çıkarım:** Her katın örnek ve sınıf sayılarını, tekil skorları ve tanımsız kalan ölçütleri göstermek, kullanıcıya ortalamadan daha fazla bilgi verir. [R0146](https://pmc.ncbi.nlm.nih.gov/articles/PMC7292817/)

## 3. Ölçülen biyolojik özellik ile modelin öğrendiği sinyal aynı mı?

Hücre görüntülerinden biyoaktivite tahmini çalışmasında, bir veri kümesindeki **209 deneyin 66’sında** yalnızca hücre sayısına eşik uygulamak ortalama dengeli doğruluğu 0,70’in üzerine çıkardı. Bunların 64’ü insan tümör hücre hattında büyüme inhibisyonu deneyiydi. Sonuç, belirli deneylerde genel büyüme etkisinin güçlü bir ipucu olduğunu gösteriyor. Bütün yapı-temelli QSAR modellerinin aynı sorunu yaşadığı sonucu çıkarılamaz. Denetim açısından soru somuttur: Modele atfedilen başarı, daha basit bir deney değişkeniyle de elde edilebiliyor mu? [R0226](https://doi.org/10.1038/s41467-026-68725-5)

Benzer bir ayrım kimyasal uzayda da geçerli. ROGI çalışmasında komşu moleküller arasında ölçülen özelliğin ne kadar sert değiştiğini özetleyen bir indeks, incelenen çok sayıda regresyon görevinde örneklem dışı hatayla ilişkiliydi. Dolayısıyla bir test molekülünün eğitimde yakın komşusu bulunması yararlı bir bilgi olsa da o komşuların deneysel değerleri birbirinden çok farklı olabilir. Denetimde benzerlik düzeyiyle birlikte komşular arasındaki ölçüm farkı ve varsa tekrarlı deneylerin saçılımı verilmelidir. İndeks, tek bir molekülün tahmin hatasını kesin olarak belirlemez. [R0134](https://pubs.acs.org/doi/10.1021/acs.jcim.2c00903)

## 4. Tahmin hatası, belirsizlik ve model açıklaması

DIONYSUS küçük moleküler veri kümelerinde tahmin başarısını ve belirsizlik kalibrasyonunu ayrı ayrı değerlendirdi. Çalışma regresyonu, ikili sınıflandırmayı ve eğitimden uzak kimyasal kümelere geçişi kapsıyor. Hangi yöntemlerin iyi davrandığı örnek sayısına ve molekülün nasıl temsil edildiğine bağlıydı. Bir yazılım için somut sınama şudur: Model %90’lık tahmin aralığı veriyorsa, bağımsız ölçümlerin kaçta kaçı bu aralıkta kaldı ve aralık ne kadar genişti? Örneğin çok geniş aralıklar yüksek kapsama sağlayabilir ama deney seçimine az katkı sunabilir. Eğitimden uzak moleküller için bu hesabı ayrı göstermek özellikle değerlidir. [R0110](https://pubs.rsc.org/en/content/articlehtml/2023/dd/d2dd00146b)

Graf sinir ağlarının açıklamalarını değerlendiren çalışma, yöntemlerin öne çıkardığı atomları önceden tanımlı ilgili alt yapılarla karşılaştırdı. Açıklamaların başarısı model ve yönteme göre değişti. Bu, DoQSh’taki SHAP çıktısının nasıl sunulması gerektiğine ışık tutuyor. SHAP bir özelliğin tahmine katkısını açıklayabilir. Bu özelliğin biyolojik etkiye neden olduğu iddiası ise bağımsız kimyasal veya deneysel kanıt gerektirir. Çalışma bütün SHAP uygulamalarının doğrudan karşılaştırması olarak okunmamalıdır. [R0048](https://pmc.ncbi.nlm.nih.gov/articles/PMC9782255/)

## 5. DoQSh’a en yakın çalışmalar

**ProQSAR** küçük veri kümeleri için ön işleme, model eğitimi, tekrarlı çapraz doğrulama, belirsizlik ve uygulanabilirlik alanını bir araya getiriyor. Eğitim sırasında öğrenilen dönüşümlerin yalnızca eğitim verisiyle kurulması ve sonraki tahminler için saklanması tasarımın parçası. Bu nedenle yalnızca çok sayıda metriği tek komutta vermek DoQSh için güçlü bir özgünlük iddiası oluşturmaz. [R0078](https://link.springer.com/article/10.1186/s13321-026-01175-9)

**TDC modellerinin bağımsız denetimi** DoQSh’ın hedeflediği probleme daha da yakın. Araştırmacılar üst sıralardaki ADMET modellerini son kullanıcının erişebildiği malzemelerle sınadı. Üç yöntemde sonuçları tam olarak yeniden üretebildiler. Kendi kontrollü deneylerinde açık test verisine göre aşırı ayarlanmış modeller 22 hedefin 10’unda ilk üçe girdi. Teste göre ayarlanmayan karşılıkları yalnızca ikisinde ilk üçe ulaştı. Bu, liderlik tablosunun test verisine göre seçim yapmaya duyarlı olduğunu gösterir. Yayımlanan modellerin hepsinin böyle ayarlandığına kanıt değildir. Bazı yöntemlerde sorun kodun veya çalışır ortamın eksikliğiydi. [R0373](https://pmc.ncbi.nlm.nih.gov/articles/PMC13417885/)

Birlikte okunduğunda bu çalışmalar **DoQSh için sınanabilir bir katkı** tarif ediyor. Kullanıcı başka bir ekibin modelini verdiğinde yazılım yayımlanan değeri, yeniden hesaplanan değeri, farkı ve farkın araştırılabileceği dosyaları aynı raporda göstermeli. Çalıştırılamayan model, yeniden üretilemeyen puan ve bağımsız testte düşük başarı üç farklı sonuçtur. Bu derleme DoQSh’ın bu alandaki ilk araç olduğunu veya bu kontrollerin tamamını bugün başarıyla yaptığını kanıtlamaz.

## Tek komutla üretilen raporda ne yazmalı?

Aşağıdaki tablo derlemeden çıkardığımız tasarım önerisidir. Aynı komut her girdiyi inceleyebilir, ancak erişilebilen dosyalar hangi sonuca varılabileceğini sınırlar.

| Kullanıcı ne sağladı? | Rapor hangi soruyu yanıtlayabilir? | Hangi sınır açık yazılmalı? |
|---|---|---|
| Ölçülen ve tahmin edilen dış test değerleri | Regresyonda RMSEP hatayı hedefin biriminde, CCC ölçümle uyumu özetler. Golbraikh–Tropsha ve Roy ölçütleri ek tanı sağlar. | Testin kökeni bilinmiyorsa bu değerler bağımsızlığı doğrulamaz. Örnek sayısı, ölçek ve tanımsız istatistikler gösterilmeli. |
| Eğitim verisi ve yeniden eğitilebilir işlem hattı | LOO her seferinde bir örneği dışarıda bırakarak iç performansı ölçer. Y-karıştırma, etiketler karıştırıldığında aynı model seçme işleminin ne kadar başarı üretebildiğini sınar. | Yalnızca hazır tahminleri karıştırmak yeniden eğitimin yerini tutmaz. LOO yüksek olsa da yeni bir seri için başarı belirsiz kalabilir. |
| Yapılar, eğitim/test kimlikleri ve mümkünse tarihler | Birebir çakışma, yakın analog, ortak iskelet ve zamana göre performans ayrı ayrı incelenebilir. | Ön eğitim verisi bilinmiyorsa tüm sızıntı yolları dışlanamaz. Bir benzerlik eşiğinin kimyasal temsile bağlı olduğu belirtilmeli. |
| Test gözlemleri ve tahmin aralıkları | Nominal kapsama, gerçekleşen kapsama, genişlik ve örnek sayısı karşılaştırılabilir. | Kalibrasyon için kullanılan veriler son testten ayrı tutulmalı. Az sayıda örnekte kapsama tahmini kararsızdır. |
| Model ve özellik tanımları | SHAP gibi yöntemlerle model çıktısına katkı veren özellikler incelenebilir. | Açıklama yöntemi, kullanılan referans örnekleri ve mekanizmaya ilişkin bağımsız kanıt ayrı bildirilmelidir. |

**Dosya dışından yöntem bağlamı.** [OECD ilkeleri](https://www.oecd.org/content/dam/oecd/en/topics/policy-sub-issues/assessment-of-chemicals/oecd-principles-for-the-validation-for-regulatory-purposes-of-quantitative-structure-activity-relationship-models.pdf) tanımlı hedef, açık algoritma, tanımlı uygulanabilirlik alanı, uygun uyum/sağlamlık/tahmin ölçütleri ve mümkün olduğunda mekanistik yorum ister. Belirli bir SHAP testi veya tek bir başarı eşiği şart koşulmaz. OECD ilkelerine göre kanıt düzenlemek resmî uygunluk onayı sağlamaz. Y-karıştırma için [Rücker ve arkadaşlarının birincil çalışması](https://doi.org/10.1021/ci700157b), LOO ve dış tahmin ayrımı için [Golbraikh ve Tropsha’nın çalışması](https://doi.org/10.1016/S1093-3263(01)00123-1) kullanıldı. Bu belgeler 14 çekirdek kayda dahil edilmedi.

## Sonuç

DoQSh için en değerli başlangıç, bağımsız bir araştırmacının bir model hakkında şu cümleyi kanıtlarıyla kurabilmesidir: “Yayımlanan sonucu yeniden elde ettim. Yeni kimyasal serilerde hatanın nasıl değiştiğini ölçtüm. Hangi moleküller için yeterli kanıtım olmadığını biliyorum.” Bunun için ilk öncelik **yeniden üretim ve veri sızıntısı**, ikinci öncelik **kullanım senaryosuna uygun dış test**, üçüncü öncelik **tekil tahminlerin belirsizliği ve açıklanmasıdır**. Bu sıralama DoQSh için öneridir. Literatürden çıkarılmış evrensel bir sıralama değildir.

## Çekirdek kaynak dizini

Kayıt numaraları gönderilen dosyayla aynıdır. Bağlantılar sentezde kullanılan sürümü açar.

- **R0014** · [Investigating the influence of data splitting on the predictive ability of QSAR/QSPR models](https://link.springer.com/article/10.1007/s11224-011-9757-4) — veri bölme ve rmsep.
- **R0048** · [Quantitative Evaluation of Explainable Graph Neural Networks for Molecular Property Prediction](https://pmc.ncbi.nlm.nih.gov/articles/PMC9782255/) — açıklamaların sınanması.
- **R0050** · [QSPR checking and validation: a case study with hydroxy radical reaction rate constant](https://pubmed.ncbi.nlm.nih.gov/18853300/) — çapraz doğrulamada işlemlerin tekrarı.
- **R0066** · [Cross-validation pitfalls when selecting and assessing regression and classification models](https://pmc.ncbi.nlm.nih.gov/articles/PMC3994246/) — model seçimi ve bağımsız değerlendirme.
- **R0078** · [ProQSAR: A modular and reproducible framework for small-data QSAR modeling with fit-and-use models](https://link.springer.com/article/10.1186/s13321-026-01175-9) — küçük veri için modelleme yazılımı.
- **R0110** · [Calibration and generalizability of probabilistic models on low-data chemical datasets with DIONYSUS](https://pubs.rsc.org/en/content/articlehtml/2023/dd/d2dd00146b) — belirsizlik ve kalibrasyon.
- **R0134** · [Roughness of molecular property landscapes and its impact on modellability](https://pubs.acs.org/doi/10.1021/acs.jcim.2c00903) — kimyasal benzerlik ve yerel hata.
- **R0135** · [Benchmarking compound activity prediction for real-world drug discovery applications](https://pmc.ncbi.nlm.nih.gov/articles/PMC11150475/) — kullanım amacına göre değerlendirme.
- **R0146** · [Validating the validation: reanalyzing a large-scale comparison of deep learning and machine learning models for bioactivity prediction](https://pmc.ncbi.nlm.nih.gov/articles/PMC7292817/) — yayımlanmış karşılaştırmanın yeniden analizi.
- **R0155** · [MoleculeNet: a benchmark for molecular machine learning](https://pubs.rsc.org/en/content/articlehtml/2018/sc/c7sc02664a) — moleküler karşılaştırma veri kümeleri.
- **R0226** · [Counting cells can accurately predict small-molecule bioactivity benchmarks](https://doi.org/10.1038/s41467-026-68725-5) — deney kaynaklı karıştırıcı etken.
- **R0317** · [Data splitting to avoid information leakage with DataSAIL](https://www.nature.com/articles/s41467-025-58606-8) — kümeler arası yapısal benzerlik.
- **R0373** · [An End-User Audit of Reproducibility, Data Leakage, and Overfitting of the Top-Ranked ADMET Prediction Models in TDC Leaderboards](https://pmc.ncbi.nlm.nih.gov/articles/PMC13417885/) — başka ekiplerin modellerinde tekrarlanabilirlik.
- **R0375** · [Toward More Trustworthy QSAR: A Systematic Discussion on Data Set Partitioning](https://pubs.acs.org/doi/10.1021/acs.jcim.5c02465) — bölme yönteminin ve tohumun etkisi.
