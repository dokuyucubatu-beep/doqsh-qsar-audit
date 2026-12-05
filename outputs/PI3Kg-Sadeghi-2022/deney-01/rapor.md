# PI3Kγ modelinin bağımsız sayısal denetimi

**Karar.** Sadeghi ve arkadaşlarının Denklem 4'ü 49 test tahmininin tamamını tablonun yayımlanma hassasiyetinde yeniden üretti. Aynı 49 bileşik için bildirilen RMSEP, makalenin tanımladığı formül ve yayımladığı değerlerle yeniden elde edilemedi. Ayrıca dış doğrulama kümesinde önceki kümelerde görülen üç yapı var.

**Kaynak ve kapsam.** [Sadeghi ve ark., Scientific Reports (2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9005662/), Denklem 4, Tablo 3, 4, 6 ve 9 ile ek S2, S4, S8 ve S9. Kaynaklar [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) altında paylaşılmıştır. Ekteki birleştirilmiş CSV ve aşağıdaki sonuçlar bu denetim için üretilmiştir. [Önceden kaydedilen kurallar](protokol.md).

## 1. Denklem tablodaki tahminleri veriyor mu?

Modeli yeniden eğitmeden, makalede basılan sabite her tanımlayıcının katsayısıyla çarpımını ekledik. Başarı ölçütü yayımlanan MLR tahminine en çok 0,005 pIC50 farktı. Aşağıdaki ölçütlerde deneysel değerler hedef alındı. RMSEP, eğitim kümesi için matematiksel olarak aynı biçimde hesaplanan uyum hatasını (RMSE) ifade eder.

| Küme | 0,005 içinde | En büyük tahmin farkı | Denklemden RMSE | Denklemden R² | Pearson r² | CCC |
|---|---:|---:|---:|---:|---:|---:|
| Eğitim | 196/196 | 0,004979 | 0,59528 | 0,62285 | 0,62305 | 0,76785 |
| Test | 49/49 | 0,004653 | 0,60309 | 0,65455 | 0,66168 | 0,77728 |
| Dış doğrulama | 45/45 | 0,004962 | 0,77737 | 0,50123 | 0,53217 | 0,66756 |

Bütün kayıtlar daha dar olan 0,005 sınırını geçti. Katsayı ve tanımlayıcı yuvarlamasına da izin veren daha geniş aralığa başvurmak gerekmedi. En büyük test farkı 164 numaralı bileşikteydi.

## 2. Makaledeki test istatistikleri aynı değer çiftlerinden çıkıyor mu?

| Ölçüt | Makalede bildirilen | Tablo 6'daki ölçüm ve MLR tahmininden | Denklem 4 ve aynı ölçümlerden |
|---|---:|---:|---:|
| Test RMSEP | 0,451 | 0,60264 | 0,60309 |
| Test R², Tablo 3 tanımı | 0,662 | 0,65507 | 0,65455 |
| Test Pearson r² | Ayrı verilmemiş | 0,66217 | 0,66168 |

Makaledeki R² değeri, Pearson korelasyonunun karesine üç ondalıkta uyuyor. Tablo 3 ise R² için 1−SSE/SST formülünü veriyor. Bu sayısal uyum, yazarların kullandığı yazılım ayarını kesinleştirmez. Test MAE de 0,49939 olduğundan RMSEP farkı, doğrudan MAE kullanılmasına bağlanamaz.

**Yuvarlamaya duyarlılık.** Her basılı ölçüm ve tahminin en yakın 0,01'e yuvarlandığını kabul edersek her artık en çok 0,01 değişebilir. Test tablosundan mümkün olan RMSEP aralığı 0,59438–0,61095'tir. Dolayısıyla 0,451 farkı bu yuvarlamayla açıklanamaz. Ham hesaplama dosyaları olmadan farkın nedeni belirlenemez. Eğitimde de tablodan bulunan 0,59521 RMSE ile bildirilen 0,473 ayrışıyor.

## 3. Dış doğrulama yapıları daha önce görülmüş mü?

290 SMILES dizisinin tamamı RDKit ile okundu. Stereokimyayı koruyan kanonik SMILES ile üç birebir eşleşme bulundu. Aşağıda kimlikler makaledeki bileşik numaralarıdır.

| Dış bileşik | Eşleştiği küme ve bileşik | Dış ölçüm | Önceki ölçüm | Dış ve önceki yayımlanmış tahmin |
|---|---|---:|---:|---|
| 275 | Eğitim 1 | 9,10 | 7,05 | 7,55 ve 8,07 |
| 267 | Test 103 | 7,60 | 7,60 | 7,11 ve 6,94 |
| 269 | Test 132 | 6,80 | 6,80 | 7,53 ve 7,78 |

Üç çiftte de yayımlanmış tanımlayıcı değerleri kısmen farklı. Kayıtları yalnızca aynı yapı diye birleştirmek, özellikle 275 ve 1 arasındaki **2,05 pIC50** ölçüm farkını gizler. Kümeler farklı kaynak yayınlara atıf yapıyor. Bu, aynı yapının farklı yayınlarda tekrar görülebileceğini gösteriyor. Hangi deney koşullarının veya üç boyutlu yapı hazırlama tercihlerinin farklara yol açtığı burada doğrulanmadı.

Dış kümedeki 45 bileşikten 8'i eğitim veya test kümesiyle en az bir Bemis–Murcko iskeleti paylaştı. Eğitim kümesine en yakın Morgan komşusunun medyan Tanimoto değeri 0,486 idi. Ortak iskelet tek başına veri sızıntısı kanıtlamaz. **Ek duyarlılık kontrolünde** üç birebir eşleşmeyi çıkarınca kalan 42 dış kayıtta Denklem 4 RMSEP'si 0,75618 oldu. Tam dış kümede 0,77737 idi. Dolayısıyla bu örnekte tekrarlar skoru iyileştirmiş görünmüyor.

## Kapsam ve yeniden çalıştırma

Metrikler arşivlenmiş DoQSh 0.3.0a9 paketinin regresyon işleviyle hesaplandı. Denklem ve yapı karşılaştırması için ayrı betik kullanıldı. Bu deney DoQSh komut satırının söz konusu modeli doğrudan içeri alabildiğini göstermiyor. Tanımlayıcılar yazarların ek tablolarından alındı. SMILES'tan 3B yapı ve Dragon tanımlayıcılarının yeniden üretimi, genetik algoritmayla özellik seçimi, Y-karıştırma ve LOO bu deneyin kapsamında değil.

Paketin klasör yapısını koruyarak betiğin yanında `python deney.py` çalıştırılabilir. Python ortamında NumPy, SciPy, RDKit, lxml ve DoQSh'ın kullandığı scikit-learn bulunmalı. Sayısal sonuçlar için [JSON](sonuclar.json), her tahmin için [290 satırlık karşılaştırma](tahminler.csv), dış bileşiklerin iki ayrı kümeyle karşılaştırılması için [yapı eşleşmeleri](dis-yapi-kontrolu.csv) kullanılabilir. Girdi dosyalarının SHA-256 özetleri ve temel yazılım sürümleri JSON dosyasındadır.
