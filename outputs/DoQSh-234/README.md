# DoQSh 0.3.0a9 · Üç kontrollü deney

## 2 · Biyolojik aktivite

[Hartman ve arkadaşlarının çalışmasındaki](https://doi.org/10.1021/jm00099a010) insan karbonik anhidraz II deneyinin [ChEMBL kayıtları](https://www.ebi.ac.uk/chembl/api/data/activity.json?assay_chembl_id=CHEMBL656569&standard_type=IC50&limit=1000) kullanıldı. Deney ve yayın meta verileri inputs klasöründedir. 42 kesin ölçümden 40'ı standart nM değerinden hesaplanan pIC50 ile 0,00500001 içinde eşleşti. 66648 ve 70596 bu eşiği sırasıyla yaklaşık 0,00027 ve 0,00003 kadar aştı. Bu fark deneysel hata olarak sınıflanamaz. 31 eğitim, 11 test molekülüyle hazırlanan doğrusal Ridge modeli yalnızca bu araç deneyi içindir. Biyolojik üstünlük veya farklı protokollere aktarılabilirlik iddiası yoktur.

Kontrol kopyasında doğru µM dönüşümü ve doğru ters çevrilmiş eşitsizlik kabul edildi. Yanlış birim etiketi, yanlış eşitsizlik, başka deney kimliği ve Ki/IC50 karışması ayrı işaretlendi. Bu altı müdahale gerçek yayın kayıtlarında yoktur. Aracın kapsamı yalnızca beyan edilmiş ölçüm ve protokol kimliği ile sınırlıdır.

## 3 · Eğitim sızıntısı

Rastgele ve bağımsız hedeflerden oluşan 240 satır, 1.500 özellik, sabit tohum 42. En iyi 32 özellik seçildi. Temiz koşuda özellik seçimi ve Ridge için 160 eğitim kaydı kullanıldı. İkinci koşuda yalnız seçiciye 80 test kaydı da verildi. Fit olayları gerçekten çağrılan işlemlerin indekslerinden kaydedildi. Test R² değerleri −0,329 ve +0,246 oldu. Bu fark yöntemlerin genel etki büyüklüğü değildir. Log yokken sonuç “doğrulanamadı”. Araç üçüncü taraf logunun doğruluğunu, bildirilmeyen işlem veya iç kat sızıntısını saptayamaz.

## 4 · Yapısal benzerlik ve kapsama

[FreeSolv](https://github.com/MobleyLab/FreeSolv/blob/6c7d19b4b565537365ffd22006aa2cd4643200c6/database.txt) üzerinde birbirinden yapı kimliğiyle ayrılmış 410 eğitim, 103 kalibrasyon ve 129 test kaydı kullanıldı. StandardScaler ve RBF-SVR yalnız eğitim kayıtlarında uyarlandı. Split-conformal yarı genişliği, kalibrasyon mutlak artıklarının 94. sıralı değeridir (2,926 kcal/mol). Test ölçümlerinin 117/129'u aralık içinde kaldı. Aralıklar kontrollü olarak dört kat daraltıldığında 56/129 kaldı. İki koşuda nokta tahminleri aynıdır.

Morgan-Tanimoto değeri 0,5 altında olanlarda 44/51, diğerlerinde 73/78 ölçüm ilk aralığın içindeydi. 0,5 yalnızca bu betikteki betimleyici gruplamadır. Evrensel uygulanabilirlik alanı eşiği ya da ileriye dönük kalibrasyon garantisi değildir.

## Tekrar

Arşivi açıp bulunduğunuz klasörde çalıştırın:

```
python -m pip install ./doqsh-0.3.0a9-py3-none-any.whl
python benchmark_three.py inputs yeni-sonuc
```

Çıktı klasörü yeni olmalıdır. Model denetimleri bu deneye odaklanmak için yeniden eğitim gerektiren LOO/SHAP/Y-scrambling grubunu kapatan `scientific=False` ile çalıştırılmıştır. Orijinal girdilerin özetleri, sürümler, kayıt bazlı sonuçlar ve bütün skorlar arşivdedir. ChEMBL verileri için EBI/ChEMBL kaynak gösterilmelidir ([kullanım koşulları](https://chembl.gitbook.io/chembl-interface-documentation/about)).
