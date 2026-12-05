# DoQSh · QSAR model denetimi

## 0.3.0a9 · Üç yeni kontrol

IC₅₀ için referans CSV'sinde endpoint=IC50, assay_id, birim (M, mM, uM/µM, nM, pM), relation ve pozitif ölçüm bulunmalıdır. Girdide y pIC₅₀ biriminde, aynı assay_id ve uygun relation ile verilir. `--reference kaynak.csv --target-unit pIC50` kullanın. Kimlik tek bir ölçüme bağlanmalıdır (örnekte ChEMBL activity_id). Eşitsizlik log dönüşümünde tersine döner. Sınır olarak işaretlenmiş hedefler nokta metriklerinin dışında kalır. Veri bütünlüğü kontrolü protokollerin biyolojik eşdeğerliğini doğrulamaz.

Tüm girdi kayıtlarında benzersiz record_id varsa `--fit-manifest olaylar.json` ile scaler veya özellik seçimine hangi kayıtların girdiğini kontrol edin. JSON örneği: `[{"stage":"SelectKBest","fit_ids":["train-1","train-2"]}]`. Yalnız bildirilen fit olayları ve dış bölme incelenir. Kayıt bulunmadığında sızıntının yokluğu doğrulanmaz.

Her test/dış molekül için en yakın eğitim komşusu ve Morgan–Tanimoto benzerliği audit.json içinde bulunur. CSV'de lower, upper, nominal sütunları varsa örneğin nominal=0.9 için kapsama ve genişlik bölme bazında hesaplanır. Uygulanabilirlik alanı için evrensel eşik veya aralık kalibrasyonu garantisi verilmez. Tekrar deneyleri [benchmarks/benchmark_three.py](../benchmarks/benchmark_three.py) içindedir.

## 0.3.0a8 · Klasik validasyon paneli

`doqsh-gui` içindeki **Tüm analizleri çalıştır** düğmesi ve `doqsh audit` aynı paneli üretir. Model ve sunulan tahminler için test ve dış küme ayrı değerlendirilir. Kullanılabilir çiftlerin sayısı değişebilir. Eğitim/test referanslarında görülmemiş yapılar için de ayrı satır grubu verilir. Dış küme etiketi bağımsızlık kanıtı değildir.

- RMSEP = √(SSE/n), MAE, tahmin eksi gözlem yönünde ortalama hata ve Lin CCC raporlanır. CCC için n paydalı varyans ve kovaryans kullanılır. Pearson r², 1−SSE/SST ile aynı olmak zorunda değildir.
- Q²F1 için payda test gözlemlerinin eğitim ortalamasından kareli sapmalar toplamıdır. Q²F2 için test ortalaması, Q²F3 için test kayıt sayısı × eğitim varyansı (n paydalı) kullanılır.
- Golbraikh–Tropsha için kullanılan sürüm: Q²LOO > 0,5; dış Pearson r² > 0,6; en az bir yönde (r²−r₀²)/r² < 0,1 ve aynı yönde 0,85 ≤ k ≤ 1,15; ayrıca |r₀²−r′₀²| < 0,3. k, gözlem = k × tahmin yönündedir. Ters yönde k′ kullanılır. r₀², orijinden geçen doğrunun artık karelerini ilgili bağımlı değişkenin merkezlenmiş kareler toplamına oranlayarak hesaplanır. Tek başına eşik geçmek bilimsel onay değildir.
- Roy için iki yönde rₘ² = r²(1−√(r²−r₀²)), ortalama ve mutlak fark ham ve ölçekli olarak verilir. Ölçekli sürümde hem tahmin hem gözlem eğitim gözlemlerinin minimumu ve aralığı ile dönüştürülür. Roy MAE sınıfı bütün hatalar ve ayrıca en yüksek floor(n/20) mutlak hata çıkarılarak verilir. Mutlak hataların örneklem SD'si kullanılır. Eğitim yanıt aralığı R için MAE ≤ 0,1R ve MAE+3SD ≤ 0,2R ise good; MAE > 0,15R veya MAE+3SD > 0,25R ise bad; diğerleri moderate. Kırpılmış sonuç ana sonucun yerini almaz.
- LOO için yalnız eğitim verisi kullanılır. Doğrulanmış tarifin ön işleme ve regresyon adımları her turda yeniden eğitilir. PRESS = kat dışı artık kareleri toplamı, RMSECV = √(PRESS/n), Q²LOO = 1−PRESS/SST(eğitim). En az üç eksiksiz eğitim satırı ve değişken hedef gerekir. Yinelenen moleküller varsa en az iki benzersiz yapı olduğunda aynı molekülü topluca dışarıda bırakan ek kontrol yapılır. Bu hesap büyük modellerde eğitim satırı sayısı kadar yeniden eğitim gerektirir. Önceki özellik/hiperparametre araması tekrarlanmaz. Tanımsız ölçütler sıfıra çevrilmez.

Kaynaklar: [Golbraikh ve Tropsha](https://pubmed.ncbi.nlm.nih.gov/11858635/), [Tropsha](https://doi.org/10.1002/minf.201000061), [Roy ve ark.](https://doi.org/10.1002/jcc.23231), [Lin](https://pubmed.ncbi.nlm.nih.gov/2720055/), [Consonni ve ark.](https://doi.org/10.1002/cem.1290).

## 0.3.0a7 · Tek düğmeyle bilimsel denetim

Notebook kurulumu `%pip install ./doqsh-0.3.0a7-py3-none-any.whl`. Masaüstünde terminalden `doqsh-gui` çalıştırın. DoQSh JSON modelini ve CSV'yi seçip **Tüm analizleri çalıştır** düğmesine basın. Alanlar boşsa paket içindeki ESOL örneği çalışır. Arayüz Tk gerektirir. Aynı denetim terminalde `doqsh demo`, kendi verinizle `doqsh audit veri.csv --model model.json` veya Python'da `doqsh.audit("veri.csv","model.json")` ile yapılır.

İskelet çapraz doğrulaması ve Y-scrambling için özgün eğitim verisi ve desteklenen eğitim tarifi gerekir. Uygun sklearn regresörlerinde export_model bu tarifi modele ekler. Eski bir modelin bilinen tarifi `--training-recipe tarif.json` ile verilebilir. Örnek doğrusal regresyon tarifi:

```json
{"estimator":"LinearRegression","params":{},"scaler":null}
```

Özgün eğitim kaydında aynı tahminler üretilemezse bu test atlanır. En fazla beş iskelet katı, eğitim-verisi permütasyonları ve kat dışı RMSE kullanılır. Başlangıçta 19 permütasyon vardır (en küçük p=0,05); örn. `--permutations 199` ile artırılabilir. Sonuç geçmişteki hiperparametre seçimini kapsamaz; aynı seri veya deneyde bağımlı gözlemler için satır bazlı permütasyon uygun olmayabilir.

SHAP doğrusal modellerde analitik, en fazla sekiz özellikli diğer modellerde tüm özellik alt kümeleri üzerinden hesaplanır. Arka plan eğitimden en fazla 16, açıklama değerlendirme kümesinden en fazla 32 kayıt içerir (tohum 42). Özellik aralıkları kimyasal alanın sadece kaba bir göstergesidir. SHAP mekanistik kanıt değildir. [OECD QAF](https://doi.org/10.1787/bbdac345-en) ile ilişki raporlanır; resmî uygunluk onayı verilmez. Hesaplanan değerler ve atlanan testlerin nedenleri audit.json dosyasındadır. Yalnız eski tahmin denetimi için `--replay-only` kullanın.

## Kaynak ölçümü denetimi

doqsh audit veri.csv --model model.json --reference referans.csv --target-unit kcal/mol komutu hedef değerlerini ayrı bir referans CSV ile karşılaştırır. Girdide compound_id gereklidir. Referans sütunları compound_id, smiles, y, unit olmalıdır. Yalnızca kcal/mol ve kJ/mol desteklenir. Beyan edilen birim y sütununa aittir. Ölçümün ve tahminlerin skor için aynı birimde olması ayrıca gereklidir. Otomatik veri düzeltmesi yapılmaz. Bir kimlik için birden fazla referans varsa karar verilmez. Ölçüm toleransı --target-atol ile hedef biriminde ayarlanır. Aynı kaynağın kontrolü özgün deneyin doğruluğunu veya bağımsızlığını kanıtlamaz.

## 0.3.0a6 · Genişletilmiş yeniden hesaplama

**Model biçimi `doqsh-model-v2`.** Özellikler serbestçe seçilir: `descriptors` alanına kurulu RDKit'in `Descriptors.descList` adları ve `AromaticAtomFraction` yazılabilir; `morgan` alanı `radius`, `n_bits`, `counts` ve `chirality` ile Morgan parmak izini ekler. Vektör sırası önce tanımlayıcılar, sonra bitlerdir. İsteğe bağlı `preprocess` (mean, scale) standartlaştırmayı uygular. Desteklenen tahminciler doğrusal modeller (LinearRegression, Ridge, Lasso, ElasticNet, SGDRegressor, LinearSVR vb.), RBF çekirdekli SVR/NuSVR ve karar ağacı toplulukları (DecisionTree, RandomForest, ExtraTrees, GradientBoosting) olarak tanımlanır. Ağaçlar sklearn'deki gibi float32 girdiyle dallanır. Model dosyası kod olarak açılmaz; yalnızca sayılar okunur. Önceki üç biçim (`doqsh-linear-v1`, `doqsh-walters-esol-v1`, `doqsh-scaled-rbf-svr-v1`) aynen desteklenir.

```python
import doqsh
ozellik = {"descriptors": ["MolLogP", "TPSA"], "morgan": {"radius": 2, "n_bits": 2048, "counts": True}}
X, gecerli = doqsh.featurize(egitim_smiles, ozellik)          # aynı özelliklerle eğitin
model.fit(X[gecerli], y[gecerli])                              # tek regresör veya StandardScaler + regresör
doqsh.export_model(model, ozellik, "model.json", check_smiles=test_smiles)
```

`export_model` yazmadan önce sklearn tahminlerini DoQSh hesabıyla karşılaştırır; fark 1e-6'yı aşarsa dosya yazılmaz. Var olan dosyanın üzerine yazmaz. Diğer sklearn modelleri (KNN, GP, HistGradientBoosting, sinir ağları) ve hedef dönüşümleri bu sürümde desteklenmez.

**RDKit sürümü.** `export_model` ve paketteki üretim betikleri modele `rdkit_version` yazar. Rapor bu değeri kurulu sürümle karşılaştırır: aynı sürüm, sürüm farkı veya sürüm kaydı yok. Fark ya da eksik kayıt durumunda tolerans dışı tahminlerin tanımlayıcı hesabındaki sürüm değişikliğinden kaynaklanabileceği belirtilir. Paketteki ESOL örnek modeli sürüm kaydı içermez; rapor bunu "Sürüm kaydı yok" olarak gösterir.

**Okunamayan yapılar.** Okunamayan veya boş SMILES artık denetimi durdurmaz. Eğitim kaydı örtüşme karşılaştırmasının dışında kalır ve kayıt numarası raporlanır. Değerlendirme kaydı `records.csv` dosyasında `replay_status=unreadable_structure` ve `comparison=not_replayed` olarak işaretlenir. Tanımlayıcısı hesaplanamayan veya sonlu olmayan kayıtlar `feature_error` olarak ayrılır. Bu kayıtlar skor dışında kalır; CSV ve model skorları yine aynı kayıt çiftlerini kapsar. Kapsam satırı okunamayan ve yeniden hesaplanamayan kayıt sayılarını gösterir.

## Önceki alfa sürümü (0.3.0a5)

Wheel dosyasını notebook çalışma klasörüne yükleyip `%pip install ./doqsh-0.3.0a6-py3-none-any.whl` çalıştırın. Yeni sürüm CSV ve model skorlarını aynı puanlanabilir kayıtlar üzerinde karşılaştırır. Eksik/geçersiz tahmin ve hedef sayıları ayrı gösterilir. Her değerlendirme kaydı için tahmin farklarını ve karşılık gelen eğitim/test kayıtlarını `records.csv` dosyasında bulabilirsiniz. İsteğe bağlı `source_id` sütunu yayın veya deney kimliklerini karşılaştırmayı sağlar. Boş kimlikler ortak kaynak sayılmaz. Dış kümede hem eğitim hem testte görülmemiş yapıların skoru ayrıca raporlanır.

```python
from doqsh import demo, audit
rapor = demo()
# Kendi verinizle: rapor = audit("veri.csv", "model.json")
```

Terminal kullanımı: `doqsh demo` veya `doqsh audit veri.csv --model model.json`. Bu sürüm PyPI'a yayımlanmadı. Önceki QSAR-Inspector arayüzü ayrıca korunur.

**Doğrusal olmayan modeller.** Yeni doqsh-scaled-rbf-svr-v1 biçimi dört RDKit özelliği, eğitim ortalamaları ve ölçekleri, standartlaştırılmış destek vektörleri, çift katsayılar, gamma ve sabit terim ile yeniden hesaplama yapar. Walters–ESOL için doqsh-walters-esol-v1 biçimi ayrıca desteklenir. [benchmarks/benchmark_freesolv.py](../benchmarks/benchmark_freesolv.py) deney betiğidir.

**Doğrusal model.** DoQSh alfa, `doqsh-linear-v1` JSON biçimindeki doğrusal regresyonu yeniden çalıştırır. Alanlar `format`, `features`, `coefficients`, `intercept` şeklindedir. Ham RDKit özellik sırası tam olarak MolWt, MolLogP, TPSA, NumRotatableBonds olmalıdır. Tahmin, sabit terim artı dört özelliğin katsayılarla çarpımlarının toplamıdır. Ölçekleme veya başka bir ön işlem otomatik eklenmez. ONNX ve pickle desteklenmez. Genel amaçlı beyan/tahmin denetimi için önceki API aşağıda anlatılır.

**Örnek.** [ESOL kaynağı](https://github.com/deepchem/deepchem/blob/master/datasets/delaney-processed.csv) deneysel çözünürlük ölçümleri içerir. Sabit tohumla seçilen 180 benzersiz molekülün 140'ı eğitim, 40'ı test içindir. Denetim testi için beş eğitim kaydı ayrıca test kümesine kopyalanmıştır. Eğitim betiği bağımsız scikit-learn tahminlerini CSV'ye yazar. Model ve veri pakette bulunur. Bu bir başarı sıralaması veya dış validasyon değildir. Dosyaları yeniden üretmek için kaynak CSV ile `python benchmarks/build_esol_demo.py delaney-processed.csv src/doqsh/example` çalıştırılır. DeepChem kaynak dosyasının SHA-256 özeti örnek model kartındadır.

**Çıktı.** CSV tahminlerinden elde edilen skor, modelden yeniden üretilen skor ve eğitimde görülmeyen yapılardaki skor ayrı gösterilir. Sonlu hedefi veya tahmini bulunmayan satırlar ilgili skorun dışında kalır. Tahmin karşılaştırmasının varsayılan mutlak toleransı 1e-6'dır. Rapor, her örtüşen kaydın eğitim kayıt numarasını verir. Girdiler beyan edilen bölmelerdir; gizli eğitim verisi, tuz/tautomer eşdeğerliği, kaynak bağımsızlığı ve modelin gerçek eğitim geçmişi doğrulanmaz.

## Önceki QSAR-Inspector sürümü

## Notebook ve pip kurulumu

Wheel dosyasını notebook çalışma klasörüne yükleyin ve `%pip install ./qsar_inspector-0.2.0-py3-none-any.whl` çalıştırın. Proje klasöründen yerel kurulum için `python -m pip install .` kullanabilirsiniz. Ardından tek çağrı bir HTML raporu ve yanında JSON oluşturur.

```python
from qsar_inspector import inspect_model, demo
demo()  # Paket içindeki sentetik örnek
rapor = inspect_model("veri.csv", "model.onnx", metadata="model_karti.json")
```

Model kartı isteğe bağlıdır. Terminal karşılıkları `qsar-inspector demo` ve `qsar-inspector audit veri.csv model.onnx` komutlarıdır. Dosya biçiminden bağımsız olarak model kimliği kaydedilir. Yeniden eğitim için aynı çağrıya `estimator=egitim_hatti, permutations=19` ekleyin. Bu nesne tek boyutlu ham SMILES dizisi kabul eden, tüm ön işlemeyi içeren, klonlanabilir bir scikit-learn regresyon hattı olmalıdır. Rastgele adımların tohumlarını sabitleyin. Yazılım yalnızca eğitim kayıtlarında en fazla beş iskelet katında modeli yeniden eğitir ve hedefleri permüte ederek aynı katlardaki RMSE ile karşılaştırır. Hiperparametre seçimi otomatik tekrarlanmaz. Bağımlı gözlemler varsa satır bazlı permütasyon testi uygun olmayabilir.

Mevcut bir regresyon modeli için yerel ve izlenebilir bir denetim raporu oluşturur. Eğitim yapılmaz. CSV, model ve isteğe bağlı model kartını seçmek için proje klasöründe aşağıdaki komutu çalıştırın. Python, RDKit ve grafik arayüz için Tk gerekir.

```powershell
python audit_gui.py
```

Komut satırından örnek kullanım (çıktı klasörü yeni olmalıdır)

```powershell
python audit_model.py examples/demo.csv examples/demo_model.json rapor-demo --metadata examples/demo_card.json
python -m unittest -v test_audit
```

UTF-8 CSV sütunları `smiles,split,y,y_pred` olmalıdır. Bölme etiketleri `train`, `test` ve isteğe bağlı `external` değerlerini alır. Eğitim tahminleri boş olabilir. En az bir eğitim satırı ve bir değerlendirme satırı gerekir. Eksik hedef veya tahminle performans hesaplanmaz, payda raporda gösterilir. Dış küme hem eğitim hem de test kayıtlarıyla karşılaştırılır.

Model dosyası herhangi bir biçimde olabilir ve yalnızca SHA-256 özeti alınır. Yazılım bu dosyadan tahmin üretmez veya CSV'deki tahminlerin o dosyadan geldiğini doğrulamaz. Örnek pakette ölçümler ve tahminler sentetiktir. Model kartı bir JSON nesnesidir. İsteğe bağlı metin alanları: endpoint, algorithm, standardization, y_randomization, applicability_domain, shap, mechanism, uncertainty, external_origin.

HTML raporu ve makinece okunabilir JSON aynı klasöre yazılır. Yapı ve iskelet örtüşmesi sızıntı incelemesinin ilk adımıdır. Ön işleme sırasında sızıntı, hiperparametre seçiminde test kullanımı ve deneysel kaynak bağımsızlığı bu girdilerle belirlenemez. SHAP, Y-randomization ve kalibrasyon ilk sürümde yalnızca beyan olarak kaydedilir. SHAP mekanistik yorumun doğrulaması değildir.

## Bilimsel çerçeve ve kapsam

[OECD QAF ikinci baskısı](https://doi.org/10.1787/bbdac345-en) model, tahmin ve birden çok tahmine dayalı sonuç değerlendirmesini ele alır. Bu araç bir ön inceleme sağlar. Resmî onay vermez. Model geliştirme ve validasyon iş akışları için [ProQSAR](https://doi.org/10.1186/s13321-026-01175-9), belirsizlik yöntemleri için [puqsar](https://github.com/Merck/puqsar) karşılaştırma kaynaklarıdır.

Pilot klasöründeki araç kendi rastgele orman modelini eğitir. Sonuçları yüklenen modelin validasyon kanıtı olarak kullanılmaz.

## Sonraki sürüm için önerilen çalışma sırası

1. hafta: Araştırmacıyla veri sözleşmesi, endpoint, birim, ölçüm kaynağı ve model eğitim geçmişini netleştirme.
2. hafta: Kaynak/yayın örtüşmesi, tuz ve tautomer politikası, kimlik bazlı kayıt dökümü.
3. hafta: Desteklenen bir model biçimi için tahminleri yeniden üretme, özellik sırası ve ön işleme zincirini kontrol etme.
4. hafta: Eğitim protokolü mevcutsa Y-randomization ve iskelet bazlı yeniden validasyon. Veri alanı ve test örneklerinin alan kapsamı.
5–6. haftalar: Kalibrasyon ve dış küme kanıtları, uzman değerlendirmesiyle karşılaştırma, yanlış alarm analizi ve sürümlü rapor.
