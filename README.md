# DoQSh — QSAR modellerinin bilimsel denetimi

![How a QSAR model audit works. DoQSh checks structures across data splits, compares predictions with measurements, and exports findings in HTML, JSON and CSV.](docs/figures/workflow-en.png)

DoQSh, araştırmacının verdiği molekül, ölçüm ve tahmin kayıtlarından yerel bir denetim raporu üretir. Desteklenen model dosyalarında tahminleri yeniden hesaplar, eğitim ve değerlendirme kümeleri arasındaki yapı tekrarlarını gösterir ve yeniden hesaplanan performansı kayıt düzeyinde incelemeye açar.

**DeepChem ve diğer regresyon modelleri.** Dışarıdan gelen bir CSV için `doqsh predictions tahminler.csv --output rapor` yeterlidir. Eğitilmiş bir DeepChem modelini yeniden çalıştırmak için [DeepChem kılavuzundaki](docs/DEEPCHEM.md) Python çağrısını kullanın.

**Mevcut sürüm 0.3.0a10.dev0, alfa (geliştirme sürümü).** Geliştirmeyi devralıyorsanız önce [devir notunu](docs/DEVIR.md), ardından [üç model karşılaştırmasını](outputs/DoQSh-cok-modelli/rapor.md) okuyun. Otomatik rapor OECD sertifikası vermez.

## İlk raporu üretme

Python 3.11 ve ayrı bir sanal ortam önerilir. Depo kökünde çalıştırın.

```bash
python -m pip install -e .
doqsh demo --output rapor-demo
```

`rapor-demo/report.html` dosyasını tarayıcıda açın. `audit.json` makine tarafından okunabilen sonuçları içerir. Var olan bir raporun üzerine yazmamak için yeni bir çıktı klasörü seçin. Jupyter veya Colab'de klonlanmış depo kökünde `%pip install .` kullanılabilir. PyPI yayını bu teslimin parçası değildir.

Kendi girdilerinizle örnek kullanım:

```bash
doqsh audit src/doqsh/example/data.csv --model src/doqsh/example/model.json --metadata src/doqsh/example/card.json --output rapor-model
```

Grafik arayüzü için `doqsh-gui` komutunu çalıştırın. CSV'de asgari alanlar `smiles`, `split`, `y` ve `y_pred`. Girdi türleri ve isteğe bağlı alanlar [bilimsel kılavuzda](docs/BILIMSEL-KILAVUZ.md) açıklanır.

## Neler denetlenebilir?

![Which checks can I run? Measured and predicted values support error and agreement metrics. A supported training recipe enables leave-one-out validation and Y-scrambling. Separate calibration and test data allow interval coverage to be assessed.](docs/figures/audit-checks-en.png)

[CDK2 ile uygulama örneği](tests/cdk2_validation/README.md) · [Görsel arşivi](docs/figures/README.md)

**Eğitim tarifi kayıtlı tahminleri yeniden üretmezse** DoQSh, desteklenen JSON regresyon modellerinde tarifi ayrıca sınar. Eğitimden test ve dış kümedeki yapılara birebir eşleşen satırlar çıkarılır. Kalan eğitim kayıtlarıyla LOO, iskelet çapraz doğrulaması ve Y-karıştırma hesaplanır. Tarif veya gerekli veriler yoksa sebep raporda yer alır. Sonuçlar `audit.json` içinde `recipe_refit`, HTML'de “Eğitim tarifinin ayrı doğrulaması” altında gösterilir. Tarifin Q²LOO değeri kayıtlı modelin Golbraikh–Tropsha kararına aktarılmaz. Tarifteki ön işleme her eğitim katında yeniden öğrenilir. Önceki model seçiminin veya tüm veri kökeninin bağımsız olduğu bu yolla doğrulanamaz.

**%90 tahmin aralıkları.** `doqsh intervals tahminler.csv --output aralik-raporu` sabit regresyon tahminlerini ayrı bir kalibrasyon kümesiyle kalibre eder. Rapor genel kapsamayı ve eğitim moleküllerine yakın/uzak grupların kapsamasını verir. [Veri düzeni, sızıntı kontrolleri ve CDK2 karşılaştırması](docs/TAHMIN-ARALIKLARI.md).

**Stereokimya.** Eğitim ve değerlendirme kümeleri arasında yalnız stereokimya kaldırılınca eşleşen çiftler için araç, her iki kaydın da stereo bilgisinin belirtilip belirtilmediğini inceler. Desteklenen JSON modellerinde özgün modelin özellik vektörleri ve yeniden hesaplanan tahminler karşılaştırılır. Böylece modelin aynı girdiyi görmesi ile farklı girdilere aynı tahmini vermesi ayrı incelenebilir. Eşleşme varsa çiftlerin kayıt numaraları, türleri, özellik ve tahmin farkları `stereo_pairs.csv` içinde yer alır. Test kayıtları eğitimle, external kayıtları tam yapı örtüşmesinde olduğu gibi eğitim ve testle karşılaştırılır. Eşleşen test satırları `test_row` ve `stereo_only_test_rows` alanlarında ayrıca gösterilir. DeepChem tekrarında yalnız tahmin farkı ölçülür. Salt tahmin tablosunda yapı sınıfı gösterilir, model duyarlılığı ölçülmez.

Denetim kayıtlı stereokimyayı kullanır, bilinmeyen konfigürasyonu tahmin etmez ve yeni izomer üretmez. İzotop etiketleri korunur. Çok merkezli çiftler için enantiyomer/diastereomer kararı verilmez. Tahmin farkı biyolojik etkinlik farkını kanıtlamaz.

- Desteklenen JSON modellerinde tahmin tekrarı, tolerans dışı fark, eksik tahmin ve her farkın satır numarası.
- Kanonik yapıyla kümeler arası örtüşme, ortak iskelet ve en yakın eğitim komşusu.
- Gözlem–tahmin çiftlerinde RMSEP, MAE, CCC, Pearson r², dış Q², Roy ölçütleri ve Golbraikh–Tropsha kriterleri.
- Uygun veri ve eğitim tarifi sağlandığında yeniden eğitim gerektiren LOO, iskelet temelli doğrulama ve Y-karıştırma. Açıklama, referans ölçüm, tahmin aralığı ve eğitimde kullanılan kayıt denetimlerinin ayrıca girdi koşulları vardır. Sağlanmayan kanıt raporda belirtilmelidir.

## Nereden devam edilir?

| İçerik | Konum |
|---|---|
| Ana Python paketi, CLI, GUI ve örnek veriler | [doqsh](src/doqsh/) |
| İlk tablo denetimi ve eski arayüz | [audit_model.py](audit_model.py), [qsar_inspector](qsar_inspector/) |
| Veri bölme pilotu | [pilot](pilot/README.md) |
| Üç araç, üç model, 18 kontrollü görev | [Rapor](outputs/DoQSh-cok-modelli/rapor.md), [tekrar talimatı](outputs/DoQSh-cok-modelli/TEKRAR.md), [satır bazında puanlar](outputs/DoQSh-cok-modelli/sonuclar/vaka-puanlari.csv) |
| PI3Kγ yayın denetimi ve belirsizlik karşılaştırması | [Denklem deneyi](outputs/PI3Kg-Sadeghi-2022/deney-01/rapor.md), [iki rakiple karşılaştırma](outputs/PI3Kg-Sadeghi-2022/deney-03-rakipler/rapor.md) |
| IC50, eğitim sızıntısı ve aralık kapsaması | [Üç kontrollü deney](outputs/DoQSh-234/README.md) |
| Literatür ve geçmiş denemeler | [499 kayıtlık derleme](outputs/DoQSh-499-literatur-ozeti.md), [kayıt dizini](outputs/DoQSh-499-kayit-dizini.csv), [çıktılar](outputs/) |
| Veri kaynakları ve kullanım koşulları | [Üçüncü taraf bildirimleri](docs/KAYNAKLAR.md) |

## Test

```bash
python -m unittest discover -v
python -m unittest discover -s pilot -p "test_*.py" -v
```

Pilot testleri için ayrıca `pandas` ve `scipy` gerekir. Rakip karşılaştırmasının sabitlenmiş bağımlılıklarını ayrı bir Python 3.11 ortamına kurun.

## Lisans

DoQSh kaynak kodu [MIT lisansı](LICENSE) altındadır. Veri setleri, yayınlardan türetilen tablolar ve üçüncü taraf yazılımlar kendi koşullarında kalır; ayrıntılar [Üçüncü taraf bildirimlerinde](docs/KAYNAKLAR.md).
