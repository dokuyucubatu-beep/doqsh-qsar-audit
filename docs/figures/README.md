# DoQSh figures

## General overview

- [How a QSAR model audit works](workflow-en.png) follows molecular structures and predictions through the audit to the exported report.
- [Which checks can I run?](audit-checks-en.png) maps available inputs to performance checks, retraining tests and prediction interval coverage.

Both illustrations are in English and apply across supported regression models. Icons and scatterplots are schematic.

## Türkçe görseller ve CDK2 örnekleri

| Görsel | İndir | Veri kaynağı |
|---|---|---|
| Girdiden rapora DoQSh iş akışı | [PNG](doqsh-workflow.png) | [Bilimsel kılavuz](../BILIMSEL-KILAVUZ.md) ve [tahmin aralıkları](../TAHMIN-ARALIKLARI.md) |
| A, B ve C vakaları | [PNG](cdk2-three-cases.png) | [Üç vakanın doğrulama tablosu](../../tests/cdk2_validation/README.md) |
| Proje kapağı | [PNG](doqsh-cover.png) · [SVG](doqsh-cover.svg) | [CDK2 tablosundaki](../../tests/cdk2_validation/source/cdk2_ic50.csv) CHEMBL260416 kaydının SMILES gösteriminden RDKit ile çizildi. |
| C vakasında veri sızıntısı | [PNG](cdk2-leakage.png) · [SVG](cdk2-leakage.svg) | [Arşivlenmiş C denetimi](../../tests/cdk2_validation/cases/C_sizinti_svr/rapor/audit.json) |
| B vakasında tahmin aralığı | [PNG](cdk2-coverage.png) · [SVG](cdk2-coverage.svg) | [Kalibrasyon deneyinin sonuçları](../../tests/cdk2_validation/intervals-results.json) ve [deney düzeni](../TAHMIN-ARALIKLARI.md) |

**Sızıntı grafiği.** Her işaret bir test kaydıdır. Yatay eksen ölçülen pIC50'yi, dikey eksen modele ait kayıtlı tahmini gösterir. Kesikli çizgi üzerindeki bir tahmin ölçümle aynıdır. Baklava işareti, kaydın yapısının eğitim kümesinde de bulunduğunu gösterir. Ölçekleyicinin hangi satırları gördüğü ayrıca eğitim günlüğünden okunur. C vakasına iki sızıntı da bilerek eklenmiştir.

**Tahmin aralığı grafiği.** En yakın eğitim molekülüyle Tanimoto benzerliği 0,70'in altında olan 55 test molekülü karşılaştırılmıştır. Dolu noktaların her biri aralığın kapsadığı bir ölçümü, boş noktalar aralık dışında kalanları temsil eder. Noktalar her satırda sayıya göre dizilmiştir. Ortalama genişlik, bu 55 molekülde üst ve alt sınır arasındaki farkın ortalamasıdır. Her iki yöntemin hedefi %90 kapsamadır. Tek bir grubun sonucu başka modeller için kapsama garantisi vermez.

## Yeniden üretim

İş akışı ve üç vaka özeti, görsel üretim aracıyla hazırlanmış iki ayrı infografiktir. Simgeler temsilidir. Başlıklar ve sonuçlar yukarıdaki proje kayıtlarıyla karşılaştırılmıştır. Aşağıdaki betik moleküllü kapağı, sızıntı grafiğini ve kapsama grafiğini yeniden üretir.

Depo kökünde, ayrı bir Python 3.11 ortamında çalıştırın.

```sh
python -m pip install rdkit==2025.3.1 resvg-py==0.5.0
python docs/figures/build.py
```

Betik yerel veri dosyalarını okuyarak üç SVG ve üç PNG oluşturur. PNG çıktılarının yazı görünümü sistemdeki fontlara bağlıdır. Kapak 1280 × 640, deney grafikleri 1120 × 652 pikseldir.

**Kaynak ve lisans.** Molekül ve deney verileri ChEMBL'den derlenmiştir. Bu verilerden uyarlanan görseller [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) kapsamında paylaşılır. Derleme ve yapılan değişiklikler [CDK2 kaynak notunda](../../tests/cdk2_validation/README.md#veri-kaynağı) açıklanmıştır. Kaynak ChEMBL sürümü ve özgün sorgu kaydedilmemiştir.
