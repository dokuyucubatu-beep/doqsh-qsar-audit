# Regresyon tahminleri için %90 aralık

Eğitimi ve model seçimi tamamlanmış tek bir regresyon modeli için özgün birimde ölçüm ve tahminleri sağlayın. DoQSh bu komutta modeli eğitmez veya çalıştırmaz. Depo kökünde paketi kurduktan sonra ilk örneği çalıştırabilirsiniz. Örnek CSV'deki sayılar yazılımı denemek için kurgusaldır.

```sh
python -m pip install .
doqsh intervals examples/intervals-demo.csv --output ilk-aralik
```

### Kendi veriniz

Bir CSV içinde farklı kayıtları `train`, `calibration` ve `test` olarak etiketleyin. `smiles,split,y,y_pred` zorunlu başlıklardır. Eğitim moleküllerinin yapıları benzerlik referansıdır. Eğitim satırlarında ölçüm ve tahmin boş kalabilir. Kalibrasyon ve test tahminlerinin tümü aynı modelden gelmeli ve sonlu olmalıdır. Boş ölçümler, `w=0` veya `relation` eşitlikten farklı olan satırlar noktasal hata hesabından çıkarılır. `w` yalnızca 0 ve 1 kabul eder. Ölçümü olmayan bir test molekülü için aralık üretilebilir.

```sh
doqsh intervals tahminler.csv --fit-manifest fit_manifest.json --output ortak-aralik
doqsh intervals tahminler.csv --method similarity --fit-manifest fit_manifest.json --output gruplu-aralik
```

Python karşılığı `from doqsh import conformal_intervals` ve `conformal_intervals("tahminler.csv", output="rapor")` çağrısıdır. Çıktı dizini yeni olmalıdır.

* **Ortak aralık** kalibrasyon kümesinin mutlak hatalarını sıralar. Küme büyüklüğü n ise 1 tabanlı ⌈0,90(n+1)⌉ sırasındaki hata yarı genişliktir. Tahmine bu değer eklenip çıkarılır. Ölçülebilen test hedefleri yalnızca nihai kapsamayı hesaplamakta kullanılır.
* **Benzerlik grupları** en yakın eğitim molekülüne kiraliteli Morgan parmak iziyle (yarıçap 2, 2048 bit) Tanimoto benzerliğini kullanır. Deneyden önce belirlenen 0,70 eşiğinde veya üstünde olanlar yakın gruptadır. `global` her iki gruba aynı yarı genişliği verir. `similarity` her grubun kendi kalibrasyon hatalarını kullanır. Bir grupta dokuzdan az ölçüm varsa sonlu %90 aralık verilmez. Dokuz ölçüm yalnızca matematiksel alt sınırdır.
* **Sızıntı kontrolü** kanonik izomerik SMILES kullanır. Bölmeler arasında yinelenen yapı veya kalibrasyon/test içinde tekrarlı yapı varsa aralık üretimi durur. Bu kontrol stereokimyası farklı analogları, tuz veya tautomer eşdeğerliğini elemez. Eğitim günlüğü sağlanırsa CSV'de benzersiz `record_id` gerekir. Herhangi bir fit adımında kalibrasyon/test kimliği veya bilinmeyen kimlik varsa aralık üretimi durur. Günlük verilmemişse rapor bu eksikliği açıklar. Kullanıcı model, hiperparametre ve yöntem seçiminde kalibrasyon/test verisinin kullanılmadığını ayrıca doğrulamalıdır.
* **Sonuçlar** `report.html`, `audit.json` ve hesap yapılabildiyse `intervals.csv` dosyalarına yazılır. JSON'da `blocked` sızıntı veya izlenemeyen fit kaydı, `insufficient_calibration` hiçbir test kaydına yeterli veri bulunmaması, `partial` yalnızca bazı kayıtlara aralık verilebilmesi anlamındadır. CLI ilk iki durumda raporu yazıp 2 koduyla çıkar. Satır numarasında CSV başlığı 1 sayılır.

### CDK2 sonucu

Saklanan A ve B modelleri ile daha önce ProQSAR ve puqsar karşılaştırmasında kullanılan aynı satırlarda elde edilen sonuçlar aşağıdadır. Genişlik tüm aralığın ortalama genişliğidir (pIC50).

| Vaka | Yöntem | Kapsanan / ölçülen | Genişlik |
|---|---|---:|---:|
| A | DoQSh ortak | 191/202 | 3,926 |
| A | DoQSh benzerlik grupları | 188/202 | 3,818 |
| A | ProQSAR / puqsar | 191/202 / 189/202 | 3,926 / 3,893 |
| B | DoQSh ortak | 169/189 | 3,454 |
| B | DoQSh benzerlik grupları | 172/189 | 3,659 |
| B | ProQSAR / puqsar | 169/189 / 169/189 | 3,454 / 3,405 |

B'nin uzak grubunda ortak aralık 47/55, gruba özgü aralık 50/55 gözlemi kapsadı. İkinci yöntem uzak gruba daha geniş aralık verdi. C vakasında 25 yinelenen yapı ve StandardScaler günlüğünde 403 ayrılmış kayıt bulunduğu için iki yöntemde de aralık üretilmedi. Bu tablo, yöntem seçimi için zaten incelenmiş bir veri kümesinden gelir. Bağımsız üstünlük kanıtı sağlamaz.

Deneyi yeniden çalıştırmak için depo kökünde `python tests/cdk2_validation/benchmark_intervals.py yeni-cdk2-sonuclari` komutunu kullanın. Başka bir veri kümesinde sınamadan önce yöntem ve benzerlik eşiğini sabitleyin. Dağılım değişirse hedef kapsama korunmayabilir. Yöntem ve varsayımlar için [Angelopoulos ve Bates’in konformal tahmin rehberi](https://arxiv.org/abs/2107.07511).
