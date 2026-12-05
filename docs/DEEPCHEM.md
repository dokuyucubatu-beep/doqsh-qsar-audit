# DeepChem regresyon denetimi

## Elinizde tahmin tablosu varsa

Depo kökünden `python -m pip install .` ile kurun. DeepChem, PyTorch ve model dosyası gerekmiyor.

```csv
smiles,split,y,y_pred
CC,train,-1.0,-1.1
CCO,test,0.4,0.3
```

```bash
doqsh predictions tahminler.csv --output rapor
```

`split` alanı `train`, `test` veya `external` olabilir. Eğitim ve model seçimi sırasında kullanılan bir doğrulama kümesini bağımsız dış test diye etiketlemeyin. Her CSV tek bir sürekli uç noktayı ve tek bir ölçü birimini temsil eder. Ölçüm ve sunulan tahmin aynı, özgün birimde olmalıdır. Boş ölçüm veya tahmin puanlamaya girmez. İsteğe bağlı `w` alanında sıfır ölçümü maskeler. `w` sütunu yoksa veya hücre boşsa ağırlık 1 sayılır. Pozitif ağırlıklı kayıtlar eşit ağırlıkla puanlanır. Yapı örtüşmesi ölçümü olmayan kayıtlarda da incelenir.

## Eğitilmiş DeepChem modeli açıksa

Python 3.11 ortamında `python -m pip install ".[deepchem]"` ile kurun. Modelin kullandığı ek hesaplama kütüphaneleri aynı ortamda kurulu olmalıdır.

```python
from doqsh import audit_deepchem

page = audit_deepchem(
    model, featurizer, "tahminler.csv", output="tekrar-raporu",
    task=0, transformers=target_transformers, atol=1e-4,
)
```

Eğitimde kullandığınız özellik çıkarıcıyı ve eğitilmiş hedef dönüştürücülerini aynı sırada verin. Hedef dönüşümü yoksa `transformers` alanını çıkartın. CSV'deki `y` seçilen görevin özgün birimdeki ölçümüdür. `y_pred` verilirse yeniden hesaplanan değerlerle kayıt kayıt karşılaştırılır. Verilmezse modelin hesapladığı tahminler ölçümle puanlanır. Bu yol kullanıcının güvendiği, bellekte yüklü modeli çağırır. Kontrol noktası dosyalarının veya eğitim geçmişinin kimliğini doğrulamaz. Özellikleri ayrıca dönüştüren iş akışları, sınıflandırma ve belirsizlik çıktıları bu sürümün kapsamı dışındadır.

`report.html` temel bulguları, `audit.json` klasik metrikleri ve `records.csv` her girdi kaydındaki ölçüm, sunulan tahmin, yeniden hesaplanan tahmin ve farkı içerir. Kayıt numarasında başlık 1 sayılır. LOO, Y-karıştırma, SHAP, iskelet temelli çapraz doğrulama ve belirsizlik kalibrasyonu bu iki giriş yolunda çalıştırılmaz.

## Tekrarlanabilir ESOL örneği

```bash
python examples/deepchem_esol.py --output esol-rf
python -m pip install torch torch-geometric
python examples/deepchem_esol.py --graph --output esol-graph
```

Betik [depodaki Delaney çözünürlük ölçümlerinden](../outputs/DoQSh-benchmark/source/delaney.csv) seçilmiş 80 farklı yapıyı kullanır. Aynı sabit çekirdekle ayrılan 64 yapıda eğitim ve hedef normalizasyonu yapılır. Kalan 16 yapı test içindir. İlk komut bir DeepChem rastgele orman sarmalayıcısı, ikincisi yönlendirilmiş mesaj iletimli bir graf sinir ağı (D-MPNN) kullanır. Betik önce bütün tahminleri karşılaştırır, sonra ilk test tahminini bir logS birimi değiştirip yalnızca o kaydın işaretlendiğini sınar. İki dönemlik graf eğitimi bir entegrasyon testidir. Model seçimi veya yeni moleküllere genelleme iddiası için kullanılmamalıdır.

[Örnek denetimin kaydedilmiş sonuçları](deepchem-esol-results.json) her iki modelde 80 tahminden 80'inin referansla mutlak 0,0001 logS toleransında uyuştuğunu gösterir. Değiştirilmiş tabloda iki modelde de yalnızca 66 numaralı kayıt işaretlendi. On altı test molekülünde RMSEP rastgele orman için 1,826 ve D-MPNN için 2,328 logS bulundu.

Betik aynı alanları ve kullanılan Python, NumPy, scikit-learn, RDKit ve DeepChem sürümlerini çıktı klasöründeki `results.json` dosyasına yazar. Farklı kütüphane sürümlerinde RMSEP ve `esol.csv` özeti (SHA-256) biraz değişebilir; örneğin scikit-learn 1.9.1 ve RDKit 2026.09.1 ile rastgele orman için RMSEP 1,794 bulundu. Kayıt eşleştirme sonucu, yani 80 tahminin tolerans içinde uyuşması ve yalnızca 66 numaralı kaydın işaretlenmesi, sürümden bağımsız olarak aynı kalmalıdır. Yukarıdaki değerler yazarın kendi çalıştırmasıdır.

Kaynaklar arasında [DeepChem 2.8 model API'si](https://deepchem.readthedocs.io/en/2.8.0/api_reference/models.html), [veri kaynaklarının koşulları](KAYNAKLAR.md) ve kullanılan DeepChem iş akışına ilişkin [Kassis ve ark., Scientific Agent Skills (2026)](https://arxiv.org/abs/2609.00065) bulunur.
