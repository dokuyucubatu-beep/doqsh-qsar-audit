# FreeSolv ile kontrollü DoQSh denetimi

Bu örnek bir dış laboratuvar veya bağımsız ekip tarafından hazırlanmadı. Aynı koleksiyondan ayrılan 129 molekül test, 513 molekül eğitim için kullanıldı. Bölme kanonik izomerik SMILES kimliğine göre gruplandı. Ölçekleme ve SVR yalnızca eğitimde uyarlandı. Test kümesi seçimi sabit tohumla yapıldı. Bu deney yeni seri veya yeni laboratuvara genellemenin ölçümü değildir.

## Sonuçlar

| Dosya | Denetim sonucu |
|---|---|
| clean | 129/129 tahmin eşleşti. Eksik tahmin ve eğitimle tam yapı örtüşmesi yok. Kaynak veya iskelet paylaşımı ayrı bulgulardır. |
| swapped_predictions | Yer değiştiren iki tahminin her iki kaydı bulundu. Bunun bir takas olduğunu araç tek başına teşhis etmedi. |
| missing_prediction | Boş tahmin doğru kayıtta raporlandı. |
| train_duplicate | Eğitimden eklenen yapının kaydı ve eğitimdeki karşılığı bulundu. |
| removed_scaling | 129 tahmin uyuşmazlığı bulundu. Denetleyici ölçekleme parametrelerinin değiştiğini bu farklardan tek başına çıkaramadı. |
| wrong_feature_order | Desteklenen şemayla uyuşmayan özellik listesi reddedildi. Bu örnekte HTML üretilmemesi beklenir. |
| target_unit_only | Ölçümlerin 4,184 ile çarpılması tahmin eşleşmesini bozmadı. Araç değişikliğin birim hatası olduğunu belirleyemedi. |

## Tekrar çalıştırma

Arşivi açın ve bu klasörde aşağıdaki komutları çalıştırın. Çıktı klasörü yeni olmalıdır.

```
python -m pip install ./doqsh-0.3.0a4-py3-none-any.whl
python benchmark_freesolv.py freesolv.txt yeni-deney
```

Kaynak [MobleyLab FreeSolv veri dosyası](https://github.com/MobleyLab/FreeSolv/blob/6c7d19b4b565537365ffd22006aa2cd4643200c6/database.txt). Eğitim hedefi deneysel hidratasyon serbest enerjisidir (kcal/mol). Hesaplanmış GAFF enerjileri girdi olarak kullanılmadı. Kaynağın SHA-256 özeti ve paket sürümleri results.json içinde kaydedildi. Koşu kaynakları bilinen hata örneklerini içerir; kör çalışma sandığı olarak kullanılmamalıdır. 
