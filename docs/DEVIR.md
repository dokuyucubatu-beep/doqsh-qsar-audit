# Geliştirici devir notu

## İlk oturum

1. Depoyu klonlayın, ayrı bir sanal ortamda kökten `python -m pip install -e .` çalıştırın. `doqsh demo --output ilk-rapor` ile örneği açın.
2. [Çok modelli raporda](../outputs/DoQSh-cok-modelli/rapor.md) sonuçları okuyun. Bilinen eksiklikleri doğrulamak için [puan tablosunu](../outputs/DoQSh-cok-modelli/sonuclar/vaka-puanlari.csv) kullanın. NA, o çağrıdan karar alınamadığı anlamına gelir.
3. Bir değişiklik öncesinde depo kökündeki testleri ve ayrı pilot testlerini çalıştırın. Ardından yeni bir çıktı klasöründe kendi denemenizi yapın. Arşivlenmiş raporları temel karşılaştırma olarak koruyun.

## İlk üç iş ve kabul koşulları

| Öncelik | İş | Tamamlandı saymak için |
|---|---|---|
| 1 | Küme içi tekrarları ana rapora entegre et | Eğitim, test ve dış kümeleri ayrı tara. İki satırın kimliğini, iki ölçümü ve farkı göster. Kayıt silme. [Deneme betiğinin](../outputs/DoQSh-cok-modelli/ek_kontrol.py) yakaladığı üç pozitif ve üç negatif görev ile, girdinin satır sırasını değiştiren ek testler geçmeli. |
| 2 | Yayımlanmış tablodan denetime doğrudan giriş sağla | Model dosyası olmadan ölçüm–tahmin çiftleri puanlanabilmeli. Ayrıca adlandırılmış tanımlayıcılar ve katsayılarla sabit denklem çalıştırılabilmeli. Özellik adı veya birim eksikse açık hata ver. İki yolu SMILES'tan yeniden üretimden ayrı raporla. |
| 3 | Makaledeki beyanı hesaplanan değerle karşılaştır | Metrik, tanım, küme, örnek sayısı, tolerans ve kaynak tablo birlikte saklanmalı. PI3Kγ RMSEP ve PIM-1 MSE örneklerinde fark görünmeli. PIM-1 eğitim MSE örneğinde yanlış alarm verilmemeli. |

İlk iş için eldeki prototip **ana paket özelliği değildir**. İkinci iş için mevcut temel tablo denetimi `audit_model.py` içindedir. Üçüncü işte rakip karşılaştırma betiğindeki eşik yalnızca kontrollü deney içindir. Evrensel tolerans olarak taşımayın.

## Son bilinen karşılaştırma

DoQSh 0.3.0a9, karar verdiği altı hata görevini buldu. Üç küme içi tekrar görevinde hazır karar yoktu. ProQSAR 0.0.9, ek standardizasyon ve satır eşleme koduyla dokuzunu buldu. İki araç da puanlanan negatiflerinde yanlış alarm üretmedi. puqsar aralık oluşturma görevinde çalıştırıldı. Bu küçük, kısmen geliştirme sırasında görülmüş veri kümeleri genel bir ürün sıralaması sağlamaz.

## Arşivi kullanma

- Karşılaştırma betikleri sürüm değişikliklerinden etkilenmemek için `outputs/` altındaki sabit wheel dosyasını yükler. Kaynak kodunda yapılan bir düzeltme eski wheel ile çalışan rapora kendiliğinden yansımaz. Geliştirme testlerini geçirdikten sonra ayrı bir sürüm ve sonuç klasörü kullanın.
- [PI3Kγ deney klasöründe](../outputs/PI3Kg-Sadeghi-2022/) ilk sayısal denetim, eğitim kümesinde model varyantı ve aynı denklemde rakiplerin sınanması ayrı tutulur.
- [Çok modelli protokol](../outputs/DoQSh-cok-modelli/protokol.md), [beklenen cevaplar](../outputs/DoQSh-cok-modelli/sonuclar/beklenen.json) ve [araç kararları](../outputs/DoQSh-cok-modelli/sonuclar/arac-kararlari.json) birlikte saklanır. Yeni denetimi beklenen cevaba göre ayarlamadan önce kuralları kaydedin.
- Geçmiş alpha wheel'leri deney tekrarı içindir. Arkadaşınız geliştirmeye **depo kökündeki kaynak kodundan** başlamalıdır.
- Yeni bir PyPI sürümü, lisans seçimi veya kullanıcıya erişim yetkisi verme işlemi yapılmadı.
