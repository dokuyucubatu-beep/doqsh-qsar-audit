# DoQSh, ProQSAR ve puqsar üç yayımlanmış modelde

**Kısa sonuç.** Üç modelde de test hatasını yeniden hesaplama ve eğitim–değerlendirme örtüşmesini bulma görevlerinde DoQSh ile ProQSAR aynı sonuca ulaştı. ProQSAR'ın tekrar temizleme bileşeniyle test kümesinin kendi içindeki üç yapay tekrar da bulundu. DoQSh 0.3.0a9'un denenen raporu bu soruyu yanıtsız bıraktı. puqsar'ı tahmin aralığı ürettiği görevde değerlendirdik. Bu çalışma genel bir araç sıralaması veya kullanıcı deneyimi araştırması değildir.

## Deney nasıl kuruldu?

Önce [protokolü](protokol.md) yazdık. PI3Kγ ve ESOL geliştirme sırasında görülmüştü. PIM-1 bu karşılaştırmaya yeni eklendi. Özgün makalelerden yeniden hesaplanan sonuçlar ile yapay kontrol sonuçları ayrı tutuldu. Hiçbir model yeniden eğitilmedi.

Kontrol kopyalarında her modeli üç soruyla sınadık. Bildirilen RMSE yanlış mı? Eğitimden değerlendirmeye aynı yapı taşınmış mı? Değerlendirme içinde bir yapı iki kez mi var? Her soru için bir bilinen hata ve bir hatasız karşılık oluşturduk. Toplam **9 pozitif, 9 negatif görev** elde edildi. Hatasız karşılıklar aynı modelin aynı yapısal olarak tekilleştirilmiş gözlemlerini yeniden kullanır. Bunlar 18 bağımsız veri kümesi değildir. “Hatasız” yalnızca sınanan hata türü için geçerlidir.

Kararlar beklenen etiketleri okumayan ayrı işlevlerde üretildi. Tekrarlarda doğru kararla beraber eklenen kaydın kimliği istendi. Makale RMSE'siyle karşılaştırma eşiği kontrol kopyalarında 0,005 olarak sabitlendi. Hatalı kopyaya 0,30 eklendi. Dolayısıyla güç algılanan sınır vakaları veya gerçek dünyadaki yanlış alarm sıklığı burada ölçülmedi.

## Hangi araç hangi soruyu yanıtladı?

| Görev | DoQSh 0.3.0a9 | ProQSAR 0.0.9 | Merck puqsar |
|---|---|---|---|
| Yanlış RMSE beyanı | 3/3 hata, 0/3 yanlış alarm | 3/3 hata, 0/3 yanlış alarm | Denenen işlevin kapsamı dışında |
| Eğitimden değerlendirmeye kopya | 3/3 hata, 0/3 yanlış alarm | 3/3 hata, 0/3 yanlış alarm | Kapsam dışında |
| Değerlendirme kümesi içinde kopya | 3 pozitif ve 3 negatif görevde hazır karar yok | 3/3 hata, 0/3 yanlış alarm | Kapsam dışında |

**Ek iş miktarı.** DoQSh'ın pakete dahil tahmin tablosu denetimi RMSE'yi hesaplıyor ve kümeler arası örtüşmeyi doğrudan uyarı ve satır numarasıyla raporluyor. ProQSAR için regresyon ölçüm işlevi kullanıldı. İki araçta da makaledeki beyanı sayısal değer olarak vermek ve toleransla karşılaştırmak için bizim kodumuz gerekti. ProQSAR'da ayrıca SMILES standardizasyonunu ve DuplicateHandler'ı çağırıp çıkarılan satırları özgün kayıtlara bağladık. Bir koşu tüm veri üzerinde, bir koşu yalnızca değerlendirme kümesi üzerinde yapıldı. DoQSh'ın hazır çıktısındaki özellik ile ProQSAR üzerindeki bu ek işlemler aynı kullanım biçimi değildir. Dakika, tıklama veya bağımsız kullanıcı başarısı ölçülmedi.

**DoQSh için sınanmış düzeltme adayı.** Sonradan yazılan [ayrı bir deneme betiği](ek_kontrol.py), kanonik yapıyı ve ilk satır kimliğini her kümede tutarak üç küme içi tekrarı da buldu. Üç hedef negatifinde yanlış alarm üretmedi. Bu deney kodu yayımlanmış DoQSh paketine eklenmedi, yukarıdaki sonuçlara da dahil edilmedi.

## Özgün yayınlardan ne öğrendik?

| Model | Ölçüm ve yayımlanan tahmin çiftleri | Yeniden hesaplanan | Yorum |
|---|---|---|---|
| [Walters ESOL](https://github.com/PatWalters/solubility/tree/d1536c58afe5e0e7ac4c96e2ffef496d5b98664b) | 56 dış kayıt | RMSE 1,02944 logS | Yayımlanan katsayılar 56 tahmini en çok 0,00498 logS farkla yeniden üretti. DoQSh ana API'si mevcut model dosyasını açtı. |
| [PI3Kγ](https://doi.org/10.1038/s41598-022-09843-0) | 49 test kaydı | RMSE 0,60264 pIC50 | Makalede 0,451. Denklemden 0,60309 elde edilmişti. Hazırladığımız ek tablo + sabit denklem JSON'u ana model API'sinde reddedildi. Yayımlanmış tahmin tablosu ayrı işlevle denetlenebildi. |
| [PIM-1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12796144/) | 7 test kaydı | **MSE 0,20477 pIC50²**, RMSE 0,45252 pIC50 | Tablo 7 dış MSE'yi 0,42 veriyor. Tablo 6'daki 7 çiftten doğrudan o değer çıkmıyor. Eğitimde 21 çiftten MSE 0,10011 elde edildi ve bu, bildirilen 0,1 ile uyumlu. |

PIM-1 için test Pearson r² değeri 0,63131. Klasik 1−SSE/SST ise 0,46526. Makaledeki 0,63 Pearson r² ile uyumlu. MSE uyuşmazlığının nedeni kaynak hesap dosyaları olmadan belli değil. Ek 4S'deki tanımlayıcılar ve basılı Denklem 2 kullanıldığında en yüksek test tahmin farkı 0,01816 pIC50 oldu. Denklem katsayıları basılı hassasiyette olduğundan bu gözlem bir hesaplama hatası kararı değildir. MSE kontrolü doğrudan yayımlanmış ölçüm–tahmin çiftlerine dayanır. PIM-1 için molekül yapıları 28 ChEMBL kimliği üzerinden alındı.

**Ürün açısından önemli sınır.** Ana model API'si üç dosyanın yalnızca ESOL olanını kabul etti. Diğer iki dosya, literatürde basılan tanımlayıcı değerleriyle çalışmak için bizim hazırladığımız JSON'lar. Bu, iki makalenin hiçbir yolla desteklenemeyeceği anlamına gelmez. Denenen kurulumda tablodan denetime sorunsuz geçiş sağlanamadığını gösterir. Kontrol puanlarında iki denklem için de paket içindeki tablo denetim işlevi kullanıldı. Bu işlev model dosyasını kimliklendirmek için okuyor, tahminleri yeniden üretmiyor.

## %90 tahmin aralıkları

| Model | Kalibrasyon / değerlendirme | ProQSAR kapsama · tam genişlik | puqsar kapsama · tam genişlik |
|---|---:|---|---|
| ESOL | 28 / 28 | 26/28 (%92,9) · 3,288 logS | 25/28 (%89,3) · 2,893 logS |
| PI3Kγ | 49 / 45 | 35/45 (%77,8) · 1,960 pIC50 | 35/45 (%77,8) · 1,953 pIC50 |
| PIM-1 | 7 toplam test kaydı | Yetersiz ayrı kalibrasyon ve değerlendirme verisi | Aynı nedenle hesaplanmadı |

Her iki araca da sabit denklemin aynı nokta tahminleri verildi. ESOL'da dış tabloyu sonradan ikiye böldük. PI3Kγ'da test tablosunu kalibrasyon için yeniden kullandık. Bu küme eğitimle bir yapı, dış kümeyle iki yapı paylaşıyor. Dolayısıyla dış bağımsızlık veya ileriye dönük kapsama garantisi çıkarılamaz. ProQSAR'ın ConformalPredictor bileşeni ve puqsar'ın CP_homo işlevi aralıkları üretti. DoQSh, sunulan sınırlar ve ölçümlerden kapsanan örnek sayılarını doğruladı. Daha geniş bir aralık daha fazla örneği kapsayabildiğinden yalnızca kapsama yüzdesine göre sıralama yapılmadı.

## Geliştirme sırası

1. **Küme içi ve kümeler arası tekrarları tek raporda ayır.** İlk kayıt, eşleşen kayıt, küme, iki ölçüm ve fark görülsün. Varsayılan olarak hiçbir kaydı silme.
2. **Yayımlanmış tahmin tablosunu bağımsız bir giriş türü yap.** İkinci giriş türü adlandırılmış tanımlayıcılar ve katsayılar olsun. “Tablo yeniden puanlandı”, “denklemden çıktı üretildi” ve “SMILES'tan tanımlayıcı yeniden üretildi” ifadelerini kanıt düzeyine göre ayır.
3. **Beyan edilen metriği rapora al.** Ölçüt adı, formül, küme, kayıt sayısı ve yayımlanma hassasiyeti tutulursa RMSE–MSE ve Pearson r²–R² farkları görünür olur.
4. Bu düzeltmelerden sonra aynı kontrol kopyalarını regresyon testleri olarak sakla. Başarı iddiasını daha önce görülmemiş modeller ve aracı geliştirmeyen araştırmacıların kurulumu ile ayrıca sına.

## Kanıt dosyaları

[Görev bazında puanlar](sonuclar/vaka-puanlari.csv) · [Araç kararları](sonuclar/arac-kararlari.json) · [Beklenen cevaplar](sonuclar/beklenen.json) · [Sayısal özet ve girdi özetleri](sonuclar/ozet.json) · [PIM-1 satırları](sonuclar/pim1-denklem.csv) · [Ek kontrol](sonuclar/ek-kontrol.json)

**Kaynaklar.** PI3Kγ verisi Sadeghi ve arkadaşlarının [Scientific Reports makalesinden](https://doi.org/10.1038/s41598-022-09843-0), PIM-1 sayıları ve tanımlayıcıları [özgün makalenin](https://doi.org/10.1177/11779322251410083) Tablo 5–7 ve ek Tablo 4S'sinden alınmıştır. PIM-1 yayını [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) altında paylaşılmıştır. Bu denetim ticari yeniden dağıtım izni vermez. Yapılar [ChEMBL](https://www.ebi.ac.uk/chembl/) üzerinden kimlikle eşleştirilmiştir. ESOL, [Walters'ın sabit depo sürümündeki](https://github.com/PatWalters/solubility/tree/d1536c58afe5e0e7ac4c96e2ffef496d5b98664b) uyarlama ve [DLS-100](https://doi.org/10.17630/3a3a5abc-8458-4924-8e6c-b804347605e8) alt kümesidir. [ProQSAR dağıtımı](https://pypi.org/project/proqsar/0.0.9/) ve [puqsar'ın sabit kaynak sürümü](https://github.com/Merck/puqsar/tree/6998b6d44a2908c0aa3c26de9d9e731d8e5d1ee2) kullanılmıştır.
