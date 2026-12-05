from pathlib import Path
import json
p=Path(__file__).resolve().parent
s=json.loads((p/'sonuclar.json').read_text())
def tr(x,k=3):
    return f'{x:.{k}f}'.replace('.',',')
def pt(key):
    a=s['point'][key]
    return ' | '.join(tr(v,5) for v in [a['proqsar_equation']['root_mean_squared_error'],a['doqsh_equation']['rmsep'],a['proqsar_equation']['r2'],a['proqsar_published_predictions']['root_mean_squared_error']])
def coverage(k):
    v=s['uq'][k];return ' | '.join(f"{n['covered']}/{n['n']} (%{tr(100*n['coverage'],1)}) | {tr(n['mean_width'])}" for n in [v['pro'],v['pu']])
def ext(label):
    val=s['structure'][label]['removed_external']
    return ', '.join(map(str,val)) if val else 'yok'
def pairs():
    return ', '.join(f"{r['external_id']} ↔ {r['prior_id']} ({'eğitim' if r['prior_split']=='train' else 'test'})" for r in s['matches'])
text=f"""# PI3Kγ için ProQSAR, puqsar ve DoQSh karşılaştırması

Sadeghi ve arkadaşlarının [Denklem 4 modeli](https://pmc.ncbi.nlm.nih.gov/articles/PMC9005662/) değişmeden tutuldu. On tanımlayıcı doğrudan ek tablolardan alındı. Araçların Python bileşenlerini aynı girdilerle çalıştırdık. Sonuçlar tek komutlu kullanıcı deneyimini, diğer modelleri veya paketlerin bütün işlevlerini karşılaştırmıyor.

## Yayımlanmış tahminler ve hata

| Küme | ProQSAR RMSE | DoQSh RMSE | ProQSAR R² (1−SSE/SST) | Yazarların yuvarlanmış tahminlerinden ProQSAR RMSE |
|---|---:|---:|---:|---:|
| 49 test bileşiği | {pt('test')} |
| 45 dış bileşik | {pt('external')} |

ProQSAR’ın ModelValidation.external_validation_report çağrısına makaledeki sabit denklem bir scikit-learn model nesnesi olarak verildi. Arayüzün fit çağrısı yalnızca yayımlanmış katsayıları yüklüyor. Yayımlanmış yuvarlak tahminler ayrıca ProQSAR’ın kendi değerlendirme işleviyle hesaplandı. DoQSh'ın regresyon işlevi aynı denklemin RMSEP, R² ve MAE değerlerini ayrı hesapladı. Denklem 290 satırın tamamında basılı tahmine 0,005 pIC50 içinde uydu. Makaledeki test RMSEP değeri 0,451. Bu sayı ile hesaplanmış değer arasındaki karşılaştırmayı deney betiği yaptı. Bu bulgu DoQSh’a özgü değildir.

## Moleküllerin kümeler arasında tekrarı

ProQSAR'ın DuplicateHandler bileşenini verinin kopyalarında, ilk kaydı koruyarak çalıştırdık. Kimlik ve aktiviteyi eşleştirme anahtarından çıkardık. Eğitim ve test satırları önce sıralandı. Özgün veride kayıt silinmedi.

| ProQSAR'a verilen karşılaştırma anahtarı | Önceki kümelerdeki kayıtlarla veya dış kümedeki önceki satırlarla tekrar olarak elenen dış kimlikler |
|---|---|
| Modelin on sayısal tanımlayıcısı | {ext('ten_descriptors')} |
| ProQSAR standardizer ile kanonik SMILES, tautomer dönüşümü kapalı | {ext('canonical_structure')} |
| Standardizer varsayılanları, tautomer dönüşümü açık | {ext('default_standardization')} |

Kanonik yapılar üzerinde önceki kümelere bağlanan çiftler {pairs()}. DoQSh'ın önceki denetiminde görülen üç dış kimlik aynıydı. Dördüncü dış kimlik 289, dış kümenin kendi içindeki 272 ile eşleşti. Test 146 eğitimdeki 145 ile, eğitimdeki 126 ise yine eğitimdeki 161 ile eşleşti. Kümeler arasındaki ilişkiyi kendi betiğimiz kurdu. Eşit yapılar, özellikle 3B tanımlayıcılar farklı olduğunda, eşit sayısal satırlar olmayabilir. puqsar’ın bu deneyde kullanılan CP_homo çağrısı yalnızca ölçüm ve tahmin alır. Yapı denetimi bu çağrıyla sınanmadı.

## %90 tahmin aralığı

49 özgün test kaydının ölçümleri bu ikinci görevde kalibrasyon için kullanıldı. 196 eğitim kaydı modelin özgün eğitim kümesi olarak kaldı. 45 dış kaydın ölçümleri aralıkları kurarken verilmedi. İkinci satırdaki 42 kayıt, üç önceki yapı eşleşmesi değerlendirmeden çıkarılarak oluşturuldu. Kalibrasyon tekrarlanmadı. Hiçbir ayar bu iki sonuca göre seçilmedi.

| Değerlendirme | ProQSAR kapsama | Ortalama tam genişlik (pIC50) | puqsar kapsama | Ortalama tam genişlik (pIC50) |
|---|---:|---:|---:|---:|
| 45 dış kayıt | {coverage('all45')} |
| Önceki kümelerle eşleşmeyen 42 kayıt | {coverage('unique42')} |
| Ek duyarlılık kontrolü, 48 kalibrasyon ve 41 dış yapı | {coverage('cal48_ext41')} |

Son satır sonradan eklenen bir duyarlılık kontrolüdür. Eğitimle eşleşen 146 kalibrasyon kümesinden çıkarıldı. Her iki araç da kalan 48 kalibrasyon kaydıyla tekrar çalıştırıldı. Dış kümede eski kümelerle eşleşmeyen her yapı için ilk bileşik numarası tutuldu. Böylece 272 kaldı ve 289 çıkarıldı. İlk iki satırda bu ek işlemler yapılmadı.

ProQSAR 0.0.9 ConformalPredictor, MAPIE 0.9.2 ile önceden belirlenmiş model üzerinde çalıştı (cv=prefit, method=base, alpha=0.1). ProQSAR aralık uçlarını üç ondalığa yuvarlayarak döndürüyor. Merck puqsar CP_homo için alpha=0.9 verildi. Bu işlev kalibrasyon mutlak hatalarının 0,9 kantilini yarı genişlik olarak kullanıyor. Tabloda her iki araç için üst uç eksi alt uç raporlandı. DoQSh’ın intervals işlevi, iki aracın ürettiği aralıkların kapsadığı ölçüm sayısını bağımsız olarak doğruladı. Bu deneyde DoQSh kendi aralıklarını üretmedi.

Dış değerlendirme küçük, retrospektif ve farklı yayınlardan geliyor. Moleküller ilişkili kimyasal serilere ait olabilir. Sonuç tek başına %90 kapsama garantisini, sistematik kalibrasyon kusurunu veya araçlar arasında genel üstünlüğü kanıtlamaz. puqsar’ın ACE yöntemi bir başlangıç belirsizlik tahmini gerektirdiği için sınanmadı. Kaynak denklem yalnızca nokta tahmini üretiyor. Kimyasal yapıları kullanarak yeni bir model eğitilmedi.

## Yeniden çalıştırma ve kaynaklar

Paket arşivini açıp bu betiklerin bulunduğu dizinde, ayrı bir Python 3.11 ortamında aşağıdaki PowerShell komutlarını çalıştırın. DoQSh wheel dosyası ve girdiler arşivdeki bağıl konumlarında kalmalı.

```powershell
python -m pip install -r requirements-lock.txt
python puqsar_kaynagi.py
$env:PYTHONPATH = (Resolve-Path vendor).Path
python karsilastir.py
python raporla.py
```

- [ProQSAR 0.0.9 dağıtımı](https://pypi.org/project/proqsar/0.0.9/) ve [ProQSAR makalesi](https://doi.org/10.1186/s13321-026-01175-9)
- [Merck puqsar, çalıştırılan kod sürümü](https://github.com/Merck/puqsar/blob/{s['puqsar_commit']}/puqsar/calibrators/ICP.py)
- [Sadeghi ve arkadaşlarının makalesi ve kaynak tabloları](https://doi.org/10.1038/s41598-022-09843-0). Deney CSV'si bu [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) çalışmasının tablolarından türetildi.
- [Ölçümler ve sürümler](sonuclar.json) · [Molekül bazında aralıklar](dis-kume-araliklari.csv)
"""
(p/'rapor.md').write_text(text,encoding='utf8')
