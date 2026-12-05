# DoQSh 0.3.0a5 · Ölçüm denetiminin tekrarı

Bu pakette önceden eğitilmiş FreeSolv modeli, deneysel değerlerin alındığı [sabit kaynak dosyası](https://github.com/MobleyLab/FreeSolv/blob/6c7d19b4b565537365ffd22006aa2cd4643200c6/database.txt), DoQSh kurulum paketi, dört senaryonun girdileri ve raporları bulunur. Deneyi yeniden çalıştırmak için arşivi açıp aşağıdaki komutları kullanın.

```
python -m pip install ./doqsh-0.3.0a5-py3-none-any.whl
python benchmark_measurements.py inputs yeni-sonuclar
```

Tek bir denetim için:

```
doqsh audit cases/wrong_label/submitted.csv --model inputs/model.json --metadata inputs/card.json --reference cases/wrong_label/reference.csv --target-unit kcal/mol --output yeni-rapor
```

Her raporda measurements.csv kaynak ve girdi satırlarını, beklenen değeri, gözlenen değeri, farkı ve varsa alternatif birim ipucunu içerir. summary.json dört senaryonun sayılarını içerir ve cases klasöründedir. Birim denetimi ısıl kalori tanımıyla 1 kcal = 4,184 kJ dönüşümünü kullanır. Kimlik çakıştığında seçim yapmaz. Denetim farklı birimlerdeki skorları otomatik düzeltmez. Kaynak kökeni, deney koşulları ve model çıktısının birimi ayrıca kontrol edilmelidir. Deney kontrollüdür ve kör değildir.
