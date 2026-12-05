# Deneyi yeniden çalıştırma

Arşivi açın. Klasör yapısını koruyun. Bir üst dizindeki DoQSh wheel dosyası betik tarafından doğrudan yüklenir. Aşağıdaki PowerShell komutlarını bu dosyanın bulunduğu klasörde, ayrı bir Python 3.11 ortamında çalıştırın.

```powershell
python -m pip install -r requirements-lock.txt
python puqsar_kaynagi.py
$env:PYTHONPATH = (Resolve-Path vendor).Path
$env:MPLBACKEND = 'Agg'
python karsilastir.py
python ek_kontrol.py
```

Arşivde hazır girdiler, vaka kopyaları, betikler, beklenen kararlar ve çıktılar bulunur. Yukarıdaki son iki komut sonuç dosyalarını yeniden yazar. Özgün girdiler değiştirilmez. PIM-1 girdisini kaynak yayın ve ChEMBL'den yeniden oluşturmak isterseniz ayrı bir kopyada `python hazirla.py` komutunu çalıştırın. Çevrimiçi veri tabanının güncellenmesi yapı gösterimlerini değiştirebilir. İlk denetimde kullanılan CSV'nin SHA-256 değeri sayısal özette kayıtlıdır.
