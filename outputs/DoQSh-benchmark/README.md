# DoQSh · İki modelin denetimi

Aşağıdaki komutları bu klasörde çalıştırın. Çıktı klasörü yeni olmalıdır.

```
python -m pip install ./doqsh-0.3.0a3-py3-none-any.whl
python compare_models.py source tekrar
```

Her modelin clean klasöründe gerçek girdilerle alınan rapor bulunur. control klasöründeki değiştirilmiş veriler yalnızca hata yakalama sınaması içindir. Özet sonuçlar, sabit kaynak sürümü, dosya SHA-256 değerleri ve kullanılan kütüphane sürümleri summary.json içindedir.

Veri ve yayımlanmış katsayı kaynağı [Walters deposu](https://github.com/PatWalters/solubility/tree/d1536c58afe5e0e7ac4c96e2ffef496d5b98664b). Deneysel dış küme [DLS-100](https://doi.org/10.17630/3a3a5abc-8458-4924-8e6c-b804347605e8) alt kümesidir. Model karşılaştırma aralığı 56 eşleşmiş molekülden yeniden örnekleme ile hesaplanmıştır. Aynı kimyasal serideki moleküller arasındaki bağımlılık ve laboratuvarlar arası farklar bu aralığa dahil değildir.
