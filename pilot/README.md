# QSAR pilotu

Pilot, aynı rastgele orman modelini rastgele satır, Bemis–Murcko iskeleti ve kaynak grubu bölmelerinde değerlendirir. Altı konumsal argüman korunmuştur. CSV başlıkları büyük/küçük harfe duyarlıdır. Kaynak sütunu yoksa dördüncü argümanda `-` kullanın.

```powershell
python split_gap.py veri.csv smiles y kaynak pilot out/yeni_sonuc.csv
# Run from the repository root:
python -m pytest tests/pilot -v
```

Python ortamında NumPy, pandas, RDKit, SciPy ve scikit-learn gerekir. Mevcut sonuçları korumak için yeni bir çıktı adı seçin.

## Sonuçları okuma

- Her yöntem bir satır üretir. Beş kat oluşturulamıyorsa `status=skipped` ve `reason` nedeni gösterir. Eksik metrik sıfır anlamına gelmez.
- `n`, o yöntem için uygun kayıt sayısıdır. Boş veya yalnızca boşluk içeren kaynaklar yalnızca kaynak bölmesinden çıkarılır. Diğer metinsel kimlikler (örneğin NA ve 001) korunur. Kaynağı bilinmeyen kayıtlar varsa yöntemler farklı kayıt kümelerini değerlendirebilir.
- `n_input` ham satır sayısıdır. Önce sayısal ve sonlu olmayan hedefler, sonra kalan satırlardaki geçersiz veya boş SMILES değerleri sayılıp çıkarılır. `n_missing_group` bu iki adımdan sonraki eksik kaynak sayısıdır.
- Her tekrarda metrikler tüm katların test tahminleri birleştirilerek hesaplanır. Rastgele bölmede üç tekrarın ortalaması alınır. İskelet ve kaynak bölmelerinde tek koşu vardır. Sabit hedefte R² ve Spearman ρ tanımsızdır. Sabit tahminlerde de ρ tanımsızdır.
- `seen_test_fraction`, aynı katın eğitim kümesinde de bulunan test satırlarının oranıdır. `max_shared_molecules`, herhangi bir tek katta eğitim ve test arasındaki en yüksek ortak benzersiz molekül sayısıdır. Kimlik karşılaştırması kanonik izomerik SMILES kullanır. Tuzlar ve tautomerler ayrıca standartlaştırılmaz. Bu göstergeler tekrarları ölçer, veriyi değiştirmez.
- Model 200 ağaç ve yarıçapı 2 olan 2048 boyutlu Morgan sayım parmak izleri kullanır. `r2_base` her test kaydı için ilgili eğitim katının hedef ortalamasını kullanan referansın R² değeridir.

Klasördeki eski sonuçlar önceki çıktı biçimindedir. Yeni denetim sütunlarını oluşturmak için ham girdiyle yeniden çalıştırmak gerekir.
