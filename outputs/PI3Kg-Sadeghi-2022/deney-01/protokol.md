# PI3Kγ doğrusal model deneyi

Bu protokol karşılaştırma sonuçları hesaplanmadan önce yazıldı. Kaynak Sadeghi ve arkadaşlarının [2022 makalesidir](https://doi.org/10.1038/s41598-022-09843-0).

**Birincil sınama.** Denklem 4'ün sabiti ve 10 katsayısı sabit kalacak. Ek Tablo S4'teki değerlerden hesaplanan tahmin, Tablo 6'da kalın yazıyla işaretlenen 49 test bileşiğinin yayımlanmış MLR tahminiyle karşılaştırılacak. Eğitim veya katsayı ayarı yapılmayacak. 196 eğitim ve 45 dış doğrulama kaydı ayrı, ikincil sonuçlar olarak incelenecek. Dış kümede S9 ve Tablo 9 kullanılacak.

**Yuvarlama kuralı.** Çıktı iki ondalıkla verilmiştir. Önce mutlak farkı en çok 0,005 pIC50 olan satırlar sayılacak. İkinci sınamada, katsayıların, sabitin ve tanımlayıcıların en yakın 0,001'e yuvarlandığı ve sondaki sıfırların gösterilmeyebildiği varsayılacak. Her satır için en geniş fark 0,005 + 0,0005 + Σ(0,0005 |xⱼ| + 0,0005 |bⱼ| + 0,0005²) alınacak. Bu sınırın aşılması, farkın bu yuvarlama varsayımıyla açıklanamadığını gösterir. Sınırın içinde kalmak gerçek yuvarlama hatasının büyüklüğünü veya nedenini kanıtlamaz. Hiçbir satır sessizce çıkarılmayacak. Birincil sonuç, her iki sınırdaki sayılar ve tekil farklardır.

**Gözlemlere göre başarı.** RMSEP = √(Σ(y−p)²/n), R² = 1−Σ(y−p)²/Σ(y−ȳ)². Yayımlanmış tahminler ve Denklem 4 tahminleri ayrı değerlendirilecek. Pearson korelasyonunun karesi ayrıca etiketlenecek. Makaleye karşı test referansları sırasıyla 0,451 ve 0,662. Bir tahminin tabloyla uyuşması, deneysel değere yakın olmasından ayrı değerlendirilecek.

**Bağımsızlık.** Dış küme eğitim ve testle ayrı karşılaştırılacak. Verilen SMILES, RDKit ile okunacak. Stereokimyayı koruyan kanonik yapı, stereokimya çıkarılmış yapı, boş olmayan Bemis–Murcko iskeleti ve en yakın Morgan parmak izi komşusu (yarıçap 2, 2048 bit, Tanimoto, kiralite kapalı) raporlanacak. 0,85 sınırı yalnızca yüksek benzerlikleri özetlemek içindir. Okunamayan yapılar belirsiz bırakılacak. Özgün SMILES, tuz ve tautomerler olduğu gibi korunacak. Ayrıca moleküllerin makalede belirtilen kaynak yayınları karşılaştırılacak. Bu işlemler bağımsız laboratuvar veya prospektif deney kanıtı sağlamaz.
