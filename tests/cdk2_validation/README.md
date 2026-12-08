# CDK2 modelleriyle bağımsız kod doğrulaması

**Bu üç vakada DoQSh için yorumumuz 8/10.** Bu öznel not denetim aracına verilmiştir. Bir model başarı skoru, doğruluk yüzdesi veya OECD onayı anlamına gelmez.

2.012 farklı molekülün CDK2 pIC50 ölçümleriyle üç regresyon modeli kuruldu. Altı RDKit tanımlayıcısı kullanıldı. DoQSh 0.3.0a9 çıktıları aynı kayıtlar üzerinde bağımsız olarak yazılmış kodla karşılaştırıldı. İki yol da aynı RDKit sürümünü kullandı. Ortak veri ve yazılım kaynaklı hatalar bu tasarımla elenemez.

| Vaka | Eğitim / test | Test R² (Q²F2) | Ne öğrendik? |
|---|---:|---:|---|
| A · Ridge, iskelet bölmesi | 1.608 / 404 | −0,127 | Tam yapı ve iskelet örtüşmesi bulunmadı. Buna rağmen model bu test kümesinde zayıftı. |
| B · RBF-SVR, rastgele bölme | 1.609 / 403 | 0,201 | Tam yapı örtüşmesi sıfır. Bağımsız hesapta 28 test kaydı bağlantı düzeyinde, 277 kayıt iskelet düzeyinde eğitimle eşleşti. Bunlar farklı ölçütlerdir. |
| C · RBF-SVR, bilerek sızıntılı | 1.634 / 403 | 0,206 | DoQSh eğitim kümesine kopyalanan 25 test kaydını doğru kimlikleriyle buldu. Eğitim günlüğü 403 test kaydının ölçekleyicinin eğitimine girdiğini gösterdi. |

C vakasında temiz eğitimle test R² değeri 0,201 oldu. Skordaki küçük değişim sızıntıyı gizleyebilirdi. C'de eğitim tarifi saklanan modelin tahminlerini yeniden üretmediği için LOO ve Y-karıştırma atlandı. A ve B'de 19 permütasyonla elde edilen p = 0,05, bu düzenin en küçük olası değeridir. Q²LOO yalnızca araç tarafından hesaplandı.

[Ölçütlerin yan yana karşılaştırması](cases/karsilastirma.md) ve [bağımsız sonuçlar](cases/bagimsiz_ozet.json) depoda bulunur. A ve B için 12'şer, C için 10 ortak karşılaştırma belirlenen toleranslar içinde kaldı. En yakın komşu benzerliklerinde kiralite ayarları farklıdır. Arşivdeki karşılaştırma betiği model tekrarında bir tarafta tolerans dışı kayıt sayısını, diğerinde en az bir hata olup olmadığını kullanır. Üç vakada da bu değer sıfırdır. Betik çoklu tahmin hatalarının sayısını doğrulamak için kullanılmamalıdır.

### Çalıştırma

C için güncel raporda ayrıca eğitim tarifinin sonuçları bulunur. Eşleşen 25 eğitim kaydı çıkarılır ve kalan 1.609 satır kullanılır. Tarife ait kat dışı tahminler `recipe_loo_predictions.csv` dosyasındadır. Kayıtlı C modeline ait LOO değeri doğrulanmamış kalır.

Güncel araçta B vakası için tam yapı kopyası sayısı 0, stereokimya kaldırılınca eğitimle eşleşen test kaydı sayısı 28'dir. İzotop etiketleri korunur. Eşleşen eğitim satırlarının numaraları `records.csv` içinde `stereo_only_train_rows` sütununda yer alır. C vakasında rapor, Y-karıştırma, iskelet çapraz doğrulaması ve LOO'nun atlanma nedenini ölçekleyicinin fit kaydındaki 403 ayrılmış kayıtla birlikte verir. Bu kayıtlar, eğitim tahminlerindeki farkın tek nedeninin sızıntı olduğunu göstermez. Arşivlenen HTML ve JSON dosyaları ilk sürümün çıktılarıdır.

Depo kökünde, paket kurulu bir ortamda aşağıdaki komut güncel DoQSh ile üç modelin tahminlerini yeniden hesaplar ve bulunan sızıntı kayıtlarını bağımsız sonuçlarla karşılaştırır. Ayrıca arşivlenen girdilerin SHA-256 değerlerini doğrular. Tarihsel sonuçları değiştirmez.

```sh
python -m pip install .
python -m unittest discover -s tests/cdk2_validation -v
```

Bağımsız hesabı sıfırdan tekrarlamak için aşağıdaki komutları **bu klasörde**, yeni bir çıktı diziniyle çalıştırın. Tarihsel raporların sürümü DoQSh 0.3.0a9, RDKit 2025.09.6 idi. DoQSh'nin o sürüme ait wheel dosyası artık depoda tutulmuyor; ilgili sürümün kaynağından `python -m build --wheel` ile yeniden oluşturulabilir (ana README'deki 'Historical records' bölümüne bakın).

```sh
python make_test_cases.py source/cdk2_ic50.csv yeni_vakalar
python independent_validation.py yeni_vakalar
```

[A](cases/A_temiz_iskelet_ridge/rapor), [B](cases/B_temiz_rastgele_svr/rapor) ve [C](cases/C_sizinti_svr/rapor) klasörleri özgün HTML ve JSON raporlarını içerir. `compare_tool_vs_independent.py` her vaka dizininde hem bağımsız sonuç hem de `rapor/audit.json` bekler. Arşiv sonuçlarını korumak için bu betiği bir kopya üzerinde çalıştırın.

### Veri kaynağı

[Girdi tablosu](source/cdk2_ic50.csv) ChEMBL bileşik kimliklerini, SMILES dizilerini ve pIC50 değerlerini içeren yerel CDK2 derlemesidir. Kaynak ChEMBL sürümü ve özgün sorgu kaydedilmemiştir. ChEMBL verileri ve onlardan uyarlanan vaka tabloları [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/) koşullarıyla paylaşılır. [ChEMBL veri bildirimi](https://chembl.gitbook.io/chembl-interface-documentation/about) ve [deponun kaynak notları](../../docs/KAYNAKLAR.md) geçerlidir. Vaka tablolarında yapılar kanonikleştirildi, bölme etiketleri ve model tahminleri eklendi. C'de 25 kayıt kasıtlı olarak kopyalandı.
