# 3B Kağıt Beyin Maketi

A4 kağıda basıp keserek, katlayarak ve yapıştırarak yapılan, yaklaşık doğal boyutta (165 mm) bir insan beyni. Loblar, beyincik ve beyin sapı ayrı renktedir.

<p align="center"><img src="docs/images/bitmis-maket.webp" width="560" alt="Bitmiş maketin yandan görünümü: kırmızı frontal, sarı parietal, yeşil temporal, mavi oksipital lob, mor beyincik ve turuncu beyin sapı"></p>

| | |
|---|---|
| ![Frontal, parietal ve oksipital parçaların numaralı kulakçıklarla dizildiği şablon sayfası](docs/images/sablon-sayfasi.webp)<br>Basılacak şablondan bir sayfa | ![Sol hemisferin birleştirildiği altı adım](docs/images/montaj-adimlari.webp)<br>30 adımlı montaj kılavuzu |

![Yan görünümde loblar, giruslar ve yarıkların adlarını gösteren anatomi haritası](docs/images/anatomi-haritasi.webp)

## Dosyalar

| Dosya | İçerik |
|---|---|
| `cikti/Beyin_Maketi_Sablon_A4.pdf` | Basılacak şablon (5 sayfa maket + 1 sayfa isteğe bağlı ayak), A4, %100 ölçek |
| `cikti/Beyin_Maketi_Montaj_Kilavuzu.pdf` | 30 adımlı görselli montaj kılavuzu + anatomi haritası (9 sayfa) |
| `cikti/denetim_raporu.txt` | Geometri denetimi sonuçları |

## Yeniden üretmek

Komut: `src/calistir.sh` (Python 3.12 `.venv`; veri: `mne.datasets.fetch_fsaverage` → `veri/mne/`).
Açınım araması süre sınırlı ve rastgele olduğundan yeniden çalıştırınca parça düzeni değişebilir; kılavuzdaki numaralar otomatik güncellenir, ama parça adlarını anlatan metinler elle denetlenmelidir.

## Kaynak

FreeSurfer fsaverage. Eğitim amaçlıdır.
