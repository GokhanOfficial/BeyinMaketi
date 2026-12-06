# 3B Kağıt Beyin Maketi

| Dosya | İçerik |
|---|---|
| `cikti/Beyin_Maketi_Sablon_A4.pdf` | Basılacak şablon (5 sayfa maket + 1 sayfa isteğe bağlı ayak), A4, %100 ölçek |
| `cikti/Beyin_Maketi_Montaj_Kilavuzu.pdf` | 30 adımlı görselli montaj kılavuzu + anatomi haritası (9 sayfa) |
| `cikti/denetim_raporu.txt` | Geometri denetimi sonuçları |

Yeniden üretmek için: `src/calistir.sh` (Python 3.12 `.venv`; veri: `mne.datasets.fetch_fsaverage` → `veri/mne/`).
Açınım araması süre sınırlı ve rastgele olduğundan yeniden çalıştırınca parça düzeni değişebilir; kılavuzdaki numaralar otomatik güncellenir, ama parça adlarını anlatan metinler elle denetlenmelidir.

Veri kaynağı: FreeSurfer fsaverage. Eğitim amaçlıdır.
