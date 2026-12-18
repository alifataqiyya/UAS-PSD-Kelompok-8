# UAS-PSD-Kelompok-8
# Analisis Pola Periodik Curah Hujan di Kota Surabaya Menggunakan Metode Fast Fourier Transform (FFT)

Proyek akhir mata kuliah **Pengolahan Sinyal dan Digital (PSD)** Program Studi Sains Data, Universitas Negeri Surabaya (2026)[cite: 1]. Proyek ini menganalisis pola periodik curah hujan harian di titik acuan Kota Surabaya selama periode 10 tahun (2015–2024) menggunakan metode **Fast Fourier Transform (FFT)**[cite: 2, 11].

## 👥 Tim Penyusun
* **Permata Witjaksana Putri** (23031554089)[cite: 1]
* **Daanisy Pasha Salsabila** (25031554062)[cite: 1]
* **Alifa Taqiyya Ramadhani** (25031554116)[cite: 1]

**Dosen Pengampu:** Dr. Atik Wintarti, M.Kom. dan Yuni Rosita Dewi, M.Si.[cite: 1]

---

## 📌 Latar Belakang & Tujuan
Curah hujan harian di Surabaya mengalami fluktuasi yang dinamis dari waktu ke waktu[cite: 2]. Jika diamati selama 10 tahun sekaligus, lonjakan hujan dan hari kering bercampur sehingga menyulitkan pembacaan pola pengulangan secara visual[cite: 2]. Dengan memperlakukan data curah hujan harian sebagai sinyal waktu diskrit ($\Delta t = 1$ hari), FFT digunakan untuk mengubah sinyal ke domain frekuensi dan mengidentifikasi periode dominan[cite: 2].

**Tujuan Proyek:**
1. Mengidentifikasi dan mengurutkan periode pengulangan yang paling menonjol pada rentang 30–730 hari menggunakan FFT[cite: 3, 8].
2. Menguji konsistensi puncak tahunan (~365,25 hari) dan setengah tahunan (~182,625 hari) dengan pembobotan **jendela Hann** (*Hann window*) serta pembagian dua segmen lima tahunan (2015–2019 dan 2020–2024)[cite: 3, 8].
3. Menyusun profil curah hujan bulanan untuk menafsirkan bulan-bulan yang cenderung basah dan kering[cite: 3].

---

## 📊 Dataset
Data curah hujan harian diunduh dari **NASA POWER Data Access Viewer (DAV)**[cite: 4, 19].

* **Parameter:** `PRECTOTCORR` (estimasi total curah hujan harian dari produk reanalisis MERRA-2, satuan `mm/day`)[cite: 4]
* **Resolusi Spasial:** Grid asli $\approx 0,5^\circ \times 0,625^\circ$ ($\approx 50–65$ km)[cite: 4]
* **Lokasi Titik Acuan:** Kota Surabaya ($7,2500^\circ$ LS, $112,7500^\circ$ BT)[cite: 4]
* **Rentang Waktu:** 1 Januari 2015 – 31 Desember 2024 (3.653 hari, termasuk 3 tahun kabisat: 2016, 2020, dan 2024)[cite: 4, 11]
* **Kolom Data:** `YEAR`, `DOY` (*Day of Year*), dan `PRECTOTCORR`[cite: 4]

**Hasil Validasi Data:**
* Data lengkap (3.653 baris × 3 kolom), tanpa nilai hilang (`NaN`) maupun duplikasi tanggal[cite: 11, 12].
* Rata-rata curah hujan harian: **5,843 mm/hari**[cite: 12].
* Curah hujan harian maksimum: **308,38 mm** (4 Desember 2023)[cite: 12].

---

## ⚙️ Metodologi & Alur Program
Implementasi dilakukan pada notebook Python (`code fix PSD.ipynb`) menggunakan pustaka `pandas`, `NumPy`, `Matplotlib`, dan `SciPy`.

1. **Pemuatan & Validasi Data:** Memeriksa metadata CSV, membentuk tanggal dari `YEAR` dan `DOY`, serta memastikan tidak ada data hilang atau duplikat[cite: 4, 11].
2. **Pemusatan Data (*Mean Removal*):** Mengurangi rata-rata deret dari setiap nilai harian ($x[n] = r[n] - \bar{r}$)[cite: 5].
3. **Perhitungan FFT & Periodogram Satu Sisi:** Menggunakan `numpy.fft.rfft` dan `numpy.fft.rfftfreq` untuk menghitung koefisien FFT, kepadatan daya spektral satu sisi, serta mengonversi frekuensi ke periode ($T_k = 1/f_k$)[cite: 5, 7].
4. **Pengujian Unit (*Unit Testing*):** Program diverifikasi melalui pengujian tanggal kabisat, penanganan data hilang, sinyal sintetis dua periode (365 & 183 hari), deret konstan, invers FFT (`irfft`), dan validasi silang dengan `scipy.signal.periodogram`[cite: 11, 19, 20].
5. **Uji Konsistensi:** Membandingkan letak puncak pada deret utama dengan spektrum berjendela **Hann** (`np.hanning`) serta dua segmen lima tahunan (2015–2019 dan 2020–2024)[cite: 6, 8, 11].

---

## 📈 Ringkasan Hasil Analisis

### 1. Lima Puncak Spektral Teratas (Rentang 30–730 Hari)
| Peringkat | Periode (Hari) | Keterangan / Interpretasi |
| :---: | :---: | :--- |
| **1 (Utama)** | **365,3 hari** ($\approx 12,0$ bulan) | Siklus tahunan dominan ($f = 0,002737$ siklus/hari; daya $= 66.633,2\text{ mm}^2/(\text{siklus/hari})$) |
| **2** | **182,7 hari** | Harmonik setengah tahunan (rasio daya tahunan/setengah tahunan $= 20,65$) |
| **3** | **57,1 hari** | Puncak spektral sekunder |
| **4** | **47,4 hari** | Puncak spektral sekunder |
| **5** | **456,6 hari** | Puncak spektral sekunder[cite: 14] |

### 2. Konsistensi Puncak
* **Puncak Tahunan:** Stabil di kisaran **365,2–365,3 hari** pada analisis utama, jendela Hann, serta segmen 2015–2019 dan 2020–2024[cite: 15, 16].
* **Puncak Setengah Tahunan:** Stabil di kisaran **182,6–182,7 hari** pada seluruh skema pengujian[cite: 15, 16].

### 3. Profil Curah Hujan Bulanan (2015–2024)
* **Periode Hujan Tinggi:** Berlangsung dalam satu rentang panjang **Desember–April**[cite: 13, 16].
* **3 Bulan Terbasah:** Februari, Desember, dan Januari (rata-rata tertinggi **13,81 mm/hari**)[cite: 13, 16, 17].
* **3 Bulan Terkering:** Agustus, September, dan Juli (rata-rata terendah **0,54 mm/hari**)[cite: 13, 17].
* Komponen harmonik tahunan menjelaskan **92%** variansi profil bulanan, sedangkan komponen setengah tahunan menjelaskan **4%** variansi[cite: 13, 17].

---

## 💻 Cuplikan Kode Inti FFT
```python
import numpy as np

def spektrum(hujan, hann=False):
    r = np.asarray(hujan, dtype=float)
    n = r.size
    delta_t = 1.0
    bobot = np.hanning(n) if hann else np.ones(n)
    x = (r - np.average(r, weights=bobot)) * bobot
    X = np.fft.rfft(x)
    frekuensi = np.fft.rfftfreq(n, d=delta_t)
    daya = (np.abs(X) ** 2) * delta_t / np.sum(bobot ** 2)
    batas = -1 if n % 2 == 0 else None
    daya[1:batas] *= 2
    return frekuensi, daya

# Pencarian 5 puncak teratas pada rentang periode 30-730 hari
f, daya = spektrum(deret_harian)
puncak = np.flatnonzero((daya[1:-1] > daya[:-2]) & (daya[1:-1] > daya[2:])) + 1
periode = 1 / f[puncak]
puncak = puncak[(periode >= 30) & (periode <= 730)]
urutan = sorted(puncak, key=lambda k: (-daya[k], k))[:5]
hasil = [(k, f[k], 1 / f[k], daya[k]) for k in urutan]
