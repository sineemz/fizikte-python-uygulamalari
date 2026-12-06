# Radyoaktif Bozunma: İyot-135 ve Ksenon-135

İyot-135 ve bozunma sonucu ortaya çıkan ksenon-135 izotoplarının radyoaktif bozunumunun, 4. mertebe Runge-Kutta (RK4) ve Euler yöntemleriyle Python'da sayısal olarak çözülmesidir. Sonuçlar analitik çözümle karşılaştırılmıştır.

**Hazırlayan:** Sinem ÖZ

## Problem

**1. problem:** Sadece iyot-135 (t = 0 … 1 saat)

$$\frac{dN_i}{dt} = -\lambda_i N_i, \qquad N_i(0) = 100$$

**2. problem:** İyot-135 ve ksenon-135 (t = 0 … 50 saat)

$$\frac{dN_i}{dt} = -\lambda_i N_i$$

$$\frac{dN_x}{dt} = \lambda_i N_i - \lambda_x N_x, \qquad N_i(0) = 100,\; N_x(0) = 0$$

Ksenon-135, iyot-135'in bozunmasıyla oluşur ve kendisi de radyoaktiftir.

| Parametre | Değer |
|---|---|
| İyot-135 bozunma sabiti, λᵢ | 0.1044 saat⁻¹ |
| Ksenon-135 bozunma sabiti, λₓ | 0.0758 saat⁻¹ |
| Adım büyüklüğü, h | 0.05 saat |

## Yöntem

**Euler yöntemi** (1. mertebe):

$$y_{i+1} = y_i + h\, f(t_i, y_i)$$

**Runge-Kutta 4 (RK4):**

$$k_1 = f(t_i, y_i), \quad k_2 = f\!\left(t_i + \tfrac{h}{2},\, y_i + \tfrac{h}{2}k_1\right)$$

$$k_3 = f\!\left(t_i + \tfrac{h}{2},\, y_i + \tfrac{h}{2}k_2\right), \quad k_4 = f(t_i + h,\, y_i + h k_3)$$

$$y_{i+1} = y_i + \frac{h}{6}\left(k_1 + 2k_2 + 2k_3 + k_4\right)$$

**Analitik çözüm** (doğrulama için):

$$N_i(t) = N_i(0)\, e^{-\lambda_i t}$$

$$N_x(t) = \frac{\lambda_i N_i(0)}{\lambda_x - \lambda_i}\left(e^{-\lambda_i t} - e^{-\lambda_x t}\right)$$

## Dosyalar

| Dosya | Açıklama |
|---|---|
| `radyoaktif_bozunma.py` | Ana kod (iki problem + Euler/RK4 karşılaştırması) |
| `grafik_iyot.png` | 1. problem: iyot-135 bozunumu |
| `grafik_iyot_ksenon.png` | 2. problem: iyot-135 ve ksenon-135 |
| `grafik_euler_rk4_hata.png` | Euler ve RK4 hata karşılaştırması |

## Çalıştırma

Gerekli kütüphaneler:

```
pip install numpy matplotlib
```

Kodu çalıştır:

```
python radyoaktif_bozunma.py
```

Kod, sonuç tablolarını ekrana yazdırır, grafikleri PNG olarak kaydeder ve grafik pencerelerini açar.

## Sonuçlar

### 1. problem: İyot-135 (RK4)

t = 1 saat sonra iyot-135 atom sayısı: **N_i ≈ 90.0865**

![İyot-135 bozunumu](grafik_iyot.png)

### 2. problem: İyot-135 ve ksenon-135 (RK4)

| t (saat) | N_i | N_x |
|---|---|---|
| 10 | 35.2044 | 5.6579 |
| 20 | 12.3935 | 1.9949 |
| 30 | 4.3630 | 0.7023 |
| 40 | 1.5360 | 0.2472 |
| 50 | 0.5407 | 0.0870 |

![İyot-135 ve ksenon-135 bozunumu](grafik_iyot_ksenon.png)

### Euler ve RK4 karşılaştırması (h = 0.05 saat)

1. problemde t = 1 saatte analitik çözüme göre mutlak hata:

| Yöntem | N_i | Mutlak hata |
|---|---|---|
| Euler | 90.0619 | 2.46 × 10⁻² |
| RK4 | 90.0865 | 5.85 × 10⁻¹¹ |

![Euler ve RK4 hata karşılaştırması](grafik_euler_rk4_hata.png)

## Yorum

- Aynı adım büyüklüğünde (h = 0.05 saat) RK4'ün hatası Euler'inkinden yaklaşık 8–9 basamak küçüktür. Bunun nedeni RK4'ün daha yüksek mertebeli bir yöntem olmasıdır.
- RK4 sonuçları analitik çözümle altı ondalık basamağa kadar uyuşmaktadır.
- Ksenon-135, iyot-135'in bozunmasıyla oluştuğundan dolayı miktarı iyotun miktarına bağlıdır. Verilen bozunma sabitlerinden kaynaklı (λₓ > λᵢ) ksenon küçük değerlerde kalır ve iyotla birlikte azalır.

## Kullanılan araçlar

Python, NumPy, Matplotlib

