import numpy as np
import matplotlib.pyplot as plt


# ORTAK PARAMETRELER

lam_i = 0.1044    # iyot-135 bozunma sabiti (1/saat)
lam_x = 0.753     # ksenon-135 bozunma sabiti (1/saat)  (0.0753 olabilir, ödev metnini kontrol et)
Ni0 = 100.0       # başlangıç iyot atom sayısı
Nx0 = 0.0         # başlangıç ksenon atom sayısı
h = 0.05          # adım (saat)



# SAYISAL YÖNTEMLER
# f      : türev fonksiyonu f(t, y)
# y0     : başlangıç değerleri (liste)
# t_son  : bitiş zamanı
# h      : adım büyüklüğü

def euler(f, y0, t_son, h):
    """Euler yöntemi: y_{i+1} = y_i + h * f(t_i, y_i)"""
    n = int(round(t_son / h))
    t = np.linspace(0, t_son, n + 1)
    y = np.zeros((n + 1, len(y0)))
    y[0] = y0
    for i in range(n):
        y[i+1] = y[i] + h * f(t[i], y[i])
    return t, y

def rk4(f, y0, t_son, h):
    """4. mertebe Runge-Kutta yöntemi"""
    n = int(round(t_son / h))
    t = np.linspace(0, t_son, n + 1)
    y = np.zeros((n + 1, len(y0)))
    y[0] = y0
    for i in range(n):
        k1 = f(t[i], y[i])
        k2 = f(t[i] + h/2, y[i] + h/2 * k1)
        k3 = f(t[i] + h/2, y[i] + h/2 * k2)
        k4 = f(t[i] + h,   y[i] + h * k3)
        y[i+1] = y[i] + h/6 * (k1 + 2*k2 + 2*k3 + k4)
    return t, y

# 1. PROBLEM: Sadece iyot-135, t = 0 ... 1 saat
# dN_i/dt = -lam_i * N_i

def f_iyot(t, y):
    return -lam_i * y

t1, y1 = rk4(f_iyot, [Ni0], 1.0, h)
_,  y1e = euler(f_iyot, [Ni0], 1.0, h)
Ni_1 = y1[:, 0]
Ni_1_euler = y1e[:, 0]
Ni_1_an = Ni0 * np.exp(-lam_i * t1)

print("=== 1. PROBLEM: İyot-135 (t = 0 ... 1 saat) ===")
print(f"{'t (saat)':>9} {'N_RK4':>12} {'N_analitik':>12}")
for ti, Ni, Na in zip(t1, Ni_1, Ni_1_an):
    print(f"{ti:9.2f} {Ni:12.6f} {Na:12.6f}")
print(f"\nt = 1 saat sonra N_i = {Ni_1[-1]:.4f}\n")

plt.figure(figsize=(8, 5))
t_ince = np.linspace(0, 1.0, 200)
plt.plot(t_ince, Ni0 * np.exp(-lam_i * t_ince), "b-", label="Analitik çözüm")
plt.plot(t1, Ni_1, "ro", markersize=5, label="RK4 (h = 0.05 saat)")
plt.xlabel("Zaman t (saat)")
plt.ylabel("Atom sayısı N(t)")
plt.title("İyot-135 Radyoaktif Bozunumu (RK4)")
plt.grid(True, alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig("grafik_iyot.png", dpi=150)

# 2. PROBLEM: İyot-135 + Ksenon-135, t = 0 ... 50 saat
# dN_i/dt = -lam_i * N_i
# dN_x/dt =  lam_i * N_i - lam_x * N_x

def f_sistem(t, y):
    Ni, Nx = y
    return np.array([-lam_i * Ni,
                      lam_i * Ni - lam_x * Nx])

t2, y2 = rk4(f_sistem, [Ni0, Nx0], 50.0, h)
_,  y2e = euler(f_sistem, [Ni0, Nx0], 50.0, h)
Ni, Nx = y2[:, 0], y2[:, 1]
Ni_e, Nx_e = y2e[:, 0], y2e[:, 1]


Ni_an = Ni0 * np.exp(-lam_i * t2)
Nx_an = lam_i * Ni0 / (lam_x - lam_i) * (np.exp(-lam_i * t2) - np.exp(-lam_x * t2))

istenen = [10, 20, 30, 40, 50]
idx = [int(round(ts / h)) for ts in istenen]

print("=== 2. PROBLEM: İyot-135 ve Ksenon-135 ===")
print(f"{'t (saat)':>9} {'N_i (RK4)':>12} {'N_x (RK4)':>12} {'N_i (analitik)':>15} {'N_x (analitik)':>15}")
for k in idx:
    print(f"{t2[k]:9.0f} {Ni[k]:12.6f} {Nx[k]:12.6f} {Ni_an[k]:15.6f} {Nx_an[k]:15.6f}")

plt.figure(figsize=(9, 5.5))
plt.plot(t2, Ni, "b-", label="İyot-135  N_i(t)")
plt.plot(t2, Nx, "r-", label="Ksenon-135  N_x(t)")
plt.plot(t2[idx], Ni[idx], "bo", markersize=7)
plt.plot(t2[idx], Nx[idx], "rs", markersize=7)
plt.xlabel("Zaman t (saat)")
plt.ylabel("Atom sayısı")
plt.title("İyot-135 ve Ksenon-135 Bozunumu (RK4, h = 0.05 saat)")
plt.grid(True, alpha=0.3)
plt.legend()
plt.tight_layout()
plt.savefig("grafik_iyot_ksenon.png", dpi=150)

# 3. EULER ve RK4 KARŞILAŞTIRMASI (h = 0.05 saat)
print("\n=== 3. EULER - RK4 KARŞILAŞTIRMASI (h = 0.05 saat) ===")

print("\n1. problem (iyot-135):")
print(f"{'t (saat)':>9} {'N_Euler':>11} {'N_RK4':>11} {'N_analitik':>11} {'hata_Euler':>11} {'hata_RK4':>10}")
for k in range(0, len(t1), 4):
    print(f"{t1[k]:9.2f} {Ni_1_euler[k]:11.5f} {Ni_1[k]:11.5f} {Ni_1_an[k]:11.5f} "
          f"{abs(Ni_1_euler[k]-Ni_1_an[k]):11.2e} {abs(Ni_1[k]-Ni_1_an[k]):10.2e}")

print("\n2. problem (iyot-135 ve ksenon-135):")
print(f"{'t (saat)':>9} {'Ni hata Euler':>14} {'Ni hata RK4':>12} {'Nx hata Euler':>14} {'Nx hata RK4':>12}")
for k in idx:
    print(f"{t2[k]:9.0f} {abs(Ni_e[k]-Ni_an[k]):14.2e} {abs(Ni[k]-Ni_an[k]):12.2e} "
          f"{abs(Nx_e[k]-Nx_an[k]):14.2e} {abs(Nx[k]-Nx_an[k]):12.2e}")

# Hata grafiği (logaritmik eksen)
taban = 1e-16   # log eksende sıfır çizilemediği için alt sınır
def hata(a, b):
    return np.maximum(np.abs(a - b), taban)

fig, ax = plt.subplots(1, 2, figsize=(12, 5))

ax[0].semilogy(t1[1:], hata(Ni_1_euler, Ni_1_an)[1:], "g--", label="Euler")
ax[0].semilogy(t1[1:], hata(Ni_1, Ni_1_an)[1:], "m-", label="RK4")
ax[0].set_title("1. problem: N_i hatası")
ax[0].set_xlabel("Zaman t (saat)")
ax[0].set_ylabel("Mutlak hata")
ax[0].grid(True, alpha=0.3, which="both")
ax[0].legend()

ax[1].semilogy(t2[1:], hata(Ni_e, Ni_an)[1:], "b--", label="N_i  Euler")
ax[1].semilogy(t2[1:], hata(Ni, Ni_an)[1:],   "b-",  label="N_i  RK4")
ax[1].semilogy(t2[1:], hata(Nx_e, Nx_an)[1:], "r--", label="N_x  Euler")
ax[1].semilogy(t2[1:], hata(Nx, Nx_an)[1:],   "r-",  label="N_x  RK4")
ax[1].set_title("2. problem: N_i ve N_x hatası")
ax[1].set_xlabel("Zaman t (saat)")
ax[1].set_ylabel("Mutlak hata")
ax[1].grid(True, alpha=0.3, which="both")
ax[1].legend()

fig.suptitle("Euler ve RK4 Hata Karşılaştırması (h = 0.05 saat)")
fig.tight_layout()
fig.savefig("grafik_euler_rk4_hata.png", dpi=150)


plt.show()