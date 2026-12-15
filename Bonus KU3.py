import numpy as np
import matplotlib.pyplot as plt
#Bonus, utmattning enligt SS-EN 13906-1
#Mått i meter, krafter i N och spänningar i Pa

#Indata G9
m = 1570
b = 1.62
h_tp = 0.55
h_rc = 0.11
v_kmh = 62
R = 64
g = 9.81
phi_mal = 2.4
tol = 0.25
theta = np.deg2rad(15)

#Materialdata FDSiCr
G = 79.5e9
rho = 7850
tau_till = 860e6

#Krafter vid farthinder
F_m = m * g / 4 / np.cos(theta)
F_a = m * g / 10
F_undre = F_m - F_a
F_ovre = F_m + F_a

#Tillåten övre spänning ur figur 14, kurvan för d = 10 mm
def tau_kO_lim(tau_kU):
    lim = 490e6 + 0.70 * tau_kU
    if lim > 645e6:
        lim = 645e6
    return lim

#Beräknar säkerheten mot utmattning för en fjäder
def utmattning(d, D):
    w = D / d
    k = (w + 0.5) / (w - 0.75)
    tau_kU = k * 8 * F_undre * D / (np.pi * d**3)
    tau_kO = k * 8 * F_ovre * D / (np.pi * d**3)
    lim = tau_kO_lim(tau_kU)
    return k, tau_kU, tau_kO, lim, lim / tau_kO

#Lättaste fjädern från del 3
d1 = 0.014
D1 = 0.130
n1 = 5.0
k1, tau_kU1, tau_kO1, lim1, S1 = utmattning(d1, D1)

print("Krafter:")
print(f"F_m = {F_m:.2f} N")
print(f"F_a = {F_a:.2f} N")
print(f"F_undre = {F_undre:.2f} N")
print(f"F_ovre = {F_ovre:.2f} N")

print("\nFjädern från del 3:")
print(f"k = {k1:.3f}")
print(f"tau_kU = {tau_kU1/1e6:.0f} MPa")
print(f"tau_kO = {tau_kO1/1e6:.0f} MPa")
print(f"tau_kO,lim = {lim1/1e6:.0f} MPa")
print(f"Säkerhet = {S1:.2f}")

#Ny sökning med samma krav som i del 3 och utmattning
v = v_kmh / 3.6
Fc = m * v**2 / R
M_fram = Fc * (h_tp - h_rc) / 2
dF_fjader = M_fram / b / np.cos(theta)
F_pre = 0.15 * m * g
F_max = 0.4 * m * g
c_max = dF_fjader / (b / 2 * np.deg2rad(phi_mal - tol) * np.cos(theta))
c_min = dF_fjader / (b / 2 * np.deg2rad(phi_mal + tol) * np.cos(theta))

lattast = None
for i in range(15):
    d = (10 + 0.5 * i) / 1000
    for j in range(101):
        D = (100 + j) / 1000
        for q in range(53):
            n = 2 + 0.25 * q
            c = G * d**4 / (8 * D**3 * n)
            if c < c_min or c > c_max:
                continue
            if D + d > 0.200 or D - d < 0.100:
                continue
            delta_max = F_max / c
            L0 = np.ceil((1.25 * (n + 1) * d + delta_max) * 1000) / 1000
            L_mont = L0 - F_pre / c
            if L_mont > 0.400:
                continue
            if L0 >= 2.6 * D:
                continue
            w = D / d
            k = (w + 0.5) / (w - 0.75)
            tau = k * 8 * F_max * D / (np.pi * d**3)
            if tau > tau_till:
                continue
            #Utmattningskravet
            k, tau_kU, tau_kO, lim, S = utmattning(d, D)
            if S <= 1:
                continue
            massa = rho * np.pi * d**2 / 4 * np.pi * D * (n + 1)
            if lattast is None or massa < lattast[9]:
                lattast = [d, D, n, c, L0, L_mont, delta_max, tau, S, massa]

d2, D2, n2, c2, L02, L_mont2, delta_max2, tau2, S2, massa2 = lattast
k2, tau_kU2, tau_kO2, lim2, S2 = utmattning(d2, D2)

print("\nLättaste fjädern som klarar utmattning:")
print(f"d = {d2*1000:.1f} mm")
print(f"D = {D2*1000:.0f} mm")
print(f"n = {n2:.2f} aktiva varv")
print(f"c = {c2/1000:.2f} N/mm")
print(f"L0 = {L02*1000:.0f} mm")
print(f"Monterad längd = {L_mont2*1000:.0f} mm")
print(f"Knäckning L0/D = {L02/D2:.2f}")
print(f"tau vid F_max = {tau2/1e6:.0f} MPa")
print(f"k = {k2:.3f}")
print(f"tau_kU = {tau_kU2/1e6:.0f} MPa")
print(f"tau_kO = {tau_kO2/1e6:.0f} MPa")
print(f"tau_kO,lim = {lim2/1e6:.0f} MPa")
print(f"Säkerhet = {S2:.3f}")
print(f"Massa = {massa2:.3f} kg")

#Goodmandiagram
x = []
y = []
for i in range(201):
    t = 5e6 * i
    x.append(t / 1e6)
    y.append(tau_kO_lim(t) / 1e6)

fig, ax = plt.subplots(figsize=(6.5, 6.5))
ax.plot(x, y, color="black", linestyle="-", label="Gränslinje, figur 14 (d = 10 mm)")
ax.plot([0, 1000], [0, 1000], color="black", linestyle="--", linewidth=0.8, label="τkO = τkU")
ax.plot(tau_kU1 / 1e6, tau_kO1 / 1e6, "s", color="red", markersize=8, label=f"Fjäder del 3, S = {S1:.2f}")
ax.vlines(tau_kU1 / 1e6, tau_kU1 / 1e6, tau_kO1 / 1e6, colors="red")
ax.plot(tau_kU2 / 1e6, tau_kO2 / 1e6, "^", color="green", markersize=8, label=f"Ny fjäder, S = {S2:.2f}")
ax.vlines(tau_kU2 / 1e6, tau_kU2 / 1e6, tau_kO2 / 1e6, colors="green")
ax.set_xlim(0, 1000)
ax.set_ylim(0, 1000)
ax.set_xlabel("τkU [MPa]")
ax.set_ylabel("τkO [MPa]")
ax.legend(loc="lower right")
ax.grid()
fig.tight_layout()
fig.savefig("Bonus_Goodman.png", dpi=300)
plt.show()
