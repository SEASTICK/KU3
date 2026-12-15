import numpy as np
import matplotlib.pyplot as plt
#5.3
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

#Utrymme i fjäderbenet
D_ytter_max = 0.200
D_inner_min = 0.100
L_mont_max = 0.400

#Krafter och styvhetsintervall från del 1 och 2
v = v_kmh / 3.6
Fc = m * v**2 / R
M_fram = Fc * (h_tp - h_rc) / 2
dF_fjader = M_fram / b / np.cos(theta)

F_pre = 0.15 * m * g
F_max = 0.4 * m * g

phi_min = np.deg2rad(phi_mal - tol)
phi_max = np.deg2rad(phi_mal + tol)
c_max = dF_fjader / (b / 2 * phi_min * np.cos(theta))
c_min = dF_fjader / (b / 2 * phi_max * np.cos(theta))

#Tråddiametrar 10-17 mm i steg om 0,5 mm
d_lista = []
for i in range(15):
    d_lista.append((10 + 0.5 * i) / 1000)

#Medeldiametrar 100-200 mm i steg om 1 mm
D_lista = []
for i in range(101):
    D_lista.append((100 + i) / 1000)

#Aktiva varv 2-15 i steg om 0,25 varv
n_lista = []
for i in range(53):
    n_lista.append(2 + 0.25 * i)

#Spara alla godkända fjädrar
godkanda = []

for d in d_lista:
    for D in D_lista:
        for n in n_lista:
            #Fjäderkonstant
            c = G * d**4 / (8 * D**3 * n)

            #Krav på styvhet
            if c < c_min or c > c_max:
                continue

            #a. Utrymme i diameter
            if D + d > D_ytter_max:
                continue
            if D - d < D_inner_min:
                continue

            #c. Bottning, minsta fria längd avrundas uppåt till hel mm
            delta_max = F_max / c
            L0 = 1.25 * (n + 1) * d + delta_max
            L0 = np.ceil(L0 * 1000) / 1000

            #a. Utrymme i längd, monterad längd
            L_mont = L0 - F_pre / c
            if L_mont > L_mont_max:
                continue

            #b. Knäckning enligt Euler fall 2
            if L0 >= 2.6 * D:
                continue

            #d. Plasticering vid F_max
            #Spänningskorrektionsfaktor enligt Bergsträsser
            w = D / d
            k = (w + 0.5) / (w - 0.75)
            tau = k * 8 * F_max * D / (np.pi * d**3)
            if tau > tau_till:
                continue

            #Massa, n+1 totala varv
            massa = rho * np.pi * d**2 / 4 * np.pi * D * (n + 1)

            godkanda.append([d, D, n, c, L0, L_mont, delta_max, k, tau, massa])

print(f"Antal godkända fjädrar: {len(godkanda)}")

#Lättaste fjädern för varje tråddiameter
print("\nLättaste fjädern för varje tråddiameter:")
print("d [mm]  D [mm]  n     c [N/mm]  L0 [mm]  Lmont [mm]  tau [MPa]  massa [kg]")
basta_d = []
basta_massa = []
for d in d_lista:
    basta = None
    for f in godkanda:
        if f[0] == d:
            if basta is None or f[9] < basta[9]:
                basta = f
    if basta is not None:
        basta_d.append(d * 1000)
        basta_massa.append(basta[9])
        print(f"{basta[0]*1000:.1f}    {basta[1]*1000:.0f}     {basta[2]:.2f}  {basta[3]/1000:.2f}     {basta[4]*1000:.0f}      {basta[5]*1000:.0f}         {basta[8]/1e6:.0f}        {basta[9]:.3f}")

#Lättaste fjädern totalt
lattast = godkanda[0]
for f in godkanda:
    if f[9] < lattast[9]:
        lattast = f

d, D, n, c, L0, L_mont, delta_max, k, tau, massa = lattast
phi = dF_fjader / (b / 2 * c * np.cos(theta))

print("\nLättaste fjädern:")
print(f"d = {d*1000:.1f} mm")
print(f"D = {D*1000:.0f} mm")
print(f"Ytterdiameter = {(D+d)*1000:.1f} mm")
print(f"Innerdiameter = {(D-d)*1000:.1f} mm")
print(f"n = {n:.2f} aktiva varv")
print(f"c = {c/1000:.2f} N/mm")
print(f"Krängningsvinkel = {np.rad2deg(phi):.2f} grader")
print(f"L0 = {L0*1000:.0f} mm")
print(f"Monterad längd = {L_mont*1000:.0f} mm")
print(f"delta_max = {delta_max*1000:.1f} mm")
print(f"Bottningskrav = {(1.25*(n+1)*d + delta_max)*1000:.1f} mm")
print(f"Knäckning L0/D = {L0/D:.2f}")
print(f"k = {k:.3f}")
print(f"tau vid F_max = {tau/1e6:.0f} MPa")
print(f"Massa = {massa:.3f} kg")

#Diagram över massan
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(basta_d, basta_massa, color="black", marker="o")
ax.set_xlabel("Tråddiameter d [mm]")
ax.set_ylabel("Massa [kg]")
ax.grid()
fig.tight_layout()
fig.savefig("Del_3_massa.png", dpi=300)
plt.show()
