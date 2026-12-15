import numpy as np
import matplotlib.pyplot as plt
#5.2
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

#Krafter från del 1
v = v_kmh / 3.6
Fc = m * v**2 / R
M_fram = Fc * (h_tp - h_rc) / 2
dF_fjader = M_fram / b / np.cos(theta)

#Fjäderkrafter längs fjäderaxeln
F_pre = 0.15 * m * g
F_stat = m * g / 4 / np.cos(theta)
F_max = 0.4 * m * g

#Styvheten som ger vinkeln phi
#Hjulet rör sig b/2*phi i höjdled, fjädern trycks ihop b/2*phi*cos(theta)
def styvhet(phi_grader):
    phi = np.deg2rad(phi_grader)
    hoptryckning = b / 2 * phi * np.cos(theta)
    return dF_fjader / hoptryckning

c_mal = styvhet(phi_mal)
#Större vinkel ger vekare fjäder
c_min = styvhet(phi_mal + tol)
c_max = styvhet(phi_mal - tol)

print("Fjäderkrafter:")
print(f"F_pre = {F_pre:.2f} N")
print(f"F_stat = {F_stat:.2f} N")
print(f"F_stat - dF = {F_stat - dF_fjader:.2f} N")
print(f"F_stat + dF = {F_stat + dF_fjader:.2f} N")
print(f"F_max = {F_max:.2f} N")

print("\nStyvhet:")
print(f"c vid {phi_mal} grader = {c_mal/1000:.2f} N/mm")
print(f"c_min = {c_min/1000:.2f} N/mm")
print(f"c_max = {c_max/1000:.2f} N/mm")

#F,delta-diagram
#Krafterna som ska markeras
namn = ["F_pre", "F_stat - dF", "F_stat", "F_stat + dF", "F_max"]
krafter = [F_pre, F_stat - dF_fjader, F_stat, F_stat + dF_fjader, F_max]
farger = ["blue", "green", "orange", "green", "red"]

fig, ax = plt.subplots(figsize=(8, 5.5))

#Linjer för c_min, c_mal och c_max
delta_mm = np.linspace(0, 230, 100)
ax.plot(delta_mm, c_max * delta_mm / 1000 / 1000, color="black", linestyle="--", label=f"c_max = {c_max/1000:.2f} N/mm")
ax.plot(delta_mm, c_mal * delta_mm / 1000 / 1000, color="black", linestyle="-", label=f"c (2,4°) = {c_mal/1000:.2f} N/mm")
ax.plot(delta_mm, c_min * delta_mm / 1000 / 1000, color="black", linestyle="-.", label=f"c_min = {c_min/1000:.2f} N/mm")

#Krafterna markeras på linjen för c_mal
for i in range(len(krafter)):
    F = krafter[i]
    delta = F / c_mal * 1000
    ax.plot(delta, F / 1000, "o", color=farger[i])
    ax.hlines(F / 1000, 0, delta, colors=farger[i], linestyles=":")
    ax.vlines(delta, 0, F / 1000, colors=farger[i], linestyles=":")
    ax.annotate(f"{namn[i]} = {F/1000:.2f} kN", (delta, F / 1000), xytext=(8, -12), textcoords="offset points", fontsize=8)

ax.set_xlabel("Fjäderns hoptryckning δ [mm]")
ax.set_ylabel("Fjäderkraft F [kN]")
ax.set_xlim(0, 230)
ax.set_ylim(0, 7.5)
ax.legend(loc="upper left")
ax.grid()

fig.tight_layout()
fig.savefig("Del_2_F_delta_diagram.png", dpi=300)
plt.show()
