import numpy as np
#5.1
#Indata G9: massa i kg, längder i meter, hastighet i km/h
m = 1570
b = 1.62
h_tp = 0.55
h_rc = 0.11
v_kmh = 62
R = 64
g = 9.81

#Fjäderaxelns lutning från lodlinjen
theta = np.deg2rad(15)

#Hastigheten omvandlas till m/s
v = v_kmh / 3.6

#Centrifugalkraften angriper i tyngdpunkten
Fc = m * v**2 / R

#Rakt fram
#Hela bilens tyngd fördelas lika på de fyra hjulen
N_hjul = m * g / 4

#Kurvtagning, hela bilen
#Kraftjämvikt i sidled: Fa + Fb = Fc
#Kraftjämvikt i höjdled: Na + Nb = m*g
#Momentjämvikt kring innerhjulets kontaktpunkt:
#Na*b - m*g*b/2 - Fc*h_tp = 0
Na_sida = m * g / 2 + Fc * h_tp / b
Nb_sida = m * g - Na_sida

#Viktfördelningen är 50/50, så framaxeln får hälften
Na_fram = Na_sida / 2
Nb_fram = Nb_sida / 2

#Friktionskraften som behövs på framaxeln
Ff_fram = Fc / 2

#5.1.3
#Krängningsmomentet som fjädrarna bär
M_krang = Fc * (h_tp - h_rc)

#Momentet delas lika mellan fram- och bakaxeln
M_fram = M_krang / 2

#Momentjämvikt kring RC för framaxeln:
#dF*b/2 + dF*b/2 - M_fram = 0
dF_hjul = M_fram / b

#Omräkning till kraft längs fjäderaxeln
dF_fjader = dF_hjul / np.cos(theta)

#Delen som går via länkarmarna
dN_lank = Fc / 2 * h_rc / b

print("Centrifugalkraft:")
print(f"v = {v:.3f} m/s")
print(f"Fc = {Fc:.2f} N")

print("\nRakt fram:")
print(f"Normalkraft per hjul = {N_hjul:.2f} N")

print("\nKurvtagning, framaxeln:")
print(f"Na (ytterhjul) = {Na_fram:.2f} N")
print(f"Nb (innerhjul) = {Nb_fram:.2f} N")
print(f"Friktionskraft framaxel = {Ff_fram:.2f} N")
print(f"Lastöverföring via länkarmar = {dN_lank:.2f} N")

print("\nKraftökning i ytterhjulets fjäder:")
print(f"Krängningsmoment = {M_krang:.2f} Nm")
print(f"Krängningsmoment framaxel = {M_fram:.2f} Nm")
print(f"dF vid hjulet = {dF_hjul:.2f} N")
print(f"dF längs fjäderaxeln = {dF_fjader:.2f} N")
