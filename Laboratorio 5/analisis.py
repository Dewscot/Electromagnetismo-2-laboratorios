import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

plt.style.use("bmh")

# Datos
with open("Datos.txt", encoding="utf-8-sig") as archivo:
    datos = np.genfromtxt(archivo.read().replace(",", ".").splitlines())

D = datos[:, 0]
y2 = datos[:, 1]
y2_sim = datos[:, 2] / 2
D4 = D[D != 1.53]
y4 = datos[D != 1.53, 3]
y4_sim = datos[:, 4] / 2

# Ajustes por el origen
def recta(D, a):
    return a * D


m = np.array([2, 2, 4, 4])
x = [D, D, D4, D]
y = [y2, y2_sim, y4, y4_sim]
a = np.zeros(4)
ua = np.zeros(4)

for i in range(4):
    p, cov = curve_fit(recta, x[i], y[i])
    a[i] = p[0]
    ua[i] = np.sqrt(np.diag(cov))[0]

# Diámetros
lambda_um = 0.6328
d = 100 * m * lambda_um / a
ud = d * ua / a

# Gráficos
fig, ejes = plt.subplots(1, 2, sharey=True, figsize=(8.4, 3.4))
D_recta = np.linspace(0, 1.03 * max(D), 150)

for i in range(2):
    j = 2 * i
    eje = ejes[i]
    eje.errorbar(x[j], y[j], yerr=0.05, fmt="o", color="tab:blue",
                 capsize=2, markersize=4, label="Directa")
    eje.errorbar(D, y[j+1], yerr=0.025, fmt="s", color="tab:orange",
                 capsize=2, markersize=3, label="Simétrica")
    eje.plot(D_recta, recta(D_recta, a[j]), color="tab:blue")
    eje.plot(D_recta, recta(D_recta, a[j+1]), "--", color="tab:orange")
    eje.set(title=f"Orden {m[j]}", xlabel="Distancia D (m)", xlim=(0, max(D_recta)))
    eje.legend(fontsize=8, loc="upper left")

ejes[0].set(ylabel="Distancia a la franja (cm)", ylim=(0, 6.4))
fig.tight_layout()
fig.savefig("figuras/ajustes.pdf")
