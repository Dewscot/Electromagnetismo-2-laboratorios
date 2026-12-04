import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

plt.style.use("bmh")

# Datos
datos = np.genfromtxt("Datos.txt")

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
    ua[i] = np.sqrt(cov[0, 0])

# Diámetros
lambda_nm = 632.8
a_SI = a / 100

d = m * lambda_nm / a_SI / 1000
ud = d * ua / a

# Resultados
print("Orden: 2 directo, 2 simétrico, 4 directo, 4 simétrico")
print("Pendientes (cm/m):", a)
print("Incertidumbres de las pendientes (cm/m):", ua)
print("Diámetros (um):", d)
print("Incertidumbres de los diámetros (um):", ud)

# Gráficos
uD = 0.0005
fig, (ax1, ax2) = plt.subplots(1, 2, sharey=True, figsize=(8.4, 3.4))
D_recta = np.linspace(0, 1.03 * max(D), 150)

# Orden 2
ax1.errorbar(D, y2, xerr=uD, yerr=0.05, fmt="o", color="tab:blue",
             capsize=2, markersize=4, label="Directa")
ax1.errorbar(D, y2_sim, xerr=uD, yerr=0.025, fmt="s", color="tab:orange",
             capsize=2, markersize=3, label="Simétrica")
ax1.plot(D_recta, recta(D_recta, a[0]), color="tab:blue")
ax1.plot(D_recta, recta(D_recta, a[1]), "--", color="tab:orange")
ax1.set(title="Orden 2", xlabel="Distancia D (m)",
        ylabel="Distancia a la franja (cm)",
        xlim=(0, max(D_recta)), ylim=(0, 6.4))
ax1.legend(fontsize=8, loc="upper left")

# Orden 4
ax2.errorbar(D4, y4, xerr=uD, yerr=0.05, fmt="o", color="tab:blue",
             capsize=2, markersize=4, label="Directa")
ax2.errorbar(D, y4_sim, xerr=uD, yerr=0.025, fmt="s", color="tab:orange",
             capsize=2, markersize=3, label="Simétrica")
ax2.plot(D_recta, recta(D_recta, a[2]), color="tab:blue")
ax2.plot(D_recta, recta(D_recta, a[3]), "--", color="tab:orange")
ax2.set(title="Orden 4", xlabel="Distancia D (m)",
        xlim=(0, max(D_recta)))
ax2.legend(fontsize=8, loc="upper left")

fig.tight_layout()
fig.savefig("figuras/ajustes.pdf")
plt.show()
