import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path

ROOT = Path(__file__).parent.parent.parent.resolve()
CSV = ROOT / "results/observables_case_0.csv"
PLOTS = ROOT / "plots"

PLOTS.mkdir(parents=True, exist_ok=True)

data = np.genfromtxt(CSV, delimiter=",", names=True)

t = data["time"]
K = data["kinetic_energy"]
U = data["potential_energy"]
E = data["total_energy"]
T = data["temperature"]

px = data["px"]
py = data["py"]
pz = data["pz"]

dE = E - E[0]
relative_error = dE / abs(E[0])
momentum = np.sqrt(px**2 + py**2 + pz**2)


def save_plot(filename, ylabel, title):
    plt.xlabel("Time (reduced units)")
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(PLOTS / filename)
    plt.close()


# energy evolution
plt.figure()
plt.plot(t, K, label="Kinetic")
plt.plot(t, U, label="Potential")
plt.plot(t, E, label="Total")
plt.legend()
save_plot("energy_0.svg", "Energy", "Energy evolution")


# total energy
plt.figure()
plt.plot(t, E)
plt.axhline(E[0], linestyle="--", label="Initial energy")
plt.legend()
save_plot("total_energy_0.svg", "Total energy", "Total energy conservation")


# relative energy error
plt.figure()
plt.plot(t, relative_error)
plt.axhline(0, linestyle="--", alpha=0.5)
save_plot("energy_error_0.svg", "Relative energy error", "Energy error")


# temperature
plt.figure()
plt.plot(t, T)
plt.axhline(T[0], linestyle="--", label="Initial temperature")
plt.legend()
save_plot("temperature_0.svg", "Temperature", "Temperature evolution")


# momentum components
plt.figure()
plt.plot(t, px, label="Px")
plt.plot(t, py, label="Py")
plt.plot(t, pz, label="Pz")
plt.legend()
plt.axhline(momentum[0], linestyle="--", color="gray", label="Initial |P|")
save_plot("momentum_0.svg", "Momentum", "Momentum conservation")


# momentum magnitude
plt.figure()
plt.axhline(momentum[0], linestyle="--", color="gray", label="Initial |P|")
plt.plot(t, momentum)
save_plot("momentum_magnitude_0.svg", "|P|", "Momentum magnitude")


# numerical statistics
print("Energy conservation")
print(f"  Initial energy:       {E[0]:.12e}")
print(f"  Final energy:         {E[-1]:.12e}")
print(f"  Max absolute error:   {np.max(np.abs(dE)):.12e}")
print(f"  Max relative error:   {np.max(np.abs(relative_error)):.12e}")
print(f"  RMS relative error:   {np.sqrt(np.mean(relative_error**2)):.12e}")
print(f"  Mean relative error:  {np.mean(relative_error):.12e}")
print(f"  Final relative error: {relative_error[-1]:.12e}")
print(f"  Linear drift slope:   {np.polyfit(t, relative_error, 1)[0]:.12e}")

print("\nMomentum conservation")
print(f"  Initial magnitude:    {momentum[0]:.12e}")
print(f"  Maximum magnitude:    {np.max(momentum):.12e}")
print(f"  Final magnitude:      {momentum[-1]:.12e}")

print("\nTemperature")
print(f"  Initial:              {T[0]:.8f}")
print(f"  Final:                {T[-1]:.8f}")
print(f"  Mean:                 {np.mean(T):.8f}")
print(f"  Standard deviation:   {np.std(T):.8f}")
