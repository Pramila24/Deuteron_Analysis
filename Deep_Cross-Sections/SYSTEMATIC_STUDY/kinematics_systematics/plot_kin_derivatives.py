from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

base = Path(__file__).resolve().parent
table = base / "summary_files/DervTable_pm580_fsi_set7.txt"

if not table.is_file():
    raise FileNotFoundError(f"Generate the derivative table first: {table}")

# Read the indexed LT text header without requiring the user-installed LT package.
header = next((line for line in table.read_text().splitlines()
               if line.startswith("#!")), None)
if header is None:
    raise ValueError("Missing column header in " + str(table))
columns = re.findall(r"(\w+)\[[^,]+,(\d+)\]", header)
values = np.loadtxt(str(table), comments="#", ndmin=2)
data = {name: values[:, int(index)] for name, index in columns}
pm = np.asarray(data["pm_bin"])
theta = np.asarray(data["thnq_bin"])

curves = [
    ("ds_dthe", "red",   "o", r"$\theta_e$ [%/mrad]"),
    ("ds_dthp", "black", "s", r"$\theta_p$ [%/mrad]"),
    ("ds_def", "blue",   "^", r"$E_f$ [%/MeV]"),
    ("ds_dE",  "green",  "v", r"$E_b$ [%/MeV]"),
]

mask = np.isclose(theta, 35.0) & np.isfinite(pm)
for column, *_ in curves:
    mask &= np.isfinite(np.asarray(data[column]))

indices = np.flatnonzero(mask)
indices = indices[np.argsort(pm[indices])]
if indices.size == 0:
    raise ValueError("No valid theta_nq = 35 degree bins.")

fig, ax = plt.subplots(figsize=(7, 6))
for column, color, marker, label in curves:
    ax.plot(
        pm[indices], np.asarray(data[column])[indices],
        linestyle="none", marker=marker, color=color, label=label,
    )

ax.set_xlabel(r"$p_m$ [GeV/c]")
ax.set_ylabel("Relative cross-section derivative [%/mrad or %/MeV]")
ax.set_title(r"120 MeV/c setting, $\theta_{nq}=35\pm5^\circ$")
ax.legend()
fig.tight_layout()

output = base / "kin_syst_results/kin_derv_pm_580_thnq35.pdf"
output.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(output)
plt.close(fig)
print(output)