"""Plot generated derivative tables. Run with PYTHONNOUSERSITE=1 python3 make_plots.py."""
from pathlib import Path
import argparse
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parent


def read_table(path):
    header = next((s for s in path.read_text().splitlines() if s.startswith("#!")), None)
    if header is None:
        raise ValueError("Missing indexed header: " + str(path))
    values = np.loadtxt(str(path), comments="#", ndmin=2)
    if values.size == 0:
        raise ValueError("Empty derivative table: " + str(path))
    return {name: values[:, int(index)] for name, index in
            re.findall(r"(\w+)\[[^,]+,(\d+)\]", header)}


def plot_derivative(pm_set, model, data_set, angles=(35,)):
    source = BASE / "summary_files" / f"DervTable_pm{pm_set}_{model}_set{data_set}.txt"
    data = read_table(source)
    output = BASE / "kin_syst_results"
    output.mkdir(exist_ok=True)
    derivatives = [
        ("ds_dthe", "red", "o", r"$\frac{d\sigma}{d\theta_e}$"),
        ("ds_dthp", "black", "s", r"$\frac{d\sigma}{d\theta_p}$"),
        ("ds_def", "blue", "^", r"$\frac{d\sigma}{dE_f}$"),
        ("ds_dE", "green", "v", r"$\frac{d\sigma}{dE_b}$"),
    ]
    contributions = [
        ("sig_the", r"$\theta_e$"), ("sig_thp", r"$\theta_p$"),
        ("sig_ef", r"$E_f$"), ("sig_E", r"$E_b$"),
    ]
    correlations = [
        ("sig_the_thp", r"$\theta_e,\theta_p$"),
        ("sig_the_Ef", r"$\theta_e,E_f$"),
        ("sig_the_Eb", r"$\theta_e,E_b$"),
        ("sig_thp_Ef", r"$\theta_p,E_f$"),
        ("sig_thp_Eb", r"$\theta_p,E_b$"),
        ("sig_Ef_Eb", r"$E_f,E_b$"),
    ]
    for angle in angles:
        mask = np.isclose(data["thnq_bin"], angle)
        for key in ["pm_bin", "sig_tot"] + [c[0] for c in derivatives + contributions + correlations]:
            mask &= np.isfinite(data[key])
        ids = np.flatnonzero(mask)
        ids = ids[np.argsort(data["pm_bin"][ids])]
        if not len(ids):
            print(f"No valid bins: pm{pm_set}, theta={angle}")
            continue
        x = data["pm_bin"][ids]
        title = (f"{pm_set} MeV/c setting, {model}, set {data_set}, "
                 + rf"$\theta_{{nq}}={angle:g}\pm5^\circ$")
        suffix = f"pm{pm_set}_{model}_set{data_set}_thnq{angle:g}.pdf"

        def save(fig, ax, prefix, ylabel):
            ax.set_xlabel(r"$p_m$ [GeV/c]")
            ax.set_ylabel(ylabel)
            ax.set_title(title, fontsize=11)
            ax.legend(fontsize=9)
            ax.grid(alpha=0.2)
            fig.text(0.5, 0.01, "Supported finite bins only; no statistical-error selection", ha="center", fontsize=8)
            fig.tight_layout(rect=(0, 0.035, 1, 1))
            path = output / (prefix + suffix)
            fig.savefig(path)
            plt.close(fig)
            print(path)
        # def save(fig, ax, prefix, ylabel):
        #     ax.set_xlabel(r"$p_m$ [GeV/c]")
        #     ax.set_ylabel(ylabel)

        #     ax.set_xlim(0.4, 1.2)  # Set x-axis range in GeV/c
        #     ax.set_xticks(np.arange(0, 1.21, 0.2))

        #     ax.set_title(title, fontsize=11)
        #     ax.legend(fontsize=9)
        #     ax.grid(alpha=0.2)
        #     fig.text(0.5, 0.01, 
        #             "Supported finite bins only; no statistical-error selection",
        #             ha="center", fontsize=8)
        #     fig.tight_layout(rect=(0, 0.035, 1, 1))
        #     path = output / (prefix + suffix)
        #     fig.savefig(path)
        #     plt.close(fig)
        #     print(path)
        fig, ax = plt.subplots(figsize=(8, 6))
        for key, color, marker, label in derivatives:
            ax.plot(x, data[key][ids], linestyle="none", color=color, marker=marker, label=label)
        save(fig, ax, "kin_derv_", "Relative PWIA/CC1 derivative [%/mrad or %/MeV]")

        fig, ax = plt.subplots(figsize=(8, 6))
        # Original presentation: each uncertainty is a symmetric bar about zero.
        y = np.zeros_like(x)
        colors = ["black", "blue", "blueviolet", "orange"]
        labels = [r"$d\sigma_{\theta_e}$", r"$d\sigma_{\theta_p}$",
                  r"$d\sigma_{k_f}$", r"$d\sigma_{E_b}$"]
        for (key, _), color, label in zip(contributions, colors, labels):
            ax.errorbar(x, y, yerr=np.abs(data[key][ids]), fmt="o",
                        color=color, label=label, capsize=3, zorder=2)
        total = ax.errorbar(x, y, yerr=np.abs(data["sig_tot"][ids]), fmt="8",
                            color="red", label=r"$d\sigma^{\mathrm{kin}}_{\mathrm{tot}}$",
                            capsize=4, zorder=4)
        for bars in total[2]:
            bars.set_linestyle("--")
        ax.axhline(0, color="gray", linewidth=0.6)
        largest = max(np.max(np.abs(data[key][ids]))
                      for key in [c[0] for c in contributions] + ["sig_tot"])
        limit = max(1.0, 1.15 * largest)
        ax.set_ylim(-limit, limit)
        save(fig, ax, "kin_syst_contributions_", "Relative kinematic uncertainty [%]")

        fig, ax = plt.subplots(figsize=(8, 6))
        for key, label in correlations:
            ax.plot(x, data[key][ids], marker="o", linestyle="none", label=label)
        ax.axhline(0, color="black", linewidth=0.7)
        save(fig, ax, "kin_covariance_", "Signed cross terms in relative variance [%²]")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--angles", nargs="+", type=float, default=list(range(5, 106, 10)))
    args = parser.parse_args()
    for pm, dataset in [(120, 1), (580, 7), (800, 7), (900, 7)]:
        plot_derivative(pm, "fsi", dataset, args.angles)


if __name__ == "__main__":
    main()
