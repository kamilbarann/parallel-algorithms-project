import argparse
import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

PLOT_DIR = "plots/analysis"
LINE = dict(marker="o", markersize=6, linewidth=2, color="#185FA5")
IDEAL = dict(linestyle="--", linewidth=1.5, color="#888780")


def read_times(path):
    # Z kazdej grupy powtorzen bierzemy MINIMUM.
    # Zaklocenia na wezle moga czas tylko wydluzyc. 
    seq = []
    par = defaultdict(list)
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            t = float(row["time_s"])
            if row["version"] == "seq":
                seq.append(t)
            else:
                par[int(row["processes"])].append(t)
    return min(seq), {p: min(ts) for p, ts in sorted(par.items())}


def metrics(t_seq, par):
    out = []
    for p, t in par.items():
        speedup = t_seq / t
        efficiency = speedup / p
        # Karp-Flatt jest niezdefiniowana dla p = 1 (dzielenie przez zero)
        karp_flatt = (1 / speedup - 1 / p) / (1 - 1 / p) if p > 1 else None
        out.append((p, t, speedup, efficiency, karp_flatt))
    return out


def save_plot(xs, ys, ylabel, title, path, ideal=None):
    fig, ax = plt.subplots(figsize=(6.2, 4.2))
    ax.plot(xs, ys, **LINE, label="pomiar", zorder=3)
    if ideal is not None:
        ax.plot(xs, ideal, **IDEAL, label="ideał", zorder=2)
        ax.legend(frameon=False)
    ax.set_xlabel("liczba procesów")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(x) for x in xs])
    ax.grid(True, linewidth=0.5, alpha=0.4)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results/scaling.csv")
    p.add_argument("--metrics", default="results/metrics.csv")
    args = p.parse_args()

    t_seq, par = read_times(args.results)
    rows = metrics(t_seq, par)

    with open(args.metrics, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["version", "processes", "time_s", "speedup",
                    "efficiency", "karp_flatt"])
        w.writerow(["seq", 1, round(t_seq, 4), "", "", ""])
        for pp, t, s, e, kf in rows:
            w.writerow(["mpi", pp, round(t, 4), round(s, 4), round(e, 4),
                        "" if kf is None else round(kf, 4)])

    xs = [r[0] for r in rows]

    save_plot(xs, [r[1] for r in rows], "czas wykonania [s]",
              "Czas wykonania", f"{PLOT_DIR}/time.png")

    save_plot(xs, [r[2] for r in rows], "przyspieszenie",
              "Przyspieszenie", f"{PLOT_DIR}/speedup.png", ideal=xs)

    save_plot(xs, [r[3] for r in rows], "efektywność",
              "Efektywność", f"{PLOT_DIR}/efficiency.png",
              ideal=[1.0] * len(xs))

    kf = [(r[0], r[4]) for r in rows if r[4] is not None]
    save_plot([k[0] for k in kf], [k[1] for k in kf],
              "metryka Karpa-Flatta",
              "Metryka Karpa-Flatta", f"{PLOT_DIR}/karp_flatt.png")


if __name__ == "__main__":
    main()