import argparse
import csv
import math
import os
import time

import numpy as np

# losowa siatka LxL kątów z [0, 2pi)
def make_lattice(L, rng):
    return rng.uniform(0.0, 2.0 * np.pi, size=(L, L))


# suma po czterech parach, w których bierze udział spin
def delta_energy(old, new, neighbours):
    dE = 0.0
    for n in neighbours:
        dE += math.cos(old - n) - math.cos(new - n) #math cos szybszy dla pojedcynczych niż np cos 
    return dE


# dE jest ciągłe, więc exp liczone na bieżąco zamiast tablicy progów
def accept(dE, u, beta):
    return dE <= 0 or u < math.exp(-beta * dE)


# magnetyzacja w modelu XY: średni wektor spinu (mx, my), długość to |m|
# |m| od 0 (niezgodna siatka, kierunki się znoszą) do 1 (wszystkie spiny zgodne)
def magnetization(lattice):
    return float(np.cos(lattice).mean()), float(np.sin(lattice).mean())


# skala od -2 (wszystkie pary zgodne) do 2 (wszystkie przeciwne)
def energy_per_spin(lattice):
    L = lattice.shape[0]
    # roll: każde pole porównujemy tylko z górnym i lewym sąsiadem,
    # żeby każda para była policzona raz
    up = np.roll(lattice, 1, axis=0)
    left = np.roll(lattice, 1, axis=1)
    return float(-(np.cos(lattice - up) + np.cos(lattice - left)).sum() / (L * L))


def ensure_dir(path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)


def save_image(lattice, path, title):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5, 5))
    # cykliczna mapa: 0 i 2pi mają ten sam kolor
    ax.imshow(lattice % (2 * np.pi), cmap="twilight", interpolation="nearest",
              vmin=0, vmax=2 * np.pi)
    ax.set_title(title)
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    ensure_dir(path)
    fig.savefig(path, dpi=140)
    plt.close(fig)


def save_panel(snapshots, path, suptitle):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(snapshots)
    fig, axes = plt.subplots(1, n, figsize=(2.6 * n, 3.1))
    for ax, (done, lat) in zip(np.atleast_1d(axes), snapshots):
        ax.imshow(lat % (2 * np.pi), cmap="twilight", interpolation="nearest",
                  vmin=0, vmax=2 * np.pi)
        ax.set_title(f"{done} sweeps", fontsize=10)
        ax.set_xticks([])
        ax.set_yticks([])
    fig.suptitle(suptitle, fontsize=12)
    fig.tight_layout()
    ensure_dir(path)
    fig.savefig(path, dpi=130)
    plt.close(fig)


FIELDS = [
    "version", #seq albo mpi 
    "processes", # moze byc seq na jednym procesie albo mpi na jednym!
    "L", 
    "sweeps",
    "beta",
    "delta", # przedział do losowania zmiany po strojeniu 
    "time_s",
    "accepted_frac",
    "mx", # pierwsza współrzędna wektora magnetyzacji 
    "my",
    "abs_magnetization", # |m| od 0 (niezgodna siatka) do 1 (wszystkie spiny zgodne)
    "energy_per_spin", # to to z rollem, suma dzielona przez liczbe spinow
]


def append_row(path, row):

    #dopisujemy do csv 
    ensure_dir(path)
    new_file = not os.path.exists(path)
    with open(path, "a", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        if new_file:
            writer.writeheader()
        writer.writerow(row)


def build_parser():
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("--L", type=int, default=128, help="lattice size L x L")
    p.add_argument("--sweeps", type=int, default=200, help="number of sweeps")
    p.add_argument("--seed-idx", type=int, default=12345)
    p.add_argument("--seed-acc", type=int, default=999)
    p.add_argument("--betas", type=float, nargs="+", default=[1.0, 4.0])
    p.add_argument("--results", default="results.csv", help="csv file to append to")
    p.add_argument("--save-image", action="store_true")
    p.add_argument("--snapshot-every", type=int, default=0,
                   help="save a snapshot panel every N sweeps (0 = off)")
    return p