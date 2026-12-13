import argparse
import csv
import os
import time

import numpy as np

#tworzenie losowej tablicy o wymiarach LxL wypełnionej -1 i 1

def make_lattice(L, rng):
    return rng.choice(np.array([-1, 1], dtype=np.int8), size=(L, L))


def acceptance_table(beta):
    # k to tablica z sumą czterech sąsiadów razy wartość spinu (odwrócenie sąsiadów zmienia sumę o 2)
    # ma 5 wartości -4 - TERAZ bardzo niekorzystne, -2 troche nie pasuje, 0 neutralnie, 2 pasuje, 4 bardzo pasuje
    # wiec jesli teraz nie pasuje to po obrocie bedzie pasowal itd.
    # dE - delta Energii -> zmiana energii 
    # wzor oryginalny wyglada tak: exp(-beta * dE) 
    # zmiana energii to 2 * k
    # bo energia liczy się po parach sąsiadow, 
    # każda para daje -1 jeśli sie zgadza
    # a +1 jeśli się nie zhadza 
    # na jej wpływ mają tylko cztery pary, w których spin bierze udział 
    # wkład przed obrotem to -k, po obrocie k więc łącznie zmiana to 2k 

    k = np.array([-4, -2, 0, 2, 4])
    return np.exp(-2.0 * beta * k)



def accept(k, u, acc):
    return k <= 0 or u < acc[(k + 4) // 2]


#średnia wartość spinu na całej siatce 
def magnetization(lattice):
    return float(lattice.mean())



#sprawdza jak bardzo ta siatka sie zgadza sama ze sobą 
#sprawdzamy pary stykających się pól i liczymy czy maja taka sama wartość czy rozne 
#skala od -2 do 2
# -2 oznacza że wszystkie pary są zgodne (cała siatka w jednym kolorze)
# 0 to pool na pol 
# 2, że pary są niezgodne wszystkie (szachownica)
# taki licznik porządku 
def energy_per_spin(lattice):
    L = lattice.shape[0]
    #taki trik, że przesuwamy tablicę o jeden w dół i o jeden w prawo
    # zeby pokrylo sie miejsce, jego lewy sąsiad i jego górny sąsiad
    # nie wszystkie, bo tu jest włąśnie trick że 
    #para i mój górny sąsiad to ta sama para co on i jego dolny sąsiad, wiec 
    # jeśli sprawdzać wszystkie strony to każda para jest policzona dwa razy, zatem s
    #sprawdzamy dla każdego pola tylko lewego i górnego sąsiada 


    # roll przesuwa sobie wszystko o jeden zgodnie z 
    # axis = 0 wiersze w dol 
    # axis = 1 kolumny w prawo
    neighbours = np.roll(lattice, 1, axis=0) + np.roll(lattice, 1, axis=1)
    return float(-(lattice * neighbours).sum() / (L * L))


def ensure_dir(path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)


def save_image(lattice, path, title):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5, 5))
    ax.imshow(lattice, cmap="binary", interpolation="nearest", vmin=-1, vmax=1)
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
        ax.imshow(lat, cmap="binary", interpolation="nearest", vmin=-1, vmax=1)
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
    "time_s",
    "accepted_frac",
    "abs_magnetization", #średnia wartosc spinu w siatce wzieta w modul, 0 remis, 1 wszystkie tak samo ustawione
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