import argparse
import csv
import os
import time

import numpy as np

import common


#acc -> tablica pięciu progów, przekazywana raz. U jedna z przedziału
# [0,1) losowa]
def metropolis_step(lattice, L, acc, i, j, u):

    #konwencja jest taka, że jak wylosujemy piksel na skraju kartki to
    #patrzymy na drugą stronę, taki rulon w obie strony zwinięty 

    s = lattice[i, j]
    neighbour_sum = (
        lattice[(i - 1) % L, j]
        + lattice[(i + 1) % L, j]
        + lattice[i, (j - 1) % L]
        + lattice[i, (j + 1) % L]
    )
    k = s * neighbour_sum

    if common.accept(k, u, acc):
        lattice[i, j] = -s
        return True
    
    return False



#nazawnictwo - per_seep to jedno zamitanie - standardowa jednostka czasu
#w symulacjach Monte Carlo. 
#jedno zamiatanie to tyle prób obrotu ile jest spinów w siatce 
def simulate(lattice, beta, sweeps, rng_idx, rng_acc):
    # rng_idx losuje POZYCJE (te same przy zrównolegleniu) -> ten sam seed
    # rng_acc liczby do decyzji o akceptacji (już będą różne od siebie przy zrównolegleniu)
    #  -> inny seed


    L = lattice.shape[0]
    acc = common.acceptance_table(beta)
    per_sweep = L * L  # jedno zamiatanie = srednio jedna proba na spin
    accepted = 0


    #wybieramy wielokrotność L*L, bo musimy średnio każdy 
    #piksel próbujemy obrócić tyle samo razy (minimum raz ale pewnie wiecej)
    for _ in range(sweeps):
        #od razu ustalamy całą tablicę zamiast losować pojedynczo
        #pozniej z tej tablicy odczytujemy sobie jedynie wartosci 
        #draws to wylosowana liczba z [0,1) ktorą porównujemy z progiem
        rows = rng_idx.integers(0, L, size=per_sweep)
        cols = rng_idx.integers(0, L, size=per_sweep)
        draws = rng_acc.random(per_sweep)
        for t in range(per_sweep):
            accepted += metropolis_step(lattice, L, acc, rows[t], cols[t], draws[t])

    return accepted



def main():
    args = common.build_parser().parse_args()

    for beta in args.betas:
        rng_start = np.random.default_rng(args.seed_idx)
        rng_idx = np.random.default_rng(args.seed_idx)
        rng_acc = np.random.default_rng(args.seed_acc)

        lattice = common.make_lattice(args.L, rng_start)

        every = args.snapshot_every if args.snapshot_every > 0 else args.sweeps
        snapshots = [(0, lattice.copy())] if args.snapshot_every > 0 else []
        accepted = 0
        elapsed = 0.0
        done = 0

        while done < args.sweeps:
            chunk = min(every, args.sweeps - done)
            t0 = time.perf_counter()
            accepted += simulate(lattice, beta, chunk, rng_idx, rng_acc)
            elapsed += time.perf_counter() - t0
            done += chunk
            if args.snapshot_every > 0:
                snapshots.append((done, lattice.copy()))

        tag = f"beta_{beta:g}"
        if args.save_image:
            common.save_image(
                lattice,
                f"plots/seq/{tag}.png",
                f"beta = {beta:g},  L = {args.L},  {args.sweeps} sweeps",
            )
        if args.snapshot_every > 0:
            common.save_panel(
                snapshots,
                f"plots/seq/{tag}_evolution.png",
                f"beta = {beta:g},  L = {args.L}",
            )

        common.append_row(
            args.results,
            {
                "version": "seq",
                "processes": 1,
                "L": args.L,
                "sweeps": args.sweeps,
                "beta": beta,
                "time_s": round(elapsed, 4),
                "accepted_frac": round(accepted / (args.sweeps * args.L * args.L), 6),
                "abs_magnetization": round(abs(common.magnetization(lattice)), 6),
                "energy_per_spin": round(common.energy_per_spin(lattice), 6),
            },
        )


if __name__ == "__main__":
    main()