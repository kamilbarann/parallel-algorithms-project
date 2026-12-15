import argparse
import csv
import math
import os
import time

import numpy as np

import common
import config


TWO_PI = 2.0 * math.pi


# shift -> zmiana kąta wylosowana z [-delta, delta], u -> losowa z [0, 1)
def metropolis_step(lattice, L, beta, i, j, shift, u):

    #konwencja jest taka, że jak wylosujemy piksel na skraju kartki to
    #patrzymy na drugą stronę, taki rulon w obie strony zwinięty

    old = lattice[i, j]
    new = (old + shift) % TWO_PI
    neighbours = (
        lattice[(i - 1) % L, j],
        lattice[(i + 1) % L, j],
        lattice[i, (j - 1) % L],
        lattice[i, (j + 1) % L],
    )
    dE = common.delta_energy(old, new, neighbours)

    if common.accept(dE, u, beta):
        lattice[i, j] = new
        return True

    return False


#nazawnictwo - per_seep to jedno zamitanie - standardowa jednostka czasu
#w symulacjach Monte Carlo. 
#jedno zamiatanie to tyle prób obrotu ile jest spinów w siatce 
def simulate(lattice, beta, delta, sweeps, rng_idx, rng_acc):
    # rng_idx losuje POZYCJE (te same przy zrównolegleniu) -> ten sam seed
    # rng_acc liczby do decyzji o akceptacji (już będą różne od siebie przy zrównolegleniu)
    #  -> inny seed


    L = lattice.shape[0]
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
        # zmiana kąta też z rng_acc, bo w wersji MPI ma być różna dla każdego procesu
        shifts = rng_acc.uniform(-delta, delta, size=per_sweep)
        for t in range(per_sweep):
            accepted += metropolis_step(lattice, L, beta, rows[t], cols[t], shifts[t], draws[t])

    return accepted



def main():
    args = common.build_parser().parse_args()

    for beta in args.betas:
        rng_start = np.random.default_rng(args.seed_idx)
        rng_idx = np.random.default_rng(args.seed_idx)
        rng_acc = np.random.default_rng(args.seed_acc)

        lattice = common.make_lattice(args.L, rng_start)

        total_sweeps = args.therm_sweeps + args.measure_sweeps
        snapshots = [(0, lattice.copy())] if args.snapshot_every > 0 else []
        accepted = 0
        abs_ms = []
        energies = []
        elapsed = 0.0
        # każda beta stroi delta od nowa, startując z DELTA_INIT; z --no-tune zostaje DELTA_INIT
        delta = config.DELTA_INIT
        tune_accepted = 0
        trace = []

        for done in range(1, total_sweeps + 1):
            t0 = time.perf_counter()
            acc = simulate(lattice, beta, delta, 1, rng_idx, rng_acc)
            elapsed += time.perf_counter() - t0 #mierzenie czasu jedynie dla symulacji

            measured = done - args.therm_sweeps #najpierw rozgrzewka, później pomiary
            if measured > 0:
                accepted += acc
                if measured % args.measure_every == 0:
                    mx, my = common.magnetization(lattice)
                    abs_ms.append(math.hypot(mx, my))
                    energies.append(common.energy_per_spin(lattice))
            elif not args.no_tune:
                # strojenie tylko w rozgrzewce!!! 
                tune_accepted += acc
                if done % config.TUNE_EVERY == 0:
                    frac = tune_accepted / (config.TUNE_EVERY * args.L * args.L)
                    delta = common.tune_delta(delta, frac)
                    tune_accepted = 0

            # sprawdzanie trace w celu wybrania długości rozgrzewki 
            # testowanie, kiedy norma wektora m i energia przestają się zmieniać 
            if args.trace and done % args.measure_every == 0:
                mx, my = common.magnetization(lattice)
                trace.append({
                    "L": args.L,
                    "beta": beta,
                    "sweep": done,
                    "phase": "measure" if measured > 0 else "therm",
                    "delta": round(delta, 6),
                    "abs_magnetization": round(math.hypot(mx, my), 6),
                    "energy_per_spin": round(common.energy_per_spin(lattice), 6),
                })

            if args.snapshot_every > 0 and done % args.snapshot_every == 0:
                snapshots.append((done, lattice.copy()))

        for row in trace:
            common.append_row(args.trace, row, common.TRACE_FIELDS)

        mx, my = common.magnetization(lattice)

        # osobny folder na każde L, żeby przebiegi dla różnych L się nie nadpisywały
        tag = f"L_{args.L}/beta_{beta:g}"
        if args.save_image:
            common.save_image(
                lattice,
                f"plots/seq/{tag}.png",
                f"beta = {beta:g},  L = {args.L},  {total_sweeps} sweeps",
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
                "therm_sweeps": args.therm_sweeps,
                "measure_sweeps": args.measure_sweeps,
                "beta": beta,
                "delta": round(delta, 6),
                "time_s": round(elapsed, 4),
                "accepted_frac": round(accepted / (args.measure_sweeps * args.L * args.L), 6),
                "mx": round(mx, 6),
                "my": round(my, 6),
                "abs_magnetization": round(float(np.mean(abs_ms)), 6),
                "energy_per_spin": round(float(np.mean(energies)), 6),
            },
        )


if __name__ == "__main__":
    main()