import math
import sys

import numpy as np
from mpi4py import MPI

import common
import config


TWO_PI = 2.0 * math.pi


def exchange_halo(comm, local, rows_local, up, down):

    #wymienianie ramki
    # nasza górna z dolną wcześniejszego ranku
    # nasza dolna z górną kolejnego ranku
    
    comm.Sendrecv( #send recieve 
        local[rows_local], dest=down, sendtag=0, #przedostatni leci w dół tzn 
        #ostatni prawdziwy wiersz
        recvbuf=local[0], source=up, recvtag=0, #z góry bierzemy do ramki 
    )

    #pierwszy prawdziwy wiersz leci do góry 
    #ostatni na dół leci 
    comm.Sendrecv(
        local[1], dest=up, sendtag=1,
        recvbuf=local[rows_local + 1], source=down, recvtag=1,
    )


def metropolis_step(local, L, beta, i, j, shift, u):
    # i to wiersz lokalny (0 .. rows_local-1), w tablicy przesuniety o 1 przez halo.

    # Brak "% L" na wierszach - zawijanie przez wiersze halo

    r = i + 1
    old = local[r, j]
    new = (old + shift) % TWO_PI
    neighbours = (
        local[r - 1, j],
        local[r + 1, j],
        local[r, (j - 1) % L],
        local[r, (j + 1) % L],
    )
    dE = common.delta_energy(old, new, neighbours)
    if common.accept(dE, u, beta):
        local[r, j] = new
        return True
    return False



def local_sums(local, rows_local):
    real = local[1:rows_local + 1]
    up = local[0:rows_local]
    left = np.roll(real, 1, axis=1)
    energy = -(np.cos(real - up) + np.cos(real - left)).sum()
    return np.array([np.cos(real).sum(), np.sin(real).sum(), energy])
# zwracamy - suma x-ów wszystkich spinów w pasku, 
# suma y-ów wszystkich spinów w pasku, e
# nergia po wszystkich parach 


def simulate(comm, local, rows_local, L, beta, delta, sweeps, rng_idx, rng_acc):
    rank = comm.Get_rank() #numer procesu
    size = comm.Get_size() #ilosc procesow
    up = (rank - 1) % size #numer procesu powyżej
    down = (rank + 1) % size #numer procesu poniżej


    #łączna praca taka jak sequential wiec per sweep musi byc proporcjonalnie mniejszy
    per_sweep = (L * L) // size
    accepted = 0

    for _ in range(sweeps):
        # rng_idx ma ten sam seed wszedzie, wiec zawsze beda wybierane te same pozycje na pasach
        rows = rng_idx.integers(0, rows_local, size=per_sweep)
        cols = rng_idx.integers(0, L, size=per_sweep)
        draws = rng_acc.random(per_sweep) #a to jest inne dla kazdego!
        shifts = rng_acc.uniform(-delta, delta, size=per_sweep) #inna propozycja dla każdego wybrańca

        for t in range(per_sweep):
            i = rows[t]

            #trzeba sie wymienić tylko gdy jest na brzegu i
            if i == 0 or i == rows_local - 1:
                exchange_halo(comm, local, rows_local, up, down)
            accepted += metropolis_step(local, L, beta, i, cols[t], shifts[t], draws[t])

    return accepted


def main():
    comm = MPI.COMM_WORLD #komiunikator MPI
    rank = comm.Get_rank()
    size = comm.Get_size()

    args = common.build_parser().parse_args()
    L = args.L

    if L % size != 0:
        if rank == 0:
            sys.stderr.write(f"L={L} is not divisible by {size} processes\n")
        comm.Abort(1)

    rows_local = L // size #wysokosc pasa 

    #pas musi miec co najmniej 2 bo inaczej nie ma sensu to zrownoleglenie bo
    #komunikacja wystepuje ZAWSZE na brzegach 
    if rows_local < 2:
        if rank == 0:
            sys.stderr.write(f"strip of {rows_local} row(s) is too thin\n")
        comm.Abort(1)

    for beta in args.betas:
        # Kazdy proces buduje cala siatke z tym samym seedem i bierze swoj pas.
        # Dzieki temu warunek poczatkowy jest identyczny jak w wersji sekwencyjnej.
        rng_start = np.random.default_rng(args.seed_idx)
        full = common.make_lattice(L, rng_start)
        #branie swojego paska 
        #tak jak ostatnio robimy offset o 1 z gory i dolu, by na ten offset
        #przenosic sasiadow 
        local = np.empty((rows_local + 2, L), dtype=np.float64) #zamiana typu!

        local[1:rows_local + 1] = full[rank * rows_local:(rank + 1) * rows_local]


        #osobny indeks (WSPÓLNY) dla pozycji 
        rng_idx = np.random.default_rng(args.seed_idx)

        #OSOBNY indeks dla losowej liczby, robimy madrze bo dajemy seed i dodajemy unikalny rank
        rng_acc = np.random.default_rng(args.seed_acc + rank)

        up = (rank - 1) % size
        down = (rank + 1) % size

        #wymiana ramki halo w pierwszej iteracji 
        exchange_halo(comm, local, rows_local, up, down)



        total_sweeps = args.therm_sweeps + args.measure_sweeps
        accepted = 0  # tylko z fazy pomiarowej
        abs_ms = []  # wypełniane tylko na procesie 0
        energies = []
        elapsed = 0.0 
        # delta wspólna dla wszystkich procesów, z --no-tune zostaje DELTA_INIT
        delta = config.DELTA_INIT
        tune_accepted = 0

        comm.Barrier() #czekamy ładnie na inne procesy

        for done in range(1, total_sweeps + 1):
            t0 = MPI.Wtime() #pomiar czasu tylko dla symulacji
            acc = simulate(comm, local, rows_local, L, beta, delta, 1, rng_idx, rng_acc)
            elapsed += MPI.Wtime() - t0

            measured = done - args.therm_sweeps
            if measured > 0:
                accepted += acc
                if measured % args.measure_every == 0:
                    # sąsiad mógł zmienić swój brzegowy wiersz po ostatniej wymianie
                    exchange_halo(comm, local, rows_local, up, down)
                    #dodajemy sumki i dajemy je procesowi 0 
                    sums = comm.reduce(local_sums(local, rows_local), op=MPI.SUM, root=0)
                    if rank == 0:
                        mx, my, energy = sums / (L * L)
                        #hypot - norma wektora 
                        abs_ms.append(math.hypot(mx, my))
                        energies.append(energy)
            elif not args.no_tune:
                tune_accepted += acc
                if done % config.TUNE_EVERY == 0:
                    # zbieramy akceptacje z całej siatki by zupdatować deltę dla wszystkich procków
                    total = comm.allreduce(tune_accepted, op=MPI.SUM)
                    frac = total / (config.TUNE_EVERY * L * L)
                    delta = common.tune_delta(delta, frac)
                    tune_accepted = 0

        #czas najwolniejszego procesu
        elapsed = comm.reduce(elapsed, op=MPI.MAX, root=0)

        #zbieramy accept, sumujemy je i oddajemy zerowemu
        total_accepted = comm.reduce(accepted, op=MPI.SUM, root=0)
        
        #pusta tablica na wyniki

        gathered = np.empty((L, L), dtype=np.float64) if rank == 0 else None

        #układanie jeden pod drugim, halo nie jest uwzględniane 
        comm.Gather(local[1:rows_local + 1], gathered, root=0)

        if rank != 0:
            continue

        mx, my = common.magnetization(gathered)

        title = f"beta = {beta:g},  L = {L},  {total_sweeps} sweeps,  {size} proc"
        # osobny folder na każde L, żeby przebiegi dla różnych L się nie nadpisywały
        tag = f"L_{L}/beta_{beta:g}_n_{size}"
        if args.save_image:
            common.save_image(gathered, f"plots/par/{tag}.png", title)

        common.append_row(
            args.results,
            {
                "version": "mpi",
                "processes": size,
                "L": L,
                "therm_sweeps": args.therm_sweeps,
                "measure_sweeps": args.measure_sweeps,
                "beta": beta,
                "delta": round(delta, 6),
                "time_s": round(elapsed, 4),
                "accepted_frac": round(total_accepted / (args.measure_sweeps * L * L), 6),
                "mx": round(mx, 6),
                "my": round(my, 6),
                "abs_magnetization": round(float(np.mean(abs_ms)), 6),
                "energy_per_spin": round(float(np.mean(energies)), 6),
            },
        )


if __name__ == "__main__":
    main()