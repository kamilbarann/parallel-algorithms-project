import sys

import numpy as np
from mpi4py import MPI

import common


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


def metropolis_step(local, L, acc, i, j, u):
    # i to wiersz lokalny (0 .. rows_local-1), w tablicy przesuniety o 1 przez halo.

    # Brak "% L" na wierszach - zawijanie przez wiersze halo 

    r = i + 1
    s = local[r, j]
    neighbour_sum = (
        local[r - 1, j]
        + local[r + 1, j]
        + local[r, (j - 1) % L]
        + local[r, (j + 1) % L]
    )
    k = s * neighbour_sum
    if common.accept(k, u, acc):
        local[r, j] = -s
        return True
    return False


def simulate(comm, local, rows_local, L, beta, sweeps, rng_idx, rng_acc):
    rank = comm.Get_rank() #numer procesu
    size = comm.Get_size() #ilosc procesow
    up = (rank - 1) % size #numer procesu powyżej
    down = (rank + 1) % size #numer procesu poniżej


    acc = common.acceptance_table(beta)


    #łączna praca taka jak sequential wiec per sweep musi byc proporcjonalnie mniejszy
    per_sweep = (L * L) // size
    accepted = 0

    for _ in range(sweeps):
        # rng_idx ma ten sam seed wszedzie, wiec zawsze beda wybierane te same pozycje na pasach
        rows = rng_idx.integers(0, rows_local, size=per_sweep)
        cols = rng_idx.integers(0, L, size=per_sweep)
        draws = rng_acc.random(per_sweep) #a to jest inne dla kazdego!

        for t in range(per_sweep):
            i = rows[t]

            #trzeba sie wymienić tylko gdy jest na brzegu i 
            if i == 0 or i == rows_local - 1:
                exchange_halo(comm, local, rows_local, up, down)
            accepted += metropolis_step(local, L, acc, i, cols[t], draws[t])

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
        local = np.empty((rows_local + 2, L), dtype=np.int8)

        local[1:rows_local + 1] = full[rank * rows_local:(rank + 1) * rows_local]


        #osobny indeks (WSPÓLNY) dla pozycji 
        rng_idx = np.random.default_rng(args.seed_idx)

        #OSOBNY indeks dla losowej liczby, robimy madrze bo dajemy seed i dodajemy unikalny rank
        rng_acc = np.random.default_rng(args.seed_acc + rank)

        up = (rank - 1) % size
        down = (rank + 1) % size

        #wymiana ramki halo w pierwszej iteracji 
        exchange_halo(comm, local, rows_local, up, down)



        comm.Barrier() #czekamy ładnie na inne procesy 
        t0 = MPI.Wtime() #pomiar czasu 
        accepted = simulate(comm, local, rows_local, L, beta, args.sweeps, rng_idx, rng_acc)
        comm.Barrier() #znowu czekamy na inne procesy, na najwolniejszy
        elapsed = MPI.Wtime() - t0



        #zbieramy accepte, sumujemy je i oddajemy zerowemu 
        total_accepted = comm.reduce(accepted, op=MPI.SUM, root=0) 
        
        #zbieramy wyniczki do jednej tablicy, offsetu juz nie bierzemy
        #ascontiguousarray -> elementy leżą w pamięci jednym nieprzerwanym ciągiem 
        #wycinek wierszy - contigous true 
        #wycinek kolumn FALSE 

        gathered = np.empty((L, L), dtype=np.int8) if rank == 0 else None

        #układanie jeden pod drugim 
        comm.Gather(local[1:rows_local + 1], gathered, root=0)

        if rank != 0:
            continue

        if args.save_image:
            common.save_image(
                gathered,
                f"plots/par/beta_{beta:g}_n_{size}.png",
                f"beta = {beta:g},  L = {L},  {args.sweeps} sweeps,  {size} proc",
            )

        common.append_row(
            args.results,
            {
                "version": "mpi",
                "processes": size,
                "L": L,
                "sweeps": args.sweeps,
                "beta": beta,
                "time_s": round(elapsed, 4),
                "accepted_frac": round(total_accepted / (args.sweeps * L * L), 6),
                "abs_magnetization": round(abs(common.magnetization(gathered)), 6),
                "energy_per_spin": round(common.energy_per_spin(gathered), 6),
            },
        )


if __name__ == "__main__":
    main()