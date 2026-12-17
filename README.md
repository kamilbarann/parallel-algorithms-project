# Algorytmy równoległe - Model XY

> ***Obecny stan repozytorium to kopia kodu z laboratorium 7 — model Isinga. Docelowo kod zostanie przerobiony na model XY.***

Model XY stanowi uogólnienie modelu Isinga, w którym klasyczny spin jest traktowany jako magnes mogący przyjmować dowolną pozycję w przestrzeni i nie jest ograniczony tylko do stanów ±1.

**Zadanie:** wzorując się na modelu Isinga, przygotować równoległą implementację algorytmu symulującego model XY w dwóch wymiarach i wykorzystać ją do wyznaczenia średniej magnetyzacji.

## Środowisko

Obliczenia prowadzone na **CPU klastra Ares** (Cyfronet AGH). Zrównoleglenie przez MPI (`mpi4py`), zadania zlecane przez SLURM.


## Model Isinga — algorytm Metropolisa

Implementacja prostej wersji Modelu Isinga: 
  
Dana jest tablica NxN. Każdy element to 1 lub -1, początkowo elementy są losowe.
 
1. Wybieramy losowo jeden element i chcemy zmienić go na odwrotny — jeśli -1 to +1, jeśli +1 to -1.
2. Patrzymy na sąsiadów tego elementu i liczymy, która liczba przeważa (czy jest więcej -1 niż 1 czy na odwrót, a może po równo).
3. Jeśli zmieniona liczba jest zgodna z większością, na pewno ją zostawiamy — tak samo wtedy, gdy sąsiadów jest po równo.
4. Jeśli zmieniona liczba jest przeciwna niż większość jej sąsiadów, losujemy czy zostawiamy ten obrót, czy może go odwołujemy.

Wynik losowania zależy od: 
- parametru beta. Jeśli beta jest duże, prawie na pewno odrzucimy obrót. Dla małych beta jest szansa, że obrót zostanie zachowany mimo faktu, że nie jest zgodny z sąsiadami.
- Od tego, jak bardzo spadła zgodność. Element może iść przeciw trzem sąsiadom z czterech albo przeciw wszystkim czterem — ten drugi przypadek będzie miał mniejszą szansę akceptacji obrotu. 

Powtarzamy ten proces bardzo dużo razy (1000-10 000 sweeps) i otrzymujemy tablicę, która przestała zmieniać swój ogólny wygląd. Pojedyncze elementy dalej się przewracają. 

## Metryki

`T_1` to czas wersji sekwencyjnej, `T_P` czas wersji równoległej na `P` procesach.

**Czas wykonania** — `T_P`, zysk z dokładania procesów 

**Przyspieszenie** — `S(P) = T_1 / T_P`, jak duży jest zysk czasowy, ideałem jest `S = P`, czyli prosta `y = x`.

**Efektywność** — `E(P) = S(P) / P`, jak dobrze wykorzystany jest pojedynczy proces. Spada zawsze, gdy przyspieszenie rośnie wolniej niż liniowo.

**Metryka Karpa-Flatta** — `e(P) = (1/S − 1/P) / (1 − 1/P)`

Eksperymentalnie wyznaczona część sekwencyjna. Oddziela przyczyny słabego skalowania: `e` stałe oznacza nieusuwalną część nierównoległą (prawo Amdahla), `e` rosnące — narzut, który sam rośnie z liczbą procesów. Niezdefiniowana dla `P = 1`.


## Teoria

![alt text](image.png)

| | Ising | XY |
|---|---|---|
| spin | wektor jednostkowy, 2 dozwolone kierunki: $\{0, \pi\}$ | wektor jednostkowy, dowolny kierunek na płaszczyźnie |
| zapis w kodzie | $\sigma = \pm 1$, `int8` | kąt $\theta \in [0, 2\pi)$, `float64` |
| zgodność dwóch sąsiadów | $\sigma_i \sigma_j$ | $\cos(\theta_i - \theta_j)$ |
| możliwe wartości zgodności | $+1$ albo $-1$ | ciągła skala od $-1$ do $+1$ |
| energia pary | $-J\,\sigma_i\sigma_j$ | $-J\cos(\theta_i - \theta_j)$ |
| liczba możliwych ruchów | 1 | nieskończenie wiele |
| jak powstaje kandydat | $\sigma' = -\sigma$, wymuszone | $\theta' = \theta + \delta$, $\delta$ jednostajne z $[-\Delta, \Delta]$ |
| parametr do dobrania | brak | $\Delta$ — wielkość kroku |
| co decyduje o akceptacji | $\Delta E$ z tablicy 5 progów | $\Delta E$ liczone z cosinusów |
| magnetyzacja | $m = \frac{1}{N}\sum_i \sigma_i$, liczba z $[-1, 1]$ | $m = (m_x, m_y)$, wektor; raportujemy $\lvert m\rvert \in [0, 1]$ |

## Energia

### Oznaczenia

$\langle i,j\rangle$ - suma po parach sąsiadów

$J$ - **stała sprzężenia**, przyjmujemy $J = 1$.
$J$ i $\beta$ wchodzą do reguły akceptacji wyłącznie jako iloczyn $\beta J$ — para $(J=2,\ \beta=0{,}5)$ daje te same wyniki co $(J=1,\ \beta=1)$. Ustalenie $J = 1$ oznacza mierzenie energii w jednostkach $J$ i usuwa jeden zbędny parametr, pozostawiając do modyfikacji jedynie $\beta$.

Suma po wszystkich parach sąsiadów:

$$E_{\text{Ising}} = -\sum_{\langle i,j\rangle} \sigma_i \sigma_j$$

$$E_{\text{XY}} = -\sum_{\langle i,j\rangle} \cos(\theta_i - \theta_j)$$

## Zmiana energii

Oznaczenia: $\theta$ to kąt obecny, $\theta'$ proponowany, $\theta_k$ to kąt $k$-tego sąsiada.

$$\Delta E_{\text{Ising}} = \sum_{k=1}^{4}\Big[\sigma\sigma_k - (-\sigma)\sigma_k\Big] = 2\sigma\sum_{k=1}^{4}\sigma_k$$

$$\Delta E_{\text{XY}} = \sum_{k=1}^{4}\Big[\cos(\theta - \theta_k) - \cos(\theta' - \theta_k)\Big]$$

W Isingu $\Delta E$ przyjmuje jedynie 5 wartości: $\{-8, -4, 0, 4, 8\}$.
W XY jest to dowolna liczba rzeczywista z przedziału $[-8, 8]$, więc nie istnieją naturalnie wyznaczone progi. 

## Strojenie $\Delta$

Skrajny przypadek $\Delta = \pi$ daje nowy kąt całkowicie losowy, niezależny od obecnego.

Niska temperatura, siatka uporządkowana:

- duże $\Delta$ → mała szansa na przyjęcie obrotu → symulacja zamarza
- małe $\Delta$ → wysoka akceptacja → potrzeba więcej kroków

$\Delta$ decyduje wyłącznie o **tempie**, w jakim symulacja przechodzi przez przestrzeń stanów. Cel: kompromis, czyli strojenie $\Delta$ pod akceptację w okolicach 30-50%.

**Symetria propozycji.** Prawdopodobieństwo zaproponowania $\theta'$ z $\theta$ równa się prawdopodobieństwu zaproponowania $\theta$ z $\theta'$. 

**Jak stroić.** Co kilkadziesiąt zamiatań w fazie termalizacji sprawdzamy zmierzoną akceptację i korygujemy:

- akceptacja powyżej celu → $\Delta \mathrel{*}= 1{,}1$
- akceptacja poniżej celu → $\Delta \mathrel{/}= 1{,}1$

z ograniczeniem $\Delta \in (0, \pi]$.

**Strojenie kończymy przed fazą pomiarową.**

**$\Delta$ zależy od temperatury.** W wysokiej temperaturze przechodzi niemal wszystko, więc $\Delta$ może być duże; w niskiej musi zmaleć. Przy przebiegu po temperaturach każda wartość $\beta$ dostaje własne $\Delta$.

**W wersji MPI** wszystkie procesy używają jednego wspólnego $\Delta$, więc do jego korekty potrzebna jest akceptacja zsumowana po wszystkich procesach (`Allreduce`), a nie lokalna.

## Mermin-Wagner — średnia magnetyzacja w 2D

**Twierdzenie Mermina-Wagnera.** W dwóch wymiarach układ o ciągłej symetrii nie wykazuje spontanicznego namagnesowania w żadnej dodatniej temperaturze. W granicy $L \to \infty$ zachodzi $\langle|m|\rangle = 0$ dla każdego $T > 0$.

Magnetyzacja - każdy wektor jednostkowy wskazuje na (x,y). Magnetyzacja to wektor, średnia wszystkich x i średnia wszystkich y. 

Ciągła symetria: 

W XY: obróć każdy spin o ten sam kąt $\alpha$. Energia zależy od $\cos(\theta_i - \theta_j)$, a dodanie $\alpha$ do obu kątów nie zmienia różnicy, więc energia jest stała. Takich przekształceń jest nieskończenie wiele i tworzą ciągłą rodzinę: $\alpha$ może być dowolną liczbą rzeczywistą, przesuwaną płynnie od zera.

Ising ma symetrię dyskretną (odwrócenie każdego pola).

Spontaniczne namagnesowanie - niezwiązane z zewnętrzną siłą wybranie jednego kierunku i dostosowanie do niego całego układu. 

W XY porządek istnieje wyłącznie w $T = 0$, a znika dla każdej dodatniej temperatury, choćby dowolnie małej (mimo, że lokalnie układ wciąż wygląda na uporządkowany)

BKT to przejście Berezinskiego–Kosterlitza–Thoulessa, czyli przejście fazowe w modelu XY w 2D. Nie pojawia się w nim zwykła magnetyzacja, co zgadza się z Merminem-Wagnerem. W siatce tworzą się wiry: miejsca, wokół których spiny obracają się o pełne 360°.

Poniżej T_BKT (β > 1.12) wiry występują w ściśle związanych parach wir–antywir. Spiny są uporządkowane na dużą odległość, choć nie w nieskończoność. Na skończonej siatce widać więc wyraźne |m|, które powoli maleje ze wzrostem L.
Powyżej T_BKT (β < 1.12) wiry są swobodne i rozbijają porządek. |m| szybko spada prawie do 0.

## Podział eksperymentów

**Fizyka — `sequential.py` (`run_seq.sh`)**, z termalizacją i strojeniem delty:
- wyznaczenie delty dla każdej bety
- wykresy wektorów, snapshoty ewolucji
- średnia magnetyzacja |m| i energia w funkcji beta (temperatury) dla kilku L

**Skalowanie — `sequential.py` i `parallel.py` (`run_par.sh`)**, bez termalizacji i strojenia (`--no-tune`), żeby każdy przebieg robił tę samą pracę:
- czas, przyspieszenie, efektywność, Karp-Flatt w zależności od liczby procesów

`parallel.py` potrafi zapisać wykres wektorów — przydaje się tylko do sprawdzenia, czy daje to samo co wersja sekwencyjna.

## Plan zadań

Podział: **osoba A** — implementacja, **osoba B** — eksperymenty na Aresie i analiza wyników z użyciem gotowego kodu.

### Etap 0 — teoria (osoba A)
- [x] uzupełnić sekcję „Teoria”
- [x] ustalić zakres parametrów: rozmiary `L`, zakres `beta` (temperatur), liczba sweepów, liczba powtórzeń — wstępnie w `config.py`, do potwierdzenia na konsultacji

### Etap 1 — implementacja (osoba A)

#### `common.py`
- [x] siatka kątów z `[0, 2π)`, `float64`
- [x] `delta_energy` — ΔE z cosinusów po czterech sąsiadach
- [x] `accept(dE, u, beta)` — `exp(-beta * ΔE)` liczone na bieżąco, usunięta tablica progów
- [x] `magnetization` zwraca wektor `(mx, my)`
- [x] `energy_per_spin` z cosinusem różnicy kątów
- [x] wizualizacja kątów cykliczną tęczową mapą `hsv` (`save_image`, `save_panel`)
- [x] `save_image` — wykres wektorów, kolor = kąt (zastąpił kolorowy wykres siatki z pikseli)
- [x] pola w CSV: `therm_sweeps`, `measure_sweeps`, `delta`, `mx`, `my`
- [x] `build_parser`: domyślne wartości z `config.py`, `--sweeps` zastąpione przez `--therm-sweeps` i `--measure-sweeps`, nowe `--measure-every`, `--no-tune` (delta stała = `DELTA_INIT`), `--save-image`

#### `sequential.py`
- [x] krok Metropolisa dla XY: nowy kąt `(θ + δ) mod 2π`, `δ` z `[-delta, delta]` losowane z `rng_acc`
- [x] podział na fazę termalizacji i fazę pomiarową
- [x] `abs_magnetization` i `energy_per_spin` jako średnie z fazy pomiarowej, akceptacja tylko z fazy pomiarowej
- [x] zapis wykresu wektorów (`--save-image`)
- [x] strojenie `delta` w fazie termalizacji (wyłączane przez `--no-tune`), `tune_delta` w `common.py`
- [x] `--trace PLIK` — zapis |m|, energii i delty co `measure_every` zamiatań, także w rozgrzewce (wykres w czasie)

#### `parallel.py`
- [x] `local` i `gathered`: `int8` → `float64`
- [x] `metropolis_step` dla XY, jak w `sequential.py` (sąsiedzi z wierszy halo)
- [x] `simulate`: parametr `delta`, zmiany kąta z `rng_acc` (różne dla każdego procesu)
- [x] fazy termalizacji i pomiarów jak w `sequential.py`
- [x] pomiary |m| i energii w trakcie: wymiana halo, lokalne sumy (`local_sums`) + `reduce` na proces 0 zamiast `Gather` całej siatki
- [x] wiersz CSV z nowymi polami, `--save-image` na procesie 0
- [x] strojenie `delta`: akceptacja sumowana po procesach (`allreduce`), jedna wspólna `delta`
- [x] czas: suma czasów samej symulacji, maksimum po procesach

#### `run_seq.sh` i `run_par.sh`
- [x] nazwy zadań `ising_*` → `xy_*`
- [x] `--sweeps` → `--therm-sweeps` / `--measure-sweeps` albo pominięcie i domyślne z `config.py`
- [x] `run_seq.sh`: pętla po rozmiarach z configu, np. `for L in $(python -c "import config; print(*config.LATTICE_SIZES)")`; `--save-image`
- [x] `run_par.sh`: `--L` = `SCALING_L`, `--betas` = `SCALING_BETA`, `--therm-sweeps 0 --measure-sweeps` = `SCALING_SWEEPS`, `--no-tune`, żeby każdy przebieg robił tę samą pracę
- [x] `run_par.sh`: lista procesów i liczba powtórzeń z configu (`PROCESSES`, `REPEATS`); `#SBATCH --ntasks` nie czyta configu, musi zostać wpisane ręcznie (= max z `PROCESSES`)

### Etap 2 — eksperymenty (osoba B)

#### 1. Przygotowanie
- [ ] `git pull`, przeczytać całe README (teoria, podział eksperymentów, plan) i `config.py`
- [ ] z dużymi przebiegami poczekać na odpowiedzi z konsultacji (zakres beta, rozmiary L)

#### 2. Krótki test na Aresie — czy wszystko się uruchamia (moduły, MPI, zapis CSV i wykresów)

Najpierw moduły jak w `run_seq.sh`, potem w zadaniu interaktywnym albo krótkim skrypcie SLURM.

Wersja sekwencyjna:
```bash
python sequential.py --L 10 --therm-sweeps 100 --measure-sweeps 200 --betas 0.5 2.0 \
    --save-image --results results/test.csv
```

Wersja równoległa (2 procesy):
```bash
srun --mpi=pmix -n 2 python parallel.py --L 10 --therm-sweeps 100 --measure-sweeps 200 --betas 0.5 2.0 \
    --save-image --results results/test.csv
```
- [ ] oba polecenia działają, w `results/test.csv` są wiersze `seq` i `mpi`, w `plots/seq/` i `plots/par/` są wykresy

#### 3. Zgodność wersji sekwencyjnej i równoległej

Ta sama siatka i te same bety, domyślna rozgrzewka i strojenie, wersja równoległa na 2 i 4 procesach:
```bash
OPTS="--L 20 --betas 0.5 1.1 2.0 --save-image --results results/compare.csv"
python sequential.py $OPTS
srun --mpi=pmix -n 2 python parallel.py $OPTS
srun --mpi=pmix -n 4 python parallel.py $OPTS
```
- [ ] w `results/compare.csv` dla każdej bety porównać `abs_magnetization`, `energy_per_spin`, `delta`, `accepted_frac` między `seq` i `mpi` — mają być podobne (nie identyczne, każda wersja ma inne liczby losowe)
- [ ] porównać wykresy z `plots/seq/` i `plots/par/` — podobny charakter (uporządkowana siatka przy beta 2.0, chaos przy 0.5)

#### 4. Długość rozgrzewki
```bash
python sequential.py --L 50 --betas 0.5 1.1 2.0 --trace results/trace.csv --results results/test.csv
```
Wykresy z `results/trace.csv`:
- [ ] **|m| od numeru zamiatania** — oś X: `sweep`, oś Y: `abs_magnetization`, osobna linia (kolor) dla każdej bety, pionowa przerywana linia na `THERM_SWEEPS`
- [ ] **energia od numeru zamiatania** — oś X: `sweep`, oś Y: `energy_per_spin`, jak wyżej
- [ ] **delta od numeru zamiatania** — oś X: `sweep`, oś Y: `delta`, jak wyżej; widać strojenie w rozgrzewce i stałą deltę w pomiarach
- [ ] odczytać, po ilu zamiataniach |m| i energia przestają dryfować i tylko fluktuują; jeśli później niż `THERM_SWEEPS` — zwiększyć w `config.py`

#### 5. Właściwe przebiegi
```bash
sbatch run_seq.sh
```
→ `results/seq.csv`, wykresy wektorów i snapshoty w `plots/seq/`
```bash
sbatch run_par.sh
```
→ `results/scaling.csv`
```bash
python analytics.py
```
→ czas, przyspieszenie, efektywność, Karp-Flatt w `plots/analysis/`
- [ ] wszystkie trzy wykonane

#### 6. Wykresy fizyczne (nowy skrypt, dane z `results/seq.csv`)
- [ ] **|m| od beta** — oś X: `beta`, oś Y: `abs_magnetization` (0–1), osobna linia dla każdego L (od jasnego dla małego L do ciemnego dla dużego), punkty pomiarowe zaznaczone, pionowa przerywana linia na beta_BKT ≈ 1.12. Oczekiwane: przy małej beta |m| bliskie 0, przy dużej bliskie 1, a linie dla większych L leżą niżej (Mermin-Wagner)
- [ ] **|m| od L** — oś X: `L`, oś Y: `abs_magnetization`, obie osie logarytmiczne, osobna linia dla kilku bet powyżej przejścia (np. 1.3, 1.5, 2.0). Oczekiwane: powolny spadek |m| ze wzrostem L — w skali log-log mniej więcej prosta
- [ ] **energia od beta** — oś X: `beta`, oś Y: `energy_per_spin`, osobna linia dla każdego L, kolory jak w |m| od beta. Oczekiwane: spadek w stronę −2 przy dużej beta, linie dla różnych L prawie się pokrywają
- [ ] **delta od beta** — oś X: `beta`, oś Y: `delta`, osobna linia dla każdego L. Pokazuje wynik strojenia: duża delta (do π) przy małej beta, mała przy dużej

### Etap 3 — podsumowanie (osoba B)
- [ ] wybrać najbardziej informatywne wykresy: fizyczne z kroku 6, skalowanie z `analytics.py`, wykresy wektorów dla kilku bet (np. 0.5, 1.1, 2.0)
- [ ] interpretacja wyników:
  - Mermin-Wagner — czy |m| maleje ze wzrostem L
  - przejście BKT — gdzie |m| zmienia się najszybciej; na wykresach wektorów przy niskiej i wysokiej becie widać wiry (punkt, wokół którego wektory obracają się o pełne 360°, spotykają się w nim wszystkie kolory)
  - skalowanie — przyspieszenie, efektywność i Karp-Flatt, co ogranicza zysk z dokładania procesów
- [ ] przedstawić wykresy z opisem w sekcji „Wyniki” na końcu README

## Pytania na konsultacje

1. Zakres rozmiarów siatki — czy wystarczy 10, 20, 50, 100? NIE, zrobić od 128 do 1024 
2. Zakres beta — pokazać obecny i ewentualnie zmienić. ZOBACZYĆ dla dwóch, chcemy mieć dwa kompletnie różne zachowania, może trzecią koło 1 
3. Docelowa akceptacja przy strojeniu delty — przyjęliśmy 40% (z przedziału 30–50%), czy to dobry wybór? TAK, może być 40 % 

+ legenda w wykresach 

## Wyniki

