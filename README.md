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

## Plan zadań

Podział: **osoba A** — implementacja, **osoba B** — eksperymenty na Aresie i analiza wyników z użyciem gotowego kodu.

### Etap 0 — teoria (osoba A)
- [x] uzupełnić sekcję „Teoria”
- [x] ustalić zakres parametrów: rozmiary `L`, zakres `beta` (temperatur), liczba sweepów, liczba powtórzeń — wstępnie w `config.py`, do potwierdzenia na konsultacji

### Etap 1 — implementacja (osoba A)
- [x] `common.py`: siatka kątów (`float64`), ΔE dla nowego kąta, akceptacja `exp(-beta * ΔE)`, wektor magnetyzacji, energia na spin
- [x] `common.py`: nowe pola w CSV (np. `mx`, `my`, `|m|`, wielkość kroku)
- [x] `common.py`: wizualizacja kątów cykliczną mapą kolorów
- [ ] `sequential.py`: krok Metropolisa dla XY + parametr wielkości kroku w CLI
- [ ] strojenie wielkości kroku pod docelową akceptację (faza termalizacji)
- [ ] `parallel.py`: przejście na `float64` (halo, `Gather`), krok Metropolisa dla XY
- [ ] sprawdzenie zgodności wersji sekwencyjnej i równoległej na małej siatce
- [ ] przekazanie B: opis argumentów CLI i formatu CSV

### Etap 2 — eksperymenty (osoba B)
- [ ] dostosowanie `run_seq.sh` i `run_par.sh` do modelu XY
- [ ] dobór liczby sweepów termalizacji (kiedy energia/magnetyzacja się stabilizuje)
- [ ] średnia magnetyzacja `|m|` w funkcji `beta` dla kilku `L` — efekt skończonego rozmiaru (Mermin-Wagner)
- [ ] snapshoty siatki poniżej i powyżej przejścia BKT (wiry)
- [ ] pomiary skalowania: czas, przyspieszenie, efektywność, Karp-Flatt (`analytics.py`)
- [ ] wykresy fizyczne (`|m|(beta)`, energia) — rozszerzenie `analytics.py` lub osobny skrypt

### Etap 3 — podsumowanie (osoba B)
- [ ] interpretacja wyników i wnioski w README / sprawozdaniu

## Pytania na konsultacje

1. Zakres rozmiarów siatki — czy wystarczy 10, 20, 50, 100?
2. Zakres beta — pokazać obecny i ewentualnie zmienić.