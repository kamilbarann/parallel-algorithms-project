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


## Zmiany względem Isinga
- [ ] spin jako kąt i energia oparta na cosinusie różnicy kątów
- [ ] propozycja ruchu — nowy kąt zamiast obrotu, parametr wielkości kroku
- [ ] ΔE jest ciągła — zastąpienie tablicy pięciu progów 
- [ ] strojenie wielkości kroku pod oczekiwaną akceptację
- [ ] magnetyzacja jako wektor 
- [ ] Mermin-Wagner i przejście BKT — średnia magnetyzacja w 2D