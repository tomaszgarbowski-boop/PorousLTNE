# PorousLTNE — MATLAB, wyniki i ponowne uruchomienie

Wersja 0.2.1-rc1 została uruchomiona 4 grudnia 2026 r. w MATLAB R2024a Update 8
na Windows 11 Home, Intel Core Ultra 9 185H, 32 GB RAM. Wszystkie 18 grup testów
przeszło. Wyniki, log, dane i edytowalne rysunki znajdują się w osobnym ZIP-ie
MATLAB_evidence. Pliki .m nie zostały zmienione po tej kampanii.

## Uruchomienie
Rozpakuj folder PorousLTNE. W MATLAB Current Folder wybierz katalog, w którym
znajduje się startup_porousltne.m. Wpisz startup_porousltne, a następnie np.:

```matlab
[p,s,o] = demo_case('phase_cycle',40);
out = plt.simulate(p,s,o);
plt.plotResult(out);
```

Pełna kampania: report = run_review_revision(hardware), gdzie hardware jest
strukturą z polami os, cpu i ramGB odpowiadającymi komputerowi nowego wykonania.
Skrypt nadpisuje własne results/ i figures/, więc zachowaj archiwum wyników
referencyjnych oddzielnie. Nie trzeba powtarzać obliczeń tylko z powodu poprawy
tekstu lub dokumentacji; zmiana kodu wymaga odpowiedniej ponownej weryfikacji.

## Odczyt wyników
Po skopiowaniu results/ z archiwum dowodowego do folderu programu:

```matlab
load('results/MATLAB_review_report.mat','report','runs');
report.regression.testGroups
report.mesh.heating.timings
report.diagnostics.oxygen_limited
openfig('figures/fig5_oxygen.fig');
```

Do openfig skopiuj również folder figures/. FIG są edytowalne; PDF są wektorowe.
Nie należy mylić wartości diagnostics obliczanych na końcu całego przebiegu
z niektórymi polami out.metrics raportowanymi w chwili zdarzenia aktywacji.
Bilans całego przebiegu wykorzystuje out.y(end,end-6:end). Siedem całek opisano
w docs/model.md. Błąd bilansu numerycznego nie jest błędem modelu fizycznego.

## Aktualizacja GitHub
Pełna instrukcja po polsku jest dołączona do pakietu jako osobny plik Word.
Wersja skrócona: docs/release.md. Wgrywasz zawartość folderu PorousLTNE do katalogu
głównego repozytorium. Dwa ZIP-y z release_assets dodajesz jako zasoby nowego
release v0.2.1-rc1. Dokumentów manuskryptu i odpowiedzi nie dodawaj do repozytorium.
