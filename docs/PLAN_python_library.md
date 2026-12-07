# Plan: Code Review addgrib und Python-Bibliothek

Stand 07.12.2026. Noch nicht begonnen.

## 1. Code Review (`src/`)

Erste Befunde, noch nicht behoben:

- **`trigger.c` ändert das Eingabe-Array:** `RH_arr3d` wird in place auf ≥ 0,01 gesetzt.
- **Speicherlecks:** `malloc` ohne `free` in `trigger.c` (ganzes 3-D-Feld), `symbol_ww.c` (3 Felder) und
  `temponheights.c`, bei jedem Aufruf. Mehrfach `sizeof(float*)` statt `sizeof(float)`.
- **`trigger.c` liest möglicherweise uninitialisierte Werte:** Der Taupunkt der obersten Fläche wird nie berechnet,
  aber gelesen. `ppaus` bleibt undefiniert, wenn `qstt >= qs` nie erfüllt ist.
- **`symbol_ww.c`:** `return SYMB, WW;` gibt einen `int*` als `float*` zurück.
- **Doppelte Symbole:** `es`, `Tw`, `L`, `cp`, `eps`, `e0` in `snowline.c` und `trigger.c`; `max`/`min` global in
  `visibility.c`. Das geht nur dank `-Wl,--allow-multiple-definition`; welche Version gewinnt, hängt von der
  Reihenfolge beim Linken ab.
- **Uneinheitliche Schnittstellen:** Druck in `snowline` als `int64`, in `trigger` als `float`. Indexreihenfolge
  `i*ny+j` (snowline, temponheights) gegenüber `b*nx+a` (trigger).
- **Implizite Deklarationen:** `showalter_` in `showalter.c`, `make_symbol_and_ww_` in `symbol_ww.c`.
- **Altlasten:** `sum.c` (Test-Rest), `func_show.f` und `func_show.f90` doppelt, `exit(0)` nach `return`,
  `src_gribex/` und `gribw/` (2,5 MB alter GRIBEX/GRIB1-Code, für `addgrib.so` nicht gebraucht).
- **`snowline_v0` (bisheriger operationeller Code):** Sind T- und Tw-Kriterium beide erfüllt, wird immer die T-Grenze
  genommen; der vorgesehene Mittelwert wird nie erreicht. Ist die oberste Fläche wärmer als 1,5 °C, wird über das
  Array hinaus gelesen. In v2/v3 behoben.

Ergebnis: Review-Dokument, ca. 1 Stunde.

## 2. Neues Repo als Python-Bibliothek

**Weg A (empfohlen): alles in Python neu, mit NumPy und Numba.** Kein C/Fortran, keine Intel-Module, installierbar
mit `pip install`.

| Routine | Quelle | Aufwand |
|---|---|---|
| visibility | `visibility.c` | einfach |
| temponheights | `temponheights.c`, `VertIntpolLinExtra.f90` | einfach |
| showalter | `showalter.c`, `func_show.f90` | einfach |
| trigger | `trigger.c` | mittel |
| snowline v0/v2/v3 | `snowline.c` | mittel |
| symbol / ww | `symbol_ww.c`, `make_symbol_and_ww.f90` (360 Zeilen Entscheidungslogik) | am meisten |

**Weg B:** C/Fortran behalten und mit meson-python oder f2py als Paket bauen. Schneller fertig, der Compiler-Aufwand
bleibt.

### Aufwand (Weg A)

| Schritt | Aufwand |
|---|---|
| Port aller Routinen, Paketstruktur (`pyproject.toml`, Tests, README) | 1–2 Claude-Sitzungen |
| Referenztests: Python gegen die alte `addgrib.so` auf Zufallsfeldern | in der Sitzung (gcc/gfortran) |
| Prüfung mit echten C-LAEF-Feldern auf ATOS | ½–1 Tag bei uns |

## Offene Punkte vor dem Start

1. Python-Wrapper, der heute `addgrib.so` aufruft (nicht in diesem Repo): Array-Formen, Einheiten, welche Funktionen
   genutzt werden.
2. Soll die Bibliothek auch GRIB lesen/schreiben oder nur rechnen?
3. Leeres neues Repo anlegen, z. B. `ChristophW-ZAMG/arome_addgrib_py`.
4. Entscheidung Weg A oder B.
