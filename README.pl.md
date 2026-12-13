[English](README.md) | [Polski](README.pl.md)

# Ekstraktor Punktów Szczytowych i Podstawy Słupów

Narzędzie automatycznie wyznacza współrzędne 3D punktu szczytowego (`top`) oraz punktu podstawy (`bottom`) dla każdego słupa na podstawie sklasyfikowanej chmury punktów LiDAR (`.las`/`.laz`) i warstwy wektorowej `.shp`. Wygenerowane punkty służą zarówno do kontroli poprawności klasyfikacji, jak i do obliczania wysokości konstrukcji oraz wychylenia (przechyłu) słupów.

## Przypisywane klasy punktów

* **Punkt szczytowy (`top`):**
  * `41` (`CLASS_TOP_LATTICE`) — wieża kratowa
  * `40` (`CLASS_TOP_NON_LATTICE`) — słup pojedynczy (`monopole`) lub portalowy / bramka H (`portal`)
* **Punkt podstawy (`bottom`):**
  * `42` (`CLASS_BASE_STRAIN`) — słup odporowo-narożny (`pylon_type == "ON"`)
  * `43` (`CLASS_BASE_SUSPENSION`) — słup przelotowy (`pylon_type == "P"` lub brak atrybutu)
  * *Uwaga:* Dla słupów zewnętrznych poza zakresem projektu (klasa wejściowa `46`) generowany jest wyłącznie punkt szczytowy.

## Logika wyznaczania geometrii i obliczenia

1. **Dopasowanie przestrzenne:** Dopasowuje każdy punkt z warstwy `vectors/*.shp` (`pylon_id`) do najbliższej chmury słupa (`CLASS_PYLON = 45` lub `CLASS_EXTERNAL_PYLON = 46`) w promieniu `SEARCH_RADIUS` (`8.0 m`).
2. **Wysokość i rzędna gruntu:** Całkowita wysokość wyliczana jest jako $h = z_{\text{top}} - z_{\text{ground}}$, gdzie $z_{\text{top}} = \max(z_{\text{pylon}})$, a $z_{\text{ground}}$ to minimalna rzędna gruntu (`klasa 2`) w promieniu `2.5 m` od wyznaczonej podstawy (z automatycznym rozszerzeniem do `6.0 m`, jeśli lokalnie brakuje punktów gruntu).
3. **Rozpoznawanie konstrukcji i wyznaczanie XY:** Analizuje wymiary prostopadłościanu 3D oraz gęstość punktów w środkowej sekcji słupa (`30%–60%` całkowitej wysokości), dobierając odpowiedni algorytm:

| Typ konstrukcji | Reguła rozpoznawania (sekcja 30%–60% wysokości) | Współrzędne szczytu (`tx, ty`) | Współrzędne podstawy (`bx, by`) |
| :--- | :--- | :--- | :--- |
| **Wieża kratowa** (`41`) | $\Delta x, \Delta y > 1.4\text{ m}$, gęstość 3D $\rho_{3\text{D}} > 2.5\text{ pkt/m}^3$, proporcja boków $< 1.8$ | Geometryczny środek obwiedni 2D (Bounding Box) górnej „czapki” ($z > z_{\text{top}} - 0.35\text{ m}$):<br>$\left(\frac{x_{\min}+x_{\max}}{2},\; \frac{y_{\min}+y_{\max}}{2}\right)$ | Geometryczny środek obwiedni 2D przekroju nóg na wysokości $30\%\text{–}50\%$ (ponad gęstą roślinnością przy gruncie) |
| **Słup portalowy / bramka H** (`40`) | Rozpiętość $> 1.8\text{ m}$ z dwoma rozdzielnymi skupiskami nóg ($\Vert{}c - c_{\text{ref}}\Vert{} > 0.6\text{ m}$) i pustą przestrzenią pośrodku ($\Vert{}c - c_{\text{ref}}\Vert{} < 0.35\text{ m}$) | Punkt środkowy pomiędzy medianami XY obu nóg w górnym plastrze $0.8\text{ m}$ | Dowiązane do geodezyjnego punktu wektorowego $(x_{\text{ref}}, y_{\text{ref}})$ |
| **Słup pojedynczy / pałkowy** (`40`) | Pojedynczy wąski trzon (przypadek domyślny) | Mediana XY z samej „czapki” wierzchołka ($z > z_{\text{top}} - 0.5\text{ m}$) ponad poprzecznikami | Dowiązane do geodezyjnego punktu wektorowego $(x_{\text{ref}}, y_{\text{ref}})$ |

### Obliczanie wychylenia (przechyłu) słupa
Ponieważ współrzędne `top` wyznaczane są bezpośrednio z geometrii wierzchołka chmury, a `bottom` z dolnej sekcji nóg (kratownice) lub geodezyjnego punktu posadowienia (słupy pojedyncze i portalowe — co uodparnia algorytm na gęstą roślinność przy ziemi), poziome wychylenie słupa wynosi:

$$\Delta_{\text{wychylenie}} = \sqrt{(x_{\text{top}} - x_{\text{bottom}})^2 + (y_{\text{top}} - y_{\text{bottom}})^2}$$

## Struktura danych wejściowych i wyjściowych

**Tryb pojedynczej linii lub wsadowy:** Narzędzie można uruchomić zarówno na folderze pojedynczej linii (np. `demo_lines/line_01_raw_clean`), jak i na folderze głównym zawierającym kilkadziesiąt podfolderów z liniami.

```text
<projekt_lub_folder_glowny>/
├── <linia_1>/
│   ├── point_clouds/        # Wejście: *.las / *.laz
│   ├── vectors/             # Wejście: *_pylons.shp
│   └── top_bottom_points/   # Wyjście (tworzone automatycznie):
│       ├── top_bottom_<kafelek>.las
│       └── pylon_heights.txt
└── <linia_2>/ ...
```

## Użycie

```bash
# Pojedyncza linia ze szczegółowymi logami w konsoli
python pylon_top_bottom_points/extract_top_bottom_points.py demo_lines/line_01_raw_clean --verbose

# Przetwarzanie wsadowe wielu linii naraz
python pylon_top_bottom_points/extract_top_bottom_points.py sciezka/do/wszystkich_linii
```