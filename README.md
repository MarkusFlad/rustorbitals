# rustorbitals – Elektronendichte kleiner Moleküle in 3D

[![CI](https://github.com/MarkusFlad/rustorbitals/actions/workflows/ci.yml/badge.svg)](https://github.com/MarkusFlad/rustorbitals/actions/workflows/ci.yml)

**▶ Live im Browser: <https://markusflad.github.io/rustorbitals/>**

Interaktive 3D-Darstellung von Elektronendichte, Differenzdichte und
Molekülorbitalen für H₂, H₂O, NH₃, CH₄, C₂H₄, H₂CO, C₆H₆ und H₂SO₄, komplett in Rust gerechnet und als
WebAssembly im Browser ausgeführt. Keine Crates, kein wasm-bindgen: Die
Rust-Seite exportiert eine schlanke `extern "C"`-API, JavaScript kopiert nur
den Framebuffer ins Canvas und leitet Ereignisse weiter.

<p align="center">
  <a href="https://markusflad.github.io/rustorbitals/"><img src="docs/screenshots/app.png" width="720" alt="Die Webanwendung mit dem π-HOMO von Benzol"></a>
</p>

## Screenshots

Alle Bilder stammen direkt aus dem Rust-Renderer (`python3 tools/screenshots.py`).

| | | |
|:---:|:---:|:---:|
| ![H₂ Dichte](docs/screenshots/h2_density.png) | ![H₂ Differenzdichte](docs/screenshots/h2_difference.png) | ![H₂O HOMO](docs/screenshots/h2o_homo.png) |
| H₂: Elektronendichte (Heitler-London) | H₂: Differenzdichte – Bindungsladung rot | H₂O: 1b₁ (HOMO), freies Elektronenpaar |
| ![NH₃ HOMO](docs/screenshots/nh3_homo.png) | ![CH₄ Dichte](docs/screenshots/ch4_density.png) | ![C₂H₄ HOMO](docs/screenshots/c2h4_homo.png) |
| NH₃: freies Elektronenpaar (HOMO) | CH₄: Elektronendichte | C₂H₄: π-Bindung (HOMO) |
| ![H₂CO Differenzdichte](docs/screenshots/h2co_difference.png) | ![C₆H₆ Dichte](docs/screenshots/c6h6_density.png) | ![C₆H₆ HOMO](docs/screenshots/c6h6_homo.png) |
| H₂CO: Differenzdichte | C₆H₆: Elektronendichte | C₆H₆: π-Orbital (HOMO) |
| ![H₂SO₄ Dichte](docs/screenshots/h2so4_density.png) | ![H₂SO₄ Differenzdichte](docs/screenshots/h2so4_difference.png) | ![H₂SO₄ HOMO](docs/screenshots/h2so4_homo.png) |
| H₂SO₄: Elektronendichte | H₂SO₄: Differenzdichte – Schwefel gibt Ladung ab | H₂SO₄: freie Elektronenpaare am S=O-Sauerstoff (HOMO) |

## Physik

### H₂ – Modellwellenfunktionen mit Slater-1s-Orbitalen

Kerne auf der x-Achse bei ±R/2, atomare Einheiten (bohr).

| Modell | Wellenfunktion | Einteilchendichte ρ |
|---|---|---|
| Heitler-London | [a(1)b(2) + b(1)a(2)] / √(2(1+S²)) | (a² + b² + 2S·ab) / (1+S²) |
| Molekülorbital | σg = (a+b)/√(2(1+S)), doppelt besetzt | (a+b)² / (1+S) |

Standardwerte: variationell optimierte Parameter
(HL: ζ = 1,166, R = 1,406 a₀ nach Wang 1928; MO: ζ = 1,197, R = 1,385 a₀).
Im Orbitalmodus werden σg und σu* gezeigt.

### Alle anderen Moleküle – Hartree-Fock (RHF/STO-3G)

Eine vollständige, kleine Quantenchemie-Rechnung in Rust:

- `gaussian.rs`: kontrahierte kartesische Gauß-Funktionen, Ein-Elektronen-
  Integrale nach McMurchie-Davidson (plus langsame Referenz-ERIs für Tests)
- `eri.rs`: schnelle Zwei-Elektronen-Integrale über Schalen: vorab
  berechnete Hermite-Tabellen je Primitivpaar, eine R-Tabelle je
  Primitivquartett für alle Komponenten, Boys-Funktion mit Abwärtsrekursion,
  Primitiv- und Schwarz-Screening; schrittweise ausführbar
- `scf.rs`: Jacobi-Eigenlöser, symmetrische Orthogonalisierung,
  Roothaan-Hall-SCF mit DIIS
- `molecule.rs`: STO-3G-Daten für H, C, N, O, S, eingebaute Geometrien
  (experimentell), Referenzdichte freier Atome (Schalen in Aufbau-
  Reihenfolge orthogonalisiert, Grundzustandsbesetzung kugelgemittelt), Orbitalnamen
  (C₂v für Wasser, σ/π für ebene Moleküle, sonst durchnummeriert)

Geprüft gegen Literaturwerte (Eₕ):

| Molekül | Basisfunktionen | Energie | Rechenzeit nativ |
|---|---|---|---|
| H₂O | 7 | −74,9629 | 3 ms |
| NH₃ | 8 | −55,4540 | 6 ms |
| CH₄ | 9 | −39,7268 | 7 ms |
| H₂CO | 12 | −112,3538 | 16 ms |
| C₂H₄ | 14 | −77,0721 | 28 ms |
| C₆H₆ | 36 | −227,8906 | 0,8 s in 24 Schritten |
| H₂SO₄ | 31 | −689,2356 | 0,3 s in 9 Schritten |

Die STO-3G-Daten (H, C, N, O, S) stammen aus der
[Basis Set Exchange](https://www.basissetexchange.org/) (MolSSI, Daten aus
Gaussian 09). Schwefel hat eine zusätzliche 3sp-Schale; geprüft an H₂S
(−394,3115 Eₕ). Für H₂SO₄ gibt es keinen Literaturwert in dieser Basis, der
Wert dient in den Tests als Regressionswert. Die Geometrie ist die
Gasphasenstruktur aus Mikrowellenspektren (C₂-Symmetrie). Die
Elektronenzahl auf dem Gitter fällt bei H₂SO₄ um 0,5 % zu niedrig aus, weil
das Gitter das sehr kompakte 1s-Orbital des Schwefels nicht ganz auflöst.

Im Browser läuft die Rechnung in Schritten von je ca. 120 000
Primitivquartetten (`mol_compute_step`), damit die Seite reagiert und einen
Fortschrittsbalken zeigen kann. Bei Wasser lassen sich O–H-Abstand und
Bindungswinkel live verändern.

### Dargestellte Felder

- Dichte: Isoflächen bei 0,25 / 0,1 / 0,025 / 0,005 e/bohr³
- Differenzdichte ρ(Molekül) − ρ(freie Atome): rot Zunahme, blau Abnahme.
  H₂: relativ zum Maximum je Vorzeichen; Hartree-Fock-Moleküle: fest bei
  0,025 und 0,0075 e/bohr³, weil sonst die 2p-Umordnung direkt an den
  schweren Kernen dominiert
- Orbital ψ: Phase orange (+) / türkis (−), |ψ| = 0,15 und 0,06

## Aufbau

- `src/physics.rs` – H₂-Slater-Modelle
- `src/gaussian.rs`, `src/eri.rs`, `src/scf.rs`, `src/molecule.rs` – Hartree-Fock
- `src/lanes.rs` – Vier-Spur-Hilfsfunktionen und eine verzweigungsfreie
  `exp`-Näherung, die der Compiler in SIMD-Befehle übersetzt
- `src/volume.rs` – Gitter (96 Punkte auf 8 bohr, 56 im Entwurfsmodus,
  bei großen Molekülen auf 1,6 Mio. Punkte begrenzt),
  trilineare Interpolation, Gradient, Bounding-Box für Empty-Space-Skipping
- `src/render.rs` – Raymarcher: geschachtelte, beleuchtete, transparente
  Isoflächen und Kerne, Front-to-Back-Compositing; ausführlich beschrieben
  in [docs/RAYMARCHING.md](docs/RAYMARCHING.md)
- `src/lib.rs` – Zustand, Caching (SCF und Gitter) und FFI
- `src/bin/preview.rs` – native Vorschau als PPM mit Zeitmessung
- `www/` – `index.html`, `main.js` und `worker.js`

Die Bibliothek ist mit `#![warn(missing_docs)]` vollständig dokumentiert;
jede öffentliche Funktion beschreibt ihre Argumente (`cargo doc --open`).

## Mehrere Kerne

Im Browser teilen sich Web Worker die Arbeit: Jeder Worker hat eine eigene
Instanz des WebAssembly-Moduls. `main.js` übergibt ihnen den Zustand der
Ansicht und das Hartree-Fock-Ergebnis, lässt sie das Volumen in Schichten
berechnen, setzt die Schichten zusammen, verteilt das fertige Volumen und lässt
dann jeden Worker Streifen von Bildzeilen zeichnen. Die Aufgaben kommen aus
einer gemeinsamen Warteschlange, so bleiben auch die unterschiedlich schnellen
Kerne eines Handys ausgelastet. Die Auswahl „Cores“ schaltet zwischen allen
Kernen (bis zu 8) und einem Kern um.

Der Rust-Code selbst bleibt single-threaded und ohne browserspezifische Teile:
Er bietet nur Funktionen für Teilaufgaben (`Viewer::compute_layers`,
`Viewer::render_rows`, `Viewer::export_state`/`import_state`,
`Viewer::export_system`/`import_system`). Das funktioniert ohne
`SharedArrayBuffer` und damit ohne besondere Server-Header auf GitHub Pages,
und es hält den Weg zu einer DOS-Version offen, auf der man die Aufteilung
einfach weglässt. Ein Test (`shared_work_equals_serial`) teilt die Arbeit nativ
mit Threads auf getrennte Viewer auf und prüft, dass das Bild Byte für Byte dem
seriellen gleicht; der WASM-Smoke-Test prüft dasselbe mit zwei Instanzen des
echten Moduls.
- `tests/wasm_smoke.mjs` – Node-Test des WASM-Moduls (alle Moleküle, Energien, Bilder)
- `tools/screenshots.py` – erzeugt die Screenshots in `docs/screenshots/`
- `.github/workflows/ci.yml` – CI und Deployment auf GitHub Pages

## SIMD

Der Gitteraufbau – die Wartezeit beim Wechsel von Molekül oder Darstellung –
wertet die Felder vier Punkte gleichzeitig aus. Der Code ist dabei
gewöhnliches Rust über `[f32; 4]` (`src/lanes.rs`), kein handgeschriebener
SIMD-Code: LLVM macht daraus 128-Bit-Vektorbefehle, im Browser WebAssembly
`simd128`, nativ SSE, und unter DOS bliebe es normaler skalarer Code. Weil
Rust Gleitkomma-Operationen weder umordnet noch zusammenfasst, rechnet jede
Spur exakt dasselbe wie die skalare Schleife.

`exp` gibt es nicht als Vektorbefehl, und der Bibliotheksaufruf verhindert
die Vektorisierung. Deshalb ersetzt eine eigene Näherung (Cody-Waite-
Reduktion, Polynom 6. Grades, Exponent direkt in die Bits geschrieben,
relativer Fehler unter 3·10⁻⁷) die Funktion in den heißen Schleifen.

`build.sh` und die CI bauen zwei Module: `rustorbitals.wasm` (läuft überall)
und `rustorbitals_simd.wasm` (mit `-C target-feature=+simd128`). Die Seite
prüft beim Start mit einem winzigen Testmodul, ob der Browser SIMD kann, und
lädt dann das passende; unter „Engine“ steht, was läuft. Der Smoke-Test
prüft in der CI, dass beide Module Byte für Byte dieselben Bilder liefern.

Gemessen nativ (SSE, ein Kern) wurde der Gitteraufbau 1,5- bis 3-mal
schneller, z. B. Benzol-Dichte 529 → 235 ms; im Browser zeigt der Smoke-Test
in der CI die Zeiten beider Module. Das Raymarching beim Drehen ist bewusst
nicht vektorisiert (siehe [docs/RAYMARCHING.md](docs/RAYMARCHING.md)).

## Bauen und starten

```sh
rustup target add wasm32-unknown-unknown   # einmalig
./build.sh
python3 -m http.server -d www 8000          # dann http://localhost:8000
```

Tests, native Vorschau und WASM-Smoke-Test:

```sh
cargo test --release
cargo run --release --bin preview /tmp
node tests/wasm_smoke.mjs www/rustorbitals.wasm www/rustorbitals_simd.wasm
```

## CI und GitHub Pages

Der Workflow `.github/workflows/ci.yml` prüft bei jedem Push und Pull
Request:

- **Rust:** `cargo fmt`, `clippy -D warnings`, `cargo doc`, alle Tests und
  ein nativer Render aller Moleküle (Bilder als Artefakt `native-frames`)
- **WebAssembly:** Build für `wasm32-unknown-unknown`, einmal normal und
  einmal mit SIMD, Smoke-Test beider Module in Node
  (lädt das Modul ohne Imports wie die Webseite, rechnet alle Moleküle und
  vergleicht die Energien mit den STO-3G-Literaturwerten, prüft außerdem die
  Aufteilung auf zwei Instanzen gegen das serielle Bild und vergleicht die
  Bilder beider Module), Syntaxcheck von
  `main.js` und `worker.js`, Zusammenstellen der Seite

Bei einem Push auf den Default-Branch wird die Seite mit dem frisch gebauten
`rustorbitals.wasm` und `rustorbitals_simd.wasm` auf GitHub Pages veröffentlicht. Die `.wasm`-Dateien werden nicht
committet (`.gitignore`). Einmalig nötig: *Settings → Pages → Source:
„GitHub Actions“*.

Die Ansicht passt sich der Fenstergröße an: Auf breiten Bildschirmen stehen
die Regler neben dem Bild, auf schmalen darunter. Die Renderauflösung folgt
der Größe des Bildbereichs (auch auf High-DPI-Displays), ist aber auf
360 000 Pixel begrenzt, damit ein Bild schnell bleibt; der Browser skaliert
es weich hoch. Während des Drehens wird je nach Einstellung „While rotating“
mit 3×3-Pixelblöcken (Standard), 2×2-Blöcken oder in voller Auflösung gerendert
(die Wahl merkt sich der Browser), beim Ziehen eines
Reglers zusätzlich auf dem groben Gitter; nach dem Loslassen folgt das volle Bild.
