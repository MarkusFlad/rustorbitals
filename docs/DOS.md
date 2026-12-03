# rustorbitals für DOS

Die DOS-Version zeigt dieselben 16 Moleküle mit denselben drei Feldern wie die
Webanwendung – berechnet von derselben Rust-Bibliothek, nur ohne `std`, im
32-Bit-Protected-Mode und im VGA-Modus 13h (320×200 Pixel, 256 Farben).

## Bedienung

```
ORBITALS          interaktiv
ORBITALS /D       Demonstration: H₂, H₂O, Cyclopropan, Ethen, dann zurück nach DOS
ORBITALS /?       Hilfe
SET ORBITALS=D    dasselbe wie /D
```

| Taste            | Wirkung                                        |
|------------------|------------------------------------------------|
| Pfeiltasten      | drehen                                         |
| `+` `-`          | zoomen                                         |
| Bild↓ / Bild↑    | nächstes / vorheriges Molekül                  |
| `M`              | Dichte → Differenzdichte → Orbital             |
| `O` / `P`        | nächstes / vorheriges Orbital                  |
| `R`              | Ansicht zurücksetzen                           |
| `H`              | Hilfe ein/aus                                  |
| `Esc`            | beenden                                        |

Oben stehen Molekül, Feld, Orbitalname, Orbitalenergie und HOMO/LUMO bzw.
während der Rechnung ein Fortschrittsbalken; unten die Legende mit Farbe,
Symbol und Namen der Elemente. Beim Beenden gibt das Programm für jedes
berechnete Molekül die Hartree-Fock-Energie und die Zahl der Iterationen aus.

Voraussetzungen: Pentium oder neuer (der Code ist für den
Pentium-Befehlssatz übersetzt, x87-FPU), VGA, mindestens 6 MB Extended Memory
(mit HIMEM.SYS oder ohne), DOS im Real Mode – also ohne EMM386, QEMM oder
Windows-DOS-Box. In DOSBox: `dosbox -conf dosbox.conf` im entpackten Ordner.

## Aufbau

```
ORBITALS.COM  (stub.asm, 16 Bit)
  ├─ lädt ORBITALS.BIN ins Extended Memory (XMS oder INT 15h)
  ├─ nimmt sich so viel Extended Memory wie möglich (bis 60 MB)
  ├─ VGA-Modus 13h, GDT mit flachen 4-GB-Segmenten ab der Ladeadresse
  └─ springt in den Protected Mode ──┐
                                     ▼
ORBITALS.BIN  (32 Bit, flaches Image)
  ├─ entry.asm   IDT, Interrupt-Controller auf 20h–2Fh, Timer-IRQ, Exceptions
  ├─ rt.asm      memcpy, memset, …, Platzhalter für Unwinding-Symbole
  └─ liborbitals_dos.a   (Rust, i586, core + alloc)
       ├─ dos.rs       Boot-Info, Heap-Start, Palette, Tastatur, Timer, VGA-Kopie
       ├─ app.rs       Hauptschleife, Tasten, Overlay, Demonstration
       ├─ screen.rs    Palette pro Bild (Median Cut), Text (5×7-Font)
       ├─ heap.rs      First-Fit-Allocator mit Zusammenfassen freier Blöcke
       └─ rustorbitals (default-features = false)
```

Der Loader und `entry.asm` stammen aus der DOS-Version des Rustrackers;
entfernt wurden Sound Blaster, DMA-Puffer, MOD-Datei, Benchmark und Watchdog.
Der Font (`font.rs`) ist ebenfalls von dort übernommen.

### Die Bibliothek ohne `std`

`rustorbitals` hat ein Feature `std` (Standard). Ohne es ist die Crate
`no_std` und nutzt nur `core` und `alloc` (`Vec`). Was fehlt, sind die
Gleitkommafunktionen von `std` – `sqrt`, `exp`, `sin`, `cos`, `powf`, `cbrt`,
`round` … Sie liefert `src/math.rs` als Trait `FloatExt`, mit denselben Namen
wie die `std`-Methoden, sodass der übrige Code unverändert bleibt: Mit `std`
gewinnen die eingebauten Methoden, ohne `std` wird der Trait importiert. Die
Genauigkeit liegt nahe an `std` (Test: `exp`, `ln` < 10⁻¹⁵ relativ), die
Energien stimmen auf alle angezeigten Stellen mit der Webversion überein.
Die FFI-Funktionen für WebAssembly und der Mehrkern-Code der Tests hängen am
Feature `std` und fehlen unter DOS.

Die Bibliothek wird als `rlib` gebaut; das WebAssembly-Modul entsteht mit
`cargo rustc --crate-type cdylib` (siehe `build.sh`). Stünde `cdylib` fest in
`Cargo.toml`, würde Cargo sie auch für die DOS-Crate als dynamische Bibliothek
linken wollen – ohne `std` geht das nicht.

### Vom Pentium-Code zum DOS-Programm

Rust bringt für `i586-unknown-linux-gnu` vorkompilierte `core`- und
`alloc`-Bibliotheken mit; genutzt wird aus Linux aber nichts: Die DOS-Crate
ist `no_std`, hat eigenen Allocator und Panic-Handler und wird als statische
Bibliothek gebaut. `ld.lld` linkt sie mit den beiden Assemblerdateien zu
einem flachen Binärimage ab Adresse 0 (`link.ld`): Header, Code, Daten, dann
`.bss`, 1 MB Stack und dahinter bis zum Ende des Speicherblocks der Heap.

Zwei Besonderheiten der vorkompilierten Bibliotheken:

- Sie sind für `panic=unwind` übersetzt und verweisen auf
  `rust_eh_personality` und `_Unwind_Resume`. Mit `panic=abort` werden diese
  nie aufgerufen; `rt.asm` stellt Platzhalter bereit, die notfalls mit Code 4
  beenden.
- Sie sind positionsunabhängig übersetzt und greifen über eine GOT auf Daten
  zu. Das Linkerskript legt `.got` zu den Daten; weil das Image an Adresse 0
  gelinkt und über die Segmentbasis verschoben wird, stimmen die Einträge
  ohne Relokation.

Physische Adressen erreicht der Rust-Code als `p − Basis`: Die Segmente sind
4 GB groß, der Überlauf landet richtig – so auch der VGA-Speicher bei A0000h,
der unterhalb des Images liegt.

### Hauptschleife

Die Schleife in `app.rs` ist von der Hardware getrennt (Trait `Platform`:
Taste abfragen, Timer-Ticks, Bild ausgeben, warten). In jeder Runde:

1. Tasten verarbeiten.
2. Hartree-Fock in Häppchen von 8000 Integralschritten rechnen
   (`Viewer::compute_step`); vorher werden schon die Atome gezeichnet.
3. Das Gitter in Paketen von zwei Schichten aufbauen; eine Taste, die das
   Feld ändert, bricht ab.
4. Nach einer Taste sofort ein grobes Bild mit 3×3-Pixelblöcken.
5. Ist ~⅓ s keine Taste gekommen, das volle Bild in Streifen von 20 Zeilen;
   zwischen den Streifen werden Tasten abgefragt.
6. Ist alles fertig, wartet die CPU mit `hlt` auf den nächsten Timer-Tick.

Das Gitter ist gröber als im Browser: 48 Punkte über den Bildausschnitt,
höchstens 120 000 Punkte. Weil die VGA-Pixel im Modus 13h nicht quadratisch
sind (320×200 auf 4:3), rechnet der Renderer mit einem Pixelseitenverhältnis
von 1,2 (`Viewer::pixel_aspect`), damit die Moleküle nicht gestaucht wirken.

### Farben

Der Renderer liefert RGBA mit 8 Bit pro Kanal, der VGA-DAC kann 6 Bit pro
Kanal und zeigt 256 Farben gleichzeitig. Statt eines festen Farbwürfels mit
Dithering (die erste Version) folgt die Palette dem Bild, ähnlich wie beim
Rustracker (`screen::Quantizer`):

- 16 Einträge sind fest: Schwarz, Weiß, Grau, die Farbe der Leisten, der
  Fortschrittsbalken und die Farbfelder der sechs Elemente in der Legende.
- Die übrigen 240 Einträge werden für jedes Bild berechnet. Ein Histogramm
  zählt die Farben des Bildes mit 6 Bit pro Kanal – genau der Genauigkeit
  des DACs, eine häufige Farbe bekommt also exakt ihren eigenen Eintrag.
- **Median Cut:** Alle vorkommenden Farben bilden zunächst eine Box. Geteilt
  wird jeweils die Box, die am meisten gewinnt – gewichteter quadratischer
  Fehler plus Ausdehnung, damit kleine, aber farblich deutlich andere
  Details wie die Atomkerne nicht in großen Flächen untergehen –, und zwar
  am Pixel-Median entlang des Kanals mit der größten Streuung (Grün zählt
  am meisten, Blau am wenigsten). Jede der 240 Boxen wird ein Eintrag mit
  dem Mittelwert ihrer Farben.
- Beim letzten Streifen eines vollen Bildes wird jede Farbe zusätzlich dem
  nächstgelegenen Eintrag zugeordnet statt nur ihrer Box.

Ein Molekülbild hat nur wenige Farbtöne (Hintergrund, die beiden
Phasenfarben, Kerne), deshalb reichen 240 Abstufungen für weiche
Übergänge. Während das volle Bild in Streifen entsteht, wird die Palette
nach jedem Streifen über das ganze Bild neu berechnet; geänderte Einträge
schreibt `dos.rs` im vertikalen Rücklauf in den DAC, unmittelbar vor dem
Kopieren des Bildes. Im Selbsttest kostet das kaum Zeit (7,9 statt 7,7 s für
alle Bilder); das Raymarching bleibt der weit größte Teil.

## Bauen

```sh
rustup target add i586-unknown-linux-gnu    # einmalig
sudo apt install nasm lld gcc-multilib      # gcc-multilib nur für den Selbsttest
dos/build.sh selftest                       # dos/out/ORBITALS.COM, ORBITALS.BIN, selftest
dos/package.sh /tmp/site                    # orbitals-dos.zip
```

`dos/.cargo/config.toml` setzt `-C target-cpu=pentium` und
`-C relocation-model=static`.

## Tests

- **Unit-Tests** der DOS-Crate auf dem Entwicklungsrechner
  (`cd dos && cargo test --release`): Heap mit zufälligem Belegen und
  Freigeben, Speichermangel, Palette (feste Einträge, wenige Farben exakt,
  weiche Verläufe mit kleinem Fehler), Text, Tastenlogik und ein
  kompletter Durchlauf der Demonstration mit simulierter Plattform.
- **Selbsttest** (`dos/selftest.c`): ein kleines C-Programm, das die
  statische Bibliothek linkt – denselben Code wie in `ORBITALS.BIN` – und
  statt der Hardware Speicher und leere Port-Funktionen bereitstellt. Es läuft
  die Demonstration und zeichnet jedes Molekül in einem der drei Felder;
  `dos/selftest_check.py` speichert die Bilder als PNG und prüft, dass jedes
  ein Molekül zeigt. Lokal läuft er auch nativ mit 64 Bit (die Screenshots
  oben stammen daher); in der CI mit `-m32` und der i586-Bibliothek.
- **DOSBox** (`dos/dosbox_test.sh`): startet `ORBITALS /D` in DOSBox ohne
  Fenster, macht alle 10 s einen Screenshot und prüft, dass am Ende „Bye!“
  ausgegeben wurde. Noch kein harter Test in der CI, damit Eigenheiten des
  Emulators das Deployment nicht blockieren.

## Stand

Getestet auf einem echten Pentium 133: Das Programm läuft, CO₂ braucht etwa
25 Sekunden bis zum vollständigen Bild (Hartree-Fock, Gitter und
Raymarching zusammen). Die Umstellung vom Dithering auf die Palette pro Bild
hat die Geschwindigkeit dort spürbar nicht verändert. In der CI prüfen
zusätzlich der i586-Build, der Selbsttest und der Lauf in DOSBox jede
Änderung. Die großen Moleküle (Schwefelsäure, Thiophen, Glycin) brauchen
auf dem Pentium entsprechend länger; gemessen ist das noch nicht.
