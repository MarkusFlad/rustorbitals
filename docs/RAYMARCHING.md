# Ray Marching in rustorbitals

Dieses Dokument beschreibt, wie rustorbitals aus einem Skalarfeld –
Elektronendichte, Differenzdichte oder Molekülorbital – ein Bild macht. Der
Code steht in `src/render.rs` (Strahlen, Isoflächen, Beleuchtung) und
`src/volume.rs` (Gitter, Interpolation, Gradient).

## Warum Software-Ray-Marching?

Das Bild entsteht komplett auf der CPU, Pixel für Pixel, ohne WebGL oder
GPU. Das hat drei Gründe:

- **Derselbe Code überall.** Nativ, im Browser (WebAssembly) und später
  vielleicht unter DOS läuft exakt dieselbe Rust-Funktion. Es gibt keinen
  Shader, der getrennt gepflegt werden müsste.
- **Pixelgenau testbar.** Die Tests vergleichen Bilder Byte für Byte, zum
  Beispiel das seriell gerenderte Bild mit dem aus Streifen von mehreren
  Workern zusammengesetzten.
- **Einfach und durchschaubar.** Der ganze Renderer hat rund 300 Zeilen.

## Überblick

```mermaid
flowchart LR
    F["Feld f(r)<br/>(Dichte, Orbital …)"] --> G["Gitter<br/>Grid + fill_layers"]
    G --> V["Volume<br/>Statistik, aktive Box"]
    V --> R["Strahl je Pixel<br/>render()"]
    C["Kamera"] --> R
    L["Isowerte<br/>levels()"] --> R
    A["Atomkerne"] --> R
    R --> B["RGBA-Framebuffer"]
```

1. Das Feld wird einmal auf einem regelmäßigen 3D-Gitter ausgewertet. Das
   ist teuer (Basisfunktionen, Orbitale), passiert aber nur, wenn sich
   Molekül, Darstellung oder Parameter ändern, nicht beim Drehen.
2. Für jedes Pixel läuft ein Sehstrahl durch das Gitter. Wo das
   interpolierte Feld einen Isowert kreuzt, liegt eine Fläche. Sie wird
   beleuchtet und halbtransparent über das bisherige Ergebnis gelegt.
3. Hinter den Flächen werden die Atomkerne als kleine Kugeln gezeichnet,
   ganz dahinter ein dunkler Verlauf als Hintergrund.

## Das Gitter

`Grid::new` legt ein Gitter um alle Kerne plus 4 bohr Rand (`MARGIN`). Der
Punktabstand ist 8 bohr / 95 ≈ 0,084 bohr. Bei großen Molekülen wird er so
weit vergrößert, dass höchstens 1,6 Mio. Punkte entstehen (Benzol:
157 × 146 × 73 Punkte, Abstand 0,112 bohr). Beim Ziehen eines Reglers gilt
ein grobes Entwurfsgitter mit höchstens 0,3 Mio. Punkten.

`Grid::fill_layers` wertet einen beliebigen Bereich von z-Schichten aus,
jeweils vier benachbarte Punkte entlang x gleichzeitig. Diese Schleifen über
`[f32; 4]` übersetzt der Compiler in SIMD-Befehle (siehe `src/lanes.rs` und
den Abschnitt „SIMD“ im README).
Damit können mehrere Instanzen (Web Worker) je einen Teil berechnen;
`Volume::from_data` setzt die Schichten zusammen und bestimmt Maximum,
Minimum und die Integrale (Elektronenzahl bzw. Norm des Orbitals).

**Trilineare Interpolation.** Zwischen den Gitterpunkten wird in allen drei
Richtungen linear interpoliert (`Volume::sample`): Aus den acht Ecken des
umgebenden Würfels entstehen zuerst vier Werte entlang x, daraus zwei
entlang y und daraus einer entlang z. Außerhalb des Gitters ist das Feld 0.

## Kamera und Sehstrahlen

Die Kamera kreist um den Ursprung (`Camera`): `yaw` dreht um die z-Achse,
`pitch` hebt sie über die xy-Ebene, `distance` ist der Abstand. Daraus folgen
das Auge `e` und drei Einheitsvektoren:

```
e   = d · (cos p · cos y,  cos p · sin y,  sin p)
fwd = −e / |e|              (Blickrichtung zum Ursprung)
right = fwd × ẑ / |…|       (nach rechts)
up    = right × fwd         (nach oben)
```

Für das Pixel (px, py) wird die Bildmitte des Pixels (bzw. des Blocks, siehe
unten) auf [−1, 1] abgebildet und der Strahl

```
dir = normalize(fwd + cx · fov_x · right + cy · fov_y · up)
```

gebildet. Der Bildwinkel von etwa 40° gilt für die **kürzere** Bildseite:
Im Querformat ist `fov_y = tan 20°` und `fov_x = fov_y · Seitenverhältnis`,
im Hochformat umgekehrt. So passt das Molekül auf dem Handy im Hochformat
genauso ins Bild wie auf dem Monitor.

## Leeren Raum überspringen

Die meisten Strahlen treffen nur Gitterbereiche, in denen das Feld weit unter
dem kleinsten Isowert liegt. `Volume::shrink_active_box` bestimmt deshalb
einmal pro Volumen den kleinsten Quader, der alle Gitterpunkte mit
`v ≥ kleinster positiver Isowert` oder `−v ≥ kleinster negativer Isowert`
enthält, plus einen Punkt Rand. Nur durch diesen Quader wird marschiert.

Der Schnitt eines Strahls mit dem Quader folgt der **Slab-Methode**
(`ray_box`): Für jede Achse a ergeben die beiden Begrenzungsebenen die
Strahlparameter `t = (min_a − e_a) / dir_a` und `(max_a − e_a) / dir_a`.
Der Eintritt ist das Maximum der drei kleineren, der Austritt das Minimum der
drei größeren Werte; ist der Eintritt hinter dem Austritt, verfehlt der
Strahl den Quader.

Die aktive Box ist meist klein: bei H₂ 18 % des Gittervolumens, bei Wasser
22 %, bei einem Orbital von Benzol nur 8 %. Strahlen außerhalb kosten fast
nichts.

## Abtasten und Isoflächen finden

Innerhalb der Box wird der Strahl in festen Schritten abgetastet:
1,25 Gitterabstände für das volle Bild, 2 Gitterabstände für die Vorschau.
Für jedes Paar aufeinanderfolgender Proben `f₀ = f(t)` und
`f₁ = f(t + Δt)` und jeden Isowert `c` wird geprüft, ob sich das Vorzeichen
von `f − c` ändert:

```
(f₀ − c) · (f₁ − c) < 0   →   Fläche zwischen t und t + Δt
```

Die genaue Lage wird linear interpoliert:

```
t* = t + Δt · (f₀ − c) / (f₀ − f₁)
```

Diese Verfeinerung macht die Flächen glatt, obwohl die Schritte grob sind.
Ein Strahl kann mehrere Flächen kreuzen; alle werden der Reihe nach
verrechnet.

Die Isowerte hängen von der Darstellung ab (`levels`):

| Darstellung | Isowerte | Farben |
|---|---|---|
| Dichte | 0,25 / 0,1 / 0,025 / 0,005 e/bohr³ | gelb → grün → blau → violett (innen → außen) |
| Differenzdichte | ±50 % und ±15 % einer Referenz | rot = Zunahme, blau = Abnahme |
| Orbital | ψ = ±0,15 und ±0,06 bohr^(−3/2) | orange = positiv, türkis = negativ |

Bei der Differenzdichte ist die Referenz für H₂ das Maximum bzw. Minimum
auf dem Gitter, für die Hartree-Fock-Moleküle fest 0,05 e/bohr³. Sonst würde
die starke Umordnung der 2p-Elektronen direkt an den schweren Kernen alles
andere überdecken.

## Beleuchtung

**Normale.** Die Flächennormale ist der normierte Gradient des Feldes am
Schnittpunkt, berechnet mit zentralen Differenzen über einen Gitterabstand
(`Volume::gradient`):

```
∂f/∂x ≈ (f(x + h) − f(x − h)) / 2h     (ebenso für y und z)
```

Ob die Normale nach innen oder außen zeigt, spielt keine Rolle: Alle Terme
verwenden den Betrag des Skalarprodukts (zweiseitige Beleuchtung). So sehen
Flächen von innen und außen gleich aus, und negative Isowerte brauchen keine
Sonderbehandlung.

**Licht.** Ein einzelnes Richtungslicht kommt von schräg oben links aus
Sicht der Kamera; es dreht sich also mit. Die Farbe einer Fläche ist

```
farbe = basis · (0,3 + 0,7 · |n · l|) + 0,45 · |n · h|^40
```

mit einem Umgebungsanteil von 0,3, diffusem Anteil nach Lambert und einem
Glanzpunkt nach Blinn-Phong (`h` = Halbvektor zwischen Licht- und
Blickrichtung).

**Randbetonung.** Damit verschachtelte Schalen räumlich wirken, werden sie
an den Rändern deckender, wo man streifend auf sie blickt:

```
alpha = min(0,95,  alpha_level · (0,6 + 0,9 · (1 − |n · dir|)))
```

Frontal angesehene Flächenteile bleiben durchsichtig, die Silhouetten treten
hervor – ähnlich wie bei Glas.

## Zusammensetzen (Front-to-Back)

Die Flächen werden in der Reihenfolge verrechnet, in der der Strahl sie
trifft, also von vorn nach hinten. Mit der bisher angesammelten Farbe `C`
und Deckkraft `A` gilt für eine Fläche mit Farbe `c` und Deckkraft `α`:

```
w = (1 − A) · α
C = C + w · c
A = A + w
```

Sobald `A ≥ 0,98` ist, wäre alles Weitere unsichtbar: Der Strahl bricht ab
(early ray termination). Zum Schluss kommt das, was hinter allen Flächen
liegt – ein Atomkern oder der Hintergrund – mit dem Restgewicht `1 − A` dazu.

## Atomkerne und Hintergrund

Vor dem Marschieren wird jeder Strahl mit allen Kernkugeln geschnitten
(`ray_sphere`, quadratische Gleichung). Der nächste Treffer begrenzt den
Marsch: Flächen hinter dem Kern werden gar nicht erst gesucht. Die Kugel
selbst wird mit Lambert- und Glanzlicht schattiert (Wasserstoff weiß und
klein, Kohlenstoff grau, Stickstoff blau, Sauerstoff rot).

Trifft der Strahl keinen Kern, ist der Hintergrund ein senkrechter Verlauf
von Dunkelblau zu fast Schwarz.

## Schnelle Vorschau beim Drehen

Mit `block = 2` oder `3` wird nur ein Strahl pro 2 × 2 bzw. 3 × 3 Pixel
verfolgt und sein Ergebnis in den ganzen Block geschrieben. Zusätzlich
werden die Schritte von 1,25 auf 2 Gitterabstände vergrößert. Das ist etwa
zehnmal schneller. Nach dem Loslassen folgt das volle Bild. Die Auswahl
„While rotating“ in der Oberfläche legt die Blockgröße fest.

## Aufteilen auf mehrere Kerne

Jedes Pixel ist unabhängig von allen anderen. `render` zeichnet deshalb auf
Wunsch nur einen Bereich von Zeilen (`rows`). Der Anfang wird auf ein
Vielfaches der Blockgröße abgerundet, damit Streifen verschiedener Aufrufe
lückenlos und ohne Abweichung zusammenpassen.

Im Browser verteilt `main.js` das Bild in Streifen von Zeilen auf mehrere
Web Worker. Jeder hat eine eigene, single-threaded Instanz des
WebAssembly-Moduls. Vorher bekommen alle Worker das Volumen, das sie ebenfalls
in Schichten gemeinsam berechnet haben. Der Rust-Code selbst kennt keine
Threads; die Aufteilung funktioniert deshalb genauso mit Threads im
nativen Test und ließe sich auf einem Einkern-System wie DOS einfach
weglassen.

## Zahlen

Gemessen nativ auf einem Kern, 480 × 480 Pixel:

| Molekül, Darstellung | Gitter | aktive Box | volles Bild | Vorschau (3 × 3) |
|---|---|---|---|---|
| H₂, Dichte | 113 × 96 × 96 | 18 % | 188 ms | 16 ms |
| H₂O, Dichte | 130 × 96 × 110 | 22 % | 216 ms | 18 ms |
| C₆H₆, Dichte | 157 × 146 × 73 | 39 % | 300 ms | 27 ms |
| C₆H₆, π-Orbital | 157 × 146 × 73 | 8 % | 66 ms | 6 ms |

Im Browser ist WebAssembly etwas langsamer; mehrere Worker gleichen das mehr
als aus.

## Grenzen und mögliche Erweiterungen

- **Dünne Strukturen.** Kreuzt ein Strahl eine Fläche zweimal innerhalb
  eines Schritts (eine sehr dünne Schale oder ein streifender Blick), sieht
  der Vorzeichentest nichts. Bei den verwendeten glatten Feldern und
  Schrittweiten kommt das praktisch nicht vor; in der Vorschau eher als im
  vollen Bild.
- **Feste Schrittweite.** Eine adaptive Schrittweite, die weit weg von allen
  Isowerten größere Schritte macht, könnte das Marschieren noch einmal
  deutlich beschleunigen.
- **Keine Schatten.** Flächen werfen keine Schatten aufeinander, und es gibt
  keine Umgebungsverdeckung (ambient occlusion). Beides würde zusätzliche
  Strahlen pro Pixel kosten.
- **Genauigkeit des Gitters.** Die Flächen stammen aus dem interpolierten
  Gitter, nicht aus dem exakten Feld. Direkt an den Kernen (Spitze der
  Dichte) wird die Dichte dadurch etwas geglättet.
- **SIMD beim Raymarching.** Der Gitteraufbau nutzt bereits SIMD, das
  Raymarching nicht. Vier Strahlen gleichzeitig zu verfolgen brächte
  geschätzt nur Faktor 1,3–1,8: Die Strahlen sind unterschiedlich lang,
  treffen Flächen an verschiedenen Stellen und brechen unterschiedlich früh
  ab, sodass ein Paket immer auf den langsamsten wartet. Außerdem liest die
  trilineare Interpolation an acht verstreuten Gitterstellen, und dafür hat
  WebAssembly-SIMD keinen Sammel-Ladebefehl. Mehrere Kerne (Web Worker)
  bringen hier deutlich mehr.
