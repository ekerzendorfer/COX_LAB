# KI-Docking: eine Vorhersage untersuchen und verbessern

**COX-LAB · SEK2 · Arbeitsfassung V0.4c**

**Stand: Der erste Lauf ist geprüft. Der zweite Lauf ist geplant; seine Ergebnisse sind noch offen.**

## Unser Auftrag

Kann KI vorhersagen, wie ein Wirkstoff in einer Bindungstasche liegt? Wir untersuchen das am Beispiel von **S-Ibuprofen und Maus-COX-2**. Boltz berechnet aus den vorgegebenen Molekülen eine mögliche räumliche Anordnung. Anschließend vergleichen wir diese KI-Vorhersage mit dem experimentell ermittelten Strukturmodell **4PH9**.

Drei Fragen begleiten uns:

1. **Wo platziert die KI den Wirkstoff?**
2. **Hat der Wirkstoff dabei die vorgegebene räumliche Molekülform?**
3. **Was stimmt mit der experimentellen Struktur überein, was weicht ab?**

## Was ist beim ersten Lauf gelungen – und was schiefgegangen?

Der erste Lauf hat tatsächlich eine Struktur berechnet. Die vorhergesagte Wirkstofflage befindet sich nahe der experimentellen Bindungsregion. Das macht sie für einen Vergleich interessant. Bei der Prüfung zeigte sich aber: Vorgegeben war **S-Ibuprofen**, die erzeugten Koordinaten beschreiben **R-Ibuprofen**. [1]

R und S bezeichnen hier zwei räumliche Spiegelbildformen. Man kann sie sich ähnlich wie eine linke und eine rechte Hand vorstellen: Durch Drehen allein werden sie nicht deckungsgleich. Für unser vorgegebenes Molekül ist diese Unterscheidung entscheidend. Eine genaue Benennung aller Regeln der Stereochemie brauchst du für den Vergleich nicht.

Der Befund betrifft die **erzeugte Modellgeometrie**. Er zeigt keine chemische Umwandlung von S- zu R-Ibuprofen durch das Enzym. Auch hohe Vertrauenswerte des KI-Modells haben diesen Fehler nicht ausgeschlossen. [1]

## Was ändern wir beim zweiten Lauf?

Protein, Wirkstoff und die bereits verwendeten Ausgangsdaten zum Sequenzvergleich bleiben gleich. Zusätzlich aktivieren wir chemische und geometrische Hilfen für die Berechnung (`use_potentials`). Diese sollen unplausible Molekülgeometrien erschweren; dazu gehört auch die falsche Händigkeit. Die experimentelle Bindungslage wird dabei nicht als Lösung vorgegeben. [1, 2]

**Ob diese Änderung hilft, wird erst das neue Ergebnis zeigen.** Wir prüfen erneut die Molekülform und betrachten anschließend die Lage in der Bindungstasche. Wir behaupten vorab weder, dass die S-Form erhalten bleibt, noch, dass das Modell näher an der experimentellen Struktur liegt.

| Ansicht | Was wissen wir bereits? |
| --- | --- |
| **Erster KI-Lauf** | Lage nahe der Referenztasche; R- statt vorgegebener S-Form. |
| **Zweiter KI-Lauf** | Geplant mit zusätzlichen Hilfen; Molekülform und Bindungslage **noch offen**. |
| **Experimentelle Referenz 4PH9** | Experimentell ermitteltes Strukturmodell von Maus-COX-2 mit S-Ibuprofen. |

## Dein Vergleich in der App

Für die geplante Vergleichsansicht: Blende KI-Modell und experimentelle Referenz abwechselnd ein. Die Proteinstrukturen sind dafür bereits passend überlagert. Betrachte die Wirkstofflage und wähle **ein oder zwei Kontakte** zu Aminosäureresten. Beschreibe, welche Gruppen nahe beieinanderliegen und welche Unterschiede du siehst.

**Räumliche Ähnlichkeit und chemische Richtigkeit sind zwei verschiedene Prüfungen.** Der erste Lauf könnte optisch sogar ähnlicher aussehen als eine spätere korrekte S-Pose. Seine falsche Molekülform würde dadurch nicht richtig. Umgekehrt bedeutet eine korrekte S-Form noch keine richtige Bindungslage. [1]

Halte zum Schluss drei kurze Aussagen fest:

- **Beobachtet habe ich:** …
- **Beim zweiten Lauf ist gegenüber dem ersten verbessert / weiterhin auffällig:** **noch offen**.
- **Für eine Aussage über Bindungsstärke oder Enzymhemmung bräuchten wir zusätzlich:** …

Ein kurzer Abstand kann zu einer möglichen Wechselwirkung passen. Er misst allein weder deren Stärke noch die Wirkung eines Medikaments.

### Belege und Hintergrund

[1] [COX-LAB: Nachprüfung des ersten GPU-Piloten](../pilots/20261202T211155Z-d6261d9c/COX_Pilot_Nachpruefung_V0.4b2.md). Die Aussagen über diesen Lauf stammen aus seinen unveränderten Ausgabedaten.

[2] [Boltz: Vorhersagedokumentation des verwendeten Softwarestands](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md).
