# KI-Docking: eine Vorhersage untersuchen und verbessern

**COX-LAB · SEK2 · Arbeitsfassung V0.4c**

**Stand: Beide Läufe sind geprüft (3. Dezember 2026). Die Vergleichsansicht wird als nächster App-Schritt vorbereitet.**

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

## Was haben wir beim zweiten Lauf geändert?

Protein, Wirkstoff und die bereits verwendeten Ausgangsdaten zum Sequenzvergleich blieben gleich. Zusätzlich haben wir chemische und geometrische Hilfen für die Berechnung aktiviert (`use_potentials`). Diese sollen unplausible Molekülgeometrien erschweren; dazu gehört auch die falsche Händigkeit. Die experimentelle Bindungslage wurde dabei nicht als Lösung vorgegeben. [1–3]

**Im zweiten Ergebnis ist die richtige S-Form erhalten.** Die Lage des Ibuprofens liegt nach Überlagerung der Proteine nahe an der experimentellen Referenz. Die quadratische mittlere Abweichung seiner 15 Nichtwasserstoffatome beträgt etwa **0,71 Å**. Der Wirkstoff wurde dafür nicht nochmals für sich passend gedreht oder verschoben. [3]

Das bedeutet nicht, dass die gesamte Vorhersage nun perfekt ist: Einzelne andere Größen sind nicht besser geworden. Beim Häm, einem weiteren Bestandteil des Enzymmodells, weicht etwa ein Abstand zwischen Eisen und Protein stärker vom Experiment ab. Unser gesicherter Fortschritt ist die richtige Ibuprofenform bei weiterhin guter räumlicher Übereinstimmung. [3]

| Ansicht | Was wissen wir bereits? |
| --- | --- |
| **Erster KI-Lauf** | Lage nahe der Referenztasche; R- statt vorgegebener S-Form. |
| **Zweiter KI-Lauf** | S-Form erhalten; Bindungslage nahe der Referenz. Für unseren gekennzeichneten Posevergleich geeignet, mit dokumentierten Grenzen des Gesamtmodells. |
| **Experimentelle Referenz 4PH9** | Experimentell ermitteltes Strukturmodell von Maus-COX-2 mit S-Ibuprofen. |

## Dein Vergleich in der App

Für die geplante Vergleichsansicht: Blende KI-Modell und experimentelle Referenz abwechselnd ein. Die Proteinstrukturen sind dafür bereits passend überlagert. Betrachte die Wirkstofflage und wähle **ein oder zwei Kontakte** zu Aminosäureresten. Beschreibe, welche Gruppen nahe beieinanderliegen und welche Unterschiede du siehst.

**Räumliche Ähnlichkeit und chemische Richtigkeit sind zwei verschiedene Prüfungen.** Die falsche Molekülform aus Lauf 1 wird durch ihre Nähe zum Experiment nicht richtig. Umgekehrt würde eine korrekte S-Form allein noch keine richtige Bindungslage garantieren. Deshalb haben wir beides geprüft. Auch die internen Vertrauenswerte der KI waren im zweiten Lauf nicht höher; die wirkliche Verbesserung wurde durch die chemische Prüfung sichtbar. [1, 3]

Halte zum Schluss drei kurze Aussagen fest:

- **Beobachtet habe ich:** …
- **Beim zweiten Lauf ist gegenüber dem ersten verbessert / weiterhin auffällig:** …
- **Für eine Aussage über Bindungsstärke oder Enzymhemmung bräuchten wir zusätzlich:** …

Ein kurzer Abstand kann zu einer möglichen Wechselwirkung passen. Er misst allein weder deren Stärke noch die Wirkung eines Medikaments.

**Was wir aus diesem Versuch lernen:** KI kann eine nützliche Strukturvorhersage liefern. Wir prüfen, ob sie die vorgegebenen Moleküle richtig darstellt, vergleichen sie mit Messdaten und benennen verbleibende Grenzen. Zwei einzelne Versuche zeigen noch nicht, wie zuverlässig die Methode bei anderen Wirkstoffen oder Enzymen sein wird.

### Belege und Hintergrund

[1] [COX-LAB: Nachprüfung des ersten GPU-Piloten](../pilots/20261202T211155Z-d6261d9c/COX_Pilot_Nachpruefung_V0.4b2.md). Die Aussagen über diesen Lauf stammen aus seinen unveränderten Ausgabedaten.

[2] [Boltz: Vorhersagedokumentation des verwendeten Softwarestands](https://github.com/jwohlwend/boltz/blob/b1ebfc46ecf57f5414e0d1a6f9027bbb122c53bc/docs/prediction.md).

[3] [COX-LAB: Nachprüfung des zweiten GPU-Piloten](../pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md). Grundlage sind die unveränderten Ausgabedaten, ein festgelegter Proteinfit und eine stereochemisch zulässige Atomzuordnung.
