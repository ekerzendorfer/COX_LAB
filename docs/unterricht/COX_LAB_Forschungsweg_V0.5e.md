# COX-LAB · Dein Forschungsweg

**Passend zu V0.5e.** Du untersuchst, wie Ibuprofen in einem Enzym liegt und was
KI-Verfahren darüber vorhersagen. Die fertigen Modelle stehen in der App bereit.
Du brauchst kein KI-Konto und musst keine eigene Berechnung starten.

## 1. Das Experiment untersuchen

Öffne die [Startseite](../../index.html?v=0.5e) und wähle **„Mit Ibuprofen beginnen“**.
Suche das goldfarben hervorgehobene Ibuprofen. Öffne anschließend die
**Bindungstasche** und wähle **Kontakte messen**.

**Deine Frage:** Welche Atome von Ibuprofen und Protein liegen nahe beieinander?
Ein kurzer Abstand kann auf eine mögliche Wechselwirkung hinweisen. Er ist
noch kein Messwert für die Hemmung des Enzyms.

Die Schaltfläche beim Modell führt dich zum nächsten Abschnitt. Über
**„Notizen festhalten“** kannst du deine Vermutung und Beobachtung aufschreiben.
Das [Forschungsskriptum](COX_LAB_Forschungsskriptum_SEK2_V1.2.html) erklärt die
Begriffe und begleitet die fünf Schreibstationen ausführlicher.

## 2. Vier Quellen vergleichen

Im [KI-Vergleich](../../comparison.html?v=0.5e) findest du jetzt vier Quellen.
Die Blickrichtung bleibt beim Umschalten gleich. Mit **Molekülform** untersuchst
du das Zentrum der Händigkeit; mit **Bindungstasche** die Kontakte zum Protein.

| Auswahl | Worauf du achtest |
|---|---|
| Experiment | Die gemessenen Röntgendaten liefern die Grundlage dieser Referenzstruktur. |
| KI-Lauf 1 | Trotz S-Eingabe hat Boltz R-Geometrie ausgegeben. Die ähnliche Lage reicht nicht als Qualitätsbeweis. |
| KI-Lauf 2 | Zusätzliche Geometriehilfen unterstützten die zweite Boltz-Berechnung. Diesmal blieb S erhalten. |
| KI-Lauf 3 · AlphaFold 3 | Ein zweites KI-Verfahren liefert ebenfalls S-Geometrie. Seine Eingaben und Vorlagen unterscheiden sich teilweise. |

**Deine Frage:** Welche Beobachtung zeigt erst die chemische Prüfung – und was
würdest du beim bloßen Betrachten der Lage übersehen?

Die Nummern ordnen unsere Beispiele. Lauf 3 ist ein AlphaFold-Ergebnis und kein
dritter Boltz-Versuch. Die KI wurde nicht an unseren ersten Fehlern nachtrainiert.

Wähle bei AlphaFold nacheinander die beiden Kontaktabstände. Die Linie verbindet
jeweils Atome des gerade ausgewählten Modells. Die beiden zusammen angegebenen
Lagewerte **0,29 Å und 0,85 Å** entstehen durch unterschiedliche Zuordnungen der
Sauerstoffatome; dabei wird kein Atom verschoben. Die kürzere der beiden Zahlen
beweist deshalb keinen allgemeinen Vorteil eines KI-Verfahrens.

Die Annäherungsanimation ist bei Experiment und KI-Lauf 2 freiwillig. Sie zeigt
eine gestaltete Bewegung zu einer gespeicherten Endlage. Ihr Weg und ihre
Geschwindigkeit wurden weder experimentell beobachtet noch als molekulare
Dynamik berechnet. Lauf 1 und AlphaFold sind statische Vergleiche.

### Wenn du genauer wissen möchtest, warum die Eingaben wichtig sind

Der deutlich verlinkte [AlphaFold-Exkurs](../../methods.html?v=0.5e) erklärt die
beiden Lagewerte und zeigt die Ergebnisse aller fünf gelieferten Modelle.
AlphaFold erhielt neutrales Ibuprofen (COOH), Boltz die negativ geladene Form
(COO⁻). AlphaFold nutzte zudem Protein-Strukturvorlagen. Das ist ein Vergleich
konkreter Ergebnisse unter unterschiedlichen Bedingungen. Daraus folgt kein
allgemeiner Sieger und kein Beweis, dass KI das Experiment ersetzen kann.

Du kannst diesen Exkurs nach Bedarf lesen oder direkt zur Matrix weitergehen.

## 3. Enzyme und Wirkstoffe vergleichen

Öffne die [Vergleichsmatrix](../../matrix.html?v=0.5e). Beginne wieder mit COX-2
und Ibuprofen. Halte den Wirkstoff gleich und wechsle das Enzym. Vergleiche
anschließend Celecoxib und die hervorgehobene Seitenkette.

**Deine Frage:** Was zeigt die räumliche Struktur und was erfährst du erst durch
die gesonderten Hemmungsdaten? Öffne diese Messdaten unterhalb des Modells.
Formuliere am Ende drei Sätze: **Ich beobachte … Ich folgere … Offen bleibt …**

Lade dein Protokoll herunter. Die einzelnen App-Bereiche speichern ihre Notizen
getrennt im Browser; ein Download sichert sie zusätzlich als Datei. Die
Bildlegende hält fest, zu welcher Quelle deine Abbildung gehört.

## Begleitung für Lehrkräfte

Der [Lehrkräfteband V1.0](COX_LAB_Lehrkraefteband_V1.0.html) ergänzt diesen
kurzen Weg um medizinische und chemische Hintergründe, Unterrichtsvorschläge,
Abbildungen und Erwartungshorizonte. Für die eigene Arbeit als Schülerin oder
Schüler genügt das Forschungsskriptum zusammen mit den kurzen App-Aufträgen.

Die konkreten KI-Befunde sind im [Boltz-Prüfbericht](../pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md)
und im [AlphaFold-Prüfbericht](../af3/20261204-cox2-ibuprofen/COX_AF3_Nachpruefung_20261204.md)
dokumentiert.
