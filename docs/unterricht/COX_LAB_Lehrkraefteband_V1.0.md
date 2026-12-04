# COX-LAB: Wirkstoffbindung verstehen und KI-Ergebnisse prüfen

## Lehrkräfteband für AHS SEK2

**Version 1.0 · Stand 4. Dezember 2026 · Begleitung zur Prüffassung COX-LAB V0.5e**

COX-LAB verbindet einen lebensweltlich vertrauten Wirkstoff mit einer überschaubaren wissenschaftlichen Untersuchung. Lernende suchen Ibuprofen in einem Protein, betrachten seine Umgebung, messen ausgewählte Atomabstände und prüfen anschließend KI-Vorhersagen. Der Vergleich von COX-1 und COX-2 erweitert die Frage: Was erklärt eine räumliche Struktur, und wofür brauchen wir zusätzlich eine Messung der Enzymaktivität?

Dieser Band richtet sich an Lehrkräfte. Er ergänzt das eigenständige **Forschungsskriptum für Schülerinnen und Schüler** um fachlichen Hintergrund, Unterrichtsvorschläge, Erwartungshorizonte und Hinweise zur Begleitung. Er ist als Vorbereitung und Nachschlagewerk gedacht; nicht jede Vertiefung gehört in jede Unterrichtsstunde. Die App verwendet fertige, geprüfte Strukturen. Die Lernenden benötigen weder ein KI-Konto noch einen eigenen Berechnungslauf.

**Entwicklungsstand:** V0.5d wurde vom Autor nach erfolgreicher Prüfung freigegeben. V0.5e ergänzt AlphaFold 3 als vierte Quelle im KI-Vergleich und verbessert den Zugang zur ausführlichen Vertiefung. Die neue Fassung und dieser Lehrkräfteband werden gesondert geprüft. Eine Autorenprüfung bestätigt die vorgesehene Bedienung; sie ist noch keine Erprobung mit einer Schulklasse.

**Direkte Zugänge:** [COX-LAB starten](https://ekerzendorfer.github.io/COX_LAB/index.html?v=0.5e) · [KI-Vergleich](https://ekerzendorfer.github.io/COX_LAB/comparison.html?v=0.5e) · [Enzym-Wirkstoff-Matrix](https://ekerzendorfer.github.io/COX_LAB/matrix.html?v=0.5e) · [AlphaFold-Vertiefung](https://ekerzendorfer.github.io/COX_LAB/methods.html?v=0.5e) · [Schülerskriptum V1.2](https://ekerzendorfer.github.io/COX_LAB/docs/unterricht/COX_LAB_Forschungsskriptum_SEK2_V1.2.html)

## 1. Worum es im Unterricht geht

### Eine Leitfrage, drei Arten von Aussagen

Die gemeinsame Leitfrage lautet:

> Wie hilft uns die räumliche Lage eines Wirkstoffs, seine Bindung zu verstehen, und welche Aussagen über seine Wirkung müssen wir anders prüfen?

Damit lassen sich drei Denkhandlungen üben. Eine **Beobachtung** beschreibt einen wiederauffindbaren Befund: Quelle, Molekül, Atompaar und Abstand werden genannt. Eine **Deutung** verbindet diesen Befund mit chemischem Wissen, etwa über Ladungen oder mögliche Wasserstoffbrücken. Eine **Funktionsaussage** betrifft eine gemessene Wirkung auf die Enzymaktivität. Ein kurzer Abstand stützt gegebenenfalls eine Deutung, misst jedoch noch keine Hemmung.

Diese Unterscheidung ist der rote Faden. Sie schützt vor zwei verbreiteten Kurzschlüssen: Ein ansprechendes Molekülbild wird für eine unmittelbar beobachtete Realität gehalten; eine räumlich plausible KI-Vorhersage wird mit einer geprüften Arzneimittelwirkung gleichgesetzt. COX-LAB bietet konkrete Gegenbeispiele, an denen sich diese Unterschiede diskutieren lassen.

### Voraussetzungen und erreichbare Lernziele

Vorausgesetzt werden Aminosäuren, Peptidbindung, die Strukturebenen von Proteinen und eine grundlegende Vorstellung von Faltung. Die Wirkstoffe sollten bereits als Beispiele vorgestellt worden sein. Hilfreich sind Kenntnisse zu polaren Bindungen, funktionellen Gruppen, Säure-Base-Gleichgewichten und zwischenmolekularen Wechselwirkungen. Fehlende Details können anhand der Abbildung zur Ibuprofenchemie nachgereicht werden.

Nach einer angemessenen Bearbeitung sollen Lernende:

- Protein, gebundenen Wirkstoff und Häm unterscheiden und einen Ausschnitt gezielt auswählen;
- einen Atomabstand mit Quelle und Atombezeichnungen protokollieren;
- eine plausible Wechselwirkung formulieren und die Grenze der Abstandsaussage nennen;
- R- und S-Geometrie als chemisch relevante Unterscheidung erkennen;
- einen KI-Fehler anhand des ursprünglichen Auftrags beurteilen;
- experimentelle Struktur, KI-Vorhersage und Hemmungsversuch auseinanderhalten;
- beim Vergleich mehrerer Modelle Eingaben und Randbedingungen berücksichtigen.

Die Namen einzelner Aminosäurereste müssen nicht auswendig gelernt werden. Die App macht Arg120 und Tyr355 zu wiederkehrenden Bezugspunkten. Entscheidend ist, dass Lernende aus einer Bezeichnung eine konkrete Stelle und aus einer Zahl eine begrenzte Aussage machen können.

### Zwei Ebenen der Benutzerführung

Die App hat einen **Kernweg mit drei Bereichen**: Experiment untersuchen, KI-Ergebnisse prüfen, Enzyme und Wirkstoffe vergleichen. Innerhalb des experimentellen Bereichs gibt es außerdem das Forschungsprotokoll mit fünf Denkstationen: Vermuten, Beobachten, Erklären, Gegenprüfen und Schlussfolgern. Daneben stehen drei räumliche Ansichten: Orientieren, Bindungstasche und Kontakte messen.

Diese Ebenen sollten zu Beginn einmal knapp erläutert werden. Die räumlichen Ansichten verändern, worauf man schaut. Die Denkstationen ordnen, was man mit einer Beobachtung macht. Eine Klasse kann die Ansichten zunächst gemeinsam kennenlernen und anschließend die Denkstationen in Partnerarbeit bearbeiten. Das Schülerskriptum unterstützt genau diese Verbindung.

## 2. Unterricht vorbereiten und sinnvoll begrenzen

### Ein Einstieg ohne technische Hürde

Öffnen Sie vor der Stunde die veröffentlichte App auf den vorgesehenen Geräten. Prüfen Sie, ob das Molekül erscheint, Drehen und Zoomen funktionieren und ein Protokoll heruntergeladen werden kann. Die fertigen Modelle brauchen keine Anmeldung. Für die räumlichen Aufgaben muss der Browser WebGL bereitstellen; die tabellarische Ersatzansicht bleibt bei einem Grafikproblem lesbar, ersetzt aber keine räumliche Beobachtung.

Ein gut sichtbarer gemeinsamer Start reicht: **„Mit Ibuprofen beginnen“**, danach die Bindungstasche öffnen. Lassen Sie die Lernenden zuerst zeigen, welches Molekül das Protein und welches der Wirkstoff ist. Weitere Einstellungen müssen nicht vorab erklärt werden. Ein zurückgesetzter Blick, eine Untereinheit und eingeschaltete Beschriftungen sind für den Anfang ausreichend.

Geeignet ist Partnerarbeit mit wechselnden Rollen: Eine Person bedient, eine beschreibt und protokolliert. Der Rollenwechsel sollte ausdrücklich eingeplant werden. So wird das Modell zum gemeinsamen Untersuchungsgegenstand, und die Bedienung bleibt nicht dauerhaft bei der technisch geübteren Person.

### Vorschlag für eine Unterrichtsstunde von etwa 50 Minuten

| Zeitrahmen | Tätigkeit | Sichtbares Ergebnis |
|---|---|---|
| 5 Minuten | Leitfrage und kurzer medizinischer Zusammenhang | Warum ein Schmerzmittel auch unerwünschte Wirkungen haben kann |
| 10 Minuten | Ibuprofen finden, Tasche öffnen, Vermutung notieren | Eine begründete Anfangsvermutung |
| 12 Minuten | Zwei Kontakte und einen Vergleichsabstand untersuchen | Tabelle und ein sauberer Beobachtungssatz |
| 12 Minuten | Experiment, R-Fehler und zweiten Boltz-Lauf vergleichen | Ein erkannter Fehler und ein begrenztes Qualitätsurteil |
| 6 Minuten | AlphaFold kurz einordnen oder Gegenprüfen vertiefen | Eine zusätzliche Prüfbedingung benennen |
| 5 Minuten | Schlussfolgerung und Sicherung | Drei Sätze: Befund, Deutung, offene Frage |

Das ist ein Planungsvorschlag, keine gemessene Bearbeitungszeit. In einer Klasse mit wenig Erfahrung im Lesen von Molekülmodellen kann bereits der experimentelle Abschnitt die Stunde sinnvoll füllen. Die Matrix lässt sich dann in einer Folgestunde bearbeiten. Der zusätzliche AlphaFold-Lauf muss nicht in jeder kurzen Durchführung behandelt werden.

### Vorschlag für zwei Unterrichtsstunden

Bei ungefähr 100 Minuten kann der vollständige Kernweg bearbeitet werden. In der ersten Hälfte stehen der experimentelle Forschungsweg und die Trennung von Bindung und Hemmung im Mittelpunkt. In der zweiten Hälfte folgen der Vergleich der drei KI-Ergebnisse, die COX-Matrix und eine gemeinsame Auswertung der Hemmungsdaten. Eine kurze Unterbrechung für einen Rollenwechsel oder eine Zwischenpräsentation verhindert, dass die Arbeit nur aus Umschalten besteht.

Für eine anspruchsvollere Gruppe eignet sich eine arbeitsteilige Vertiefung: Eine Gruppe untersucht die Molekülgeometrie, eine die ausgewählten Abstände, eine die Herkunft der Strukturen und eine die Unterschiede der Eingabebedingungen. Im anschließenden Austausch sollen die Gruppen erklären, welche Aussage ihre jeweilige Prüfung trägt. Jede Gruppe erhält damit eine begrenzte, verständliche Aufgabe; niemand muss das gesamte methodische Detailwissen gleichzeitig beherrschen.

### Was bewusst nicht vorausgesetzt wird

Die Lernenden müssen keinen Colab-Lauf starten, keine GPU auswählen und keine Eingabedatei programmieren. Eine solche Demonstration kann später interessant sein, ist aber für die fachlichen Lernziele nicht erforderlich. Auch die RMSD-Berechnung und die statistische Bedeutung von KI-Vertrauensmaßen sind Vertiefungen. Der grundlegende Unterrichtsertrag entsteht bereits durch genaues Beobachten, chemisches Prüfen und begrenztes Schlussfolgern.

## 3. Medizinischer Zusammenhang: Wirkung und Nebenwirkung gehören zusammen

### Vom bekannten Medikament zur molekularen Frage

Ibuprofen ist ein nichtsteroidales entzündungshemmendes Arzneimittel, kurz NSAR beziehungsweise englisch NSAID. Es wirkt schmerzlindernd, fiebersenkend und entzündungshemmend. Sein Wirkprinzip umfasst die Hemmung der Prostaglandinsynthese über COX-Enzyme. Damit lässt sich eine alltägliche Erfahrung in eine überprüfbare molekulare Frage übersetzen: Wie kann ein kleines Molekül die Tätigkeit eines Proteins beeinflussen? [4]

Für den Einstieg genügt eine sachliche Alltagssituation, etwa die Angaben auf einer Arzneimittelpackung. Persönliche Einnahmegeschichten der Schülerinnen und Schüler sind dafür nicht nötig. Ziel ist das Verstehen eines Wirkprinzips. Aus den App-Daten werden keine Einnahmeempfehlungen, Dosierungen oder Entscheidungen für einzelne Personen abgeleitet.

### Der Weg von Arachidonsäure zu Botenstoffen

Arachidonsäure ist eine mehrfach ungesättigte Fettsäure. Wird sie aus Membranlipiden freigesetzt, kann sie Ausgangsstoff verschiedener Signalstoffwege sein. Die in der App betrachteten COX-Enzyme gehören zur Prostaglandin-H-Synthase. Sie katalysieren zwei gekoppelte Reaktionsschritte: Die Cyclooxygenaseaktivität überführt Arachidonsäure in das instabile Zwischenprodukt PGG₂; die Peroxidaseaktivität führt anschließend zu PGH₂. Das Enzym besitzt dafür räumlich unterscheidbare, funktionell gekoppelte Bereiche. Die Hämgruppe gehört zur Peroxidasechemie. [1, 3]

Aus PGH₂ entstehen durch weitere Enzyme verschiedene Prostanoide, beispielsweise Prostaglandin E₂, Prostacyclin und Thromboxan A₂. Welche Produkte gebildet werden und wie sie wirken, hängt von Gewebe, Enzymausstattung und Rezeptoren ab. „COX erzeugt den Schmerzstoff“ wäre deshalb zu einfach. Für den Unterricht reicht die Vorstellung eines gemeinsamen frühen Reaktionswegs, der zu mehreren Botenstoffen mit unterschiedlichen Aufgaben führt. [1, 3]

![Abbildung 1. Vereinfachtes Reaktions- und Wirkungsschema. COX-1 und COX-2 speisen einen gemeinsamen frühen Syntheseweg; nachgeschaltete Enzyme und Rezeptoren bestimmen die weiteren Wirkungen. Das Schema ist keine maßstäbliche Strukturabbildung und bildet nicht sämtliche Stoffwechselwege ab. Grundlagen: [1, 3–7].](lehrkraefte_v1/01_cox_signalweg.png)

### COX-1 und COX-2 sind keine Gegenspieler mit festen moralischen Rollen

COX-1 ist in vielen Geweben kontinuierlich vorhanden und beteiligt sich unter anderem an Funktionen der Magenschleimhaut und der Blutplättchen. COX-2 wird bei Entzündungsreizen häufig stärker gebildet, ist aber nicht ausschließlich ein Entzündungsenzym. Auch in gesunden Organen, etwa der Niere, lassen sich COX-2-abhängige Funktionen beziehungsweise Expression nachweisen. Die genaue Verteilung ist gewebs-, entwicklungs- und artspezifisch. Aussagen aus Tierexperimenten dürfen nicht ungeprüft auf jede menschliche Zellart übertragen werden. [4, 5, 7]

Die verbreitete Gegenüberstellung „COX-1 schützt, COX-2 schadet“ erleichtert zwar scheinbar das Merken, führt aber beim Verständnis der Nebenwirkungen in die Irre. Besser ist: Beide Enzyme tragen zu physiologischen Vorgängen bei; unter bestimmten Bedingungen kann ihre Hemmung erwünscht sein, zugleich werden andere Funktionen beeinflusst.

Die Bezeichnungen **COX-1 und COX-2** meinen zwei verwandte Enzymtypen. **Untereinheit A und B** meinen dagegen zwei Proteinketten innerhalb eines untersuchten Komplexes. Das ist eine besonders wichtige sprachliche Trennung in der App. Die beiden Untereinheiten der experimentellen COX-2-Struktur sind nicht je ein COX-1- und ein COX-2-Molekül.

COX-Enzyme werden als Dimere betrachtet. Ihre Untereinheiten können funktionell miteinander gekoppelt sein; aus gleicher Sequenz folgt nicht, dass beide unabhängig und in jeder Situation gleich arbeiten. Solche Kopplungen sind ein Hintergrund dafür, weshalb eine beobachtete Ligandenbindung und die gemessene Gesamtaktivität nicht einfach gleichgesetzt werden können. Unsere KI-Eingaben enthalten jeweils eine Proteinuntereinheit mit Wirkstoff und Häm. Diese begrenzte Modellzusammensetzung eignet sich für den räumlichen Lernvergleich, bildet aber weder sämtliche Dimerfunktionen noch die vollständige Membran- und Zellumgebung ab. [3, 10, 16, 17]

### Wie sich die Nebenwirkungen aus dem Zusammenhang erschließen lassen

Ibuprofen hemmt beide COX-Enzymtypen. Wenn die Bildung bestimmter Prostanoide zurückgeht, kann dies erwünschte Effekte auf Schmerz, Fieber und Entzündungsreaktionen haben. Zugleich können physiologische Schutz- und Regulationsfunktionen beeinträchtigt werden. Fachinformationen nennen unter anderem Magen-Darm-Geschwüre und Blutungen, Auswirkungen auf Nierenfunktion und Flüssigkeitshaushalt sowie Herz-Kreislauf-Risiken. Die medizinische Bedeutung hängt von Wirkstoff, Anwendung, Dauer und individuellen Voraussetzungen ab. [4–6]

Für den Unterricht ist die Erklärungskette bedeutsamer als eine Liste möglicher Schäden: Ein Arzneistoff wirkt auf einen molekularen Vorgang; dieser Vorgang erfüllt im Organismus mehrere Aufgaben. Eine räumlich passende Bindung garantiert daher keine ausschließlich erwünschte Wirkung. Auch ein bevorzugt COX-2-hemmender Wirkstoff ist nicht generell frei von Magen-Darm-, Nieren- oder Herz-Kreislauf-Risiken. Die aktuellen Warnhinweise zu Celecoxib machen das deutlich. [5]

Eine angemessene Schüleraussage könnte lauten: „Die Hemmung kann Beschwerden lindern, weil sie die Bildung bestimmter Botenstoffe verändert. Dieselben Enzyme sind aber auch an normalen Körperfunktionen beteiligt. Deshalb muss man Wirkung und unerwünschte Wirkungen zusätzlich untersuchen.“ Die Aussage verlangt weder eine individuelle Risikoberechnung noch eine Entscheidung zwischen Medikamenten.

### Ibuprofen, Celecoxib und Aspirin: drei verschiedene Fragen

**Ibuprofen** ist für den Einstieg besonders geeignet: eine überschaubare Molekülgröße, eine Carboxylgruppe, ein großer kohlenstoffreicher Bereich und ein stereogenes Zentrum. Seine Bindung ist nicht als dauerhafte kovalente Verknüpfung mit dem Enzym angelegt. Im Unterricht kann es als Beispiel für reversible Hemmung dienen; die tatsächliche Enzymkinetik ist differenzierter als ein starres Schlüssel-Schloss-Bild. [1, 4]

**Celecoxib** eröffnet die Frage nach Selektivität. Es hemmt COX-2 unter geeigneten Vergleichsbedingungen bevorzugt. Eine zusätzliche Tasche und Unterschiede ihrer Umgebung liefern strukturelle Erklärungsansätze. Dennoch wurde Celecoxib auch gebunden an COX-1 experimentell beobachtet. „Es passt nur in COX-2“ ist daher für unsere Daten kein tragfähiger Schluss. Die App verbindet die Strukturansicht bewusst mit einer gesonderten Untersuchung der Hemmung. [5, 10, 11]

**Acetylsalicylsäure, Aspirin**, eignet sich als mündlicher Ausblick: Sie kann eine Serin-Seitenkette im COX-Kanal kovalent acetylieren. Das ist ein anderer Mechanismus als die hier betrachtete nichtkovalente Ibuprofenbindung. Für ein korrektes Strukturbeispiel müsste man auch das chemisch veränderte Protein und den Reaktionscharakter berücksichtigen. Deshalb ist Aspirin im vorliegenden Kernweg kein zusätzlich berechneter Fall. Es verdeutlicht vielmehr, warum ein Wirkstoffname allein noch keine einheitliche Art von „Andocken“ beschreibt. [9]

## 4. Chemie der Bindung: mehr als räumliche Passung

### Ibuprofen hat unterschiedliche chemische Bereiche

Ibuprofen enthält einen aromatischen Ring und weitere Kohlenwasserstoffgruppen. Diese Bereiche sind überwiegend unpolar. Die Carboxylgruppe verhält sich anders: Sie ist polar und kann ein Proton abgeben. Bei wässrigen Bedingungen nahe dem Blut-pH ist Ibuprofen überwiegend als Carboxylat vorhanden. Diese qualitative Aussage genügt für den Schülerauftrag. [4]

![Abbildung 2. Zwei Protonierungsformen desselben S-Enantiomers. Links steht die neutrale Carbonsäure, rechts das Carboxylat mit einer über beide Sauerstoffatome verteilten negativen Ladung. Die Abbildung zeigt keine Gegenüberstellung von R- und S-Ibuprofen. „Bei pH 7,4 überwiegend Carboxylat“ beschreibt eine wässrige Modellannahme und ist kein experimenteller Nachweis der Protonierung in der COX-Tasche. Chemische Basis: [4]; geprüfte Darstellung aus dem Schülerskriptum.](lehrkraefte_v1/02_ibuprofen_chemie.png)

Eine Strukturformel des Carboxylats wird häufig mit einer einzelnen C=O-Bindung und einer C–O⁻-Bindung gezeichnet. Die beiden Resonanzstrukturen sind Darstellungen desselben delokalisierten elektronischen Zustands. Sie bedeuten nicht, dass die negative Ladung zeitlich zwischen zwei vollständig getrennten Molekülzuständen hin- und herspringt. Gerade für die spätere Sauerstoffzuordnung im Modellvergleich ist diese Unterscheidung hilfreich.

### Vertiefung für Lehrkräfte: pH und Protonierung

Die zitierte offizielle Ibuprofen-Fachinformation nennt für die Säurekonstante pKₐ = 4,43 ± 0,03. Für eine vereinfachte wässrige Betrachtung ergibt die Henderson-Hasselbalch-Beziehung bei pH 7,4 ein Verhältnis Carboxylat zu neutraler Säure von ungefähr 10^(7,4−4,43)^, also rund 930 zu 1. Das entspricht ungefähr 99,9 Prozent Carboxylat. Diese Rechnung illustriert eine Gleichgewichtslage unter vereinfachten Bedingungen; sie ist kein Ergebnis der KI-Berechnung. [4]

In einer Proteinbindungstasche verändern benachbarte Ladungen, Wasserzugänglichkeit und weitere Wechselwirkungen die energetischen Bedingungen. Aus einer pH-Angabe für eine Lösung folgt deshalb nicht automatisch die exakte Protonierung jeder gebundenen Gruppe. Ebenso wenig darf eine neutrale Ligandenbeschreibung im chemischen Wörterbuch als direkte Beobachtung eines Wasserstoffatoms verstanden werden. Für unsere Modelle werden Protonierungszustände vorgegeben und anschließend offen benannt.

Im Boltz-Beispiel wurde **S-Ibuprofen-Carboxylat mit Gesamtladung −1** eingegeben. Der AlphaFold-Serverauftrag verwendete dagegen den **neutralen CCD-Eintrag IBP mit Gesamtladung 0**. Der Serverlauf ist deshalb eine zusätzliche praktische Fallstudie unter teilweise anderen chemischen Bedingungen. Diese Differenz soll die Lernenden nicht vom Beobachten abhalten; sie gehört aber zu einem sachgerechten Vergleich der Ergebnisse. [16, 17]

### Welche Kontakte sind chemisch plausibel?

Die positiv geladene Guanidiniumgruppe von Arginin kann mit einem negativ geladenen Carboxylat günstige elektrostatische Wechselwirkungen eingehen. Passend ausgerichtete N–H-Gruppen können außerdem an Wasserstoffbrücken beteiligt sein. Die OH-Gruppe von Tyrosin kann als Wasserstoffbrückendonor wirken. Ein kurzer Abstand zwischen den entsprechenden schweren Atomen ist damit vereinbar, entscheidet den vollständigen Kontakt aber nicht allein. [1]

Die überwiegend unpolaren Bereiche des Ibuprofens können mit einer entsprechend beschaffenen Umgebung zusammenwirken. Dabei spielen Dispersionswechselwirkungen und der Umgang des Systems mit Wasser eine Rolle. Der Ausdruck „hydrophobe Wechselwirkung“ sollte nicht als besondere chemische Bindung zwischen zwei benannten Atomen eingeführt werden. Er beschreibt einen Beitrag zur Stabilität des Gesamtsystems, der mit Wasser und zugänglicher Oberfläche zusammenhängt.

Für die Bindung zählen außerdem die Beweglichkeit von Ligand und Protein, das Verdrängen beziehungsweise Ordnen von Wasser und die Gesamtheit der Kontakte. Eine günstige Einzelwechselwirkung kann durch andere ungünstige Beiträge aufgewogen werden. Die thermodynamische Größe hinter einer Bindung ist eine Änderung der freien Enthalpie; in COX-LAB wird sie aus den angezeigten Abständen nicht berechnet.

### Warum „kürzer“ nicht automatisch „stärker“ bedeutet

Die App misst zwischen ausgewählten Atomzentren. Für die Beurteilung einer Wasserstoffbrücke wären zusätzlich die Wasserstoffposition und die Winkelgeometrie relevant. Für elektrostatische Wechselwirkungen wären unter anderem Ladungsverteilung, Abschirmung und Umgebung zu berücksichtigen. Sehr kurze Abstände können sogar auf eine ungünstige Überlappung hinweisen.

Die experimentelle Referenz zeigt für die gewählten Paare ungefähr 3,01 Å zwischen Arg120-NH2 und Ibuprofen-O2 sowie 2,42 Å zwischen Tyr355-OH und demselben O2. Daraus soll nicht gefolgert werden, der Tyrosinkontakt sei allein wegen der kleineren Zahl „stärker“. Die App vergleicht unterschiedliche chemische Gruppen. Der dritte Abstand von etwa 9,27 Å zwischen Ser530-OG und O2 ist eine räumliche Vergleichsgröße; er erklärt nicht, Ser530 sei für die Funktion des Enzyms insgesamt unwichtig. [16]

### Stereochemie: derselbe Name reicht nicht

Ibuprofen besitzt ein stereogenes Kohlenstoffatom. R und S bezeichnen die Konfiguration nach den üblichen Prioritätsregeln. Die beiden Formen sind spiegelbildlich und lassen sich nicht durch bloßes Drehen des ganzen Moleküls deckungsgleich machen. Sie haben in einer achiralen Umgebung viele gleiche Eigenschaften, können aber in der chiralen Umgebung eines Proteins unterschiedlich wechselwirken.

Im menschlichen Stoffwechsel kann ein Teil von R-Ibuprofen enzymatisch in S-Ibuprofen überführt werden. Das ist eine reale biochemische Umwandlung. Unsere Strukturvorhersage berechnet diesen Stoffwechsel jedoch nicht: In beiden Boltz-Eingaben war S vorgegeben, im ersten Ergebnis wurde R gefunden. Dieser Befund ist eine Abweichung vom Rechenauftrag und darf nicht als simulierte Stoffwechselreaktion erklärt werden. Er beweist auch nicht, dass R-Ibuprofen grundsätzlich an kein COX-Enzym binden könnte. [8, 16]

## 5. Woher die Strukturen stammen

### Experimentelle Struktur: aus Messdaten ein Atommodell aufbauen

Für die Referenz 4PH9 wurde Maus-COX-2 hergestellt, gereinigt und zusammen mit Häm und einem R/S-Ibuprofen-Gemisch kristallisiert. Im resultierenden Strukturmodell wurde S-Ibuprofen in beiden Bindungstaschen zugeordnet. Die Studie untersucht also ein Gemisch, während die App die im Strukturmodell zugeordnete S-Form zeigt. Diese beiden Aussagen widersprechen sich nicht. [1, 2]

Ein Proteinkristall enthält viele regelmäßig angeordnete Moleküle. Bei seiner Untersuchung mit Röntgenstrahlung werden Intensitäten von Beugungsreflexen gemessen. Aus den Daten und der Phasenbestimmung wird eine Elektronendichtekarte abgeleitet. Ein chemisch sinnvolles Atommodell wird in diese Dichte eingepasst, verfeinert und überprüft. Die Positionen in einer PDB-Datei sind das Ergebnis dieser Modellbildung, keine unmittelbar aufgenommenen Fotografien einzelner Atome. [12]

Die Auflösung von 4PH9 beträgt 1,81 Å. Diese Angabe beschreibt die durch die Beugungsdaten gestützte räumliche Detailinformation. Sie ist weder eine einheitliche Ortsunsicherheit jedes Atoms noch eine Erlaubnis, alle dargestellten Abstände als auf 0,01 Å genau gemessen zu behandeln. Beweglichkeit, Besetzung, lokale Datenqualität und Modellannahmen können sich innerhalb einer Struktur unterscheiden. [2, 12]

### KI-Vorhersage: Eingaben, gelerntes Modell und neue Koordinaten

Boltz-2 und AlphaFold 3 erzeugen räumliche Modelle biomolekularer Komplexe. Sie nutzen vortrainierte Modelle, die aus vielen Beispielen strukturelle Zusammenhänge gelernt haben. Je nach Verfahren und Auftrag kommen Proteinsequenzen, chemische Ligandenbeschreibungen, Vergleiche verwandter Sequenzen und gegebenenfalls Strukturvorlagen hinzu. Die Ausgabe enthält vorgeschlagene Koordinaten und interne Vertrauensinformationen. [13–15]

Bei unseren Boltz-Läufen wurden Protein und Ligand gemeinsam vorhergesagt. Es handelte sich nicht um das bloße Einsetzen eines Liganden in eine unveränderlich vorgegebene experimentelle Proteinstruktur. Der alltagssprachliche Ausdruck „KI-Docking“ bleibt für den Unterricht brauchbar, wenn diese konkrete Arbeitsweise erläutert wird. Die experimentellen Zielkoordinaten, die Kontaktabstände und eine vorab festgelegte Tasche waren keine Eingaben der beiden Pilotläufe. [16]

Die Berechnung lief in vorbereiteten Notebooks auf GPU-Rechnern über Google Colab. Der Browser war die Bedienoberfläche. Beim AlphaFold Server übernimmt ein Webformular die Vorbereitung des Auftrags. Seine leichtere Bedienung ändert nichts daran, dass Protein, Liganden, Molekülanzahl und Randbedingungen sorgfältig gewählt werden müssen. Ein erfolgreich abgeschlossener Auftrag beantwortet zunächst nur, dass ein Ergebnis geliefert wurde; seine chemische und fachliche Prüfung folgt danach. [17, 19]

![Abbildung 3. Schematische Gegenüberstellung der Informationswege. Beide Wege liefern Strukturmodelle, aber ihre unmittelbare Datenbasis ist verschieden. Ein erfolgreiches Rechenergebnis und eine hohe interne Konfidenz ersetzen keine externe Prüfung. Die Darstellung fasst Verfahren zusammen und bildet keine vollständige Labor- oder Softwarepipeline ab. Quellen: [12–17].](lehrkraefte_v1/03_strukturgewinnung.png)

### Was zwischen dem ersten und zweiten Boltz-Lauf verändert wurde

Beide Läufe verwendeten dieselbe Proteinsequenz, dieselbe S-Ibuprofen-Carboxylat-Eingabe, Häm, den vorbereiteten Sequenzvergleich und dasselbe trainierte KI-Modell. Im zweiten Lauf wurden zusätzliche Geometriehilfen aktiviert; die zugehörige Partikelsteuerung wurde angepasst. Der ursprüngliche Zufallsstartwert blieb gleich. Die KI wurde nicht nachtrainiert und lernte nicht selbstständig aus dem ersten Ergebnis. Geändert wurde die Art ihrer Anwendung. [16]

Der erste Lauf lieferte R-Geometrie. Im zweiten Lauf blieb S erhalten. Das ist eine konkrete Verbesserung bezüglich des vorgegebenen Moleküls. Sie darf nicht zu der Behauptung erweitert werden, jede geometrische Eigenschaft sei im zweiten Lauf besser. Beispielsweise weicht dessen Häm-Eisen–Histidin-Abstand weiterhin deutlich von der experimentellen Referenz ab. Der Unterricht gewinnt gerade dadurch eine präzise Form von Qualitätsurteil: besser hinsichtlich welcher überprüften Eigenschaft?

### Wie die Modelle für den Vergleich ausgerichtet werden

Eine Vorhersage kann im Raum zunächst beliebig gedreht und verschoben sein. Für den Vergleich werden deshalb 549 einander zugeordnete Cα-Atome des Proteinrückgrats möglichst gut überlagert. Dieselbe Drehung und Verschiebung wird auf den ganzen vorhergesagten Komplex angewandt. Die internen Abstände bleiben erhalten. Es gibt keine Spiegelung, keine Skalierung und keine nachträgliche Anpassung nur des Liganden. [16, 17]

Erst danach wird die Lageabweichung zugeordneter Ligandenatome bestimmt. Die Pose-RMSD fasst die quadratischen Abstände dieser Atompaare zu einer Zahl zusammen. Für den zweiten Boltz-Lauf ergibt sich ungefähr 0,71 Å über die 15 Nichtwasserstoffatome des Ibuprofens. Diese Zahl ist ein geometrisches Vergleichsmaß zu dieser Referenz, keine Bindungsenergie und kein Maß für die Wirkung eines Medikaments. Für das R-Fehlerbeispiel wird kein regulärer S-Ibuprofen-Pose-RMSD ausgewiesen. [16]

### Vertrauenswerte und bekannte Beispiele

pLDDT und PAE beschreiben interne Vertrauensinformationen zur vorhergesagten lokalen Struktur beziehungsweise zur relativen Anordnung von Modellteilen. Ein hoher pLDDT-Wert ist nicht als Prozentwahrscheinlichkeit zu lesen, dass das Modell „richtig“ oder das Medikament wirksam sei. Die Werte verschiedener Verfahren sind auch kein gemeinsamer Punktestand. Im COX-LAB steht deshalb die externe chemische und geometrische Prüfung im Vordergrund. [13, 14, 17]

Unsere Referenzstrukturen waren bereits lange vor den heutigen Vorhersagen veröffentlicht. Ob ein bestimmter Komplex im Training enthalten war, wurde hier nicht unabhängig nachgewiesen oder ausgeschlossen. Im AlphaFold-Auftrag waren zudem Protein-Strukturvorlagen eingeschaltet. Der Rücklauf enthält vier entsprechende Vorlagen, keine davon mit der Kennung 4PH9; das schließt eine Kenntnis verwandter Strukturen im Training nicht aus. Die Beispiele zeigen praktische Möglichkeiten und Grenzen an bekannten Strukturen. Sie sind kein blinder Leistungstest an einem zuvor unbekannten Ziel. [16, 17]

## 6. Bereich 1: Das Experiment untersuchen

### Den räumlichen Einstieg gemeinsam sichern

Öffnen Sie mit der Klasse die Startseite und wählen Sie **„Mit Ibuprofen beginnen“**. Die Ansicht zeigt die experimentelle Referenz mit Untereinheit A. Lassen Sie zunächst nur die Größenordnung und die Bestandteile beschreiben: Das Protein ist wesentlich größer als das gebundene Ibuprofen. Häm ist ein weiterer Bestandteil des Komplexes und nicht der zu untersuchende Schmerzmittelwirkstoff.

Die Schaltfläche **„Bindungstasche öffnen“** führt zum Ausschnitt. **„Kontakte messen“** stellt anschließend die ausgewählten Abstände bereit. Die drei Ansichten lassen sich auch direkt anwählen. **„Darstellung anpassen“** öffnet zusätzliche Optionen, etwa die Auswahl einer Untereinheit. Mit **„Notizen festhalten“** wird das Forschungsprotokoll zugänglich.

Die Farben sind Darstellungsvereinbarungen. Rot markiert Sauerstoff, Blau Stickstoff; die Liganden-Kohlenstofffarbe hängt im Vergleich von der Quelle ab. Lassen Sie nicht allein über Farben argumentieren: Eine gute Beschreibung nennt zusätzlich Molekül beziehungsweise Rest und Atomname.

### Station 1: Vermuten

**Arbeitsauftrag:** Welche Eigenschaften könnten dazu beitragen, dass Ibuprofen in dieser Tasche gebunden wird? Die Lernenden notieren einen Satz mit „Ich vermute …, weil …“. Eine fachlich noch unvollständige Vermutung ist zulässig und soll später wieder aufgegriffen werden.

**Erwartungshorizont:** Ein nachvollziehbarer Bezug zu Form, chemischen Gruppen oder Umgebung genügt. Beispiel: „Ich vermute, dass die Sauerstoffgruppe zu einer polaren Stelle des Proteins passt, während der kohlenstoffreiche Teil eine andere Umgebung hat.“ Das benennt eine prüfbare Richtung, ohne bereits sämtliche Restnamen zu kennen.

**Hilfestellung:** Lassen Sie die beiden Sauerstoffatome und einen kohlenstoffreichen Bereich zeigen. Fragen Sie dann nach einer möglichen unterschiedlichen Umgebung. Geben Sie nicht sofort die vollständige Erklärung vor; sonst wird die Vermutung lediglich abgeschrieben.

### Station 2: Beobachten

**Bedienung:** Im Forschungsprotokoll **„Beobachten“** wählen, die Bindungstasche aus zwei Blickrichtungen betrachten und anschließend die drei Messpaare aufrufen. **„Messwerte übernehmen“** hält die ausgewählten Werte der aktiven Untereinheit im Protokoll fest. Es handelt sich nicht um eine freie Suche nach beliebigen kürzesten Abständen.

| Atompaar in Untereinheit A | Ungefährer Abstand | Angemessene erste Aussage |
|---|---:|---|
| Arg120-NH2 zu Ibuprofen-O2 | 3,01 Å | Die ausgewählten Atome liegen nahe beieinander. |
| Tyr355-OH zu Ibuprofen-O2 | 2,42 Å | Dieses ausgewählte Paar ist ebenfalls räumlich nah. |
| Ser530-OG zu Ibuprofen-O2 | 9,27 Å | Dieses Vergleichspaar ist deutlich weiter entfernt. |

**Erwartungshorizont:** „In der experimentellen Untereinheit A beträgt der Abstand von Arg120-NH2 zu Ibuprofen-O2 etwa 3,01 Å.“ Ein solcher Satz ist überprüfbar. „Arginin bindet am besten“ wäre durch die Messung nicht gedeckt. [16]

**Hintergrund:** NH2, OH und OG sind in diesem Zusammenhang Atomnamen. Die Messlinie verbindet zwei Atomzentren und keine ganzen Aminosäuren. Historische COX-Restbezeichnungen sind durch Zuordnung mit der jeweiligen Struktur verbunden; sie dürfen nicht ungeprüft als Positionsnummer in jede Sequenz übertragen werden.

**Typische Schwierigkeit:** Die zweidimensionale Bildschirmprojektion kann zwei Atome dicht erscheinen lassen, die in der Tiefe getrennt liegen. Drehen und die numerische Messung ergänzen sich. Zwei Dezimalstellen dienen der konsistenten Anzeige, nicht der Behauptung einer entsprechenden experimentellen Genauigkeit.

### Station 3: Erklären

**Arbeitsauftrag:** Eine der beobachteten Nähen auswählen und mit den chemischen Gruppen verbinden. Die Antwort soll drei Teile enthalten: Beobachtung, mögliche Wechselwirkung und eine noch offene Aussage.

**Musterantwort:** „Das ausgewählte Stickstoffatom von Arg120 liegt nahe an einem Sauerstoff des Ibuprofens. Bei einer Carboxylatgruppe wäre eine günstige elektrostatische Wechselwirkung mit der positiv geladenen Argininseitenkette plausibel. Aus dem Abstand allein kenne ich aber noch nicht die Bindungsenergie oder die Hemmungsstärke.“

**Alternative:** Die Nähe der Tyrosin-OH-Gruppe ist mit einer Wasserstoffbrücke vereinbar. Für deren vollständige Beurteilung müssen Orientierung und Wasserstoffposition berücksichtigt werden. Ein gelungener Schülertext darf kürzer sein; entscheidend ist die sachliche Begrenzung.

**Vertiefung:** Fragen Sie, was beim Binden mit Wasser und Beweglichkeit geschieht. So wird verständlich, warum eine Summe schön sichtbarer Kontaktlinien noch keine freie Bindungsenthalpie ergibt. Für die Grundaufgabe ist diese thermodynamische Sprache nicht erforderlich.

### Station 4: Gegenprüfen

Die App stellt dem Strukturmodell einen zusätzlichen Befund aus der Originalstudie gegenüber. Bei **Y355F** wurde Tyrosin durch Phenylalanin ersetzt. Beide Reste besitzen einen aromatischen Ring; Phenylalanin fehlt die OH-Gruppe des Tyrosins. Die App zeigt dabei weiterhin die ursprüngliche Referenzstruktur, kein räumliches Modell der Variante. [1]

Im Wärmestabilitätstest erhöhte Ibuprofen die Stabilität der Y355F-Variante. Die Autoren werteten das als indirekten Hinweis auf Bindung. Unter den untersuchten Bedingungen zeigte der Aktivitätsversuch jedoch keine entsprechende Hemmung. Beide Versuche verwendeten ein R/S-Ibuprofen-Gemisch. Die räumliche Referenz und diese Funktionsversuche dürfen daher nicht als identische Beobachtung behandelt werden. [1]

**Arbeitsauftrag:** Welcher Versuch fragt nach einem indirekten Bindungshinweis, welcher nach Enzymaktivität? Welche Aussage aus Station 3 bleibt plausibel, welche braucht zusätzliche Daten?

**Musterantwort:** „Der Wärmetest zeigt, dass Ibuprofen die Stabilität dieser Proteinvariante verändert; das wird als Bindungshinweis gedeutet. Der Aktivitätstest beantwortet eine andere Frage. Ein Bindungshinweis allein beweist unter diesen Bedingungen keine Hemmung.“

**Didaktischer Wert:** Die Variante macht eine chemische Hypothese konkret. Zugleich verhindert sie, dass aus einer einzigen OH-Gruppe eine vollständige Erklärung der Arzneimittelwirkung konstruiert wird. Es wird nicht behauptet, die Mutation ändere ausschließlich einen isolierten Kontakt ohne weitere Folgen für das Protein.

### Station 5: Schlussfolgern und sichern

Lassen Sie die ursprüngliche Vermutung wieder aufrufen. Eine Überarbeitung ist erwünscht, wenn sie begründet wird. Als Abschluss genügen drei Sätze: „Beobachtet habe ich …“, „Das ist vereinbar mit …“, „Für die Aussage … brauche ich zusätzlich …“.

**Mögliches Ergebnis:** „In der experimentellen Struktur liegt S-Ibuprofen in einer Tasche von Maus-COX-2. Die Carboxylgruppe befindet sich nahe bei ausgewählten Atomen von Arg120 und Tyr355; dazu passen mögliche polare beziehungsweise elektrostatische Kontakte. Ob und wie stark die Enzymaktivität gehemmt wird, muss zusätzlich in einem Aktivitätsversuch untersucht werden.“

**Sicherung:** **„Protokoll als Markdown“** speichert Notizen und ausdrücklich übernommene Messwerte. Für eine Abbildung wird im unteren Seitenbereich **„Abbildung & Ansicht speichern“** geöffnet. Nach **„Vorschau erstellen“** können PNG und Legende heruntergeladen werden; eine Ansichtsdatei bewahrt zusätzlich Auswahl und Blickrichtung. Das Bild sollte genau die Aussage zeigen, die im Protokoll erläutert wird.

Notizen im Browser sind an Gerät und Browserprofil gebunden. Für die Abgabe oder dauerhafte Sicherung ist deshalb der Download vorgesehen. Die App versendet keine Schülerprotokolle automatisch. Papiernotizen sind eine gleichwertige Alternative, wenn das räumliche Modell gemeinsam untersucht wird.

## 7. Bereich 2: Vier Quellen im KI-Vergleich

### Die Reihenfolge als Untersuchung nutzen

Der zweite Bereich enthält in V0.5e vier Quellen: **Experiment**, **KI-Lauf 1**, **KI-Lauf 2** und **„KI-Lauf 3 · AlphaFold 3“**. Die Nummerierung ordnet unsere Unterrichtsbeispiele. Der dritte KI-Lauf ist ein anderes Verfahren und keine weitere Optimierungsstufe desselben Boltz-Modells.

Beginnen Sie mit dem Experiment. Wechseln Sie dann zum ersten Boltz-Ergebnis und fragen Sie zunächst nur: „Was sieht ähnlich aus, was ist chemisch anders?“ Die gleiche Blickrichtung und die überlagerte Referenz erleichtern den Vergleich. In **„Molekülform“** lässt sich die Konfiguration gezielt betrachten; in **„Bindungstasche“** stehen Umgebung und Kontakte im Vordergrund.

![Abbildung 4. Strukturvergleich auf Grundlage der geprüften COX-LAB-Daten. Die Vorhersagen wurden am Protein auf die Referenz ausgerichtet; der Ligand wurde nicht nachträglich separat passend gedreht. Die Darstellung ist eine aus den Koordinaten erzeugte Abbildung und kein Bildschirmfoto der App. Lauf 1 bleibt wegen der ausgegebenen R-Geometrie als Fehlerbeispiel gekennzeichnet. Datenbasis: [16, 17].](lehrkraefte_v1/04_modellvergleich.png)

### KI-Lauf 1: eine überzeugende Lage kann chemisch falsch sein

Der erste Boltz-Lauf setzt Ibuprofen nahe an die experimentelle Lage, erhält aber die verlangte S-Geometrie nicht. Die zentrale Frage ist deshalb nicht „Sieht es ungefähr richtig aus?“, sondern „Entspricht das ausgegebene Molekül dem vorgegebenen Stoff?“ Die Nähe zur Referenz kann den Stereofehler nicht aufheben.

**Arbeitsauftrag:** Nenne den erteilten Auftrag und den beobachteten Fehler. Formuliere, warum die Lage allein noch keine Freigabe rechtfertigt.

**Musterantwort:** „Es sollte S-Ibuprofen vorhergesagt werden. Die Koordinaten ergeben jedoch R-Geometrie. Deshalb ist dieses Modell für den vorgesehenen S-Vergleich fehlerhaft, auch wenn es nahe an der Referenz liegt.“

Für dieses Modell wird kein regulärer S-Pose-RMSD angegeben. Die Annäherungsbedienung ist vollständig ausgeblendet. Dadurch wird auch keine Bewegung nahegelegt, die eine Umformung von R zu S zeigen würde. Die statische Gegenüberstellung ist hier die passende Darstellung.

### KI-Lauf 2: gezielt besser, weiterhin prüfbedürftig

Nun zum zweiten Boltz-Lauf wechseln. Die S-Konfiguration ist erhalten. Die Schülerinnen und Schüler sollen mindestens eine Verbesserung und eine verbleibende Grenze nennen. Die zusätzliche Geometrieunterstützung wird als Veränderung der Berechnungsbedingungen erklärt, nicht als neues Training.

Die betrachteten Abstände betragen ungefähr 2,70 Å zu Arg120 und 2,64 Å zu Tyr355. Beide unterscheiden sich vom Experiment. Die Pose-RMSD von ungefähr 0,71 Å fasst die Lageabweichung der schweren Ibuprofenatome nach dem Proteinvergleich zusammen. Am Häm bleibt ein auffälligerer Abstand dokumentiert: Eisen zu Histidin-NE2 etwa 2,87 Å gegenüber etwa 2,12 Å im Experiment. [16]

**Musterantwort:** „Lauf 2 ist für unseren Auftrag besser geeignet, weil die S-Form erhalten bleibt. Die Lage ähnelt dem Experiment, stimmt aber nicht in jedem Detail überein. Das Modell ist dadurch weder insgesamt fehlerfrei noch eine Messung der Hemmungsstärke.“

### KI-Lauf 3: AlphaFold als zusätzliche Quelle

**„KI-Lauf 3 · AlphaFold 3“** zeigt die erste ausgelieferte Modelldatei des geprüften Serverauftrags. Die Proteinsequenz und die Zahl der Moleküle stimmen mit dem Boltz-Beispiel überein. Alle fünf Servermodelle wurden nachgeprüft und behalten S-Ibuprofen. Angezeigt wird Modell 0, ohne es wegen einer besonders kleinen Abweichung zum Experiment ausgewählt zu haben. [17]

Die Oberfläche benennt die abweichenden Bedingungen: neutrales IBP statt Carboxylat und eingeschaltete Strukturvorlagen. Die Lernenden können die gleiche Frage nach Molekülform und Kontakten stellen. Die zusätzliche Quelle bietet statische Ansichten, Messlinien, Referenzüberlagerung und Exporte. In dieser Fassung hat AlphaFold im Hauptvergleich keine Annäherungsanimation.

| Ausgewählter Abstand | Experiment | Boltz-Lauf 2 | AlphaFold-Modell 0 |
|---|---:|---:|---:|
| Arg120-NH2 zum zugeordneten Ibuprofen-O | 3,01 Å | 2,70 Å | 2,78 Å |
| Tyr355-OH zum zugeordneten Ibuprofen-O | 2,42 Å | 2,64 Å | 2,56 Å |
| Häm-Fe zu Histidin-NE2 | 2,12 Å | 2,87 Å | 2,09 Å |

In diesem angezeigten AlphaFold-Modell liegen die drei ausgewählten Abstände näher an der experimentellen Referenz. Das ist ein konkreter Befund. Es belegt keine allgemeine Überlegenheit von AlphaFold und keine höhere Arzneimittelwirksamkeit. Die übrigen vier AlphaFold-Modelle zeigen eigene Unterschiede; beispielsweise liegt der Häm–Histidin-Abstand über alle fünf Modelle ungefähr zwischen 2,09 und 2,62 Å. [17]

![Abbildung 5. Aus Originalkoordinaten berechnete Abstände in Ångström. Die Ibuprofen-Sauerstoffatome werden über eine einmal festgelegte räumliche Ligandenzuordnung verglichen; es wird nicht pro Kontakt der jeweils kürzeste Abstand ausgewählt. Die Werte sind geometrische Befunde, keine Bindungsenergien. Datenbasis: [16, 17].](lehrkraefte_v1/05_kontaktabstaende.png)

### Die beiden AlphaFold-Lagewerte verständlich erklären

Für Modell 0 wird eine Abweichung von **0,29 Å** angegeben, wenn die beiden Carboxyl-Sauerstoffpositionen beim räumlichen Vergleich als austauschbar zugeordnet werden. Hält man die chemisch unterschiedlichen Sauerstoffatome des neutralen COOH-Eintrags strikt auseinander, ergeben sich **0,85 Å**. Beide Werte gehören zur transparenten Beschreibung desselben Ergebnisses. [17]

Eine geeignete Lehrererklärung lautet: „Für einen Vergleich müssen wir festlegen, welches Atom welchem Atom entspricht. Bei der neutralen Säure sind die beiden Sauerstoffatome chemisch unterschiedlich. Bei einer vereinheitlichten Betrachtung der beiden Sauerstoffpositionen können wir sie vertauscht zuordnen. Dann wird die Lageabweichung kleiner, obwohl kein Atom bewegt wurde.“

Die ursprüngliche Eingabe, Ladung, Bindungsordnungen und Koordinaten werden durch diese Auswertung nicht verändert. Nur für die Zuordnung werden vorübergehende Molekülgraphkopien in eine gemeinsame Carboxylatform gebracht. Die kleinere Zahl macht aus dem ursprünglichen neutralen AlphaFold-Liganden kein nachträglich berechnetes Carboxylat. In einer kurzen Unterrichtssequenz muss dieser technische Schritt nicht im Detail entwickelt werden; beide Zahlen sollen aber gemeinsam und mit ihrer Bedeutung sichtbar bleiben.

Der ausführliche **AlphaFold-Exkurs** bietet dieselben drei geeigneten Vergleichsquellen, die fünf Serverausgaben und weiterführende Erläuterungen. Er bleibt ein Zusatzangebot. Der Hauptweg kann nach der begrenzten Auswertung zur Enzymmatrix weiterführen.

### Die Annäherungsanimation richtig einsetzen

Für Experiment und zweiten Boltz-Lauf lässt sich eine schematische Annäherung ansehen. Sie führt zur gespeicherten Endlage. **„Protein und Umgebung“** und **„Bindungstasche nah“** verändern den Ausschnitt, in dem die Bewegung betrachtet wird. Pause und direkte Endlage helfen bei der Besprechung.

Zeigen Sie die Animation erst, nachdem die Lernenden die statische Endlage kennen. Eine passende Ankündigung ist: „Wir lassen das Molekül jetzt zur vorhandenen Lage wandern, damit wir die räumliche Beziehung leichter verfolgen können.“ Weg, Geschwindigkeit und Wiedergabedauer sind gestaltet. Die Animation berechnet weder Diffusion noch eine Bindungskinetik oder molekulare Dynamik. Ein im Protein ausgeblendeter Bereich ist eine Darstellungshilfe und kein nachgewiesener Eintrittskanal.

Eine kurze Rückfrage sichert die Modellkritik: „Welche Information stammt aus den Koordinaten, welche wurde für die Darstellung gestaltet?“ Erwartet wird: Die Endlage stammt aus dem gewählten Datensatz; der gezeigte Weg und seine zeitliche Ausführung sind eine Illustration.

## 8. Bereich 3: COX-1, COX-2 und zwei Wirkstoffe vergleichen

### Erst nur eine Bedingung verändern

Die Matrix enthält vier Kombinationen: COX-1 beziehungsweise COX-2, jeweils mit S-Ibuprofen oder Celecoxib. Beginnen Sie mit dem bereits bekannten COX-2/Ibuprofen-Beispiel. Wechseln Sie zunächst nur den Wirkstoff oder nur das Enzym. Anschließend kann innerhalb einer Kombination zwischen KI und Experiment umgeschaltet werden.

Diese Reihenfolge erleichtert die Zuordnung sichtbarer Unterschiede: Wenn gleichzeitig Enzym, Wirkstoff und Quelle wechseln, ist ein sichtbarer Unterschied kaum eindeutig zuzuordnen. Die App erhält beim Umschalten die Blickrichtung. Eine gleiche Kameraperspektive erzeugt aber keine Identität der zugrunde liegenden biologischen Proben.

Alle vier KI-Modelle verwenden Maus-Sequenzen. Die experimentellen COX-2-Referenzen stammen ebenfalls von der Maus; die COX-1-Referenzen stammen vom Schaf. Die Auswahl ist in den Quellenangaben sichtbar. Unterschiede zwischen einer COX-1-KI-Struktur und ihrer Referenz können daher neben dem Verfahren auch Spezies, Konstrukt und experimentelle Bedingungen betreffen. [18]

### Vergleichsstelle 523: eine Seitenkette als Erklärungsansatz

Aktivieren Sie bei Celecoxib **„Vergleichsstelle 523 hervorheben“**. Die App markiert Isoleucin in COX-1 und Valin in COX-2 an den einander zugeordneten Positionen. Isoleucin besitzt die größere Seitenkette. Das liefert eine anschauliche Hypothese über verfügbare Räume und mögliche Kontakte.

Die Schülerfrage sollte offen bleiben: „Wie könnte dieser Unterschied beeinflussen, welche Lagen der Wirkstoff einnehmen kann?“ Eine voreilige Antwort „Celecoxib kann deshalb unmöglich in COX-1 binden“ wird anschließend mit der experimentellen COX-1/Celecoxib-Struktur geprüft. Dort ist eine veränderte Stellung von Ile523 beschrieben, die die Bindung ermöglicht. Proteine sind beweglich; eine einzelne Seitenkette ist keine starre Tür. [10]

**Musterantwort:** „Die größere Isoleucin-Seitenkette kann den verfügbaren Raum beeinflussen. Sie verhindert die beobachtete Celecoxibbindung in COX-1 aber nicht grundsätzlich. Der Unterschied liefert einen Erklärungsansatz, reicht allein jedoch nicht aus, um die Hemmwirkung zu bestimmen.“

Die historische Bezeichnung 523 bleibt eine Zuordnung. Tatsächliche Restnummern und selbst die Identität anderer entsprechender Reste können zwischen den verwendeten Sequenzen abweichen. Für eine exakte Auswertung sind deshalb die Angaben des aktiven Datensatzes maßgeblich. [18]

### Hemmung mit einer eigenen Datenart beurteilen

Unter **„Was zeigt erst ein Hemmungsversuch?“** werden Werte aus Warner et al. geöffnet. Die App verwendet genau die Spalten COX-1 und WHMA-COX-2 aus Tabelle 1 der Studie. COX-1 wurde in menschlichem Vollblut untersucht; WHMA-COX-2 mit zuvor stimulierten humanen A549-Zellen und zugesetztem menschlichem Blut. Das sind benannte biologische Präparationen mit unterschiedlichen gemessenen Produkten. [11]

**IC₅₀** bezeichnet hier die Wirkstoffkonzentration, bei der die Bildung des gemessenen Produkts gegenüber der Kontrolle ohne Wirkstoff auf die Hälfte sinkt. Ein kleinerer Wert bedeutet unter diesen Versuchsbedingungen, dass eine geringere Konzentration für diesen Effekt genügte. Die IC₅₀ ist keine Medikamentendosis, keine direkte Bindungskonstante und keine allgemeine Rangliste klinischer Wirksamkeit.

| Wirkstoff der Studie | COX-1: IC₅₀ | WHMA-COX-2: IC₅₀ |
|---|---:|---:|
| Ibuprofen | 7,6 µM | 20 µM |
| Celecoxib | 1,2 µM | 0,34 µM |

**Arbeitsauftrag:** Vergleiche zuerst innerhalb eines Wirkstoffs die beiden Werte. In welcher Präparation war die geringere Konzentration nötig? Verbinde dieses Ergebnis anschließend mit dem Strukturvergleich, ohne die beiden Datenarten gleichzusetzen.

**Erwartungshorizont:** In dieser Versuchsreihe liegt der Ibuprofenwert für COX-1 niedriger als der WHMA-COX-2-Wert. Bei Celecoxib ist es umgekehrt. Das stützt die Aussage einer bevorzugten COX-2-Hemmung von Celecoxib in diesem benannten Vergleich. Daraus folgt weder „Ibuprofen wirkt nur auf COX-1“ noch „Celecoxib kann nicht an COX-1 binden“.

![Abbildung 6. Experimentelle Werte nach Warner et al. 1999, Tabelle 1: COX-1 und WHMA-COX-2, jeweils in µM. Die Daten stammen aus menschlichem Material und wurden unabhängig von den gezeigten Maus- beziehungsweise Schafstrukturen erhoben. Sie werden nicht aus den KI-Modellen oder Atomabständen berechnet. Quelle: [11].](lehrkraefte_v1/06_hemmungsdaten.png)

### Eine mögliche rechnerische Vertiefung

Fortgeschrittene Lernende können die Quotienten der beiden IC₅₀-Werte bilden. Für Celecoxib beträgt COX-1/WHMA-COX-2 ungefähr 3,5; für Ibuprofen ungefähr 0,38. Die Rechnung beschreibt das Verhältnis der hier ausgewählten Werte. Sie sollte stets zusammen mit den Assaybezeichnungen stehen. Eine universelle „Selektivitätszahl“ unabhängig vom Versuch entsteht daraus nicht.

Die Studie enthält außerdem einen anderen COX-2-Vollblutassay. Dessen Spalte wird in COX-LAB nicht mit WHMA vermischt. Eine enantiomerenreine S-Ibuprofen-Probe ist im Methodentext für die gezeigten Hemmungswerte nicht belegt. Deshalb sind diese Human-Daten keine quantitative Validierung unserer Maus-S-Ibuprofen-Strukturmodelle. Die Stärke des Unterrichtsbeispiels liegt in der Ergänzung verschiedener Informationsarten. [11, 18]

### Den vollständigen Forschungsweg abschließen

Die Abschlussfrage verbindet die drei Bereiche: **„Was zeigt eine Struktur – und welche Aussage braucht ein zusätzliches Experiment?“** Lassen Sie dazu einen räumlichen Befund, einen KI-Prüfbefund und einen Funktionsbefund nennen. Für jeden Befund soll die Quelle erkennbar sein.

**Mögliches Abschlussstatement:** „Die Struktur zeigt eine mögliche beziehungsweise experimentell gestützte Anordnung des Wirkstoffs. Bei der KI müssen wir außerdem prüfen, ob das Molekül chemisch stimmt; im ersten Lauf war das nicht der Fall. Wie stark die Enzymaktivität abnimmt, zeigt erst ein eigener Hemmungsversuch unter benannten Bedingungen.“

Die Notizen der drei App-Bereiche bleiben jeweils dort gespeichert. Im KI-Vergleich und in der Matrix können das jeweilige Markdown-Protokoll sowie Abbildung und Bildlegende heruntergeladen werden. Die Klasse sollte vorab wissen, welche Dokumente für die gemeinsame Auswertung benötigt werden. Eine kleine, klare Auswahl ist hilfreicher als eine Sammlung aller möglichen Exporte.

![Abbildung 7. Unterrichtlicher Weg durch COX-LAB V0.5e. Die Pfeile zeigen eine empfohlene Bearbeitungsfolge, keine technischen Zugangssperren. Der AlphaFold-Lauf gehört zu den auswählbaren Quellen in Bereich 2; der ausführliche Methodenexkurs bleibt zusätzlich verfügbar. Grundlage: die Benutzerführung der App.](lehrkraefte_v1/07_forschungsweg.png)

## 9. Häufige Fehlvorstellungen gezielt aufgreifen

| Aussage im Unterricht | Sinnvolle Rückfrage oder Korrektur |
|---|---|
| „COX-1 ist gut, COX-2 ist schlecht.“ | Welche normalen Funktionen können auch COX-2-Produkte erfüllen? Wirkung und Nebenwirkung hängen vom biologischen Zusammenhang ab. |
| „A und B sind COX-1 und COX-2.“ | A/B bezeichnen Untereinheiten derselben untersuchten Struktur; der Enzymtyp steht gesondert an der Quelle. |
| „Die Linie ist eine chemische Bindung.“ | Welche zwei Atomzentren verbindet sie? Zunächst zeigt sie nur den ausgewählten Abstand. |
| „Der kürzere Kontakt ist stärker.“ | Sind die chemischen Gruppen, Winkel und die Umgebung überhaupt gleich? Welche Größen fehlen? |
| „Ser530 hat keine Funktion, weil der Abstand groß ist.“ | Wir messen nur Ser530-OG zu einem ausgewählten Ibuprofen-O; andere Kontakte und Funktionen sind damit nicht geprüft. |
| „Die KI hat R in S umgewandelt.“ | Beide Eingaben verlangten S. Der erste Lauf gab R aus; der zweite erhielt S. Es wurde keine chemische Reaktion simuliert. |
| „Lauf 3 ist die dritte Verbesserung von Boltz.“ | Lauf 3 stammt von AlphaFold 3 und hat teilweise andere Eingaben. Die Nummer ordnet das Unterrichtsbeispiel. |
| „0,29 Å beweist, dass AlphaFold immer besser ist.“ | Welche Atomzuordnung wurde verwendet? Warum steht auch 0,85 Å dabei? Welche Bedingungen unterschieden sich? |
| „Celecoxib kann nur in COX-2 liegen.“ | Was zeigt die experimentelle COX-1/Celecoxib-Struktur? Bindung und bevorzugte Hemmung sind verschiedene Aussagen. |
| „Die Animation zeigt den tatsächlichen Bindungsweg.“ | Welche Größen wurden berechnet? Die Endlage stammt aus dem Datensatz, Weg und Dauer sind gestaltet. |
| „Ein hoher KI-Vertrauenswert bedeutet ein sicheres Medikament.“ | Ein Strukturvertrauenswert untersucht keine Wirkung, Verteilung oder Nebenwirkung im Organismus. |

Die Tabelle ist als Gesprächshilfe gedacht. Es ist nicht erforderlich, alle Fehlvorstellungen vorab vorzulesen. Greifen Sie sie auf, wenn sie in einer Schüleraussage auftreten, und verlangen Sie anschließend eine präzisere Formulierung mit Bezug zum beobachteten Befund.

## 10. Lernende unterstützen und Ergebnisse beurteilen

### Hilfen in kleinen Schritten

Bei Schwierigkeiten mit der Orientierung sollte zunächst nur das Zielmolekül gesucht werden. Erst danach kommen Restnamen und Messlinien hinzu. Bei Schwierigkeiten mit der Chemie hilft die zweidimensionale Ibuprofenabbildung neben der 3D-Ansicht. Lernende können denselben Bereich in beiden Darstellungen zeigen und begründen, warum er polar beziehungsweise überwiegend unpolar ist.

Für sprachliche Unterstützung eignen sich Satzanfänge: „In der Quelle … beobachte ich …“, „Das ist mit … vereinbar, weil …“, „Die Aussage … ist damit noch nicht geprüft.“ Diese Formulierungen unterstützen die Trennung von Befund und Schlussfolgerung, ohne den fachlichen Inhalt vorzugeben.

Bei räumlichen Aufgaben kann eine gemeinsam geführte Demonstration sinnvoller sein als längeres ungerichtetes Drehen. Die Schaltflächen für Drehen und Zoom bieten eine Alternative zur Mausgeste. Beschriftungen und Zahlen sollten zusätzlich zur Farbe verwendet werden. Wenn die Grafik auf einem Gerät ausfällt, kann die Gruppe an einem funktionierenden Gerät weiterarbeiten; rein tabellarische Arbeit darf nicht als selbst durchgeführte räumliche Beobachtung ausgegeben werden.

### Unterschiedliche Anspruchsniveaus

**Grundniveau:** Protein und Ligand unterscheiden, zwei Abstände mit Quelle nennen, Stereofehler erkennen und eine offene Frage formulieren. Das ist bereits ein sinnvoller Lernertrag.

**Regeln anwenden:** Protonierung und mögliche Wechselwirkungen einbeziehen, Bindung gegen Hemmung abgrenzen und die Matrix mit den experimentellen IC₅₀-Werten verbinden. Hier werden verschiedene chemische Konzepte zusammengeführt.

**Vertiefung:** Sauerstoffzuordnung bei der RMSD, Grenzen von Konfidenzwerten, unterschiedliche Arten von Eingabeinformation, Artenunterschiede und das Verhältnis von Strukturbildung und Messdaten diskutieren. Diese Ebene passt zu fortgeschrittenen Gruppen oder einer anschließenden Seminararbeit; sie ist kein versteckter Mindeststandard für den Einstieg.

### Eine kurze formative Rückmeldung

Für die Rückmeldung können vier Kriterien verwendet werden: Ist der Befund wiederauffindbar? Passt die chemische Erklärung? Wird eine Grenze genannt? Ist die benötigte zusätzliche Untersuchung zur offenen Frage passend gewählt? Ein präziser kurzer Text kann diese Kriterien besser erfüllen als eine lange Beschreibung vieler gleichzeitig sichtbarer Details.

Eine mögliche Abschlussaufgabe lautet: „Wähle eine Aussage aus deinem Protokoll, die du gut belegen kannst, und eine, für die noch Daten fehlen. Nenne jeweils, was du als Beleg verwendest beziehungsweise welche Untersuchung du ergänzen würdest.“ So wird wissenschaftliches Denken bewertet, ohne eine automatische Richtig-falsch-Bewertung durch die App vorzutäuschen.

Eine zweite Möglichkeit ist ein kurzer Quellenwechsel-Auftrag: „Zeige denselben Kontakt in Experiment und einer KI-Vorhersage. Nenne eine Ähnlichkeit, einen Unterschied und eine Bedingung, die den Vergleich einschränkt.“ Damit werden Bedienung, Beobachtung und Einordnung gemeinsam sichtbar.

## 11. Hinweise für den ersten Einsatz mit einer Klasse

Die erste Klassenerprobung soll vor allem zeigen, ob die vorgesehenen Lernhandlungen tatsächlich ausgelöst werden. Ein funktionierender Knopf und ein wissenschaftlich korrekter Text sind notwendige Voraussetzungen, beweisen aber noch keine niedrige Zugangsschwelle für eine konkrete Lerngruppe.

Notieren Sie deshalb nach der Stunde wenige beobachtbare Punkte: Finden die Lernenden ohne Einzelhilfe den Einstieg? Können sie Protein, Ibuprofen und Häm unterscheiden? Nutzen sie die nächste Handlung im Forschungsweg? Entsteht eine eigene Beobachtung, oder werden nur Erläuterungen abgeschrieben? Wird der Unterschied zwischen Bindung und Hemmung am Ende sprachlich klarer?

Hilfreich ist eine kurze Sammlung typischer Fragen, jeweils mit der Station, an der sie auftraten. Daraus lassen sich konkrete Verbesserungen ableiten: eine unverständliche Bezeichnung, ein zu großer Sprung im Vorwissen oder eine überladene Ansicht. Eine allgemeine Rückmeldung wie „spannend“ oder „schwierig“ wird dadurch um verwertbare Beobachtungen ergänzt.

**Vor der Stunde:** Geräte und WebGL prüfen; Startlink und Schülerskriptum bereitstellen; Zeitrahmen und gewünschte Protokolle festlegen; die Unterscheidung zwischen Ansichten und Denkstationen selbst einmal durchgehen.

**Während der Stunde:** zuerst eine Beobachtung verlangen; bei Deutungen nach dem Beleg fragen; die Quelle mitnennen lassen; die Animation kurz einordnen; bei Schwierigkeiten eine konkrete nächste Handlung anbieten.

**Am Ende:** Protokolle herunterladen; einen Befund und eine offene Frage sichern; Rückmeldung zur Bedienung und zum Verständnis trennen. Die Ausgangsvermutung darf verändert worden sein. Gerade eine begründete Revision zeigt, dass mit den Daten gearbeitet wurde.

## 12. Begriffe zum Nachschlagen

| Begriff | Bedeutung in diesem Unterrichtsbeispiel |
|---|---|
| Analgetikum | Arzneimittel mit schmerzlindernder Wirkung. |
| Aminosäurerest | In eine Proteinkette eingebaute Aminosäure. |
| Bindungslage, Pose | Räumliche Anordnung eines Liganden relativ zum Protein. |
| Carboxylat | Deprotonierte Carboxylgruppe mit negativer Gesamtladung; die Ladung ist über beide Sauerstoffatome delokalisiert. |
| CCD | Chemical Component Dictionary; chemische Definitionen und Atombezeichnungen für Komponenten in Strukturdateien. |
| Cα-Atom | Zentrales Kohlenstoffatom eines Aminosäurerests; dient hier zur Überlagerung entsprechender Proteinpositionen. |
| Cofaktor, Häm | Nichtproteinischer Bestandteil, der zur Funktion beitragen kann; Häm enthält ein Eisenion und gehört zur Peroxidasefunktion des COX-Enzyms. |
| COX-1/COX-2 | Verwandte Enzymtypen; nicht mit den Untereinheiten A/B zu verwechseln. |
| Elektronendichte | Aus Röntgenbeugungsdaten abgeleitete räumliche Information, an die ein Strukturmodell angepasst wird. |
| Enzymaktivität | Umsetzung eines Substrats pro Zeit unter angegebenen Bedingungen. |
| Enantiomere | Nicht deckungsgleiche Spiegelbildformen; bei Ibuprofen R und S. |
| Hemmstoff | Stoff, der unter bestimmten Bedingungen die Enzymaktivität verringert. |
| IC₅₀ | Konzentration für die Halbierung einer gemessenen Aktivität beziehungsweise Produktbildung im benannten Assay. |
| Ligand | Gebundenes Molekül oder Ion; die Bezeichnung allein sagt noch nichts über eine Hemmwirkung. |
| MSA | Alignment mehrerer verwandter Sequenzen; zusätzliche Informationsquelle für die Vorhersage. |
| PAE | Vorhergesagte Unsicherheit der relativen Position von Modellteilen nach einer bestimmten Ausrichtung. |
| pLDDT | Interner Vertrauenswert zur lokalen vorhergesagten Struktur; keine Wahrscheinlichkeit klinischer Wirksamkeit. |
| Protonierung | Zustand einer Gruppe hinsichtlich gebundener oder abgegebener Protonen. |
| RMSD | Zusammenfassendes geometrisches Abweichungsmaß für festgelegte zugeordnete Atome. |
| Selektivität | Bevorzugte Wirkung auf eines von mehreren untersuchten Zielen unter benannten Vergleichsbedingungen. |
| Strukturvorlage | Bekannte Struktur, die als zusätzliche Information in einen Vorhersageablauf eingehen kann. |
| Ångström | Längeneinheit: 1 Å = 0,1 nm. |

## 13. Quellen und weiterführende Unterlagen

Die nummerierten Quellen tragen jeweils die im Text benannten Aussagen. Projektberichte belegen unsere konkreten Eingaben, Zuordnungen und Ergebnisse; sie sind keine unabhängigen allgemeinen Leistungsstudien. Die medizinischen Quellen dienen der fachlichen Unterrichtseinordnung. Die Abbildungen dieses Bandes sind eigens erstellte Schemata oder Darstellungen der genannten Daten; übernommene App-Daten behalten ihre jeweiligen Quellenhinweise.

**[1] Orlando, B. J.; Lucido, M. J.; Malkowski, M. G. (2015).** *The structure of ibuprofen bound to cyclooxygenase-2.* Journal of Structural Biology 189, 62–66. Originalarbeit zu 4PH9, Racemat bei der Kristallisation, zugeordnetem S-Ibuprofen, ausgewählten Kontakten und den ergänzenden Variantenversuchen. [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC4276492/) · [DOI](https://doi.org/10.1016/j.jsb.2014.11.005).

**[2] RCSB PDB, 4PH9.** Experimenteller Strukturdatensatz: Maus-COX-2, S-Ibuprofen, Röntgenbeugung, Auflösung 1,81 Å. [Datensatz](https://www.rcsb.org/structure/4PH9). Die chemische Komponentendefinition ist separat unter [CCD IBP](https://www.rcsb.org/ligand/IBP) dokumentiert.

**[3] Picot, D.; Loll, P. J.; Garavito, R. M. (1994).** *The X-ray crystal structure of the membrane protein prostaglandin H2 synthase-1.* Nature 367, 243–249. Primärstruktur zur Organisation der Cyclooxygenase- und Peroxidasebereiche. [DOI und Verlagsseite](https://doi.org/10.1038/367243a0). Ergänzend Yuan, C. et al. (2006): *Partnering between monomers of cyclooxygenase-2 homodimers.* PNAS 103, 6142–6147; Originalarbeit zur funktionellen Kopplung mit Beschreibung der PGG₂/PGH₂-Reaktionsfolge. [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC1458845/) · [DOI](https://doi.org/10.1073/pnas.0601805103).

**[4] DailyMed.** *IBUPROFEN suspension*, aktualisiert am 15.07.2026. Offizielle Produktinformation, besonders Description, Clinical Pharmacology und Warnings; Säurekonstante, Racemat, chirale Inversion und medizinische Einordnung. [Fachinformation](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=38ebacc3-378f-483e-babc-76119677e7df). Für das COX-Wirkprinzip ergänzend *CALDOLOR – ibuprofen injection*, Abschnitt 12.1: [Fachinformation](https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=1eaa7790-f1a1-4f51-b10a-cbbaf033f684).

**[5] U.S. Food and Drug Administration (2024).** *CELEBREX prescribing information*. Wirkmechanismus und weiterhin bestehende gastrointestinale, renale und kardiovaskuläre Risiken; insbesondere Abschnitte 5 und 12.1. [Offizielle Fachinformation](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/020998s058lbl.pdf).

**[6] European Medicines Agency.** *Updated advice on use of high-dose ibuprofen.* Regulatorische Einordnung kardiovaskulärer Risiken. Hier für den Zusammenhang zwischen Risiko und Anwendungsbedingungen herangezogen; keine Dosierungsanleitung im Lehrmaterial. [EMA-Mitteilung](https://www.ema.europa.eu/en/news/updated-advice-use-high-dose-ibuprofen).

**[7] Therland, K. L. et al. (2004).** *Cycloxygenase-2 is expressed in vasculature of normal and ischemic adult human kidney and is colocalized with vascular prostaglandin E2 EP4 receptors.* Journal of the American Society of Nephrology 15, 1189–1198. Originaluntersuchung an menschlichem Gewebe; Beleg gegen eine Beschränkung von COX-2 auf entzündetes Gewebe. [PubMed](https://pubmed.ncbi.nlm.nih.gov/15100359/) · [DOI](https://doi.org/10.1097/01.asn.0000124673.79934.24). Ergänzend Kirkby et al. (2018), experimentelle Untersuchung zur renalen Gefäßregulation; Tiermodell und Übertragungsgrenzen beachten: [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC5770101/).

**[8] Baillie, T. A. et al. (1989).** *Mechanistic studies of the metabolic chiral inversion of (R)-ibuprofen in humans.* Originaluntersuchung zur metabolischen R→S-Inversion. [PubMed](https://pubmed.ncbi.nlm.nih.gov/2724138/).

**[9] Loll, P. J.; Picot, D.; Garavito, R. M. (1995).** *The structural basis of aspirin activity inferred from the crystal structure of inactivated prostaglandin H2 synthase.* Nature Structural Biology 2, 637–643. Strukturgrundlage des Mechanismus anhand eines inaktivierten Enzyms; die Untersuchung verwendet ein Aspirinanalogon. Sie ist keine direkte Filmaufnahme des Reaktionsablaufs. [DOI](https://doi.org/10.1038/nsb0895-637).

**[10] Rimon, G. et al. (2010).** *Coxibs interfere with the action of aspirin by binding tightly to one monomer of cyclooxygenase-1.* PNAS 107, 28–33. Originalarbeit zu Celecoxibbindung an COX-1, veränderter Ile523-Stellung und funktioneller Einordnung. [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC2806742/) · [DOI](https://doi.org/10.1073/pnas.0909765106).

**[11] Warner, T. D. et al. (1999).** *Nonsteroid drug selectivities for cyclo-oxygenase-1 rather than cyclo-oxygenase-2 are associated with human gastrointestinal toxicity: a full in vitro analysis.* PNAS 96, 7563–7568. Tabelle 1 und Methoden; verwendet werden ausschließlich COX-1 und WHMA-COX-2. [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC22126/) · [DOI](https://doi.org/10.1073/pnas.96.13.7563).

**[12] RCSB PDB-101.** *Crystallographic Structure Factors, Electron Density, and the Phase Problem; Resolution; R-value and R-free.* Methodenerklärung der Protein Data Bank. [Lehrmaterial](https://pdb101.rcsb.org/learn/guide-to-understanding-pdb-data/crystallographic-structure-factors-and-electron-density-resolution-and-r-value).

**[13] Passaro, S. et al. (2025).** *Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction.* bioRxiv-Preprint. Verfahren und Trainingsgrundlagen; die hier eingesetzten Strukturvorhersagen sind nicht mit einer experimentell geprüften Affinitätsmessung gleichzusetzen. [Volltext](https://pmc.ncbi.nlm.nih.gov/articles/PMC12262699/) · [DOI](https://doi.org/10.1101/2025.06.14.659707).

**[14] Abramson, J. et al. (2024).** *Accurate structure prediction of biomolecular interactions with AlphaFold 3.* Nature 630, 493–500. [Originalpublikation](https://www.nature.com/articles/s41586-024-07487-w) · [DOI](https://doi.org/10.1038/s41586-024-07487-w). Ergänzend die offizielle [Dokumentation der Ausgaben und Konfidenzmaße](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md).

**[15] Boltz, offizielle Dokumentation.** *Prediction.* Eingaben, Sequenzinformationen und Geometriehilfen. Der Projektrücklauf dokumentiert den tatsächlich verwendeten festen Softwarestand. [Dokumentation](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md).

**[16] COX-LAB: Referenz, Pilotläufe und Nachprüfung.** [Dokumentation der Messpaare](https://ekerzendorfer.github.io/COX_LAB/docs/V0.2b_MESSPUNKTE.md), [erster Pilotlauf](https://ekerzendorfer.github.io/COX_LAB/docs/pilots/20261202T211155Z-d6261d9c/COX_Pilot_Nachpruefung_V0.4b2.md), [zweiter Pilotlauf](https://ekerzendorfer.github.io/COX_LAB/docs/pilots/20261203T080559Z-02e182a1/COX_Pilot_Nachpruefung_V0.4c.md) und [veränderte Berechnungsvorgaben](https://ekerzendorfer.github.io/COX_LAB/docs/V0.4c_FOLGELAUF.md). Projektspezifische Belege zu S/R, Eingaben, 549-Cα-Ausrichtung und Kontaktabständen.

**[17] COX-LAB: AlphaFold-Nachprüfung vom 4.12.2026.** [Fachbericht](https://ekerzendorfer.github.io/COX_LAB/docs/af3/20261204-cox2-ibuprofen/COX_AF3_Nachpruefung_20261204.md) und [vollständige maschinenlesbare Auswertung](https://ekerzendorfer.github.io/COX_LAB/docs/af3/20261204-cox2-ibuprofen/scientific-review.json). Enthält alle fünf Modelle, ursprüngliche Chemie, Vorlagen, beide Sauerstoffzuordnungen und Geometrieprüfungen. Diese Daten und davon abgeleitete Darstellungen unterliegen den [AlphaFold Server Output Terms of Use](https://alphafoldserver.com/output-terms). Für den Vergleich wurde der ganze Komplex starr gedreht und verschoben; seine interne Molekülgeometrie blieb unverändert.

**[18] COX-LAB: Vergleichsmatrix und Referenzen.** [Berechnungsübersicht V0.5a](https://ekerzendorfer.github.io/COX_LAB/docs/V0.5a_BERECHNUNGEN.md) und [Lernbegleitung zur Matrix](https://ekerzendorfer.github.io/COX_LAB/docs/unterricht/COX_LAB_Enzym_Wirkstoffvergleich_V0.5b.md). Experimentelle Referenzen: [1EQG](https://www.rcsb.org/structure/1EQG), [3KK6](https://www.rcsb.org/structure/3KK6), [4PH9](https://www.rcsb.org/structure/4PH9), [3LN1](https://www.rcsb.org/structure/3LN1). Artzuordnung: COX-1 Schaf, COX-2 Maus; KI-Eingaben Maus.

**[19] EMBL-EBI, AlphaFold-Kurs.** *AlphaFold Server: Your gateway to AlphaFold 3.* Zugang mit Google-Konto und kostenloser nichtkommerzieller Nutzung; die tatsächlich verfügbare Serveroberfläche und ihr Kontingent sind jeweils zu prüfen. [Kursseite](https://www.ebi.ac.uk/training/online/courses/alphafold/alphafold-3-and-alphafold-server/alphafold-server-your-gateway-to-alphafold-3/). Nutzungsbedingungen: [Google AlphaFold Server Additional Terms](https://www.gstatic.com/alphafoldserver/app/app/routes/terms_text/AlphaFold-Server-Additional-Terms-of-Service.pdf).
