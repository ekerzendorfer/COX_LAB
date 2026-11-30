/** Learner-facing research prompts; source evidence is shown only on request. */
export const ARTICLE_QUESTION = 'Was zeigt die Lage von S-Ibuprofen in Maus-COX-2 – und welche Aussage über seine Wirkung braucht zusätzliche Experimente?';

export const RESEARCH_STEPS = Object.freeze([
  Object.freeze({
    id: 'hypothesis',
    title: 'Vermuten',
    prompt: 'Betrachte zunächst den Überblick. Welche Eigenschaften des Ibuprofens und seiner Umgebung könnten für die Bindung wichtig sein? Halte eine eigene Vermutung mit einer kurzen Begründung fest.',
    placeholder: 'Ich vermute …, weil …',
    view: 'overview',
  }),
  Object.freeze({
    id: 'observation',
    title: 'Beobachten',
    prompt: 'Untersuche die Bindungstasche. Vergleiche anschließend unter „Kontakte messen“ die drei ausgewählten Atompaare mit Arg120, Tyr355 und Ser530. Beschreibe die räumliche Lage und die Abstände. Nenne die betrachtete Untereinheit. Ein Wechsel zu B ermöglicht eine Gegenprobe.',
    placeholder: 'In Untereinheit … beobachte ich … Die ausgewählten Abstände unterscheiden sich …',
    view: 'contacts',
    contactId: 'arg120',
  }),
  Object.freeze({
    id: 'explanation',
    title: 'Erklären',
    prompt: 'Wähle eine beobachtete Nähe aus. Welche chemischen Gruppen könnten dort miteinander wechselwirken? Begründe deine Vermutung mit bekannten chemischen Begriffen. Trenne dabei das, was du siehst, von deiner Erklärung.',
    placeholder: 'Die Nähe zwischen … und … könnte … ermöglichen. Dafür spricht … Noch ungeprüft ist …',
    view: 'pocket',
  }),
  Object.freeze({
    id: 'crosscheck',
    title: 'Gegenprüfen',
    prompt: 'Lies die beiden Quellenhinweise. Welche Aussage wird durch die Struktur gestützt, und was wurde im zusätzlichen Experiment untersucht? Erkläre, weshalb ein Hinweis auf Bindung allein noch keine Hemmung belegt.',
    placeholder: 'Meine Erklärung wird durch … gestützt oder begrenzt. Das zusätzliche Experiment zeigt …',
    view: 'contacts',
    contactId: 'tyr355',
  }),
  Object.freeze({
    id: 'conclusion',
    title: 'Schlussfolgern',
    prompt: 'Beantworte die Leitfrage in drei kurzen Sätzen: Was hast du beobachtet? Was darfst du daraus begründet folgern? Welche Frage bleibt offen, und welche zusätzliche Untersuchung könnte sie beantworten?',
    placeholder: 'Beobachtet habe ich …\nDaraus darf ich folgern …\nOffen bleibt … Dafür müsste man …',
    view: 'pocket',
  }),
]);

export const EVIDENCE = Object.freeze([
  Object.freeze({
    id: 'structure',
    title: 'Was die Struktur zeigt',
    text: 'PDB 4PH9 beschreibt Maus-COX-2 mit S-Ibuprofen. Das Strukturmodell wurde aus Röntgenbeugungsdaten bestimmt; die Auflösung beträgt 1,81 Å. Die App verwendet seine ursprünglichen Atomkoordinaten. Ein daraus berechneter Atomabstand beschreibt die Geometrie dieses Modells. Er ist kein gemessener Wert für die Bindungs- oder Hemmungsstärke.',
    sources: Object.freeze([
      Object.freeze({ label: 'PDB 4PH9 · experimentelle Struktur', url: 'https://www.rcsb.org/structure/4PH9' }),
    ]),
  }),
  Object.freeze({
    id: 'experiment',
    title: 'Was zusätzlich experimentell geprüft wurde',
    text: 'In der Studie wurde bei einer Maus-COX-2-Variante Tyr355 durch Phenylalanin ersetzt (Y355F). Ibuprofen erhöhte weiterhin ihre Wärmestabilität, was die Autoren als Hinweis auf Bindung werteten. Im getrennten Aktivitätstest wurde die Umsetzung von Arachidonsäure unter den untersuchten Bedingungen jedoch nicht gehemmt. Diese Versuche verwendeten ein R/S-Ibuprofen-Gemisch; die gezeigte Struktur enthält S-Ibuprofen.',
    sources: Object.freeze([
      Object.freeze({ label: 'Orlando et al. (2015) · Abschnitt 3.2', url: 'https://pmc.ncbi.nlm.nih.gov/articles/PMC4276492/' }),
      Object.freeze({ label: 'Publikation · DOI', url: 'https://doi.org/10.1016/j.jsb.2014.11.005' }),
    ]),
  }),
]);
