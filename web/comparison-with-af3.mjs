/** Combine separately reviewed sources without relabelling or changing their geometry. */
import { decodeComparison } from './comparison-data.mjs?v=0.5e';
import { decodeAf3, COMPARISON_SHA256, AF3_SHA256 } from './methods-data.mjs?v=0.5e';

export { COMPARISON_SHA256, AF3_SHA256 };

export function decodeComparisonWithAf3(comparisonPacked, af3Packed) {
  const comparison = decodeComparison(comparisonPacked), af3 = decodeAf3(af3Packed);
  const datasets = [...comparison.datasets, af3.dataset];
  const allIds = datasets.flatMap((dataset) => [...dataset.byId.keys()]);
  if (new Set(allIds).size !== allIds.length || comparison.frame.id !== af3.frame.id
      || comparison.frame.fit_atom_count !== af3.frame.fit_atom_count) {
    throw new Error('Die Quellen teilen keinen eindeutigen Vergleichsrahmen.');
  }
  return { ...comparison, datasets, af3 };
}
