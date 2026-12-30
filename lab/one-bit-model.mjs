// White noise is a fraction in [0,1]. These are the bounds in the cited
// preprints. Equality tests use the unrounded constants, never UI strings.
export const LOWER_V = 4 * Math.asinh(1 / Math.sqrt(2)) / Math.PI + 1e-13;
export const UPPER_V = 20729 * Math.SQRT2 / (10677 * Math.PI);
export const E7_LIMIT = 1 / 126;
export const FAIL_BELOW = 1 - UPPER_V;
export const GUARANTEE_FROM = 1 - LOWER_V;
export function evaluateNoise(p) {
  if (!Number.isFinite(p) || p < 0 || p > 1) throw new RangeError('Noise must be in [0,1]');
  return {
    visibility: 1 - p,
    e7: p < E7_LIMIT ? 'insufficient' : 'sufficient',
    universal: p < FAIL_BELOW ? 'counterexample' : p >= GUARANTEE_FROM ? 'guaranteed' : 'unresolved',
    e7Score: 1008 * (1 - p)
  };
}

// The projective roots, in the same order as check_boundary.py.
// The eight integer coordinates have squared norm 8 and sum to zero.
export function gramE7() {
  const roots = [];
  const row = fn => Array.from({length: 8}, (_, i) => fn(i));
  for (let a = 0; a < 8; a++) for (let b = a + 1; b < 8; b++)
    roots.push(row(i => i === a ? -2 : i === b ? 2 : 0));
  for (let a = 0; a < 7; a++) for (let b = a + 1; b < 7; b++)
    for (let c = b + 1; c < 7; c++)
      roots.push(row(i => [a,b,c,7].includes(i) ? 1 : -1));
  return roots.map(x => roots.map(y => x.reduce((s,v,i) => s + v*y[i], 0) / 8));
}

export function pairStats(g, noise) {
  const r = g * evaluateNoise(noise).visibility;
  return {correlation: r, equalProbability: (1+r)/2};
}
