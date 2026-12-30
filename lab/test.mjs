import assert from 'node:assert/strict';
import test from 'node:test';
import {gramE7, pairStats, evaluateNoise, FAIL_BELOW, GUARANTEE_FROM, E7_LIMIT} from './one-bit-model.mjs';

test('v4 gives a one-sided guarantee at one endpoint only', () => {
  assert.ok(FAIL_BELOW > .1260346 && FAIL_BELOW < .1260347);
  assert.ok(GUARANTEE_FROM > .1615985 && GUARANTEE_FROM < .1615986);
  for (const [noise, status] of [[0,'counterexample'], [.125,'counterexample'],
    [FAIL_BELOW-1e-10,'counterexample'], [FAIL_BELOW,'unresolved'],
    [.14,'unresolved'], [GUARANTEE_FROM-1e-10,'unresolved'],
    [GUARANTEE_FROM,'guaranteed'], [1,'guaranteed']]) {
    assert.equal(evaluateNoise(noise).universal, status);
  }
  for (const n of [-1, 1.1, NaN, Infinity, '0', null]) assert.throws(() => evaluateNoise(n), RangeError);
});

test('one bit works at the E7 boundary', () => {
  assert.equal(evaluateNoise(E7_LIMIT-1e-12).e7,'insufficient');
  assert.equal(evaluateNoise(E7_LIMIT).e7,'sufficient');
  assert.equal(evaluateNoise(E7_LIMIT).e7Score,1000);
  assert.equal(evaluateNoise(E7_LIMIT+1e-12).e7,'sufficient');
  assert.equal(evaluateNoise(.125).e7,'sufficient');
  assert.equal(evaluateNoise(1).e7Score,0);
});

test('all E7 entries, rank identity, witness score and white-noise marginals', () => {
  const G = gramE7();
  assert.equal(G.length,63);
  let score = 0;
  for (const [i,row] of G.entries()) {
    assert.equal(row.length,63);
    assert.equal(row[i],1);
    assert.equal(row.filter(x => x === 0).length,30);
    for (const [j,x] of row.entries()) {
      assert.equal(x,G[j][i]);
      assert.equal(row.reduce((s,y,k) => s+y*G[k][j],0),9*x);
      assert.equal(pairStats(x,1).equalProbability,.5);
      assert.equal(pairStats(x,.125).correlation,.875*x);
      score += (2*x-2*Number(i===j))*x;
    }
  }
  assert.equal(score,1008);
});
