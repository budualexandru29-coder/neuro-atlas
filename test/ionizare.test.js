import { test } from 'node:test';
import assert from 'node:assert/strict';
import { unionizedBase } from '../sim/ionizare.js';
// Valori calculate în LP 2 pentru lidocaină, pKa 7,7: 33,38% la pH 7,4 și 9,1% la pH 6,7.
test('lidocaina, țesut normal și inflamat', () => {
  assert.ok(Math.abs(unionizedBase(7.7, 7.4) - 0.3338) < 5e-4);
  assert.ok(Math.abs(unionizedBase(7.7, 6.7) - 0.091) < 5e-4);
});
