// Hodgkin & Huxley (1952) J Physiol 117:500-544. Potențialele sunt relative la repaus (mV, depolarizare > 0).
export const HH = { Cm: 1, gNa: 120, gK: 36, gL: 0.3, ENa: 115, EK: -12, EL: 10.613, Q10: 3, T0: 6.3 };

const vtrap = (x, y) => (Math.abs(x / y) < 1e-6 ? y * (1 - x / y / 2) : x / (Math.exp(x / y) - 1));

export function rates(v) {
  return {
    am: 0.1 * vtrap(25 - v, 10), bm: 4 * Math.exp(-v / 18),
    ah: 0.07 * Math.exp(-v / 20), bh: 1 / (Math.exp((30 - v) / 10) + 1),
    an: 0.01 * vtrap(10 - v, 10), bn: 0.125 * Math.exp(-v / 80),
  };
}
export const phi = (T, p = HH) => Math.pow(p.Q10, (T - p.T0) / 10);

export function restingGates(v = 0) {
  const r = rates(v);
  return { m: r.am / (r.am + r.bm), h: r.ah / (r.ah + r.bh), n: r.an / (r.an + r.bn) };
}
// Pas exact pentru porți, la V constant pe durata pasului.
function stepGates(s, v, dt, q) {
  const r = rates(v);
  const f = (x, a, b) => a / (a + b) + (x - a / (a + b)) * Math.exp(-dt * q * (a + b));
  s.m = f(s.m, r.am, r.bm); s.h = f(s.h, r.ah, r.bh); s.n = f(s.n, r.an, r.bn);
}

// Membrană uniformă (space clamp). stim(t) în µA/cm²; naBlock și kBlock între 0 și 1.
export function simulatePatch({ T = 6.3, tMax = 30, dt = 0.01, stim = () => 0, naBlock = 0, kBlock = 0, p = HH } = {}) {
  const q = phi(T, p), s = restingGates(), out = { t: [], v: [], m: [], h: [], n: [] };
  let v = 0;
  for (let i = 0, N = Math.round(tMax / dt); i <= N; i++) {
    out.t.push(i * dt); out.v.push(v); out.m.push(s.m); out.h.push(s.h); out.n.push(s.n);
    stepGates(s, v, dt, q);
    const gNa = p.gNa * (1 - naBlock) * s.m ** 3 * s.h, gK = p.gK * (1 - kBlock) * s.n ** 4;
    const g = gNa + gK + p.gL;
    const vInf = (gNa * p.ENa + gK * p.EK + p.gL * p.EL + stim(i * dt)) / g;
    v = vInf + (v - vInf) * Math.exp((-dt * g) / p.Cm);
  }
  return out;
}

// Axon nemielinizat: a/(2 Ri) d²V/dx² = Cm dV/dt + Iion. Crank-Nicolson, porți decalate cu dt/2.
// a în cm, Ri în ohm·cm, dx în cm, dt în ms. Viteza se măsoară între 40% și 70% din lungime.
export function simulateAxon({ T = 18.5, a = 0.0238, Ri = 35.4, length = 6, dx = 0.02, dt = 0.002, tMax = 6, naBlock = 0, p = HH } = {}) {
  const N = Math.round(length / dx) + 1, q = phi(T, p);
  const D = (1000 * a) / (2 * Ri * dx * dx); // mS/cm²
  const V = new Float64Array(N), g0 = restingGates();
  const S = Array.from({ length: N }, () => ({ ...g0 }));
  const c = new Float64Array(N), d = new Float64Array(N), cross = new Float64Array(N).fill(NaN);
  const nStim = Math.max(1, Math.round(0.1 / dx));
  let peak = 0;
  for (let k = 0; k < tMax / dt; k++) {
    for (let i = 0; i < N; i++) {
      stepGates(S[i], V[i], dt, q);
      const gNa = p.gNa * (1 - naBlock) * S[i].m ** 3 * S[i].h, gK = p.gK * S[i].n ** 4, g = gNa + gK + p.gL;
      const E = gNa * p.ENa + gK * p.EK + p.gL * p.EL + (i < nStim && k * dt < 0.2 ? 3000 : 0);
      const L = i > 0 ? D : 0, R = i < N - 1 ? D : 0;
      const lap = (L ? L * (V[i - 1] - V[i]) : 0) + (R ? R * (V[i + 1] - V[i]) : 0);
      const A = (2 * p.Cm) / dt, b = A + g + L + R;
      const rhs = (A - g) * V[i] + lap + 2 * E;
      const den = b - (i ? L * c[i - 1] : 0);
      c[i] = R / den; d[i] = (rhs + (i ? L * d[i - 1] : 0)) / den;
    }
    let next = 0;
    for (let i = N - 1; i >= 0; i--) {
      const old = V[i];
      next = d[i] + (i < N - 1 ? c[i] * next : 0);
      if (Number.isNaN(cross[i]) && old < 50 && next >= 50) cross[i] = (k + (50 - old) / (next - old)) * dt;
      V[i] = next;
      if (i > 0.4 * N && i < 0.7 * N && next > peak) peak = next;
    }
  }
  const i1 = Math.round(0.4 * (N - 1)), i2 = Math.round(0.7 * (N - 1));
  const velocity = ((i2 - i1) * dx * 10) / (cross[i2] - cross[i1]); // cm/ms * 10 = m/s
  return { velocity: Number.isFinite(velocity) ? velocity : 0, peak };
}
