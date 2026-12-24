// Modele cinetice după Destexhe, Mainen & Sejnowski (1998). Transmițător: impuls de 1 mM, 1 ms.
// alpha: 1/(mM·ms), beta: 1/ms, E: mV
export const RECEPTORS = {
  AMPA: { alpha: 1.1, beta: 0.19, E: 0 },
  NMDA: { alpha: 0.072, beta: 0.0066, E: 0, mg: true },
  GABAA: { alpha: 5, beta: 0.18, E: -80 },
};
// Blocul prin Mg2+ (Jahr & Stevens 1990); mg în mM, v în mV.
export const mgUnblock = (v, mg = 1) => 1 / (1 + Math.exp(-0.062 * v) * (mg / 3.57));

export function simulateSynapse({ receptor = 'AMPA', spikes = [5], g = 0.5, v = -65, mg = 1, tMax = 200, dt = 0.02, reuptake = 1 } = {}) {
  const p = RECEPTORS[receptor], pulse = 1 / reuptake; // recaptare redusă = impuls mai lung
  const out = { t: [], open: [], current: [] };
  let r = 0;
  for (let i = 0, N = Math.round(tMax / dt); i <= N; i++) {
    const t = i * dt, C = spikes.some((s) => t >= s && t < s + pulse) ? 1 : 0;
    const gate = p.mg ? mgUnblock(v, mg) : 1;
    out.t.push(t); out.open.push(r); out.current.push(g * r * gate * (v - p.E));
    const k = p.alpha * C + p.beta, inf = (p.alpha * C) / k;
    r = inf + (r - inf) * Math.exp(-k * dt);
  }
  return out;
}
