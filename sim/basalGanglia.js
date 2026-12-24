// Model de rată, didactic (schema Albin-DeLong). Ponderile sunt alese, nu măsurate:
// contează direcția schimbărilor, nu valorile absolute. da: 1 = normal, 0 = fără dopamină.
const relu = (x) => Math.max(0, x);
export function basalGanglia({ da = 1, cortex = 1, stnDbs = 0, tMax = 400, dt = 0.5 } = {}) {
  const tau = 10, s = { D1: 0, D2: 0, GPe: 0, STN: 0, GPi: 0, Th: 0 };
  for (let t = 0; t < tMax; t += dt) {
    const target = {
      D1: relu(cortex * (0.4 + 0.6 * da)),
      D2: relu(cortex * (1.4 - 0.8 * da)),
      GPe: relu(1.6 - 1.0 * s.D2 + 0.2 * s.STN),
      STN: relu(1.4 - 0.8 * s.GPe) * (1 - stnDbs),
      GPi: relu(0.9 + 0.7 * s.STN - 0.6 * s.D1 - 0.2 * s.GPe),
      Th: relu(1.6 - 1.0 * s.GPi),
    };
    for (const k in s) s[k] += (dt / tau) * (target[k] - s[k]);
  }
  return { ...s };
}
