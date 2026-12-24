export const R = 8.314462618, F = 96485.33212;
const K = (c) => c + 273.15;
// Concentrații în mM, rezultat în mV.
export const nernst = (z, out, inn, tempC = 37) => (1000 * R * K(tempC)) / (z * F) * Math.log(out / inn);
export function ghk({ P, out, inn, tempC = 37 }) {
  const a = P.K * out.K + P.Na * out.Na + P.Cl * inn.Cl, b = P.K * inn.K + P.Na * inn.Na + P.Cl * out.Cl;
  return (1000 * R * K(tempC)) / F * Math.log(a / b);
}
