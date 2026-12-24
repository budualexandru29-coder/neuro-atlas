// Concentrații și constante în M.
export const hill = (A, ec50, n = 1, emax = 1) => (A <= 0 ? 0 : emax / (1 + (ec50 / A) ** n));
export const occupancy = (L, Kd) => L / (L + Kd);
// Gaddum/Schild: antagonistul competitiv deplasează curba la dreapta, fără să scadă maximul.
export const doseRatio = (B, Kb) => 1 + B / Kb;
export const competitive = (A, ec50, B, Kb, n = 1, emax = 1) => hill(A, ec50 * doseRatio(B, Kb), n, emax);
// Antagonist necompetitiv: scade maximul.
export const noncompetitive = (A, ec50, B, Kb, n = 1, emax = 1) => hill(A, ec50, n, emax) * (1 - occupancy(B, Kb));
export const pToM = (pX) => 10 ** -pX;
