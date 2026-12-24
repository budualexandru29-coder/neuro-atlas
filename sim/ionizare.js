// Henderson-Hasselbalch pentru o bază slabă: fracția neionizată, care traversează membrana.
export const unionizedBase = (pKa, pH) => 1 / (1 + 10 ** (pKa - pH));
