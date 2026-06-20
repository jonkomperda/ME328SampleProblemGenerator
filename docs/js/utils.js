export const EPSILON = 1e-10;

export function createRng(seedText = "ME328") {
  let h = 2166136261 >>> 0;
  const text = String(seedText);
  for (let i = 0; i < text.length; i += 1) {
    h ^= text.charCodeAt(i);
    h = Math.imul(h, 16777619);
  }

  return {
    next() {
      h += 0x6d2b79f5;
      let t = h;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    },
    int(min, max) {
      return Math.floor(this.next() * (max - min + 1)) + min;
    },
    float(min, max) {
      return this.next() * (max - min) + min;
    },
    choice(values) {
      return values[this.int(0, values.length - 1)];
    }
  };
}

export function round(value, digits = 8) {
  if (!Number.isFinite(value)) return value;
  const scale = 10 ** digits;
  return Math.round((value + Number.EPSILON) * scale) / scale;
}

export function fmt(value, digits = 4) {
  if (value === null || value === undefined) return "";
  if (Number.isNaN(value)) return "NaN";
  if (!Number.isFinite(value)) return value > 0 ? "inf" : "-inf";
  const abs = Math.abs(value);
  if ((abs >= 1e5 || (abs > 0 && abs < 1e-4)) && digits <= 5) {
    return value.toExponential(digits);
  }
  return Number(value).toFixed(digits).replace(/\.?0+$/, "");
}

export function cloneMatrix(matrix) {
  return matrix.map((row) => row.slice());
}

export function matrixToAugmented(A, b) {
  return A.map((row, i) => [...row, b[i]]);
}

export function maxAbs(values) {
  return Math.max(...values.map((value) => Math.abs(value)));
}

export function isNearlyZero(value, epsilon = EPSILON) {
  return Math.abs(value) < epsilon;
}

export function evaluatePolynomial(coefficients, x) {
  return coefficients.reduce((sum, coefficient, power) => sum + coefficient * x ** power, 0);
}

export function derivativePolynomial(coefficients, order, x) {
  let total = 0;
  for (let power = order; power < coefficients.length; power += 1) {
    let multiplier = 1;
    for (let k = 0; k < order; k += 1) {
      multiplier *= power - k;
    }
    total += coefficients[power] * multiplier * x ** (power - order);
  }
  return total;
}

export function integratePolynomial(coefficients, a, b) {
  return coefficients.reduce((sum, coefficient, power) => {
    const nextPower = power + 1;
    return sum + coefficient * (b ** nextPower - a ** nextPower) / nextPower;
  }, 0);
}
