import {
  EPSILON,
  cloneMatrix,
  createRng,
  derivativePolynomial,
  evaluatePolynomial,
  integratePolynomial,
  isNearlyZero,
  matrixToAugmented,
  maxAbs,
  round
} from "./utils.js";

export const FINITE_DIFFERENCE_FORMULAS = {
  forward: {
    1: {
      1: { offsets: [0, 1], coeffs: [-1, 1], divisor: 1, label: "(f[i+1] - f[i]) / h" },
      2: { offsets: [0, 1, 2], coeffs: [-3, 4, -1], divisor: 2, label: "(-3f[i] + 4f[i+1] - f[i+2]) / (2h)" },
      3: { offsets: [0, 1, 2, 3], coeffs: [-1, 3, -3, 1], divisor: 1, label: "(-f[i] + 3f[i+1] - 3f[i+2] + f[i+3]) / h^3" },
      4: { offsets: [0, 1, 2, 3, 4], coeffs: [1, -4, 6, -4, 1], divisor: 1, label: "(f[i] - 4f[i+1] + 6f[i+2] - 4f[i+3] + f[i+4]) / h^4" }
    },
    2: {
      1: { offsets: [0, 1, 2], coeffs: [-3, 4, -1], divisor: 2, label: "(-3f[i] + 4f[i+1] - f[i+2]) / (2h)" },
      2: { offsets: [0, 1, 2, 3], coeffs: [2, -5, 4, -1], divisor: 1, label: "(2f[i] - 5f[i+1] + 4f[i+2] - f[i+3]) / h^2" },
      3: { offsets: [0, 1, 2, 3, 4], coeffs: [-5, 18, -24, 14, -3], divisor: 2, label: "(-5f[i] + 18f[i+1] - 24f[i+2] + 14f[i+3] - 3f[i+4]) / (2h^3)" },
      4: { offsets: [0, 1, 2, 3, 4, 5], coeffs: [3, -14, 26, -24, 11, -2], divisor: 1, label: "(3f[i] - 14f[i+1] + 26f[i+2] - 24f[i+3] + 11f[i+4] - 2f[i+5]) / h^4" }
    }
  },
  backward: {
    1: {
      1: { offsets: [0, -1], coeffs: [1, -1], divisor: 1, label: "(f[i] - f[i-1]) / h" },
      2: { offsets: [0, -1, -2], coeffs: [1, -2, 1], divisor: 1, label: "(f[i] - 2f[i-1] + f[i-2]) / h^2" },
      3: { offsets: [0, -1, -2, -3], coeffs: [1, -3, 3, -1], divisor: 1, label: "(f[i] - 3f[i-1] + 3f[i-2] - f[i-3]) / h^3" },
      4: { offsets: [0, -1, -2, -3, -4], coeffs: [1, -4, 6, -4, 1], divisor: 1, label: "(f[i] - 4f[i-1] + 6f[i-2] - 4f[i-3] + f[i-4]) / h^4" }
    },
    2: {
      1: { offsets: [0, -1, -2], coeffs: [3, -4, 1], divisor: 2, label: "(3f[i] - 4f[i-1] + f[i-2]) / (2h)" },
      2: { offsets: [0, -1, -2, -3], coeffs: [2, -5, 4, -1], divisor: 1, label: "(2f[i] - 5f[i-1] + 4f[i-2] - f[i-3]) / h^2" },
      3: { offsets: [0, -1, -2, -3, -4], coeffs: [5, -18, 24, -14, 3], divisor: 2, label: "(5f[i] - 18f[i-1] + 24f[i-2] - 14f[i-3] + 3f[i-4]) / (2h^3)" },
      4: { offsets: [0, -1, -2, -3, -4, -5], coeffs: [3, -14, 26, -24, 11, -2], divisor: 1, label: "(3f[i] - 14f[i-1] + 26f[i-2] - 24f[i-3] + 11f[i-4] - 2f[i-5]) / h^4" }
    }
  },
  central: {
    2: {
      1: { offsets: [-1, 1], coeffs: [-1, 1], divisor: 2, label: "(f[i+1] - f[i-1]) / (2h)" },
      2: { offsets: [-1, 0, 1], coeffs: [1, -2, 1], divisor: 1, label: "(f[i+1] - 2f[i] + f[i-1]) / h^2" },
      3: { offsets: [-2, -1, 1, 2], coeffs: [-1, 2, -2, 1], divisor: 2, label: "(f[i+2] - 2f[i+1] + 2f[i-1] - f[i-2]) / (2h^3)" },
      4: { offsets: [-2, -1, 0, 1, 2], coeffs: [1, -4, 6, -4, 1], divisor: 1, label: "(f[i+2] - 4f[i+1] + 6f[i] - 4f[i-1] + f[i-2]) / h^4" }
    },
    4: {
      1: { offsets: [-2, -1, 1, 2], coeffs: [1, -8, 8, -1], divisor: 12, label: "(-f[i+2] + 8f[i+1] - 8f[i-1] + f[i-2]) / (12h)" },
      2: { offsets: [-2, -1, 0, 1, 2], coeffs: [-1, 16, -30, 16, -1], divisor: 12, label: "(-f[i+2] + 16f[i+1] - 30f[i] + 16f[i-1] - f[i-2]) / (12h^2)" },
      3: { offsets: [-3, -2, -1, 1, 2, 3], coeffs: [1, -8, 13, -13, 8, -1], divisor: 8, label: "(-f[i+3] + 8f[i+2] - 13f[i+1] + 13f[i-1] - 8f[i-2] + f[i-3]) / (8h^3)" },
      4: { offsets: [-3, -2, -1, 0, 1, 2, 3], coeffs: [-1, 12, -39, 56, -39, 12, -1], divisor: 6, label: "(-f[i+3] + 12f[i+2] - 39f[i+1] + 56f[i] - 39f[i-1] + 12f[i-2] - f[i-3]) / (6h^4)" }
    }
  }
};

export const FINITE_FUNCTIONS = {
  polynomial: {
    label: "Quartic polynomial",
    make(rng) {
      const coefficients = [rng.int(-5, 5), rng.int(-4, 4), rng.int(-3, 4), rng.int(-2, 2), rng.int(-1, 1) || 1];
      return {
        name: `f(x) = ${polynomialLabel(coefficients)}`,
        coefficients,
        f: (x) => evaluatePolynomial(coefficients, x),
        derivative: (order, x) => derivativePolynomial(coefficients, order, x),
        integral: (a, b) => integratePolynomial(coefficients, a, b)
      };
    }
  },
  trig: {
    label: "Sine/cosine mix",
    make(rng) {
      const a = rng.int(1, 4);
      const b = rng.int(-3, 3) || 2;
      const c = rng.int(-2, 2);
      return {
        name: `f(x) = ${a} sin(x) + ${b} cos(x) + ${c}x`,
        f: (x) => a * Math.sin(x) + b * Math.cos(x) + c * x,
        derivative: (order, x) => {
          const sinCycle = [Math.sin(x), Math.cos(x), -Math.sin(x), -Math.cos(x)];
          const cosCycle = [Math.cos(x), -Math.sin(x), -Math.cos(x), Math.sin(x)];
          return a * sinCycle[order % 4] + b * cosCycle[order % 4] + (order === 1 ? c : 0);
        },
        integral: (a0, b0) => (-a * Math.cos(b0) + b * Math.sin(b0) + c * b0 ** 2 / 2) - (-a * Math.cos(a0) + b * Math.sin(a0) + c * a0 ** 2 / 2)
      };
    }
  }
};

export const INTEGRATION_FUNCTIONS = {
  cubic: {
    label: "Cubic polynomial",
    make(rng) {
      const coefficients = [rng.int(-3, 4), rng.int(-2, 5), rng.int(-2, 3), rng.int(1, 3)];
      return {
        name: `f(x) = ${polynomialLabel(coefficients)}`,
        coefficients,
        f: (x) => evaluatePolynomial(coefficients, x),
        integral: (a, b) => integratePolynomial(coefficients, a, b)
      };
    }
  },
  sine: {
    label: "Shifted sine",
    make(rng) {
      const a = rng.int(1, 3);
      const c = rng.int(1, 4);
      return {
        name: `f(x) = ${a} sin(x) + ${c}`,
        f: (x) => a * Math.sin(x) + c,
        integral: (lo, hi) => (-a * Math.cos(hi) + c * hi) - (-a * Math.cos(lo) + c * lo)
      };
    }
  },
  exponential: {
    label: "Exponential decay",
    make(rng) {
      const a = rng.int(2, 6);
      const k = rng.int(1, 4) / 5;
      return {
        name: `f(x) = ${a} exp(-${round(k, 2)}x)`,
        f: (x) => a * Math.exp(-k * x),
        integral: (lo, hi) => (-a / k) * (Math.exp(-k * hi) - Math.exp(-k * lo))
      };
    }
  }
};

export const ODE_PRESETS = {
  cooling: {
    order: 1,
    label: "Cooling/heating: y' = -k(y - Ta)",
    defaults: { k: 0.35, Ta: 22 },
    f: (t, state, p) => [-p.k * (state[0] - p.Ta)]
  },
  linear: {
    order: 1,
    label: "Linear: y' = ay + b",
    defaults: { a: -0.4, b: 3 },
    f: (t, state, p) => [p.a * state[0] + p.b]
  },
  spring: {
    order: 2,
    label: "Mass-spring-damper: y'' = (P - c y' - k y) / m",
    defaults: { m: 2, c: 0.7, k: 4, P: 1 },
    f: (t, state, p) => [state[1], (p.P - p.c * state[1] - p.k * state[0]) / p.m]
  },
  projectile: {
    order: 2,
    label: "Projectile drag: y'' = -g - a y' - b(y')^2",
    defaults: { g: 9.8, a: 0.05, b: 0.002 },
    f: (t, state, p) => [state[1], -p.g - p.a * state[1] - p.b * state[1] ** 2]
  },
  pendulum: {
    order: 2,
    label: "Nonlinear pendulum: y'' = -(g/L) sin(y) - c y'",
    defaults: { g: 9.8, L: 1.5, c: 0.08 },
    f: (t, state, p) => [state[1], -(p.g / p.L) * Math.sin(state[0]) - p.c * state[1]]
  }
};

export function polynomialLabel(coefficients) {
  const terms = coefficients
    .map((coefficient, power) => ({ coefficient, power }))
    .filter(({ coefficient }) => Math.abs(coefficient) > EPSILON)
    .map(({ coefficient, power }) => {
      const sign = coefficient < 0 ? "-" : "+";
      const abs = Math.abs(coefficient);
      const base = power === 0 ? `${abs}` : power === 1 ? `${abs === 1 ? "" : abs}x` : `${abs === 1 ? "" : abs}x^${power}`;
      return { sign, base };
    });
  if (!terms.length) return "0";
  return terms.map((term, i) => (i === 0 && term.sign === "+" ? term.base : `${term.sign} ${term.base}`)).join(" ");
}

function polynomialFromRoots(roots, scale = 1) {
  return roots.reduce((coefficients, root) => {
    const next = Array(coefficients.length + 1).fill(0);
    coefficients.forEach((coefficient, power) => {
      next[power] -= root * coefficient;
      next[power + 1] += coefficient;
    });
    return next;
  }, [scale]);
}

function addPolynomials(a, b) {
  const length = Math.max(a.length, b.length);
  return Array.from({ length }, (_, i) => (a[i] || 0) + (b[i] || 0));
}

function scalePolynomial(coefficients, scalar) {
  return coefficients.map((coefficient) => coefficient * scalar);
}

function multiplyPolynomialByLinear(coefficients, root) {
  const next = Array(coefficients.length + 1).fill(0);
  coefficients.forEach((coefficient, power) => {
    next[power] -= root * coefficient;
    next[power + 1] += coefficient;
  });
  return next;
}

function normalizeInterpolationData(data, warnings = []) {
  if (!Array.isArray(data) || data.length < 2) {
    warnings.push("At least two data points are required for an exact-fit polynomial.");
    return [];
  }
  if (data.length > 8) warnings.push("This tool supports 2 to 8 data points; extra points were ignored.");
  const points = data
    .slice(0, 8)
    .map((point) => ({ x: Number(point.x), y: Number(point.y) }))
    .sort((a, b) => a.x - b.x);
  if (points.some((point) => !Number.isFinite(point.x) || !Number.isFinite(point.y))) {
    warnings.push("All interpolation data values must be finite numbers.");
    return [];
  }
  for (let i = 1; i < points.length; i += 1) {
    if (Math.abs(points[i].x - points[i - 1].x) < EPSILON) {
      warnings.push("Duplicate x values are not allowed for exact-fit interpolation.");
      return points;
    }
  }
  if (points.length > 6) {
    warnings.push("High-order exact-fit polynomials can oscillate strongly; use the result as a practice calculation, not a modeling recommendation.");
  }
  return points;
}

function evaluationRows(coefficients, points, evalXs = []) {
  if (!coefficients?.length || !evalXs?.length || !points.length) return [];
  const lo = points[0].x;
  const hi = points.at(-1).x;
  return evalXs.map((x) => {
    const value = evaluatePolynomial(coefficients, Number(x));
    return {
      x: Number(x),
      value,
      label: Number(x) < lo || Number(x) > hi ? "extrapolation" : "interpolation"
    };
  });
}

export function makePolynomialRootFunction(coefficients) {
  const clean = coefficients.map(Number);
  return {
    label: `f(x) = ${polynomialLabel(clean)}`,
    coefficients: clean,
    f: (x) => evaluatePolynomial(clean, x),
    df: (x) => derivativePolynomial(clean, 1, x),
    ddf: (x) => derivativePolynomial(clean, 2, x)
  };
}

export const ROOT_PRESETS = {
  cubic: {
    label: "Cubic polynomial with three real roots",
    make(rng) {
      const roots = rng.next() > 0.5 ? [1, 2, 3] : [-2, 1, 4];
      const coefficients = polynomialFromRoots(roots);
      const fn = makePolynomialRootFunction(coefficients);
      return {
        ...fn,
        knownRoots: roots,
        defaults: {
          x0: roots[0] + 0.35,
          x1: roots[0] - 0.6,
          x2: roots[0] + 0.6,
          xMax: roots.at(-1) + 1,
          dx: 0.25,
          reductionFactor: 10,
          tolerance: 0.00001,
          maxIterations: 50
        }
      };
    }
  },
  transcendental: {
    label: "Transcendental equation",
    make() {
      return {
        label: "f(x) = x cos(x) - 1",
        f: (x) => x * Math.cos(x) - 1,
        df: (x) => Math.cos(x) - x * Math.sin(x),
        ddf: (x) => -2 * Math.sin(x) - x * Math.cos(x),
        defaults: {
          x0: 0.75,
          x1: 0,
          x2: 1.5,
          xMax: 3,
          dx: 0.25,
          reductionFactor: 10,
          tolerance: 0.00001,
          maxIterations: 50
        }
      };
    }
  },
  multiple: {
    label: "Polynomial with a repeated root",
    make() {
      const coefficients = polynomialFromRoots([1, 1, -2]);
      const fn = makePolynomialRootFunction(coefficients);
      return {
        ...fn,
        knownRoots: [1, 1, -2],
        defaults: {
          x0: 1.8,
          x1: -3,
          x2: 0,
          xMax: 3,
          dx: 0.25,
          reductionFactor: 10,
          tolerance: 0.00001,
          maxIterations: 60
        }
      };
    }
  }
};

export function generateExactFitProblem(seed, count = 5) {
  const rng = createRng(seed);
  const pointCount = Math.max(2, Math.min(8, Math.round(Number(count) || 5)));
  const degree = pointCount - 1;
  const coefficients = Array.from({ length: degree + 1 }, (_, power) => {
    if (power === degree) return rng.choice([-2, -1, 1, 2]);
    return rng.int(-4, 4);
  });
  const step = rng.choice([0.5, 1]);
  const center = (pointCount - 1) / 2;
  const data = Array.from({ length: pointCount }, (_, i) => {
    const x = round((i - center) * step, 6);
    return { x, y: round(evaluatePolynomial(coefficients, x), 8) };
  });
  const evalXs = [
    round((data[0].x + data[1].x) / 2, 6),
    round((data.at(-2).x + data.at(-1).x) / 2, 6),
    round(data.at(-1).x + step, 6)
  ];
  return { coefficients, data, evalXs };
}

export function exactFitPolynomial(data, evalXs = []) {
  const warnings = [];
  const points = normalizeInterpolationData(data, warnings);
  if (warnings.some((warning) => warning.includes("Duplicate") || warning.includes("finite") || warning.includes("At least"))) {
    return { warnings, points, coefficients: null, evaluations: [] };
  }
  const degree = points.length - 1;
  const vandermonde = points.map((point) => Array.from({ length: degree + 1 }, (_, power) => point.x ** power));
  const rhs = points.map((point) => point.y);
  const solved = solveGaussian(vandermonde, rhs);
  if (!solved.solution) {
    return {
      warnings: [...warnings, ...(solved.warnings || []), "The Vandermonde system could not be solved."],
      points,
      vandermonde,
      rhs,
      solverSteps: solved.steps,
      coefficients: null,
      evaluations: []
    };
  }
  const coefficients = solved.solution;
  return {
    warnings: [...warnings, ...(solved.warnings || [])],
    points,
    vandermonde,
    rhs,
    solverSteps: solved.steps,
    coefficients,
    evaluations: evaluationRows(coefficients, points, evalXs)
  };
}

export function lagrangeInterpolation(data, evalXs = []) {
  const warnings = [];
  const points = normalizeInterpolationData(data, warnings);
  if (warnings.some((warning) => warning.includes("Duplicate") || warning.includes("finite") || warning.includes("At least"))) {
    return { warnings, points, basis: [], coefficients: null, evaluations: [] };
  }
  let coefficients = Array(points.length).fill(0);
  const basis = points.map((point, i) => {
    let numerator = [1];
    let denominator = 1;
    points.forEach((other, j) => {
      if (i === j) return;
      numerator = multiplyPolynomialByLinear(numerator, other.x);
      denominator *= point.x - other.x;
    });
    const scale = point.y / denominator;
    coefficients = addPolynomials(coefficients, scalePolynomial(numerator, scale));
    return { index: i, x: point.x, y: point.y, denominator, scale };
  });
  return {
    warnings,
    points,
    basis,
    coefficients,
    evaluations: evaluationRows(coefficients, points, evalXs)
  };
}

export function newtonDividedDifferences(data, evalXs = []) {
  const warnings = [];
  const points = normalizeInterpolationData(data, warnings);
  if (warnings.some((warning) => warning.includes("Duplicate") || warning.includes("finite") || warning.includes("At least"))) {
    return { warnings, points, dividedTable: [], newtonCoefficients: [], coefficients: null, evaluations: [] };
  }
  const n = points.length;
  const dividedTable = Array.from({ length: n }, () => Array(n).fill(null));
  for (let row = 0; row < n; row += 1) dividedTable[row][0] = points[row].y;
  for (let col = 1; col < n; col += 1) {
    for (let row = 0; row < n - col; row += 1) {
      dividedTable[row][col] = (dividedTable[row + 1][col - 1] - dividedTable[row][col - 1]) / (points[row + col].x - points[row].x);
    }
  }
  const newtonCoefficients = dividedTable[0].slice();
  let basis = [1];
  let coefficients = Array(n).fill(0);
  for (let order = 0; order < n; order += 1) {
    coefficients = addPolynomials(coefficients, scalePolynomial(basis, newtonCoefficients[order]));
    basis = multiplyPolynomialByLinear(basis, points[order].x);
  }
  const evaluations = evalXs.map((rawX) => {
    const x = Number(rawX);
    let value = newtonCoefficients[n - 1];
    for (let i = n - 2; i >= 0; i -= 1) value = value * (x - points[i].x) + newtonCoefficients[i];
    return {
      x,
      value,
      label: x < points[0].x || x > points.at(-1).x ? "extrapolation" : "interpolation"
    };
  });
  return { warnings, points, dividedTable, newtonCoefficients, coefficients, evaluations };
}

export function generateRootProblem(seed, presetKey = "cubic") {
  const rng = createRng(seed);
  const key = ROOT_PRESETS[presetKey] ? presetKey : rng.choice(Object.keys(ROOT_PRESETS));
  const preset = ROOT_PRESETS[key].make(rng);
  return { presetKey: key, ...preset };
}

export function generateFiniteDifferenceProblem(seed, options = {}) {
  const rng = createRng(seed);
  const presetKey = options.presetKey || rng.choice(Object.keys(FINITE_FUNCTIONS));
  const fn = FINITE_FUNCTIONS[presetKey].make(rng);
  const h = options.h ?? rng.choice([0.1, 0.2, 0.25, 0.5]);
  const x0 = options.x0 ?? rng.choice([-1, -0.5, 0, 0.5, 1, 2]);
  const offsets = Array.from({ length: 11 }, (_, i) => i - 5);
  const data = offsets.map((offset) => ({ x: round(x0 + offset * h, 10), y: fn.f(x0 + offset * h) }));
  return { fn, h, x0, data };
}

export function finiteDifference({ derivativeOrder, direction, accuracyOrder, h, x0, data, fn }) {
  const formula = FINITE_DIFFERENCE_FORMULAS[direction]?.[accuracyOrder]?.[derivativeOrder];
  if (!formula) {
    return { warnings: [`Unsupported combination: ${direction}, 𝒪[(Δx)^${accuracyOrder}], derivative order ${derivativeOrder}.`] };
  }
  if (!h || h <= 0) return { warnings: ["Step size Δx must be positive."] };

  const valueByX = new Map((data || []).map((point) => [round(point.x, 9), point.y]));
  const rows = [];
  let numerator = 0;
  const warnings = [];

  for (let index = 0; index < formula.offsets.length; index += 1) {
    const offset = formula.offsets[index];
    const coefficient = formula.coeffs[index];
    const x = round(x0 + offset * h, 9);
    let y = fn ? fn.f(x) : valueByX.get(x);
    if (y === undefined) {
      warnings.push(`Missing data value at x = ${x}.`);
      y = NaN;
    }
    const contribution = coefficient * y;
    numerator += contribution;
    rows.push({ offset, coefficient, x, y, contribution });
  }

  const denominator = formula.divisor * h ** derivativeOrder;
  const estimate = numerator / denominator;
  const exact = fn?.derivative ? fn.derivative(derivativeOrder, x0) : null;
  const absoluteError = exact === null ? null : Math.abs(estimate - exact);
  return {
    formula,
    rows,
    numerator,
    denominator,
    estimate,
    exact,
    absoluteError,
    warnings
  };
}

export function generateLinearSystem(seed, size = 3, diagonalDominant = false) {
  const rng = createRng(seed);
  const xTrue = Array.from({ length: size }, () => rng.int(-4, 5) || 2);
  const A = Array.from({ length: size }, (_, i) => {
    const row = Array.from({ length: size }, (_, j) => (i === j ? 0 : rng.int(-4, 4)));
    if (diagonalDominant) {
      const offSum = row.reduce((sum, value) => sum + Math.abs(value), 0);
      row[i] = (rng.next() > 0.25 ? 1 : -1) * (offSum + rng.int(2, 6));
    } else {
      row[i] = rng.int(2, 8) * (rng.next() > 0.15 ? 1 : -1);
    }
    return row;
  });
  const b = multiplyMatrixVector(A, xTrue);
  return { A, b, xTrue };
}

export function multiplyMatrixVector(A, x) {
  return A.map((row) => row.reduce((sum, value, index) => sum + value * x[index], 0));
}

export function solveDirect(A, b, method = "gaussian") {
  return method === "gauss-jordan" ? solveGaussJordan(A, b) : solveGaussian(A, b);
}

export function solveGaussian(A, b) {
  const n = A.length;
  const aug = matrixToAugmented(cloneMatrix(A), b.slice());
  const steps = [{ label: "Initial augmented matrix", matrix: cloneMatrix(aug) }];
  const warnings = [];

  for (let pivot = 0; pivot < n - 1; pivot += 1) {
    const swapRow = findPivotRow(aug, pivot);
    if (isNearlyZero(aug[swapRow][pivot])) {
      warnings.push(`Pivot in column ${pivot + 1} is zero; the system is singular or nearly singular.`);
      return { steps, warnings, solution: null };
    }
    if (swapRow !== pivot) {
      [aug[pivot], aug[swapRow]] = [aug[swapRow], aug[pivot]];
      steps.push({ label: `Swap R${pivot + 1} and R${swapRow + 1} for partial pivoting`, matrix: cloneMatrix(aug) });
    }
    for (let row = pivot + 1; row < n; row += 1) {
      const factor = aug[row][pivot] / aug[pivot][pivot];
      for (let col = pivot; col <= n; col += 1) {
        aug[row][col] -= factor * aug[pivot][col];
      }
      aug[row][pivot] = 0;
      steps.push({ label: `R${row + 1} <- R${row + 1} - (${round(factor, 6)})R${pivot + 1}`, matrix: cloneMatrix(aug) });
    }
  }

  if (isNearlyZero(aug[n - 1][n - 1])) {
    warnings.push("Final pivot is zero; the system is singular or nearly singular.");
    return { steps, warnings, solution: null };
  }

  const solution = Array(n).fill(0);
  const backSubstitution = [];
  for (let row = n - 1; row >= 0; row -= 1) {
    const known = solution.reduce((sum, value, col) => (col > row ? sum + aug[row][col] * value : sum), 0);
    solution[row] = (aug[row][n] - known) / aug[row][row];
    backSubstitution.push({ variable: `x${row + 1}`, value: solution[row] });
  }
  steps.push({ label: "Back-substitution", backSubstitution: backSubstitution.reverse(), matrix: cloneMatrix(aug) });
  return { steps, warnings, solution };
}

export function solveGaussJordan(A, b) {
  const n = A.length;
  const aug = matrixToAugmented(cloneMatrix(A), b.slice());
  const steps = [{ label: "Initial augmented matrix", matrix: cloneMatrix(aug) }];
  const warnings = [];

  for (let pivot = 0; pivot < n; pivot += 1) {
    const swapRow = findPivotRow(aug, pivot);
    if (isNearlyZero(aug[swapRow][pivot])) {
      warnings.push(`Pivot in column ${pivot + 1} is zero; the system is singular or nearly singular.`);
      return { steps, warnings, solution: null };
    }
    if (swapRow !== pivot) {
      [aug[pivot], aug[swapRow]] = [aug[swapRow], aug[pivot]];
      steps.push({ label: `Swap R${pivot + 1} and R${swapRow + 1} for partial pivoting`, matrix: cloneMatrix(aug) });
    }
    const pivotValue = aug[pivot][pivot];
    for (let col = pivot; col <= n; col += 1) {
      aug[pivot][col] /= pivotValue;
    }
    steps.push({ label: `Normalize R${pivot + 1} by pivot ${round(pivotValue, 6)}`, matrix: cloneMatrix(aug) });

    for (let row = 0; row < n; row += 1) {
      if (row === pivot) continue;
      const factor = aug[row][pivot];
      if (isNearlyZero(factor)) continue;
      for (let col = pivot; col <= n; col += 1) {
        aug[row][col] -= factor * aug[pivot][col];
      }
      aug[row][pivot] = 0;
      steps.push({ label: `R${row + 1} <- R${row + 1} - (${round(factor, 6)})R${pivot + 1}`, matrix: cloneMatrix(aug) });
    }
  }

  return { steps, warnings, solution: aug.map((row) => row[n]) };
}

function findPivotRow(aug, pivotCol) {
  let best = pivotCol;
  for (let row = pivotCol + 1; row < aug.length; row += 1) {
    if (Math.abs(aug[row][pivotCol]) > Math.abs(aug[best][pivotCol])) best = row;
  }
  return best;
}

export function diagonalDominanceReport(A) {
  return A.map((row, i) => {
    const diagonal = Math.abs(row[i]);
    const offDiagonal = row.reduce((sum, value, j) => (i === j ? sum : sum + Math.abs(value)), 0);
    return { row: i + 1, diagonal, offDiagonal, dominant: diagonal > offDiagonal };
  });
}

export function solveIterative(A, b, method = "gauss-seidel", options = {}) {
  const n = A.length;
  const tolerance = Number(options.tolerance ?? 1e-4);
  const maxIterations = Number(options.maxIterations ?? 50);
  const criterion = options.criterion || "relative";
  const warnings = [];
  const dominance = diagonalDominanceReport(A);
  if (dominance.some((row) => !row.dominant)) {
    warnings.push("The matrix is not strictly diagonally dominant in every row; convergence is not guaranteed.");
  }
  if (A.some((row, i) => isNearlyZero(row[i]))) {
    warnings.push("A diagonal coefficient is zero, so the system cannot be iterated in the current equation order.");
    return { warnings, dominance, iterations: [], solution: null, converged: false };
  }

  let previous = options.initial?.slice() || Array(n).fill(0);
  const iterations = [{ iteration: 0, values: previous.slice(), absErrors: Array(n).fill(null), relErrors: Array(n).fill(null), maxError: null }];
  let converged = false;

  for (let iteration = 1; iteration <= maxIterations; iteration += 1) {
    const next = method === "jacobi" ? Array(n).fill(0) : previous.slice();
    for (let i = 0; i < n; i += 1) {
      let sum = b[i];
      for (let j = 0; j < n; j += 1) {
        if (j === i) continue;
        const value = method === "gauss-seidel" && j < i ? next[j] : previous[j];
        sum -= A[i][j] * value;
      }
      next[i] = sum / A[i][i];
    }
    const absErrors = next.map((value, i) => Math.abs(value - previous[i]));
    const relErrors = next.map((value, i) => absErrors[i] / Math.max(Math.abs(value), EPSILON));
    const maxError = criterion === "absolute" ? maxAbs(absErrors) : maxAbs(relErrors);
    iterations.push({ iteration, values: next.slice(), absErrors, relErrors, maxError });
    previous = next;
    if (maxError <= tolerance) {
      converged = true;
      break;
    }
  }

  if (!converged) warnings.push(`Method did not satisfy the ${criterion} tolerance within ${maxIterations} iterations.`);
  return { warnings, dominance, iterations, solution: previous, converged };
}

export function solveRoot(options = {}) {
  const method = options.method || "bisection";
  const f = options.f || options.fn;
  const df = options.df;
  const ddf = options.ddf;
  const tolerance = Number(options.tolerance ?? 1e-5);
  const maxIterations = Math.max(1, Math.round(Number(options.maxIterations ?? 50)));
  const warnings = [];

  if (typeof f !== "function") {
    return { warnings: ["A root-finding function is required."], rows: [], converged: false, root: null, fRoot: null };
  }
  if (tolerance <= 0 || !Number.isFinite(tolerance)) {
    return { warnings: ["Tolerance must be a positive finite number."], rows: [], converged: false, root: null, fRoot: null };
  }

  if (["search", "bisection", "regula-falsi"].includes(method)) {
    warnings.push("Bracketing and search methods can miss even-multiplicity roots because the function may not change sign.");
  }

  if (method === "search") {
    return solveSearchRoot({ ...options, f, tolerance, maxIterations, warnings });
  }
  if (method === "bisection") {
    return solveBracketRoot({ ...options, f, tolerance, maxIterations, warnings, falsePosition: false });
  }
  if (method === "regula-falsi") {
    return solveBracketRoot({ ...options, f, tolerance, maxIterations, warnings, falsePosition: true });
  }
  if (method === "newton" || method === "modified-newton") {
    if (typeof df !== "function") {
      return { warnings: [...warnings, "Newton methods require f'(x)."], rows: [], converged: false, root: null, fRoot: null };
    }
    if (method === "modified-newton" && typeof ddf !== "function") {
      return { warnings: [...warnings, "Second-order Newton-Raphson requires f''(x)."], rows: [], converged: false, root: null, fRoot: null };
    }
    return solveNewtonRoot({ ...options, f, df, ddf, tolerance, maxIterations, warnings, modified: method === "modified-newton" });
  }
  return { warnings: [...warnings, `Unknown root-finding method: ${method}.`], rows: [], converged: false, root: null, fRoot: null };
}

function solveSearchRoot({ f, x0 = 0, xMax = 10, dx = 1, reductionFactor = 10, tolerance, maxIterations, warnings }) {
  let start = Number(x0);
  let end = Number(xMax);
  let step = Number(dx);
  const reducer = Number(reductionFactor);
  const rows = [];
  let root = null;
  let fRoot = null;
  let previousEstimate = null;
  let stoppingReason = "";

  if (![start, end, step, reducer].every(Number.isFinite)) {
    return { warnings: [...warnings, "Search inputs must be finite numbers."], rows, converged: false, root: null, fRoot: null };
  }
  if (isNearlyZero(step)) {
    return { warnings: [...warnings, "Search step Δx must be nonzero."], rows, converged: false, root: null, fRoot: null };
  }
  if (end < start) [start, end] = [end, start];
  step = Math.abs(step);
  if (Math.abs(reducer) <= 1) {
    return { warnings: [...warnings, "The search reduction factor must be greater than 1."], rows, converged: false, root: null, fRoot: null };
  }

  for (let iteration = 1; iteration <= maxIterations; iteration += 1) {
    let found = false;
    let left = start;
    let fLeft = f(left);

    if (!Number.isFinite(fLeft)) {
      warnings.push("The function produced a non-finite value during the search.");
      break;
    }

    while (left + step <= end + EPSILON) {
      const right = left + step;
      const fRight = f(right);
      const current = (left + right) / 2;
      const fCurrent = f(current);
      const signChange = fLeft === 0 || fRight === 0 || fLeft * fRight < 0;
      const estimate = fLeft === 0 ? left : fRight === 0 ? right : current;
      const absError = previousEstimate === null ? Math.abs(right - left) : Math.abs(estimate - previousEstimate);
      const relError = absError / Math.max(Math.abs(estimate), EPSILON);
      rows.push({
        iteration,
        xLower: left,
        xUpper: right,
        fLower: fLeft,
        fUpper: fRight,
        xCurrent: current,
        fCurrent,
        xNext: estimate,
        fNext: f(estimate),
        absError,
        relError,
        note: signChange ? "sign change" : ""
      });
      if (!Number.isFinite(fRight) || !Number.isFinite(fCurrent)) {
        warnings.push("The function produced a non-finite value during the search.");
        return { warnings, rows, converged: false, root, fRoot, stoppingReason: "non-finite function value" };
      }
      if (signChange) {
        found = true;
        root = estimate;
        fRoot = f(root);
        previousEstimate = estimate;
        if (Math.abs(fRoot) <= tolerance || Math.abs(right - left) <= tolerance) {
          stoppingReason = Math.abs(fRoot) <= tolerance ? "|f(x)| tolerance satisfied" : "search interval tolerance satisfied";
          return { warnings, rows, converged: true, root, fRoot, stoppingReason };
        }
        start = Math.min(left, right);
        end = Math.max(left, right);
        step /= reducer;
        break;
      }
      left = right;
      fLeft = fRight;
    }

    if (!found) {
      warnings.push("No sign-change interval was found in the requested search range.");
      return { warnings, rows, converged: false, root, fRoot, stoppingReason: "no sign change found" };
    }
  }

  warnings.push(`Search did not satisfy the tolerance within ${maxIterations} refinement levels.`);
  return { warnings, rows, converged: false, root, fRoot, stoppingReason: "maximum iterations reached" };
}

function solveBracketRoot({ f, x1 = 0, x2 = 1, tolerance, maxIterations, warnings, falsePosition }) {
  let lower = Number(x1);
  let upper = Number(x2);
  let fLower = f(lower);
  let fUpper = f(upper);
  const rows = [];
  let previous = null;

  if (![lower, upper, fLower, fUpper].every(Number.isFinite)) {
    return { warnings: [...warnings, "Bracket endpoints and function values must be finite."], rows, converged: false, root: null, fRoot: null };
  }
  if (fLower === 0) return { warnings, rows, converged: true, root: lower, fRoot: 0, stoppingReason: "lower endpoint is a root" };
  if (fUpper === 0) return { warnings, rows, converged: true, root: upper, fRoot: 0, stoppingReason: "upper endpoint is a root" };
  if (fLower * fUpper > 0) {
    return { warnings: [...warnings, "The bracket does not contain a sign change."], rows, converged: false, root: null, fRoot: null, stoppingReason: "no sign change" };
  }

  for (let iteration = 1; iteration <= maxIterations; iteration += 1) {
    const current = falsePosition
      ? (lower * fUpper - upper * fLower) / (fUpper - fLower)
      : (lower + upper) / 2;
    const fCurrent = f(current);
    const absError = previous === null ? Math.abs(upper - lower) : Math.abs(current - previous);
    const relError = absError / Math.max(Math.abs(current), EPSILON);
    rows.push({
      iteration,
      xLower: lower,
      xUpper: upper,
      fLower,
      fUpper,
      xCurrent: current,
      fCurrent,
      xNext: current,
      fNext: fCurrent,
      absError,
      relError,
      note: falsePosition ? "false-position estimate" : "midpoint"
    });

    if (!Number.isFinite(fCurrent)) {
      warnings.push("The function produced a non-finite value.");
      return { warnings, rows, converged: false, root: current, fRoot: fCurrent, stoppingReason: "non-finite function value" };
    }
    if (Math.abs(fCurrent) <= tolerance || (previous !== null && absError <= tolerance)) {
      return {
        warnings,
        rows,
        converged: true,
        root: current,
        fRoot: fCurrent,
        stoppingReason: Math.abs(fCurrent) <= tolerance ? "|f(x)| tolerance satisfied" : "root-change tolerance satisfied"
      };
    }

    if (fLower * fCurrent < 0) {
      upper = current;
      fUpper = fCurrent;
    } else {
      lower = current;
      fLower = fCurrent;
    }
    previous = current;
  }

  const finalRoot = rows.at(-1)?.xCurrent ?? null;
  const finalValue = finalRoot === null ? null : f(finalRoot);
  warnings.push(`The method did not satisfy the tolerance within ${maxIterations} iterations.`);
  return { warnings, rows, converged: false, root: finalRoot, fRoot: finalValue, stoppingReason: "maximum iterations reached" };
}

function solveNewtonRoot({ f, df, ddf, x0 = 1, tolerance, maxIterations, warnings, modified }) {
  let x = Number(x0);
  const rows = [];

  if (!Number.isFinite(x)) {
    return { warnings: [...warnings, "Initial guess x0 must be finite."], rows, converged: false, root: null, fRoot: null };
  }

  for (let iteration = 1; iteration <= maxIterations; iteration += 1) {
    const fCurrent = f(x);
    const derivative = df(x);
    const secondDerivative = modified ? ddf(x) : null;
    if (![fCurrent, derivative].every(Number.isFinite) || (modified && !Number.isFinite(secondDerivative))) {
      warnings.push("The function or derivative produced a non-finite value.");
      return { warnings, rows, converged: false, root: x, fRoot: fCurrent, stoppingReason: "non-finite function value" };
    }
    if (Math.abs(derivative) < EPSILON) {
      warnings.push("The derivative is zero or nearly zero at the current estimate.");
      return { warnings, rows, converged: false, root: x, fRoot: fCurrent, stoppingReason: "near-zero derivative" };
    }
    const denominator = modified ? derivative - (fCurrent * secondDerivative) / (2 * derivative) : derivative;
    if (Math.abs(denominator) < EPSILON) {
      warnings.push("The Newton denominator is zero or nearly zero.");
      return { warnings, rows, converged: false, root: x, fRoot: fCurrent, stoppingReason: "near-zero denominator" };
    }
    const next = x - fCurrent / denominator;
    const fNext = f(next);
    const absError = Math.abs(next - x);
    const relError = absError / Math.max(Math.abs(next), EPSILON);
    rows.push({
      iteration,
      xCurrent: x,
      fCurrent,
      derivative,
      secondDerivative,
      xNext: next,
      fNext,
      absError,
      relError,
      note: modified ? "second-order Newton step" : "Newton step"
    });

    if (![next, fNext].every(Number.isFinite)) {
      warnings.push("The iteration diverged to a non-finite value.");
      return { warnings, rows, converged: false, root: next, fRoot: fNext, stoppingReason: "non-finite iterate" };
    }
    if (Math.abs(fNext) <= tolerance || absError <= tolerance) {
      return {
        warnings,
        rows,
        converged: true,
        root: next,
        fRoot: fNext,
        stoppingReason: Math.abs(fNext) <= tolerance ? "|f(x)| tolerance satisfied" : "root-change tolerance satisfied"
      };
    }
    if (iteration > 4 && rows.at(-1).absError > rows.at(-2).absError * 100) {
      warnings.push("The Newton iteration appears to be diverging from this initial guess.");
    }
    x = next;
  }

  const fRoot = f(x);
  warnings.push(`Newton iteration did not satisfy the tolerance within ${maxIterations} iterations.`);
  return { warnings, rows, converged: false, root: x, fRoot, stoppingReason: "maximum iterations reached" };
}

export function solveOde({ presetKey, params = {}, method = "rk4", t0 = 0, y0 = 1, v0 = 0, h = 0.1, steps = 10 }) {
  const preset = ODE_PRESETS[presetKey];
  if (!preset) return { warnings: ["Unknown ODE preset."], rows: [] };
  const p = { ...preset.defaults, ...params };
  const stateNames = preset.order === 1 ? ["y"] : ["y", "y'"];
  let state = preset.order === 1 ? [Number(y0)] : [Number(y0), Number(v0)];
  let t = Number(t0);
  const rows = [];
  const transitions = [];

  for (let step = 0; step < steps; step += 1) {
    const advanced = advanceOdeStep(preset.f, t, state, Number(h), p, method);
    rows.push({ step, t, values: state.slice(), kValues: advanced.kValues });
    transitions.push({
      step,
      t,
      values: state.slice(),
      kValues: advanced.kValues,
      deltaValues: advanced.next.map((value, index) => value - state[index]),
      nextT: t + Number(h),
      nextValues: advanced.next.slice()
    });
    state = advanced.next;
    t += Number(h);
  }
  rows.push({ step: Number(steps), t, values: state.slice(), kValues: [] });
  return { preset, params: p, stateNames, rows, transitions, warnings: [] };
}

function advanceOdeStep(f, t, state, h, params, method) {
  if (method === "rk1") {
    const k1 = scaleVector(f(t, state, params), h);
    return { next: addVectors(state, k1), kValues: [k1] };
  }
  if (method === "rk2") {
    const k1 = scaleVector(f(t, state, params), h);
    const midpoint = addVectors(state, scaleVector(k1, 0.5));
    const k2 = scaleVector(f(t + h / 2, midpoint, params), h);
    return { next: addVectors(state, k2), kValues: [k1, k2] };
  }
  const k1 = scaleVector(f(t, state, params), h);
  const k2 = scaleVector(f(t + h / 2, addVectors(state, scaleVector(k1, 0.5)), params), h);
  const k3 = scaleVector(f(t + h / 2, addVectors(state, scaleVector(k2, 0.5)), params), h);
  const k4 = scaleVector(f(t + h, addVectors(state, k3), params), h);
  const weighted = state.map((value, i) => value + (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6);
  return { next: weighted, kValues: [k1, k2, k3, k4] };
}

function scaleVector(vector, scalar) {
  return vector.map((value) => value * scalar);
}

function addVectors(a, b) {
  return a.map((value, i) => value + b[i]);
}

export function generateIntegrationProblem(seed, presetKey = "cubic", a = 0, b = 2, n = 6) {
  const rng = createRng(seed);
  const fn = INTEGRATION_FUNCTIONS[presetKey].make(rng);
  const h = (b - a) / n;
  const data = Array.from({ length: n + 1 }, (_, i) => {
    const x = a + i * h;
    return { x, y: fn.f(x) };
  });
  return { fn, data, a, b, n };
}

export function integrateData(data, method = "trapezoidal") {
  const warnings = [];
  if (!data || data.length < 2) return { warnings: ["At least two data points are required."], result: null };
  const sorted = data.slice().sort((a, b) => a.x - b.x);
  const n = sorted.length - 1;
  const hValues = Array.from({ length: n }, (_, i) => sorted[i + 1].x - sorted[i].x);
  const uniform = hValues.every((h) => Math.abs(h - hValues[0]) < 1e-8);
  const rows = [];
  let result = 0;

  if (method === "trapezoidal") {
    for (let i = 0; i < n; i += 1) {
      const contribution = hValues[i] * (sorted[i].y + sorted[i + 1].y) / 2;
      rows.push({ segment: i + 1, xRange: [sorted[i].x, sorted[i + 1].x], coefficient: "1/2, 1/2", contribution });
      result += contribution;
    }
    return { warnings, rows, result, uniform };
  }

  if (!uniform) warnings.push("Simpson rules require uniformly spaced data.");
  if (method === "simpson13" && n % 2 !== 0) warnings.push("Simpson 1/3 requires an even number of segments.");
  if (method === "simpson38" && n % 3 !== 0) warnings.push("Simpson 3/8 requires the number of segments to be a multiple of 3.");
  if (warnings.length) return { warnings, rows, result: null, uniform };

  const h = hValues[0];
  if (method === "simpson13") {
    result = sorted[0].y + sorted[n].y;
    for (let i = 1; i < n; i += 1) result += (i % 2 === 1 ? 4 : 2) * sorted[i].y;
    result *= h / 3;
    for (let i = 0; i <= n; i += 1) {
      rows.push({ point: i, x: sorted[i].x, y: sorted[i].y, weight: i === 0 || i === n ? 1 : i % 2 === 1 ? 4 : 2 });
    }
    return { warnings, rows, result, uniform };
  }

  result = sorted[0].y + sorted[n].y;
  for (let i = 1; i < n; i += 1) result += (i % 3 === 0 ? 2 : 3) * sorted[i].y;
  result *= (3 * h) / 8;
  for (let i = 0; i <= n; i += 1) {
    rows.push({ point: i, x: sorted[i].x, y: sorted[i].y, weight: i === 0 || i === n ? 1 : i % 3 === 0 ? 2 : 3 });
  }
  return { warnings, rows, result, uniform };
}

export function generateLeastSquaresData(seed, order = 2, count = 8) {
  const rng = createRng(seed);
  const coefficients = Array.from({ length: order + 1 }, (_, i) => (i === order ? rng.int(1, 3) : rng.int(-4, 4)));
  const data = Array.from({ length: count }, (_, i) => {
    const x = -2 + i * (4 / (count - 1));
    const exact = evaluatePolynomial(coefficients, x);
    const y = exact + rng.float(-0.7, 0.7);
    return { x: round(x, 6), y: round(y, 6) };
  });
  return { coefficients, data };
}

export function leastSquaresPolynomial(data, order = 2) {
  const warnings = [];
  if (data.length < order + 1) {
    return { warnings: [`At least ${order + 1} points are required for a ${order}th-order fit.`] };
  }
  const m = order;
  const sums = Array.from({ length: 2 * m + 1 }, (_, power) => data.reduce((sum, point) => sum + point.x ** power, 0));
  const normalA = Array.from({ length: m + 1 }, (_, row) => Array.from({ length: m + 1 }, (_, col) => sums[row + col]));
  const normalB = Array.from({ length: m + 1 }, (_, row) => data.reduce((sum, point) => sum + point.y * point.x ** row, 0));
  const solved = solveGaussian(normalA, normalB);
  if (!solved.solution) return { warnings: ["Normal equations could not be solved."], normalA, normalB };
  const coefficients = solved.solution;
  const meanY = data.reduce((sum, point) => sum + point.y, 0) / data.length;
  const rows = data.map((point) => {
    const fitted = evaluatePolynomial(coefficients, point.x);
    const residual = point.y - fitted;
    return { ...point, fitted, residual, residualSquared: residual ** 2 };
  });
  const sse = rows.reduce((sum, row) => sum + row.residualSquared, 0);
  const sst = data.reduce((sum, point) => sum + (point.y - meanY) ** 2, 0);
  const r2 = sst < EPSILON ? 1 : 1 - sse / sst;
  return { warnings, normalA, normalB, coefficients, rows, sse, r2, solverSteps: solved.steps };
}
