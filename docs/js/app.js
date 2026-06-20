import {
  FINITE_FUNCTIONS,
  INTEGRATION_FUNCTIONS,
  ODE_PRESETS,
  ROOT_PRESETS,
  finiteDifference,
  generateFiniteDifferenceProblem,
  generateIntegrationProblem,
  generateLeastSquaresData,
  generateLinearSystem,
  generateRootProblem,
  integrateData,
  leastSquaresPolynomial,
  makePolynomialRootFunction,
  solveDirect,
  solveIterative,
  solveOde,
  solveRoot
} from "./numerics.js";
import { createRng, fmt, round } from "./utils.js";

const state = {
  finite: 0,
  direct: 0,
  iterative: 0,
  ode: 0,
  integration: 0,
  least: 0,
  roots: 0
};

const PRACTICE_TOOLS = ["finite", "direct", "iterative", "ode", "integration", "least", "roots"];
const COOKIE_NOTICE_KEY = "me328-cookie-notice-dismissed";

const $ = (selector) => document.querySelector(selector);
const $$ = (selector) => Array.from(document.querySelectorAll(selector));

function seed(tool) {
  return `${$("#global-seed").value || "ME328"}:${tool}:${state[tool]}`;
}

function bump(tool) {
  state[tool] += 1;
}

function escapeHtml(value) {
  return String(value)
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#039;");
}

function trustedHtml(html) {
  return { __trustedHtml: true, html };
}

function renderCell(cell) {
  return cell && typeof cell === "object" && cell.__trustedHtml ? cell.html : escapeHtml(cell);
}

function mathInline(inner, label) {
  return `<math class="math-inline" aria-label="${escapeHtml(label)}" title="${escapeHtml(label)}"><mrow>${inner}</mrow></math>`;
}

function mathTextEquation(text) {
  return mathInline(`<mtext>${escapeHtml(text)}</mtext>`, text);
}

function mathOAccuracy(order) {
  return mathInline(
    `<mi>&#x1D4AA;</mi><mo>[</mo><msup><mrow><mo>(</mo><mi>&#x0394;x</mi><mo>)</mo></mrow><mn>${escapeHtml(order)}</mn></msup><mo>]</mo>`,
    `cal O of (Delta x)^${order}`
  );
}

function finiteDerivativeLeftMath(derivativeOrder) {
  const superscripts = {
    1: "<mo>&#x2032;</mo>",
    2: "<mo>&#x2033;</mo>",
    3: "<mo>&#x2034;</mo>"
  };
  const superscript = superscripts[derivativeOrder] || `<mrow><mo>(</mo><mn>${escapeHtml(derivativeOrder)}</mn><mo>)</mo></mrow>`;
  return `<msubsup><mi>f</mi><mi>i</mi>${superscript}</msubsup>`;
}

function finiteDataTermMath(offset) {
  const subscript = offset === 0
    ? "<mi>i</mi>"
    : `<mrow><mi>i</mi><mo>${offset > 0 ? "+" : "-"}</mo><mn>${Math.abs(offset)}</mn></mrow>`;
  return `<msub><mi>f</mi>${subscript}</msub>`;
}

function finiteDenominatorMath(divisor, derivativeOrder) {
  const delta = derivativeOrder === 1
    ? "<mi>&#x0394;x</mi>"
    : `<msup><mrow><mo>(</mo><mi>&#x0394;x</mi><mo>)</mo></mrow><mn>${escapeHtml(derivativeOrder)}</mn></msup>`;
  return divisor === 1 ? delta : `<mrow><mn>${escapeHtml(divisor)}</mn>${delta}</mrow>`;
}

function finiteFormulaMath(formula, derivativeOrder) {
  const terms = formula.offsets
    .map((offset, index) => ({ offset, coefficient: formula.coeffs[index] }))
    .filter((term) => Math.abs(term.coefficient) > 1e-12);
  const orderedTerms = [
    ...terms.filter((term) => term.coefficient > 0),
    ...terms.filter((term) => term.coefficient < 0)
  ];
  const numerator = orderedTerms.map((term, index) => {
    const sign = term.coefficient < 0 ? "-" : "+";
    const absCoefficient = Math.abs(term.coefficient);
    const signMarkup = index === 0
      ? (sign === "-" ? "<mo>-</mo>" : "")
      : `<mo>${sign}</mo>`;
    const coefficientMarkup = Math.abs(absCoefficient - 1) < 1e-12 ? "" : `<mn>${escapeHtml(absCoefficient)}</mn>`;
    return `${signMarkup}${coefficientMarkup}${finiteDataTermMath(term.offset)}`;
  }).join("");
  const denominator = finiteDenominatorMath(formula.divisor, derivativeOrder);
  const label = `${formula.label.replaceAll("h", "Delta x")} for derivative order ${derivativeOrder}`;
  return mathInline(`${finiteDerivativeLeftMath(derivativeOrder)}<mo>=</mo><mfrac><mrow>${numerator}</mrow>${denominator}</mfrac>`, label);
}

function orderedFiniteRows(result) {
  const rowsByOffset = new Map(result.rows.map((row) => [row.offset, row]));
  const terms = result.formula.offsets
    .map((offset, index) => ({ offset, coefficient: result.formula.coeffs[index], row: rowsByOffset.get(offset) }))
    .filter((term) => Math.abs(term.coefficient) > 1e-12 && term.row);
  return [
    ...terms.filter((term) => term.coefficient > 0),
    ...terms.filter((term) => term.coefficient < 0)
  ];
}

function finiteNumericDenominatorMath(formula, derivativeOrder, h) {
  const hValue = `<mn>${escapeHtml(fmt(h, 8))}</mn>`;
  const stepMarkup = derivativeOrder === 1
    ? hValue
    : `<msup><mrow><mo>(</mo>${hValue}<mo>)</mo></mrow><mn>${escapeHtml(derivativeOrder)}</mn></msup>`;
  return formula.divisor === 1 ? stepMarkup : `<mrow><mn>${escapeHtml(formula.divisor)}</mn><mo>(</mo>${stepMarkup}<mo>)</mo></mrow>`;
}

function finiteSubstitutionMath(result, derivativeOrder, h) {
  const numerator = orderedFiniteRows(result).map((term, index) => {
    const sign = term.coefficient < 0 ? "-" : "+";
    const absCoefficient = Math.abs(term.coefficient);
    const signMarkup = index === 0
      ? (sign === "-" ? "<mo>-</mo>" : "")
      : `<mo>${sign}</mo>`;
    const coefficientMarkup = Math.abs(absCoefficient - 1) < 1e-12 ? "" : `<mn>${escapeHtml(fmt(absCoefficient, 8))}</mn>`;
    return `${signMarkup}${coefficientMarkup}<mo>(</mo><mn>${escapeHtml(fmt(term.row.y, 8))}</mn><mo>)</mo>`;
  }).join("");
  const denominator = finiteNumericDenominatorMath(result.formula, derivativeOrder, h);
  return mathInline(
    `${finiteDerivativeLeftMath(derivativeOrder)}<mo>=</mo><mfrac><mrow>${numerator}</mrow>${denominator}</mfrac>`,
    "finite difference formula with numeric values substituted"
  );
}

function polynomialMath(coefficients) {
  const terms = coefficients
    .map((coefficient, power) => ({ coefficient, power }))
    .filter(({ coefficient }) => Math.abs(coefficient) > 1e-12)
    .map(({ coefficient, power }, index) => {
      const sign = coefficient < 0 ? "-" : index === 0 ? "" : "+";
      const value = Math.abs(coefficient);
      const coefficientText = fmt(value, 8);
      const variable = power === 0
        ? ""
        : power === 1
          ? "<mi>x</mi>"
          : `<msup><mi>x</mi><mn>${power}</mn></msup>`;
      const coefficientPart = power > 0 && Math.abs(value - 1) < 1e-12 ? "" : `<mn>${coefficientText}</mn>`;
      return `${sign ? `<mo>${sign}</mo>` : ""}${coefficientPart}${variable}`;
    });
  const body = terms.length ? terms.join("") : "<mn>0</mn>";
  return mathInline(`<mi>y</mi><mo>=</mo>${body}`, `y equals ${coefficients.map((coefficient, i) => `${fmt(coefficient, 8)} x^${i}`).join(" plus ")}`);
}

function odePresetTitle(label) {
  return label.split(":")[0];
}

function odePresetEquationMath(presetKey) {
  const equations = {
    cooling: mathInline(
      `<msup><mi>y</mi><mo>&#x2032;</mo></msup><mo>=</mo><mo>-</mo><mi>k</mi><mo>(</mo><mi>y</mi><mo>-</mo><msub><mi>T</mi><mi>a</mi></msub><mo>)</mo>`,
      "y prime equals negative k times y minus T sub a"
    ),
    linear: mathInline(
      `<msup><mi>y</mi><mo>&#x2032;</mo></msup><mo>=</mo><mi>a</mi><mi>y</mi><mo>+</mo><mi>b</mi>`,
      "y prime equals a y plus b"
    ),
    spring: mathInline(
      `<msup><mi>y</mi><mo>&#x2033;</mo></msup><mo>=</mo><mfrac><mrow><mi>P</mi><mo>-</mo><mi>c</mi><msup><mi>y</mi><mo>&#x2032;</mo></msup><mo>-</mo><mi>k</mi><mi>y</mi></mrow><mi>m</mi></mfrac>`,
      "y double prime equals P minus c y prime minus k y over m"
    ),
    projectile: mathInline(
      `<msup><mi>y</mi><mo>&#x2033;</mo></msup><mo>=</mo><mo>-</mo><mi>g</mi><mo>-</mo><mi>a</mi><msup><mi>y</mi><mo>&#x2032;</mo></msup><mo>-</mo><mi>b</mi><msup><mrow><mo>(</mo><msup><mi>y</mi><mo>&#x2032;</mo></msup><mo>)</mo></mrow><mn>2</mn></msup>`,
      "y double prime equals negative g minus a y prime minus b y prime squared"
    ),
    pendulum: mathInline(
      `<msup><mi>y</mi><mo>&#x2033;</mo></msup><mo>=</mo><mo>-</mo><mfrac><mi>g</mi><mi>L</mi></mfrac><mo>sin</mo><mo>(</mo><mi>y</mi><mo>)</mo><mo>-</mo><mi>c</mi><msup><mi>y</mi><mo>&#x2032;</mo></msup>`,
      "y double prime equals negative g over L sine y minus c y prime"
    )
  };
  return equations[presetKey] || mathTextEquation(ODE_PRESETS[presetKey]?.label || "");
}

function integrationRuleMath(method) {
  const rules = {
    trapezoidal: mathInline(
      `<mi>I</mi><mo>&#x2248;</mo><mfrac><mrow><mi>&#x0394;x</mi></mrow><mn>2</mn></mfrac><mo>[</mo><msub><mi>f</mi><mn>0</mn></msub><mo>+</mo><mn>2</mn><munderover><mo>&#x2211;</mo><mrow><mi>i</mi><mo>=</mo><mn>1</mn></mrow><mrow><mi>n</mi><mo>-</mo><mn>1</mn></mrow></munderover><msub><mi>f</mi><mi>i</mi></msub><mo>+</mo><msub><mi>f</mi><mi>n</mi></msub><mo>]</mo>`,
      "I approximately equals Delta x over 2 times f0 plus two sum fi plus fn"
    ),
    simpson13: mathInline(
      `<mi>I</mi><mo>&#x2248;</mo><mfrac><mrow><mi>&#x0394;x</mi></mrow><mn>3</mn></mfrac><mo>[</mo><msub><mi>f</mi><mn>0</mn></msub><mo>+</mo><mn>4</mn><munderover><mo>&#x2211;</mo><mrow><mi>i</mi><mo>=</mo><mtext>odd</mtext></mrow><mrow><mi>n</mi><mo>-</mo><mn>1</mn></mrow></munderover><msub><mi>f</mi><mi>i</mi></msub><mo>+</mo><mn>2</mn><munderover><mo>&#x2211;</mo><mrow><mi>i</mi><mo>=</mo><mtext>even</mtext></mrow><mrow><mi>n</mi><mo>-</mo><mn>2</mn></mrow></munderover><msub><mi>f</mi><mi>i</mi></msub><mo>+</mo><msub><mi>f</mi><mi>n</mi></msub><mo>]</mo>`,
      "Simpson one third composite rule"
    ),
    simpson38: mathInline(
      `<mi>I</mi><mo>&#x2248;</mo><mfrac><mrow><mn>3</mn><mi>&#x0394;x</mi></mrow><mn>8</mn></mfrac><mo>[</mo><msub><mi>f</mi><mn>0</mn></msub><mo>+</mo><mn>3</mn><mtext> nonmultiples of 3 </mtext><mo>+</mo><mn>2</mn><mtext> multiples of 3 </mtext><mo>+</mo><msub><mi>f</mi><mi>n</mi></msub><mo>]</mo>`,
      "Simpson three eighths composite rule"
    )
  };
  return rules[method] || mathTextEquation(displayMethodName(method));
}

function integrationSetupMath(a, b) {
  return mathInline(
    `<mi>I</mi><mo>=</mo><msubsup><mo>&#x222B;</mo><mrow><mi>a</mi><mo>=</mo><mn>${escapeHtml(fmt(a, 6))}</mn></mrow><mrow><mi>b</mi><mo>=</mo><mn>${escapeHtml(fmt(b, 6))}</mn></mrow></msubsup><mi>f</mi><mo>(</mo><mi>x</mi><mo>)</mo><mi>d</mi><mi>x</mi>`,
    `I equals integral from a equals ${fmt(a, 6)} to b equals ${fmt(b, 6)} of f of x dx`
  );
}

function integrationSetupHtml(fn, data, lowerLimit, upperLimit) {
  return `
    <div class="status-line">
      <span class="pill">${escapeHtml(fn?.name || "custom data table")}</span>
      <span class="pill">${data.length - 1} segments</span>
    </div>
    ${equationBlock("Equation", mathTextEquation(fn?.name || "f(x) from the data table"))}
    ${equationBlock("Integral", integrationSetupMath(lowerLimit, upperLimit))}
  `;
}

function integrationResultsTable(result, method) {
  if (!result.rows?.length) return "";
  if (method === "trapezoidal") {
    const rows = result.rows.map((row) => [
      row.segment,
      row.xRange.map((item) => fmt(item, 6)).join(" to "),
      row.coefficient,
      fmt(row.contribution, 8)
    ]);
    if (result.result !== null) rows.push(["Total Sum:", "", "", fmt(result.result, 8)]);
    return numberTable(["segment", "x range", "coefficient", "sub-interval"], rows);
  }

  const rows = result.rows.map((row) => [
    row.point,
    fmt(row.x, 6),
    fmt(row.y, 8),
    row.weight,
    fmt(row.weight * row.y, 8)
  ]);
  if (result.result !== null) rows.push(["Total Sum:", "", "", "", fmt(result.result, 8)]);
  return numberTable(["point", "x", "y", "weight", "weighted term"], rows);
}

function odeStateMarkup(componentIndex, componentCount, stepExpression = "i") {
  const stepMarkup = stepExpression === "i+1"
    ? "<mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow>"
    : `<mi>${escapeHtml(stepExpression)}</mi>`;
  if (componentCount === 1) return `<msub><mi>Y</mi>${stepMarkup}</msub>`;
  return `<msub><mi>Y</mi><mrow><mn>${componentIndex + 1}</mn><mo>,</mo>${stepMarkup}</mrow></msub>`;
}

function odeStateMath(componentIndex, componentCount, stepExpression = "i") {
  const componentLabel = componentCount === 1 ? "Y" : `Y${componentIndex + 1}`;
  return mathInline(odeStateMarkup(componentIndex, componentCount, stepExpression), `${componentLabel} ${stepExpression}`);
}

function odeKMarkup(kIndex, componentIndex, componentCount) {
  const subscript = componentCount === 1 ? `${kIndex + 1}` : `${kIndex + 1}${componentIndex + 1}`;
  return `<msub><mi>K</mi><mn>${subscript}</mn></msub>`;
}

function odeFunctionMarkup(componentIndex, componentCount) {
  return componentCount === 1 ? "<mi>f</mi>" : `<msub><mi>F</mi><mn>${componentIndex + 1}</mn></msub>`;
}

function odeTimeArgumentMarkup(stageIndex) {
  if (stageIndex === 0) return `<msub><mi>t</mi><mi>i</mi></msub>`;
  if (stageIndex === 3) return `<msub><mi>t</mi><mi>i</mi></msub><mo>+</mo><mi>h</mi>`;
  return `<msub><mi>t</mi><mi>i</mi></msub><mo>+</mo><mfrac><mi>h</mi><mn>2</mn></mfrac>`;
}

function odeStateArgumentMarkup(componentIndex, componentCount, previousKIndex, halfStep = false) {
  const base = odeStateMarkup(componentIndex, componentCount, "i");
  if (previousKIndex === null) return base;
  const k = odeKMarkup(previousKIndex, componentIndex, componentCount);
  const increment = halfStep ? `<mfrac>${k}<mn>2</mn></mfrac>` : k;
  return `${base}<mo>+</mo>${increment}`;
}

function odeKEquationMath(method, kIndex, componentIndex, componentCount) {
  const previousKIndex = kIndex === 0 ? null : kIndex - 1;
  const halfStep = kIndex === 1 || kIndex === 2;
  const args = [
    odeTimeArgumentMarkup(kIndex),
    ...Array.from({ length: componentCount }, (_, stateIndex) => odeStateArgumentMarkup(stateIndex, componentCount, previousKIndex, halfStep))
  ];
  return mathInline(
    `${odeKMarkup(kIndex, componentIndex, componentCount)}<mo>=</mo><mi>h</mi>${odeFunctionMarkup(componentIndex, componentCount)}<mo>(</mo>${args.join("<mo>,</mo>")}<mo>)</mo>`,
    `K ${kIndex + 1} equation`
  );
}

function odeKEquations(method, componentCount) {
  const maxK = method === "rk4" ? 4 : method === "rk2" ? 2 : 1;
  return Array.from({ length: maxK }, (_, kIndex) => (
    Array.from({ length: componentCount }, (_, componentIndex) => odeKEquationMath(method, kIndex, componentIndex, componentCount))
  )).flat();
}

function odeUpdateMath(method, componentIndex, componentCount) {
  const current = odeStateMarkup(componentIndex, componentCount, "i");
  const next = odeStateMarkup(componentIndex, componentCount, "i+1");
  let increment = odeKMarkup(0, componentIndex, componentCount);
  if (method === "rk2") increment = odeKMarkup(1, componentIndex, componentCount);
  if (method === "rk4") {
    increment = `
      <mfrac>
        <mrow>
          ${odeKMarkup(0, componentIndex, componentCount)}
          <mo>+</mo><mn>2</mn>${odeKMarkup(1, componentIndex, componentCount)}
          <mo>+</mo><mn>2</mn>${odeKMarkup(2, componentIndex, componentCount)}
          <mo>+</mo>${odeKMarkup(3, componentIndex, componentCount)}
        </mrow>
        <mn>6</mn>
      </mfrac>
    `;
  }
  const label = componentCount === 1
    ? "Y i plus 1 update equation"
    : `Y ${componentIndex + 1} i plus 1 update equation`;
  return mathInline(`${next}<mo>=</mo>${current}<mo>+</mo>${increment}`, label);
}

function odeUpdateEquations(method, componentCount) {
  return Array.from({ length: componentCount }, (_, componentIndex) => odeUpdateMath(method, componentIndex, componentCount));
}

function rootMethodMath(method) {
  const rules = {
    search: mathInline(
      `<mi>f</mi><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo><mi>f</mi><mo>(</mo><msub><mi>x</mi><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>)</mo><mo>&#x2264;</mo><mn>0</mn>`,
      "search for adjacent points whose function values change sign"
    ),
    bisection: mathInline(
      `<msub><mi>x</mi><mi>r</mi></msub><mo>=</mo><mfrac><mrow><msub><mi>x</mi><mn>1</mn></msub><mo>+</mo><msub><mi>x</mi><mn>2</mn></msub></mrow><mn>2</mn></mfrac>`,
      "x r equals x one plus x two over two"
    ),
    "regula-falsi": mathInline(
      `<msub><mi>x</mi><mn>3</mn></msub><mo>=</mo><mfrac><mrow><msub><mi>x</mi><mn>1</mn></msub><mi>f</mi><mo>(</mo><msub><mi>x</mi><mn>2</mn></msub><mo>)</mo><mo>-</mo><msub><mi>x</mi><mn>2</mn></msub><mi>f</mi><mo>(</mo><msub><mi>x</mi><mn>1</mn></msub><mo>)</mo></mrow><mrow><mi>f</mi><mo>(</mo><msub><mi>x</mi><mn>2</mn></msub><mo>)</mo><mo>-</mo><mi>f</mi><mo>(</mo><msub><mi>x</mi><mn>1</mn></msub><mo>)</mo></mrow></mfrac>`,
      "regula falsi false-position equation"
    ),
    newton: mathInline(
      `<msub><mi>x</mi><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>=</mo><msub><mi>x</mi><mi>i</mi></msub><mo>-</mo><mfrac><mrow><mi>f</mi><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo></mrow><mrow><msup><mi>f</mi><mo>&#x2032;</mo></msup><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo></mrow></mfrac>`,
      "Newton-Raphson update"
    ),
    "modified-newton": mathInline(
      `<msub><mi>x</mi><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>=</mo><msub><mi>x</mi><mi>i</mi></msub><mo>-</mo><mfrac><mrow><mi>f</mi><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo></mrow><mrow><msup><mi>f</mi><mo>&#x2032;</mo></msup><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo><mo>-</mo><mfrac><mrow><mi>f</mi><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo><msup><mi>f</mi><mo>&#x2033;</mo></msup><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo></mrow><mrow><mn>2</mn><msup><mi>f</mi><mo>&#x2032;</mo></msup><mo>(</mo><msub><mi>x</mi><mi>i</mi></msub><mo>)</mo></mrow></mfrac></mrow></mfrac>`,
      "second-order Newton-Raphson update"
    )
  };
  return rules[method] || mathTextEquation(displayMethodName(method));
}

function rootEquationMath(problem) {
  if (problem?.coefficients) return polynomialMath(problem.coefficients).replace("<mi>y</mi>", "<mi>f</mi><mo>(</mo><mi>x</mi><mo>)</mo>");
  if (problem?.presetKey === "transcendental" || problem?.label?.includes("cos")) {
    return mathInline(`<mi>f</mi><mo>(</mo><mi>x</mi><mo>)</mo><mo>=</mo><mi>x</mi><mo>cos</mo><mo>(</mo><mi>x</mi><mo>)</mo><mo>-</mo><mn>1</mn>`, "f of x equals x cosine x minus one");
  }
  return mathTextEquation(problem?.label || "f(x)");
}

function renderWarnings(warnings = []) {
  if (!warnings.length) return "";
  return `<div class="status-line">${warnings.map((warning) => `<span class="pill warn">${escapeHtml(warning)}</span>`).join("")}</div>`;
}

function renderFragment(fragment) {
  if (fragment && typeof fragment === "object" && fragment.__trustedHtml) return fragment.html;
  return escapeHtml(fragment ?? "");
}

function solutionLayout(sections) {
  return `<div class="solution-layout">${sections.filter(Boolean).join("")}</div>`;
}

function solutionSummary(title, metrics = []) {
  return `
    <div class="solution-summary">
      <div class="summary-main">
        <span>Result</span>
        <strong>${renderFragment(title)}</strong>
      </div>
      ${metrics.length ? `
        <dl class="summary-metrics">
          ${metrics.map(({ label, value }) => `
            <div>
              <dt>${escapeHtml(label)}</dt>
              <dd>${renderFragment(value)}</dd>
            </div>
          `).join("")}
        </dl>
      ` : ""}
    </div>
  `;
}

function solutionSection(title, body) {
  if (!body) return "";
  return `
    <section class="solution-section">
      <h3>${escapeHtml(title)}</h3>
      <div class="solution-section-body">${body}</div>
    </section>
  `;
}

function equationBlock(label, body) {
  return `
    <div class="equation-line">
      <span>${escapeHtml(label)}</span>
      <div class="equation-body">${body}</div>
    </div>
  `;
}

function equationStackHtml(equations) {
  return `<div class="equation-stack">${equations.map((equation) => `<div class="equation-item">${equation}</div>`).join("")}</div>`;
}

function numberTable(headers, rows) {
  return `
    <div class="table-wrap">
      <table>
        <thead><tr>${headers.map((header) => `<th>${renderCell(header)}</th>`).join("")}</tr></thead>
        <tbody>${rows.map((row) => `<tr>${row.map((cell) => `<td>${renderCell(cell)}</td>`).join("")}</tr>`).join("")}</tbody>
      </table>
    </div>
  `;
}

function matrixBlock(matrix) {
  const body = matrix
    .map((row) => row.map((value) => fmt(value, 5).padStart(10, " ")).join(" "))
    .join("\n");
  return `<pre class="matrix">${escapeHtml(body)}</pre>`;
}

function vectorText(values, digits = 5) {
  return `[${values.map((value) => fmt(value, digits)).join(", ")}]`;
}

function variableMarkup(index) {
  return `<msub><mi>x</mi><mn>${index + 1}</mn></msub>`;
}

function mathToken(inner, label) {
  return `<span class="math-token" aria-label="${escapeHtml(label)}" title="${escapeHtml(label)}">${inner}</span>`;
}

function variableMath(index) {
  return mathToken(`<i>x</i><sub>${index + 1}</sub>`, `x ${index + 1}`);
}

function variableCell(variable) {
  const match = /^x(\d+)$/.exec(String(variable));
  if (!match) return variable;
  return trustedHtml(variableMath(Number(match[1]) - 1));
}

function variableToken(subscript, label) {
  return mathToken(`<i>x</i><sub>${escapeHtml(subscript)}</sub>`, label);
}

function fOfVariableToken(subscript, label) {
  return mathToken(`<i>f</i>(<i>x</i><sub>${escapeHtml(subscript)}</sub>)`, `f of ${label}`);
}

function fDerivativeOfVariableToken(order, subscript, label) {
  const primes = order === 2 ? "&Prime;" : "&prime;";
  const spoken = order === 2 ? "f double prime" : "f prime";
  return mathToken(`<i>f</i>${primes}(<i>x</i><sub>${escapeHtml(subscript)}</sub>)`, `${spoken} of ${label}`);
}

function signedNumeratorMath(terms) {
  const nonzero = terms.filter((term) => Math.abs(term.coefficient) > 1e-12);
  if (!nonzero.length) return "<mn>0</mn>";
  return nonzero.map((term, index) => {
    const sign = term.coefficient < 0 ? "-" : "+";
    const absCoefficient = Math.abs(term.coefficient);
    const signMarkup = index === 0
      ? (sign === "-" ? "<mo>-</mo>" : "")
      : `<mo>${sign}</mo>`;
    if (term.kind === "constant") return `${signMarkup}<mn>${escapeHtml(fmt(absCoefficient, 8))}</mn>`;
    const coefficientMarkup = Math.abs(absCoefficient - 1) < 1e-12 ? "" : `<mn>${escapeHtml(fmt(absCoefficient, 8))}</mn>`;
    return `${signMarkup}${coefficientMarkup}${variableMarkup(term.index)}`;
  }).join("");
}

function iterativeEquationMath(A, b, rowIndex) {
  const diagonal = A[rowIndex][rowIndex];
  if (Math.abs(diagonal) < 1e-12) {
    return mathTextEquation(`x${rowIndex + 1} cannot be isolated because a${rowIndex + 1}${rowIndex + 1} is zero`);
  }
  const denominatorSign = diagonal < 0 ? -1 : 1;
  const denominator = Math.abs(diagonal);
  const terms = [
    { kind: "constant", coefficient: denominatorSign * b[rowIndex] },
    ...A[rowIndex].map((coefficient, columnIndex) => ({
      kind: "variable",
      index: columnIndex,
      coefficient: denominatorSign * -coefficient
    })).filter((term) => term.index !== rowIndex)
  ];
  const numerator = signedNumeratorMath(terms);
  const denominatorMarkup = Math.abs(denominator - 1) < 1e-12 ? "<mn>1</mn>" : `<mn>${escapeHtml(fmt(denominator, 8))}</mn>`;
  return mathInline(
    `${variableMarkup(rowIndex)}<mo>=</mo><mfrac><mrow>${numerator}</mrow>${denominatorMarkup}</mfrac>`,
    `x ${rowIndex + 1} iterative equation`
  );
}

function iterativeEquationsHtml(A, b) {
  return equationStackHtml(A.map((row, rowIndex) => iterativeEquationMath(A, b, rowIndex)));
}

function setReveal(tool, hidden = true) {
  const solution = $(`#${tool}-solution`);
  const button = $(`#${tool}-reveal`);
  solution.hidden = hidden;
  button.textContent = hidden ? "Reveal Solution" : "Hide Solution";
}

function resetReveal(tool) {
  setReveal(tool, true);
}

function parseDataTable(text) {
  const rows = text
    .split(/\n+/)
    .map((line) => line.trim())
    .filter(Boolean)
    .map((line) => line.split(/[,\s]+/).map(Number));
  rows.forEach((row) => {
    if (row.length < 2 || row.some((value) => Number.isNaN(value))) {
      throw new Error("Data rows must contain numeric x and y values.");
    }
  });
  return rows.map(([x, y]) => ({ x, y }));
}

function dataToText(data) {
  return data.map((point) => `${round(point.x, 8)}, ${round(point.y, 8)}`).join("\n");
}

function parseNumberList(text, { min = 1 } = {}) {
  const values = text.split(/[,\s]+/).filter(Boolean).map(Number);
  if (values.length < min || values.some((value) => Number.isNaN(value))) {
    throw new Error(`Enter at least ${min} numeric value${min === 1 ? "" : "s"}.`);
  }
  return values;
}

function coefficientsToText(coefficients = []) {
  return coefficients.map((coefficient) => round(coefficient, 10)).join(", ");
}

function parseAugmentedMatrix(text, size) {
  const rows = text
    .split(/\n+/)
    .map((line) => line.trim())
    .filter(Boolean)
    .map((line) => line.split(/[,\s]+/).map(Number));
  if (rows.length !== size || rows.some((row) => row.length !== size + 1 || row.some((value) => Number.isNaN(value)))) {
    throw new Error(`Enter ${size} rows with ${size + 1} numeric values per row.`);
  }
  return {
    A: rows.map((row) => row.slice(0, size)),
    b: rows.map((row) => row[size])
  };
}

function augmentedToText(A, b) {
  return A.map((row, i) => [...row, b[i]].join(", ")).join("\n");
}

function parseVector(text, size) {
  const values = text.split(/[,\s]+/).filter(Boolean).map(Number);
  if (values.length !== size || values.some((value) => Number.isNaN(value))) {
    throw new Error(`Enter ${size} numeric initial values.`);
  }
  return values;
}

function parseParams(text) {
  const params = {};
  text
    .split(/[,\n]+/)
    .map((part) => part.trim())
    .filter(Boolean)
    .forEach((part) => {
      const [rawKey, rawValue] = part.split("=").map((item) => item.trim());
      const value = Number(rawValue);
      if (!rawKey || Number.isNaN(value)) throw new Error("Parameters must use name=value pairs.");
      params[rawKey] = value;
    });
  return params;
}

function paramsToText(params) {
  return Object.entries(params).map(([key, value]) => `${key}=${round(value, 6)}`).join(", ");
}

function displayMethodName(value) {
  return {
    "gaussian": "Gaussian elimination",
    "gauss-jordan": "Gauss-Jordan elimination",
    "gauss-seidel": "Gauss-Seidel",
    "jacobi": "Jacobi",
    "rk1": "RK1 Euler",
    "rk2": "RK2 midpoint",
    "rk4": "RK4",
    "trapezoidal": "Trapezoidal",
    "simpson13": "Simpson 1/3",
    "simpson38": "Simpson 3/8",
    "search": "Search method",
    "bisection": "Bisection",
    "regula-falsi": "Regula falsi",
    "newton": "Newton-Raphson",
    "modified-newton": "Second-order Newton-Raphson"
  }[value] || value;
}

function polynomialOrderLabel(order) {
  return {
    1: "linear polynomial",
    2: "2nd-order polynomial",
    3: "3rd-order polynomial"
  }[order] || `${order}th-order polynomial`;
}

function renderFiniteGenerated() {
  const problem = generateFiniteDifferenceProblem(seed("finite"), {
    h: Number($("#finite-h").value),
    x0: Number($("#finite-x0").value)
  });
  $("#finite-data").value = dataToText(problem.data);
}

function runFinite() {
  try {
    const source = $("#finite-source").value;
    const h = Number($("#finite-h").value);
    const x0 = Number($("#finite-x0").value);
    const derivativeOrder = Number($("#finite-derivative").value);
    const direction = $("#finite-direction").value;
    const accuracyOrder = Number($("#finite-accuracy").value);
    const generated = source === "generated"
      ? generateFiniteDifferenceProblem(seed("finite"), { h, x0 })
      : null;
    const data = source === "generated" ? generated.data : parseDataTable($("#finite-data").value);
    if (source === "generated") $("#finite-data").value = dataToText(data);
    const result = finiteDifference({
      derivativeOrder,
      direction,
      accuracyOrder,
      h,
      x0,
      data,
      fn: generated?.fn
    });
    const problemName = generated?.fn?.name || "custom data";
    $("#finite-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(problemName)}</span>
        <span class="pill">${escapeHtml(direction)} difference</span>
        <span class="pill">Derivative order ${derivativeOrder}</span>
        <span class="pill">${mathOAccuracy(accuracyOrder)}</span>
      </div>
      ${renderWarnings(result.warnings)}
    `;
    if (!result.formula || result.warnings?.length) {
      $("#finite-solution").innerHTML = renderWarnings(result.warnings);
      resetReveal("finite");
      return;
    }
    const finiteRowsTable = numberTable(["offset", "coefficient", "x", trustedHtml(mathTextEquation("f(x)")), trustedHtml(mathTextEquation("coefficient f(x)"))], result.rows.map((row) => [
        row.offset,
        fmt(row.coefficient, 6),
        fmt(row.x, 6),
        fmt(row.y, 8),
        fmt(row.contribution, 8)
      ]));
    $("#finite-solution").innerHTML = solutionLayout([
      solutionSummary(`Estimate = ${fmt(result.estimate, 8)}`, [
        ...(result.exact !== null ? [
          { label: "Exact", value: fmt(result.exact, 8) },
          { label: "Absolute error", value: fmt(result.absoluteError, 8) }
        ] : []),
        { label: "Numerator", value: fmt(result.numerator, 8) },
        { label: "Denominator", value: fmt(result.denominator, 8) }
      ]),
      solutionSection("Formula", `
        ${equationBlock("Stencil formula", finiteFormulaMath(result.formula, derivativeOrder))}
        ${equationBlock("Substitution", finiteSubstitutionMath(result, derivativeOrder, h))}
      `),
      solutionSection("Stencil data", finiteRowsTable)
    ]);
    resetReveal("finite");
  } catch (error) {
    showError("finite", error);
  }
}

function renderDirectGenerated() {
  const size = Number($("#direct-size").value);
  const { A, b } = generateLinearSystem(seed("direct"), size, false);
  $("#direct-matrix").value = augmentedToText(A, b);
}

function runDirect() {
  try {
    const size = Number($("#direct-size").value);
    const method = $("#direct-method").value;
    const { A, b } = parseAugmentedMatrix($("#direct-matrix").value, size);
    const result = solveDirect(A, b, method);
    $("#direct-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(displayMethodName(method))}</span>
        <span class="pill">${size} x ${size}</span>
        <span class="pill">Partial pivoting</span>
      </div>
      ${renderWarnings(result.warnings)}
    `;
    const directSteps = `
      <div class="step-list">
        ${result.steps.map((step) => `
          <div class="step">
            <p class="step-title">${escapeHtml(step.label)}</p>
            ${step.matrix ? matrixBlock(step.matrix) : ""}
            ${step.backSubstitution ? `
              <div class="substep">
                <p>Back substitution values</p>
                ${numberTable(["variable", "value"], step.backSubstitution.map((row) => [variableCell(row.variable), fmt(row.value, 8)]))}
              </div>
            ` : ""}
          </div>
        `).join("")}
      </div>
    `;
    $("#direct-solution").innerHTML = solutionLayout([
      result.solution ? solutionSummary(`Solution ${vectorText(result.solution, 8)}`) : "",
      solutionSection("Elimination steps", directSteps)
    ]);
    resetReveal("direct");
  } catch (error) {
    showError("direct", error);
  }
}

function renderIterativeGenerated() {
  const size = Number($("#iterative-size").value);
  const { A, b } = generateLinearSystem(seed("iterative"), size, true);
  $("#iterative-matrix").value = augmentedToText(A, b);
  $("#iterative-initial").value = Array(size).fill(0).join(", ");
}

function runIterative() {
  try {
    const size = Number($("#iterative-size").value);
    const method = $("#iterative-method").value;
    const { A, b } = parseAugmentedMatrix($("#iterative-matrix").value, size);
    const initial = parseVector($("#iterative-initial").value, size);
    const result = solveIterative(A, b, method, {
      initial,
      tolerance: Number($("#iterative-tolerance").value),
      maxIterations: Number($("#iterative-max").value),
      criterion: $("#iterative-criterion").value
    });
    $("#iterative-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(displayMethodName(method))}</span>
        <span class="pill">${size} x ${size}</span>
        <span class="pill">Initial ${escapeHtml(vectorText(initial, 4))}</span>
      </div>
      ${renderWarnings(result.warnings)}
    `;
    const headers = ["iteration", ...Array.from({ length: size }, (_, i) => trustedHtml(variableMath(i))), "max abs error", "max rel error"];
    const rows = result.iterations.map((iteration) => [
      iteration.iteration,
      ...iteration.values.map((value) => fmt(value, 8)),
      iteration.absErrors.every((value) => value === null) ? "" : fmt(maxFinite(iteration.absErrors), 8),
      iteration.relErrors.every((value) => value === null) ? "" : fmt(maxFinite(iteration.relErrors), 8)
    ]);
    $("#iterative-solution").innerHTML = solutionLayout([
      solutionSummary(`${result.converged ? "Converged" : "Final iterate"} ${vectorText(result.solution || [], 8)}`, [
        { label: "Iterations shown", value: String(result.iterations.length) },
        { label: "Tolerance", value: $("#iterative-tolerance").value }
      ]),
      solutionSection("Iteration equations", iterativeEquationsHtml(A, b)),
      solutionSection("Iteration history", numberTable(headers, rows))
    ]);
    resetReveal("iterative");
  } catch (error) {
    showError("iterative", error);
  }
}

function maxFinite(values) {
  return Math.max(...values.filter((value) => Number.isFinite(value)));
}

function updateOdePresetOptions() {
  const order = Number($("#ode-order").value);
  const select = $("#ode-preset");
  const current = select.value;
  select.innerHTML = Object.entries(ODE_PRESETS)
    .filter(([, preset]) => preset.order === order)
    .map(([key, preset]) => `<option value="${key}">${escapeHtml(preset.label)}</option>`)
    .join("");
  if (Array.from(select.options).some((option) => option.value === current)) select.value = current;
  renderOdeParams();
  $("#ode-v0").closest("label").style.display = order === 2 ? "grid" : "none";
}

function renderOdeParams(randomize = false) {
  const preset = ODE_PRESETS[$("#ode-preset").value];
  const params = randomize ? randomParams($("#ode-preset").value, seed("ode")) : preset.defaults;
  $("#ode-params").value = paramsToText(params);
}

function randomParams(presetKey, seedValue) {
  const rng = createRng(seedValue);
  if (presetKey === "cooling") return { k: round(rng.float(0.15, 0.75), 3), Ta: rng.int(18, 28) };
  if (presetKey === "linear") return { a: round(rng.float(-0.8, -0.15), 3), b: rng.int(1, 5) };
  if (presetKey === "spring") return { m: rng.int(1, 4), c: round(rng.float(0.2, 1.2), 3), k: rng.int(2, 7), P: rng.int(0, 3) };
  if (presetKey === "projectile") return { g: 9.8, a: round(rng.float(0.01, 0.09), 3), b: round(rng.float(0.001, 0.006), 4) };
  if (presetKey === "pendulum") return { g: 9.8, L: round(rng.float(0.8, 2.5), 3), c: round(rng.float(0.02, 0.2), 3) };
  return ODE_PRESETS[presetKey].defaults;
}

function renderOdeGenerated() {
  const order = Number($("#ode-order").value);
  const rng = createRng(seed("ode"));
  const keys = Object.entries(ODE_PRESETS).filter(([, preset]) => preset.order === order).map(([key]) => key);
  $("#ode-preset").value = rng.choice(keys);
  renderOdeParams(true);
  if (order === 1) {
    $("#ode-y0").value = rng.int(5, 40);
  } else {
    if ($("#ode-preset").value === "pendulum") {
      $("#ode-y0").value = round(rng.float(0.2, 1), 3);
      $("#ode-v0").value = round(rng.float(-0.25, 0.25), 3);
    } else {
      $("#ode-y0").value = rng.int(0, 10);
      $("#ode-v0").value = rng.int(3, 30);
    }
  }
}

function runOde() {
  try {
    const presetKey = $("#ode-preset").value;
    const result = solveOde({
      presetKey,
      params: parseParams($("#ode-params").value),
      method: $("#ode-method").value,
      t0: Number($("#ode-t0").value),
      y0: Number($("#ode-y0").value),
      v0: Number($("#ode-v0").value),
      h: Number($("#ode-h").value),
      steps: Number($("#ode-steps").value)
    });
    $("#ode-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(displayMethodName($("#ode-method").value))}</span>
        <span class="pill">${escapeHtml(odePresetTitle(result.preset.label))}</span>
        <span class="pill">Step size = ${escapeHtml($("#ode-h").value)}</span>
      </div>
      ${equationBlock("Equation", odePresetEquationMath(presetKey))}
      ${renderWarnings(result.warnings)}
    `;
    const method = $("#ode-method").value;
    const maxK = method === "rk4" ? 4 : method === "rk2" ? 2 : 1;
    const componentCount = result.stateNames.length;
    const kEquations = odeKEquations(method, componentCount);
    const updateEquations = odeUpdateEquations(method, componentCount);
    const stateHeaders = Array.from({ length: componentCount }, (_, componentIndex) => trustedHtml(odeStateMath(componentIndex, componentCount, "i")));
    const kHeaders = result.stateNames.length === 1
      ? Array.from({ length: maxK }, (_, i) => trustedHtml(mathInline(odeKMarkup(i, 0, componentCount), `K ${i + 1}`)))
      : Array.from({ length: maxK }, (_, kIndex) => result.stateNames.map((name, componentIndex) => trustedHtml(mathInline(odeKMarkup(kIndex, componentIndex, componentCount), `K ${kIndex + 1} ${componentIndex + 1}`)))).flat();
    const headers = ["step i", trustedHtml(mathInline(`<msub><mi>t</mi><mi>i</mi></msub>`, "t i")), ...stateHeaders, ...kHeaders];
    const rows = result.rows.map((row) => [
      row.step,
      fmt(row.t, 6),
      ...row.values.map((value) => fmt(value, 8)),
      ...(result.stateNames.length === 1
        ? Array.from({ length: maxK }, (_, i) => row.kValues[i] ? fmt(row.kValues[i][0], 6) : "")
        : Array.from({ length: maxK }, (_, kIndex) => result.stateNames.map((name, componentIndex) => row.kValues[kIndex] ? fmt(row.kValues[kIndex][componentIndex], 6) : "")).flat())
    ]);
    $("#ode-solution").innerHTML = solutionLayout([
      solutionSummary(`Final state ${vectorText(result.rows.at(-1).values, 8)}`, [
        { label: "Final step", value: String(result.rows.at(-1).step) },
        { label: "Final t", value: fmt(result.rows.at(-1).t, 6) }
      ]),
      solutionSection("K equations", equationStackHtml(kEquations)),
      solutionSection("Update equations", equationStackHtml(updateEquations)),
      solutionSection("Step history", numberTable(headers, rows))
    ]);
    resetReveal("ode");
  } catch (error) {
    showError("ode", error);
  }
}

function renderIntegrationGenerated() {
  const method = $("#integration-method").value;
  let n = Number($("#integration-n").value);
  if (method === "simpson13" && n % 2 !== 0) n += 1;
  if (method === "simpson38" && n % 3 !== 0) n += 3 - (n % 3);
  $("#integration-n").value = n;
  const problem = generateIntegrationProblem(
    seed("integration"),
    $("#integration-preset").value,
    Number($("#integration-a").value),
    Number($("#integration-b").value),
    n
  );
  $("#integration-data").value = dataToText(problem.data);
}

function runIntegration() {
  try {
    const source = $("#integration-source").value;
    const method = $("#integration-method").value;
    let fn = null;
    let data;
    if (source === "generated") {
      const problem = generateIntegrationProblem(
        seed("integration"),
        $("#integration-preset").value,
        Number($("#integration-a").value),
        Number($("#integration-b").value),
        Number($("#integration-n").value)
      );
      fn = problem.fn;
      data = problem.data;
      $("#integration-data").value = dataToText(data);
    } else {
      data = parseDataTable($("#integration-data").value);
    }
    const sortedData = data.slice().sort((a, b) => a.x - b.x);
    const lowerLimit = sortedData[0].x;
    const upperLimit = sortedData.at(-1).x;
    const result = integrateData(data, method);
    const exact = fn?.integral ? fn.integral(lowerLimit, upperLimit) : null;
    $("#integration-setup").innerHTML = integrationSetupHtml(fn, data, lowerLimit, upperLimit);
    $("#integration-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(displayMethodName(method))}</span>
      </div>
      ${renderWarnings(result.warnings)}
    `;
    $("#integration-solution").innerHTML = solutionLayout([
      solutionSection("Discrete rule", equationBlock("Rule", integrationRuleMath(method))),
      result.result !== null ? solutionSummary(`Integral estimate = ${fmt(result.result, 8)}`, [
        ...(exact !== null ? [
          { label: "Exact", value: fmt(exact, 8) },
          { label: "Absolute error", value: fmt(Math.abs(result.result - exact), 8) }
        ] : [])
      ]) : "",
      solutionSection("Sub-interval sum", integrationResultsTable(result, method))
    ]);
    resetReveal("integration");
  } catch (error) {
    showError("integration", error);
  }
}

function renderLeastGenerated() {
  const order = Number($("#least-order").value);
  const countInput = $("#least-count");
  countInput.min = String(order + 1);
  if (Number(countInput.value) < order + 1) countInput.value = order + 1;
  const count = Number(countInput.value);
  const generated = generateLeastSquaresData(seed("least"), order, count);
  $("#least-data").value = dataToText(generated.data);
}

function runLeast() {
  try {
    const order = Number($("#least-order").value);
    const data = parseDataTable($("#least-data").value);
    const result = leastSquaresPolynomial(data, order);
    $("#least-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(polynomialOrderLabel(order))}</span>
        <span class="pill">${data.length} data points</span>
      </div>
      ${renderWarnings(result.warnings)}
    `;
    if (!result.coefficients) {
      $("#least-solution").innerHTML = renderWarnings(result.warnings);
      resetReveal("least");
      return;
    }
    const leastResidualsTable = numberTable(["x", "y", "fitted y", "residual", "residual²"], result.rows.map((row) => [
        fmt(row.x, 6),
        fmt(row.y, 8),
        fmt(row.fitted, 8),
        fmt(row.residual, 8),
        fmt(row.residualSquared, 8)
      ]));
    $("#least-solution").innerHTML = solutionLayout([
      solutionSummary(trustedHtml(polynomialMath(result.coefficients)), [
        { label: "SSE", value: fmt(result.sse, 8) },
        { label: "R²", value: fmt(result.r2, 8) }
      ]),
      solutionSection("Normal equations", matrixBlock(result.normalA.map((row, i) => [...row, result.normalB[i]]))),
      solutionSection("Residual table", leastResidualsTable)
    ]);
    resetReveal("least");
  } catch (error) {
    showError("least", error);
  }
}

function renderRootsGenerated() {
  const generated = generateRootProblem(seed("roots"), $("#roots-preset").value);
  $("#roots-x0").value = generated.defaults.x0;
  $("#roots-x1").value = generated.defaults.x1;
  $("#roots-x2").value = generated.defaults.x2;
  $("#roots-xmax").value = generated.defaults.xMax;
  $("#roots-dx").value = generated.defaults.dx;
  $("#roots-reduction").value = generated.defaults.reductionFactor;
  $("#roots-tolerance").value = generated.defaults.tolerance;
  $("#roots-max").value = generated.defaults.maxIterations;
  $("#roots-coefficients").value = generated.coefficients ? coefficientsToText(generated.coefficients) : "";
}

function currentRootProblem() {
  if ($("#roots-source").value === "custom") {
    const coefficients = parseNumberList($("#roots-coefficients").value, { min: 2 });
    return {
      presetKey: "custom",
      ...makePolynomialRootFunction(coefficients)
    };
  }
  return generateRootProblem(seed("roots"), $("#roots-preset").value);
}

function rootIterationTable(method, result) {
  if (!result.rows?.length) return "<p>No iteration rows were produced.</p>";
  const value = (input) => input === undefined || input === null ? "" : fmt(input, 10);
  const x1 = trustedHtml(variableMath(0));
  const x2 = trustedHtml(variableMath(1));
  const x3 = trustedHtml(variableMath(2));
  const xi = trustedHtml(variableToken("i", "x i"));
  const xLeft = trustedHtml(variableToken("left", "x left"));
  const xRight = trustedHtml(variableToken("right", "x right"));
  const xMid = trustedHtml(variableToken("m", "x m"));
  const fx1 = trustedHtml(fOfVariableToken("1", "x 1"));
  const fx2 = trustedHtml(fOfVariableToken("2", "x 2"));
  const fx3 = trustedHtml(fOfVariableToken("3", "x 3"));
  const fxi = trustedHtml(fOfVariableToken("i", "x i"));
  const fxLeft = trustedHtml(fOfVariableToken("left", "x left"));
  const fxRight = trustedHtml(fOfVariableToken("right", "x right"));
  const fxMid = trustedHtml(fOfVariableToken("m", "x m"));
  const fPrimeXi = trustedHtml(fDerivativeOfVariableToken(1, "i", "x i"));
  const fDoublePrimeXi = trustedHtml(fDerivativeOfVariableToken(2, "i", "x i"));
  const tables = {
    search: {
      headers: ["iteration", xLeft, xRight, fxLeft, fxRight, "estimate", "f(estimate)", "absolute error", "relative error", "status"],
      row: (item) => [
        item.iteration,
        value(item.xLower),
        value(item.xUpper),
        value(item.fLower),
        value(item.fUpper),
        value(item.xNext),
        value(item.fNext),
        value(item.absError),
        value(item.relError),
        item.note || ""
      ]
    },
    bisection: {
      headers: ["iteration", x1, x2, xMid, fx1, fx2, fxMid, "absolute error", "relative error"],
      row: (item) => [
        item.iteration,
        value(item.xLower),
        value(item.xUpper),
        value(item.xCurrent),
        value(item.fLower),
        value(item.fUpper),
        value(item.fCurrent),
        value(item.absError),
        value(item.relError)
      ]
    },
    "regula-falsi": {
      headers: ["iteration", x1, x2, x3, fx1, fx2, fx3, "absolute error", "relative error"],
      row: (item) => [
        item.iteration,
        value(item.xLower),
        value(item.xUpper),
        value(item.xCurrent),
        value(item.fLower),
        value(item.fUpper),
        value(item.fCurrent),
        value(item.absError),
        value(item.relError)
      ]
    },
    newton: {
      headers: ["iteration", xi, fxi, fPrimeXi, "absolute error", "relative error"],
      row: (item) => [
        item.iteration,
        value(item.xCurrent),
        value(item.fCurrent),
        value(item.derivative),
        value(item.absError),
        value(item.relError)
      ]
    },
    "modified-newton": {
      headers: ["iteration", xi, fxi, fPrimeXi, fDoublePrimeXi, "absolute error", "relative error"],
      row: (item) => [
        item.iteration,
        value(item.xCurrent),
        value(item.fCurrent),
        value(item.derivative),
        value(item.secondDerivative),
        value(item.absError),
        value(item.relError)
      ]
    }
  };
  const table = tables[method] || tables.bisection;
  return numberTable(table.headers, result.rows.map(table.row));
}

function runRoots() {
  try {
    const method = $("#roots-method").value;
    const problem = currentRootProblem();
    const result = solveRoot({
      method,
      f: problem.f,
      df: problem.df,
      ddf: problem.ddf,
      x0: Number($("#roots-x0").value),
      x1: Number($("#roots-x1").value),
      x2: Number($("#roots-x2").value),
      xMax: Number($("#roots-xmax").value),
      dx: Number($("#roots-dx").value),
      reductionFactor: Number($("#roots-reduction").value),
      tolerance: Number($("#roots-tolerance").value),
      maxIterations: Number($("#roots-max").value)
    });
    $("#roots-problem").innerHTML = `
      <div class="status-line">
        <span class="pill">${escapeHtml(displayMethodName(method))}</span>
        <span class="pill">${escapeHtml($("#roots-source").value === "custom" ? "custom polynomial" : ROOT_PRESETS[$("#roots-preset").value]?.label || "generated preset")}</span>
      </div>
      ${equationBlock("Function", rootEquationMath(problem))}
      ${equationBlock("Method", rootMethodMath(method))}
      ${renderWarnings(result.warnings)}
    `;
    $("#roots-solution").innerHTML = solutionLayout([
      solutionSummary(`${result.converged ? "Converged root" : "Final estimate"} = ${result.root === null || result.root === undefined ? "not available" : fmt(result.root, 10)}`, [
        { label: "f(root)", value: result.fRoot === null || result.fRoot === undefined ? "not available" : fmt(result.fRoot, 10) },
        { label: "Stopping reason", value: result.stoppingReason || "not available" }
      ]),
      solutionSection("Iteration history", rootIterationTable(method, result))
    ]);
    resetReveal("roots");
  } catch (error) {
    showError("roots", error);
  }
}

function showError(tool, error) {
  $(`#${tool}-problem`).innerHTML = renderWarnings([error.message]);
  $(`#${tool}-solution`).innerHTML = "";
  resetReveal(tool);
}

function setNavOpen(isOpen) {
  document.body.classList.toggle("nav-open", isOpen);
  $("#mobile-nav-toggle")?.setAttribute("aria-expanded", String(isOpen));
}

function showTool(tool, { scroll = false } = {}) {
  if (!document.getElementById(tool)) return;
  $$(".tool-panel").forEach((panel) => panel.classList.toggle("active", panel.id === tool));
  $$(".tab-button").forEach((button) => {
    const active = button.dataset.tool === tool;
    button.classList.toggle("active", active);
    if (active) {
      button.setAttribute("aria-current", "page");
    } else {
      button.removeAttribute("aria-current");
    }
  });
  setNavOpen(false);
  if (scroll) {
    $(".app-shell")?.scrollIntoView({ block: "start" });
  }
}

function wireNavigation() {
  $("#mobile-nav-toggle")?.addEventListener("click", () => {
    setNavOpen(!document.body.classList.contains("nav-open"));
  });

  $$("[data-tool]").forEach((button) => {
    button.addEventListener("click", () => {
      showTool(button.dataset.tool, { scroll: !button.classList.contains("tab-button") });
    });
  });

  document.addEventListener("keydown", (event) => {
    if (event.key === "Escape") setNavOpen(false);
  });
}

function readStoredFlag(key) {
  try {
    return window.localStorage.getItem(key);
  } catch {
    return null;
  }
}

function storeFlag(key, value) {
  try {
    window.localStorage.setItem(key, value);
  } catch {
    // Storage can be unavailable in strict privacy modes; the notice still dismisses for this page view.
  }
}

function wireCookieNotice() {
  const notice = $("#cookie-notice");
  const dismiss = $("#cookie-dismiss");
  if (!notice || !dismiss) return;
  notice.hidden = readStoredFlag(COOKIE_NOTICE_KEY) === "true";
  dismiss.addEventListener("click", () => {
    storeFlag(COOKIE_NOTICE_KEY, "true");
    notice.hidden = true;
  });
}

function wireResponsibilityModal() {
  const modal = $("#responsibility-modal");
  const agree = $("#responsibility-agree");
  if (!modal || !agree) return;

  document.body.classList.add("modal-open");
  modal.hidden = false;
  window.setTimeout(() => agree.focus({ preventScroll: true }), 0);

  agree.addEventListener("click", () => {
    modal.hidden = true;
    document.body.classList.remove("modal-open");
  });

  modal.addEventListener("keydown", (event) => {
    if (modal.hidden) return;
    if (event.key === "Escape") {
      event.preventDefault();
      return;
    }
    if (event.key !== "Tab") return;

    const focusable = Array.from(modal.querySelectorAll("button, [href], input, select, textarea, [tabindex]:not([tabindex='-1'])"))
      .filter((element) => !element.disabled && element.offsetParent !== null);
    if (!focusable.length) return;

    const first = focusable[0];
    const last = focusable.at(-1);
    if (event.shiftKey && document.activeElement === first) {
      event.preventDefault();
      last.focus();
    } else if (!event.shiftKey && document.activeElement === last) {
      event.preventDefault();
      first.focus();
    }
  });
}

function wireReveal(tool) {
  $(`#${tool}-reveal`).addEventListener("click", () => {
    const solution = $(`#${tool}-solution`);
    setReveal(tool, !solution.hidden);
  });
}

function initialize() {
  wireNavigation();
  wireCookieNotice();
  wireResponsibilityModal();
  PRACTICE_TOOLS.forEach(wireReveal);

  $("#finite-generate").addEventListener("click", () => { bump("finite"); renderFiniteGenerated(); runFinite(); });
  $("#finite-run").addEventListener("click", runFinite);
  $("#finite-source").addEventListener("change", () => { if ($("#finite-source").value === "generated") renderFiniteGenerated(); });

  $("#direct-generate").addEventListener("click", () => { bump("direct"); renderDirectGenerated(); runDirect(); });
  $("#direct-run").addEventListener("click", runDirect);
  $("#direct-size").addEventListener("change", () => { renderDirectGenerated(); runDirect(); });

  $("#iterative-generate").addEventListener("click", () => { bump("iterative"); renderIterativeGenerated(); runIterative(); });
  $("#iterative-run").addEventListener("click", runIterative);
  $("#iterative-size").addEventListener("change", () => { renderIterativeGenerated(); runIterative(); });

  $("#ode-order").addEventListener("change", () => { updateOdePresetOptions(); renderOdeGenerated(); runOde(); });
  $("#ode-preset").addEventListener("change", () => { renderOdeParams(); runOde(); });
  $("#ode-generate").addEventListener("click", () => { bump("ode"); renderOdeGenerated(); runOde(); });
  $("#ode-run").addEventListener("click", runOde);

  $("#integration-generate").addEventListener("click", () => { bump("integration"); renderIntegrationGenerated(); runIntegration(); });
  $("#integration-run").addEventListener("click", runIntegration);
  $("#integration-method").addEventListener("change", () => { if ($("#integration-source").value === "generated") renderIntegrationGenerated(); runIntegration(); });
  $("#integration-source").addEventListener("change", () => { if ($("#integration-source").value === "generated") renderIntegrationGenerated(); });

  $("#least-generate").addEventListener("click", () => { bump("least"); renderLeastGenerated(); runLeast(); });
  $("#least-run").addEventListener("click", runLeast);
  $("#least-order").addEventListener("change", () => { renderLeastGenerated(); runLeast(); });

  $("#roots-generate").addEventListener("click", () => { bump("roots"); renderRootsGenerated(); runRoots(); });
  $("#roots-run").addEventListener("click", runRoots);
  $("#roots-method").addEventListener("change", runRoots);
  $("#roots-source").addEventListener("change", () => { if ($("#roots-source").value === "generated") renderRootsGenerated(); runRoots(); });
  $("#roots-preset").addEventListener("change", () => { if ($("#roots-source").value === "generated") renderRootsGenerated(); runRoots(); });

  renderFiniteGenerated();
  renderDirectGenerated();
  renderIterativeGenerated();
  updateOdePresetOptions();
  renderOdeGenerated();
  renderIntegrationGenerated();
  renderLeastGenerated();
  renderRootsGenerated();

  runFinite();
  runDirect();
  runIterative();
  runOde();
  runIntegration();
  runLeast();
  runRoots();

  const initialTool = location.hash ? location.hash.slice(1) : "overview";
  showTool(document.getElementById(initialTool) ? initialTool : "overview");
}

initialize();
