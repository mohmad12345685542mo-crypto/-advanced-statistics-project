
/* Advanced Statistics & Probability - Complete main.js */

// =========================
// 1) Probability distributions
// =========================

function logGamma(z) {
  const c = [
    76.18009172947146,
    -86.50532032941677,
    24.014098240245205,
    -1.231739572450155,
    0.001208650973866179,
    -0.000005395239384953
  ];

  let x = z, y = z, tmp = x + 5.5;
  tmp -= (x + 0.5) * Math.log(tmp);

  let ser = 1.000000000190015;

  for (let j = 0; j < 6; j++) {
    ser += c[j] / ++y;
  }

  return -tmp + Math.log(2.5066282746310005 * ser / x);
}

function normalPDF(z) {
  return Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
}

function normalCDF(z) {
  const x = Math.abs(z);
  const t = 1 / (1 + 0.2316419 * x);
  const d = 0.3989423 * Math.exp(-x * x / 2);

  const q = d * t * (
    0.3193815 +
    t * (
      -0.3565638 +
      t * (
        1.781478 +
        t * (
          -1.821256 +
          t * 1.330274
        )
      )
    )
  );

  return z >= 0 ? 1 - q : q;
}

function normalInv(p) {
  if (p <= 0) return -Infinity;
  if (p >= 1) return Infinity;

  const a = [
    -39.69683028665376,
    220.9460984245205,
    -275.9285104469687,
    138.357751867269,
    -30.66479806614716,
    2.506628277459239
  ];

  const b = [
    -54.47609879822406,
    161.5858368580409,
    -155.6989798598866,
    66.80131188771972,
    -13.28068155288572
  ];

  const c = [
    -0.007784894002430293,
    -0.3223964580411365,
    -2.400758277161838,
    -2.549732539343734,
    4.374664141464968,
    2.938163982698783
  ];

  const d = [
    0.007784695709041462,
    0.3224671290700398,
    2.445134137142996,
    3.754408661907416
  ];

  const pl = 0.02425;
  const ph = 1 - pl;

  let q, r;

  if (p < pl) {
    q = Math.sqrt(-2 * Math.log(p));

    return (
      (((((c[0] * q + c[1]) * q + c[2]) * q +
        c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q +
        d[3]) * q + 1)
    );
  }

  if (p <= ph) {
    q = p - 0.5;
    r = q * q;

    return (
      (((((a[0] * r + a[1]) * r + a[2]) * r +
        a[3]) * r + a[4]) * r + a[5]) * q /
      (((((b[0] * r + b[1]) * r + b[2]) * r +
        b[3]) * r + b[4]) * r + 1)
    );
  }

  q = Math.sqrt(-2 * Math.log(1 - p));

  return -(
    (((((c[0] * q + c[1]) * q + c[2]) * q +
      c[3]) * q + c[4]) * q + c[5]) /
    ((((d[0] * q + d[1]) * q + d[2]) * q +
      d[3]) * q + 1)
  );
}

function betacf(a, b, x) {
  const qab = a + b;
  const qap = a + 1;
  const qam = a - 1;

  let c = 1;
  let d = 1 - qab * x / qap;

  if (Math.abs(d) < 1e-30) d = 1e-30;

  d = 1 / d;
  let h = d;

  for (let m = 1; m <= 200; m++) {
    const m2 = 2 * m;

    let aa = m * (b - m) * x /
      ((qam + m2) * (a + m2));

    d = 1 + aa * d;
    if (Math.abs(d) < 1e-30) d = 1e-30;

    c = 1 + aa / c;
    if (Math.abs(c) < 1e-30) c = 1e-30;

    d = 1 / d;
    h *= d * c;

    aa = -(a + m) * (qab + m) * x /
      ((a + m2) * (qap + m2));

    d = 1 + aa * d;
    if (Math.abs(d) < 1e-30) d = 1e-30;

    c = 1 + aa / c;
    if (Math.abs(c) < 1e-30) c = 1e-30;

    d = 1 / d;

    const delta = d * c;
    h *= delta;

    if (Math.abs(delta - 1) < 3e-8) break;
  }

  return h;
}

function betai(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;

  const bt = Math.exp(
    logGamma(a + b) -
    logGamma(a) -
    logGamma(b) +
    a * Math.log(x) +
    b * Math.log(1 - x)
  );

  return x < (a + 1) / (a + b + 2)
    ? bt * betacf(a, b, x) / a
    : 1 - bt * betacf(b, a, 1 - x) / b;
}

function tPDF(t, df) {
  return Math.exp(
    logGamma((df + 1) / 2) -
    logGamma(df / 2)
  ) / (
    Math.sqrt(df * Math.PI) *
    Math.pow(1 + t * t / df, (df + 1) / 2)
  );
}

function tCDF(t, df) {
  const q = 0.5 * betai(
    df / 2,
    0.5,
    df / (df + t * t)
  );

  return t >= 0 ? 1 - q : q;
}

function tInv(p, df) {
  if (p <= 0) return -Infinity;
  if (p >= 1) return Infinity;
  if (p === 0.5) return 0;

  let lo = -1000;
  let hi = 1000;

  for (let i = 0; i < 90; i++) {
    const mid = (lo + hi) / 2;

    if (tCDF(mid, df) < p) {
      lo = mid;
    } else {
      hi = mid;
    }
  }

  return (lo + hi) / 2;
}

function gammap(a, x) {
  if (x <= 0) return 0;

  if (x < a + 1) {
    let ap = a;
    let sum = 1 / a;
    let del = sum;

    for (let n = 1; n <= 300; n++) {
      ap++;
      del *= x / ap;
      sum += del;

      if (Math.abs(del) < Math.abs(sum) * 1e-12) {
        break;
      }
    }

    return sum * Math.exp(
      -x + a * Math.log(x) - logGamma(a)
    );
  }

  let b = x + 1 - a;
  let c = 1e30;
  let d = 1 / b;
  let h = d;

  for (let i = 1; i <= 300; i++) {
    const an = -i * (i - a);

    b += 2;
    d = an * d + b;

    if (Math.abs(d) < 1e-30) d = 1e-30;

    c = b + an / c;

    if (Math.abs(c) < 1e-30) c = 1e-30;

    d = 1 / d;

    const delta = d * c;
    h *= delta;

    if (Math.abs(delta - 1) < 1e-12) break;
  }

  return 1 - Math.exp(
    -x + a * Math.log(x) - logGamma(a)
  ) * h;
}

function chi2PDF(x, df) {
  if (x <= 0) return 0;

  const k = df / 2;

  return Math.exp(
    (k - 1) * Math.log(x) -
    x / 2 -
    k * Math.log(2) -
    logGamma(k)
  );
}

function chi2CDF(x, df) {
  return x <= 0 ? 0 : gammap(df / 2, x / 2);
}

function chi2Inv(p, df) {
  if (p <= 0) return 0;
  if (p >= 1) return Infinity;

  let lo = 0;
  let hi = Math.max(100, df * 5);

  while (chi2CDF(hi, df) < p) {
    hi *= 2;
  }

  for (let i = 0; i < 90; i++) {
    const mid = (lo + hi) / 2;

    if (chi2CDF(mid, df) < p) {
      lo = mid;
    } else {
      hi = mid;
    }
  }

  return (lo + hi) / 2;
}


// =========================
// 2) Shared helpers and tabs
// =========================

let currentCIType = 'mean';
let currentHTType = 'mean';
let currentSDType = 'mean';

const $ = id => document.getElementById(id);

const num = id => {
  const v = Number($(id).value);

  return Number.isFinite(v) &&
    $(id).value.trim() !== ''
    ? v
    : NaN;
};

const int = id => {
  const v = num(id);
  return Number.isInteger(v) ? v : NaN;
};

const fmt = (v, d = 3) => Number(v).toFixed(d);

function showError(outputId, message) {
  const el = $(outputId);

  if (el) el.textContent = message;
}

function clearCanvas(id) {
  const c = $(id);

  if (c) {
    const ctx = c.getContext('2d');
    ctx.clearRect(0, 0, c.width, c.height);
  }
}

function validProbability(id, label) {
  const v = num(id);

  if (!Number.isFinite(v) || v <= 0 || v >= 1) {
    throw new Error(
      `${label} must be greater than 0 and less than 1.`
    );
  }

  return v;
}

function positive(id, label, min = 0, allowZero = false) {
  const v = num(id);

  if (
    !Number.isFinite(v) ||
    (allowZero ? v < min : v <= min)
  ) {
    throw new Error(
      `${label} must be ${allowZero ? 'at least' : 'greater than'} ${min}.`
    );
  }

  return v;
}

function sampleSize(id, label, min = 2) {
  const v = int(id);

  if (!Number.isInteger(v) || v < min) {
    throw new Error(
      `${label} must be an integer of at least ${min}.`
    );
  }

  return v;
}

function switchPart(part) {
  [1, 2, 3].forEach(p => {
    $(`sectionPart${p}`).classList.toggle(
      'hidden',
      p !== part
    );

    $(`btnPart${p}`).classList.toggle(
      'active',
      p === part
    );
  });

  if (part === 1) calculateCI();
  if (part === 2) calculateHT();
  if (part === 3) calculateSD();
}

function switchCIType(type) {
  currentCIType = type;

  const key = {
    mean: 'Mean',
    variance: 'Var',
    proportion: 'Prop'
  }[type];

  ['Mean', 'Var', 'Prop'].forEach(k => {
    $(`ciTab${k}`).classList.toggle(
      'active-blue',
      k === key
    );

    $(`ciInputs${k}`).classList.toggle(
      'hidden',
      k !== key
    );
  });

  $('ciRawDataBox').style.display =
    type === 'proportion' ? 'none' : 'block';

  calculateCI();
}

function switchHTType(type) {
  currentHTType = type;

  const key = {
    mean: 'Mean',
    variance: 'Var',
    proportion: 'Prop'
  }[type];

  ['Mean', 'Var', 'Prop'].forEach(k => {
    $(`htTab${k}`).classList.toggle(
      'active-green',
      k === key
    );

    $(`htInputs${k}`).classList.toggle(
      'hidden',
      k !== key
    );
  });

  $('htRawDataBox').style.display =
    type === 'proportion' ? 'none' : 'block';

  calculateHT();
}

function switchSDType(type) {
  currentSDType = type;

  const key = {
    mean: 'Mean',
    variance: 'Var',
    proportion: 'Prop'
  }[type];

  ['Mean', 'Var', 'Prop'].forEach(k => {
    $(`sdTab${k}`).classList.toggle(
      'active-purple',
      k === key
    );

    $(`sdInputs${k}`).classList.toggle(
      'hidden',
      k !== key
    );
  });

  if (type === 'mean') {
    $('sdCond').value = 'greater';
    $('sdValA').value = '2.2';
  }

  if (type === 'variance') {
    $('sdCond').value = 'between';
    $('sdValA').value = '1.5';
    $('sdValB').value = '6';
  }

  if (type === 'proportion') {
    $('sdCond').value = 'greater';
    $('sdValA').value = '0.55';
  }

  toggleSDBounds();
  calculateSD();
}

function toggleSDBounds() {
  const between = $('sdCond').value === 'between';

  $('sdBoxB').classList.toggle('hidden', !between);

  $('sdLabelA').textContent = between
    ? 'Lower Value (a)'
    : 'Value (a)';
}


// =========================
// 3) Raw data and examples
// =========================

function parseRawData(section) {
  const input = $(
    section === 'ci' ? 'ciRawInput' : 'htRawInput'
  );

  const raw = input.value.trim();

  if (!raw) {
    alert('Enter sample values separated by commas or spaces.');
    input.focus();
    return;
  }

  const tokens = raw.split(/[\s,;]+/).filter(Boolean);
  const values = tokens.map(Number);

  if (
    values.length < 2 ||
    values.some(v => !Number.isFinite(v))
  ) {
    alert('Enter at least two valid numeric observations.');
    input.focus();
    return;
  }

  const n = values.length;

  const mean = values.reduce((a, b) => a + b, 0) / n;

  const variance = values.reduce(
    (a, v) => a + (v - mean) ** 2,
    0
  ) / (n - 1);

  const sd = Math.sqrt(variance);

  if (section === 'ci') {
    if (currentCIType === 'mean') {
      $('ciMeanXbar').value = mean.toFixed(4);
      $('ciMeanStd').value = sd.toFixed(4);
      $('ciMeanN').value = n;
      $('ciSigmaKnown').value = 'unknown';
    }

    if (currentCIType === 'variance') {
      $('ciVarS2').value = variance.toFixed(4);
      $('ciVarN').value = n;
    }

    calculateCI();
  } else {
    if (currentHTType === 'mean') {
      $('htMeanXbar').value = mean.toFixed(4);
      $('htMeanStd').value = sd.toFixed(4);
      $('htMeanN').value = n;
      $('htSigmaKnown').value = 'unknown';
    }

    if (currentHTType === 'variance') {
      $('htVarS2').value = variance.toFixed(4);
      $('htVarN').value = n;
    }

    calculateHT();
  }
}

function loadPosterPresetsCI() {
  $('ciConfLevel').value = '0.95';

  if (currentCIType === 'mean') {
    $('ciSigmaKnown').value = 'known';
    $('ciMeanXbar').value = '13.0';
    $('ciMeanStd').value = '3.0';
    $('ciMeanN').value = '24';
  } else if (currentCIType === 'variance') {
    $('ciVarS2').value = '10.65';
    $('ciVarN').value = '25';
  } else {
    $('ciPropX').value = '20';
    $('ciPropN').value = '40';
  }

  calculateCI();
}

function loadExampleHT() {
  $('htAlpha').value = '0.05';
  $('htTail').value = 'two';

  if (currentHTType === 'mean') {
    $('htSigmaKnown').value = 'unknown';
    $('htMeanMu0').value = '50';
    $('htMeanXbar').value = '53.2';
    $('htMeanStd').value = '6.5';
    $('htMeanN').value = '25';
  } else if (currentHTType === 'variance') {
    $('htVarSigma0').value = '10';
    $('htVarS2').value = '16.5';
    $('htVarN').value = '20';
  } else {
    $('htPropP0').value = '0.50';
    $('htPropX').value = '62';
    $('htPropN').value = '100';
  }

  calculateHT();
}

function loadLectureExampleSD() {
  if (currentSDType === 'mean') {
    $('sdSigmaKnown').value = 'known';
    $('sdMeanMu').value = '3.2';
    $('sdMeanStd').value = '64';
    $('sdMeanN').value = '5';
    $('sdCond').value = 'greater';
    $('sdValA').value = '2.2';
  } else if (currentSDType === 'variance') {
    $('sdVarSigma2').value = '4';
    $('sdVarN').value = '8';
    $('sdCond').value = 'between';
    $('sdValA').value = '1.5';
    $('sdValB').value = '6';
  } else {
    $('sdPropP').value = '0.50';
    $('sdPropN').value = '100';
    $('sdCond').value = 'greater';
    $('sdValA').value = '0.55';
  }

  toggleSDBounds();
  calculateSD();
}


// =========================
// 4) Confidence intervals
// =========================

function calculateCI() {
  try {
    const conf = validProbability(
      'ciConfLevel',
      'Confidence level'
    );

    const alpha = 1 - conf;
    const pct = (conf * 100).toFixed(2);

    let lower, upper, estimate;
    let heading, badge, symbol, color, detail, dec;

    if (currentCIType === 'mean') {
      const known = $('ciSigmaKnown').value === 'known';
      const xbar = num('ciMeanXbar');
      const sd = positive('ciMeanStd', 'Standard deviation', 0);
      const n = sampleSize('ciMeanN', 'Sample size', 2);

      if (!Number.isFinite(xbar)) {
        throw new Error('Enter a valid sample mean.');
      }

      const critical = known
        ? normalInv(1 - alpha / 2)
        : tInv(1 - alpha / 2, n - 1);

      const me = critical * sd / Math.sqrt(n);

      lower = xbar - me;
      upper = xbar + me;
      estimate = xbar;

      heading = 'CI for Mean (μ)';
      symbol = 'μ';
      color = '#1d4ed8';
      dec = 2;

      badge = known
        ? `Z-Interval (z* = ${fmt(critical, 3)})`
        : `t-Interval (df=${n - 1}, t* = ${fmt(critical, 3)})`;

      detail =
        `Point Estimate (x̄): ${fmt(estimate, 2)} | ` +
        `Margin of Error: ±${fmt(me, 2)}`;

    } else if (currentCIType === 'variance') {
      const s2 = positive(
        'ciVarS2',
        'Sample variance',
        0
      );

      const n = sampleSize('ciVarN', 'Sample size', 2);
      const df = n - 1;

      const qLow = chi2Inv(alpha / 2, df);
      const qHigh = chi2Inv(1 - alpha / 2, df);

      lower = df * s2 / qHigh;
      upper = df * s2 / qLow;
      estimate = s2;

      heading = 'CI for Variance (σ²)';
      symbol = 'σ²';
      color = '#15803d';
      dec = 2;

      badge = `Chi-Square (df=${df})`;

      detail =
        `Sample Variance (s²): ${fmt(s2, 2)} | ` +
        `Degrees of Freedom: ${df}`;

    } else {
      const n = sampleSize('ciPropN', 'Sample size', 1);
      const x = int('ciPropX');

      if (!Number.isInteger(x) || x < 0 || x > n) {
        throw new Error(
          'Successes (x) must be an integer between 0 and the sample size.'
        );
      }

      const phat = x / n;
      const z = normalInv(1 - alpha / 2);
      const me = z * Math.sqrt(phat * (1 - phat) / n);

      lower = Math.max(0, phat - me);
      upper = Math.min(1, phat + me);
      estimate = phat;

      heading = 'CI for Proportion (p)';
      symbol = 'p';
      color = '#7e22ce';
      dec = 3;

      badge = `Z-Proportion (z* = ${fmt(z, 3)})`;

      detail =
        `Sample Proportion (p̂): ${fmt(phat, 3)} | ` +
        `Margin of Error: ±${fmt(me, 3)} (Wald interval)`;
    }

    $('ciResultHeading').textContent = heading;
    $('ciMethodBadge').textContent = badge;

    $('ciBoundsText').textContent =
      `Lower = ${fmt(lower, dec)}, Upper = ${fmt(upper, dec)}`;

    $('ciPointEstText').textContent = detail;

    $('ciConclusionText').textContent =
      `We are ${pct}% confident that the true population parameter ` +
      `(${symbol}) lies between ${fmt(lower, dec)} and ${fmt(upper, dec)}.`;

    drawCIPlot(
      lower,
      estimate,
      upper,
      symbol,
      color,
      dec
    );

  } catch (e) {
    showError('ciBoundsText', `Input error: ${e.message}`);
    showError(
      'ciPointEstText',
      'Please correct the inputs to calculate the interval.'
    );
    showError(
      'ciConclusionText',
      'The confidence interval has not been calculated.'
    );

    clearCanvas('ciCanvas');
  }
}

function drawCIPlot(lower, point, upper, symbol, color, dec) {
  const canvas = $('ciCanvas');

  if (!canvas) return;

  const ctx = canvas.getContext('2d');
  const w = canvas.width;
  const h = canvas.height;

  ctx.clearRect(0, 0, w, h);

  let span = Math.max(upper - lower, 0.001);
  let min = lower - span * 0.45;
  let max = upper + span * 0.45;

  if (symbol === 'σ²') {
    min = Math.max(0, min);
  }

  if (symbol === 'p') {
    min = Math.max(0, min);
    max = Math.min(1, max);
  }

  if (max <= min) {
    min -= 0.5;
    max += 0.5;
  }

  const pad = 55;
  const plot = w - 2 * pad;

  const toX = v =>
    pad + (v - min) / (max - min) * plot;

  const y = 82;
  const axis = 132;

  ctx.strokeStyle = '#64748b';
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(pad, axis);
  ctx.lineTo(w - pad, axis);
  ctx.stroke();

  ctx.fillStyle = '#334155';
  ctx.font = '12px sans-serif';
  ctx.textAlign = 'center';

  for (let i = 0; i <= 4; i++) {
    const v = min + i / 4 * (max - min);
    const x = toX(v);

    ctx.beginPath();
    ctx.moveTo(x, axis);
    ctx.lineTo(x, axis + 6);
    ctx.stroke();

    ctx.fillText(v.toFixed(dec), x, axis + 22);
  }

  const x1 = toX(lower);
  const x2 = toX(upper);
  const xp = toX(point);

  ctx.strokeStyle = color;
  ctx.lineWidth = 3.5;
  ctx.beginPath();

  ctx.moveTo(x1, y);
  ctx.lineTo(x2, y);

  ctx.moveTo(x1, y - 11);
  ctx.lineTo(x1, y + 11);

  ctx.moveTo(x2, y - 11);
  ctx.lineTo(x2, y + 11);

  ctx.stroke();

  ctx.fillStyle = '#dc2626';
  ctx.beginPath();
  ctx.arc(xp, y, 6, 0, Math.PI * 2);
  ctx.fill();

  ctx.font = 'bold 12px sans-serif';
  ctx.fillStyle = color;

  ctx.fillText(fmt(lower, dec), x1, y - 16);
  ctx.fillText(fmt(upper, dec), x2, y - 16);

  ctx.fillStyle = '#0f172a';
  ctx.font = 'bold 15px serif';
  ctx.fillText(symbol, w / 2, axis + 44);
}


// =========================
// 5) Hypothesis tests
// =========================

function calculateHT() {
  try {
    const alpha = validProbability(
      'htAlpha',
      'Significance level'
    );

    const tail = $('htTail').value;

    let stat, pVal, df = 1;
    let dist = 'z';
    let label = 'z';
    let hypothesis, badge;
    let critLow = null;
    let critHigh = null;

    if (currentHTType === 'mean') {
      const known = $('htSigmaKnown').value === 'known';
      const mu0 = num('htMeanMu0');
      const xbar = num('htMeanXbar');

      const sd = positive(
        'htMeanStd',
        'Standard deviation',
        0
      );

      const n = sampleSize('htMeanN', 'Sample size', 2);

      if (!Number.isFinite(mu0) || !Number.isFinite(xbar)) {
        throw new Error(
          'Enter valid values for the null mean and sample mean.'
        );
      }

      df = n - 1;

      stat = (xbar - mu0) / (sd / Math.sqrt(n));

      dist = known ? 'z' : 't';
      label = known ? 'z' : 't';

      badge = known
        ? 'One-Sample Z-Test'
        : `One-Sample t-Test (df=${df})`;

      const cdf = known
        ? normalCDF(stat)
        : tCDF(stat, df);

      const inv = p =>
        known ? normalInv(p) : tInv(p, df);

      if (tail === 'two') {
        pVal = 2 * Math.min(cdf, 1 - cdf);

        critLow = inv(alpha / 2);
        critHigh = inv(1 - alpha / 2);

        hypothesis =
          `H₀: μ = ${mu0} | H₁: μ ≠ ${mu0}`;

      } else if (tail === 'right') {
        pVal = 1 - cdf;

        critHigh = inv(1 - alpha);

        hypothesis =
          `H₀: μ ≤ ${mu0} | H₁: μ > ${mu0}`;

      } else {
        pVal = cdf;

        critLow = inv(alpha);

        hypothesis =
          `H₀: μ ≥ ${mu0} | H₁: μ < ${mu0}`;
      }

    } else if (currentHTType === 'variance') {
      const sigma0 = positive(
        'htVarSigma0',
        'Null variance',
        0
      );

      const s2 = positive(
        'htVarS2',
        'Sample variance',
        0
      );

      const n = sampleSize('htVarN', 'Sample size', 2);

      df = n - 1;

      stat = df * s2 / sigma0;

      dist = 'chi2';
      label = 'χ²';

      badge = `Chi-Square Test (df=${df})`;

      const cdf = chi2CDF(stat, df);

      if (tail === 'two') {
        pVal = 2 * Math.min(cdf, 1 - cdf);

        critLow = chi2Inv(alpha / 2, df);
        critHigh = chi2Inv(1 - alpha / 2, df);

        hypothesis =
          `H₀: σ² = ${sigma0} | H₁: σ² ≠ ${sigma0}`;

      } else if (tail === 'right') {
        pVal = 1 - cdf;

        critHigh = chi2Inv(1 - alpha, df);

        hypothesis =
          `H₀: σ² ≤ ${sigma0} | H₁: σ² > ${sigma0}`;

      } else {
        pVal = cdf;

        critLow = chi2Inv(alpha, df);

        hypothesis =
          `H₀: σ² ≥ ${sigma0} | H₁: σ² < ${sigma0}`;
      }

    } else {
      const p0 = num('htPropP0');
      const n = sampleSize('htPropN', 'Sample size', 1);
      const x = int('htPropX');

      if (
        !Number.isFinite(p0) ||
        p0 <= 0 ||
        p0 >= 1
      ) {
        throw new Error(
          'Null proportion p₀ must be between 0 and 1.'
        );
      }

      if (!Number.isInteger(x) || x < 0 || x > n) {
        throw new Error(
          'Successes (x) must be an integer between 0 and the sample size.'
        );
      }

      if (n * p0 < 5 || n * (1 - p0) < 5) {
        throw new Error(
          'Normal approximation condition is not met: ' +
          'n·p₀ and n·(1−p₀) must both be at least 5.'
        );
      }

      const phat = x / n;

      stat = (phat - p0) /
        Math.sqrt(p0 * (1 - p0) / n);

      dist = 'z';
      label = 'z';

      badge =
        `One-Proportion Z-Test (p̂=${fmt(phat, 3)})`;

      const cdf = normalCDF(stat);

      if (tail === 'two') {
        pVal = 2 * Math.min(cdf, 1 - cdf);

        critLow = normalInv(alpha / 2);
        critHigh = normalInv(1 - alpha / 2);

        hypothesis =
          `H₀: p = ${p0} | H₁: p ≠ ${p0}`;

      } else if (tail === 'right') {
        pVal = 1 - cdf;

        critHigh = normalInv(1 - alpha);

        hypothesis =
          `H₀: p ≤ ${p0} | H₁: p > ${p0}`;

      } else {
        pVal = cdf;

        critLow = normalInv(alpha);

        hypothesis =
          `H₀: p ≥ ${p0} | H₁: p < ${p0}`;
      }
    }

    pVal = Math.max(0, Math.min(1, pVal));

    const reject = pVal <= alpha;

    $('htHypoText').textContent = hypothesis;
    $('htTestTypeBadge').textContent = badge;

    $('htStatVal').textContent =
      `${label} = ${fmt(stat, 3)}`;

    $('htPVal').textContent =
      pVal < 0.0001
        ? '< 0.0001'
        : fmt(pVal, 4);

    const banner = $('htDecisionBanner');

    banner.className = reject
      ? 'decision reject'
      : 'decision accept';

    banner.querySelector('.dec-label').textContent =
      `Decision at α = ${alpha}`;

    $('htDecisionTitle').textContent = reject
      ? 'Reject H₀ (Significant)'
      : 'Fail to Reject H₀ (Not Significant)';

    $('htConclusionText').textContent = reject
      ? `Since P-value (${fmt(pVal, 4)}) ≤ α (${alpha}), ` +
        'we reject H₀. There is statistically significant evidence supporting H₁.'
      : `Since P-value (${fmt(pVal, 4)}) > α (${alpha}), ` +
        'we fail to reject H₀. There is insufficient evidence to support H₁.';

    drawHTCurve(
      dist,
      df,
      stat,
      critLow,
      critHigh,
      tail,
      label
    );

  } catch (e) {
    showError(
      'htHypoText',
      `Input error: ${e.message}`
    );

    $('htTestTypeBadge').textContent = 'Check Inputs';
    $('htStatVal').textContent = '—';
    $('htPVal').textContent = '—';
    $('htDecisionTitle').textContent = 'Calculation unavailable';

    $('htDecisionBanner').className = 'decision';

    $('htDecisionBanner')
      .querySelector('.dec-label')
      .textContent = 'Correct the inputs';

    showError(
      'htConclusionText',
      'The hypothesis test has not been calculated.'
    );

    clearCanvas('htCanvas');
  }
}

function drawHTCurve(
  dist,
  df,
  stat,
  critLow,
  critHigh,
  tail,
  label
) {
  const c = $('htCanvas');

  if (!c) return;

  const ctx = c.getContext('2d');
  const w = c.width;
  const h = c.height;

  ctx.clearRect(0, 0, w, h);

  const L = 40;
  const R = 40;
  const T = 28;
  const B = 38;

  const pw = w - L - R;
  const ph = h - T - B;

  let min = -4.2;
  let max = 4.2;

  let pdf = x => normalPDF(x);

  if (dist === 't') {
    pdf = x => tPDF(x, df);
  }

  if (dist === 'chi2') {
    min = 0;

    max = Math.max(
      df + 4 * Math.sqrt(2 * df),
      stat * 1.25,
      (critHigh || 10) * 1.25,
      10
    );

    pdf = x => chi2PDF(x, df);
  }

  let peak = 0;

  for (let i = 0; i <= 240; i++) {
    peak = Math.max(
      peak,
      pdf(min + i / 240 * (max - min))
    );
  }

  if (!peak) peak = 0.4;

  const X = x =>
    L + (x - min) / (max - min) * pw;

  const Y = y =>
    T + ph - y / (peak * 1.12) * ph;

  const base = Y(0);

  function shade(a, b) {
    a = Math.max(min, a);
    b = Math.min(max, b);

    if (b <= a) return;

    ctx.fillStyle = 'rgba(225, 29, 72, 0.28)';
    ctx.beginPath();
    ctx.moveTo(X(a), base);

    for (let i = 0; i <= 90; i++) {
      const v = a + i / 90 * (b - a);
      ctx.lineTo(X(v), Y(pdf(v)));
    }

    ctx.lineTo(X(b), base);
    ctx.closePath();
    ctx.fill();
  }

  if (
    (tail === 'left' || tail === 'two') &&
    critLow !== null
  ) {
    shade(min, critLow);
  }

  if (
    (tail === 'right' || tail === 'two') &&
    critHigh !== null
  ) {
    shade(critHigh, max);
  }

  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 2.2;
  ctx.beginPath();

  for (let i = 0; i <= 240; i++) {
    const x = min + i / 240 * (max - min);

    if (i === 0) {
      ctx.moveTo(X(x), Y(pdf(x)));
    } else {
      ctx.lineTo(X(x), Y(pdf(x)));
    }
  }

  ctx.stroke();

  ctx.strokeStyle = '#94a3b8';
  ctx.beginPath();
  ctx.moveTo(L, base);
  ctx.lineTo(w - R, base);
  ctx.stroke();

  ctx.font = '11px sans-serif';
  ctx.textAlign = 'center';
  ctx.fillStyle = '#be123c';

  [critLow, critHigh].forEach(v => {
    if (v !== null && v >= min && v <= max) {
      const x = X(v);

      ctx.setLineDash([4, 4]);
      ctx.strokeStyle = '#be123c';
      ctx.beginPath();
      ctx.moveTo(x, T + 8);
      ctx.lineTo(x, base);
      ctx.stroke();
      ctx.setLineDash([]);

      ctx.fillText(
        `Crit: ${fmt(v, 2)}`,
        x,
        base + 15
      );
    }
  });

  const sx = X(
    Math.max(min, Math.min(max, stat))
  );

  ctx.strokeStyle = '#0369a1';
  ctx.lineWidth = 2.5;
  ctx.beginPath();
  ctx.moveTo(sx, T);
  ctx.lineTo(sx, base);
  ctx.stroke();

  ctx.fillStyle = '#0369a1';
  ctx.font = 'bold 12px sans-serif';

  ctx.fillText(
    `${label} = ${fmt(stat, 2)}`,
    sx,
    T - 6
  );
}


// =========================
// 6) Sampling distributions
// =========================

function calculateSD() {
  try {
    const cond = $('sdCond').value;

    const a = num('sdValA');
    const b = num('sdValB');

    if (!Number.isFinite(a)) {
      throw new Error('Enter a valid value for a.');
    }

    if (
      cond === 'between' &&
      !Number.isFinite(b)
    ) {
      throw new Error('Enter a valid upper value b.');
    }

    let prob, df = 1;
    let dist = 'z';
    let label = 'Z';

    let sa, sb;
    let heading, badge;
    let original, standard, formula;

    if (currentSDType === 'mean') {
      const known = $('sdSigmaKnown').value === 'known';

      const mu = num('sdMeanMu');

      const sd = positive(
        'sdMeanStd',
        'Standard deviation',
        0
      );

      const n = sampleSize(
        'sdMeanN',
        'Sample size',
        2
      );

      if (!Number.isFinite(mu)) {
        throw new Error('Enter a valid population mean.');
      }

      df = n - 1;

      const se = sd / Math.sqrt(n);

      dist = known ? 'z' : 't';
      label = known ? 'Z' : 't';

      heading = 'Probability for Sample Mean (x̄)';

      badge = known
        ? 'Z ~ N(0, 1)'
        : `t ~ t(df=${df})`;

      const cdf = x =>
        known ? normalCDF(x) : tCDF(x, df);

      sa = (a - mu) / se;
      sb = (b - mu) / se;

      if (cond === 'less') {
        prob = cdf(sa);

        original = `P(x̄ ≤ ${a})`;
        standard = `P(${label} ≤ ${fmt(sa)})`;

        formula =
          `${label} = (${a} − ${mu}) / ` +
          `(${sd} / √${n}) = ${fmt(sa)}; ` +
          `Probability = ${fmt(prob, 4)}`;

      } else if (cond === 'greater') {
        prob = 1 - cdf(sa);

        original = `P(x̄ ≥ ${a})`;
        standard = `P(${label} ≥ ${fmt(sa)})`;

        formula =
          `${label} = (${a} − ${mu}) / ` +
          `(${sd} / √${n}) = ${fmt(sa)}; ` +
          `1 − CDF = ${fmt(prob, 4)}`;

      } else {
        const lo = Math.min(sa, sb);
        const hi = Math.max(sa, sb);

        const vl = Math.min(a, b);
        const vh = Math.max(a, b);

        prob = cdf(hi) - cdf(lo);

        sa = lo;
        sb = hi;

        original = `P(${vl} < x̄ < ${vh})`;
        standard =
          `P(${fmt(lo)} < ${label} < ${fmt(hi)})`;

        formula =
          `CDF(${fmt(hi)}) − CDF(${fmt(lo)}) = ` +
          `${fmt(prob, 4)}`;
      }

    } else if (currentSDType === 'variance') {
      const variance = positive(
        'sdVarSigma2',
        'Population variance',
        0
      );

      const n = sampleSize(
        'sdVarN',
        'Sample size',
        2
      );

      df = n - 1;

      dist = 'chi2';
      label = 'χ²';

      heading = 'Probability for Sample Variance (s²)';
      badge = `χ² ~ χ²(df=${df})`;

      sa = df * a / variance;
      sb = df * b / variance;

      if (a < 0 || (cond === 'between' && b < 0)) {
        throw new Error(
          'Sample variance bounds cannot be negative.'
        );
      }

      if (cond === 'less') {
        prob = chi2CDF(sa, df);

        original = `P(s² ≤ ${a})`;
        standard = `P(χ² ≤ ${fmt(sa)})`;

        formula =
          `χ² = (${df} × ${a}) / ${variance} = ` +
          `${fmt(sa)}; Probability = ${fmt(prob, 4)}`;

      } else if (cond === 'greater') {
        prob = 1 - chi2CDF(sa, df);

        original = `P(s² ≥ ${a})`;
        standard = `P(χ² ≥ ${fmt(sa)})`;

        formula =
          `χ² = (${df} × ${a}) / ${variance} = ` +
          `${fmt(sa)}; 1 − CDF = ${fmt(prob, 4)}`;

      } else {
        const lo = Math.min(sa, sb);
        const hi = Math.max(sa, sb);

        const vl = Math.min(a, b);
        const vh = Math.max(a, b);

        prob = chi2CDF(hi, df) - chi2CDF(lo, df);

        sa = lo;
        sb = hi;

        original = `P(${vl} < s² < ${vh})`;
        standard =
          `P(${fmt(lo)} < χ² < ${fmt(hi)})`;

        formula =
          `CDF(${fmt(hi)}) − CDF(${fmt(lo)}) = ` +
          `${fmt(prob, 4)}`;
      }

    } else {
      const p = num('sdPropP');

      const n = sampleSize(
        'sdPropN',
        'Sample size',
        1
      );

      if (
        !Number.isFinite(p) ||
        p <= 0 ||
        p >= 1
      ) {
        throw new Error(
          'Population proportion p must be between 0 and 1.'
        );
      }

      if (n * p < 5 || n * (1 - p) < 5) {
        throw new Error(
          'Normal approximation condition is not met: ' +
          'n·p and n·(1−p) must both be at least 5.'
        );
      }

      const se = Math.sqrt(p * (1 - p) / n);

      dist = 'z';
      label = 'Z';

      heading = 'Probability for Sample Proportion (p̂)';
      badge = 'Z ~ N(0, 1)';

      sa = (a - p) / se;
      sb = (b - p) / se;

      if (cond === 'less') {
        prob = normalCDF(sa);

        original = `P(p̂ ≤ ${a})`;
        standard = `P(Z ≤ ${fmt(sa)})`;

        formula =
          `Z = (${a} − ${p}) / ` +
          `√(${p}(1−${p})/${n}) = ${fmt(sa)}; ` +
          `Probability = ${fmt(prob, 4)}`;

      } else if (cond === 'greater') {
        prob = 1 - normalCDF(sa);

        original = `P(p̂ ≥ ${a})`;
        standard = `P(Z ≥ ${fmt(sa)})`;

        formula =
          `Z = (${a} − ${p}) / SE = ${fmt(sa)}; ` +
          `1 − Φ(${fmt(sa)}) = ${fmt(prob, 4)}`;

      } else {
        const lo = Math.min(sa, sb);
        const hi = Math.max(sa, sb);

        const vl = Math.min(a, b);
        const vh = Math.max(a, b);

        prob = normalCDF(hi) - normalCDF(lo);

        sa = lo;
        sb = hi;

        original = `P(${vl} < p̂ < ${vh})`;
        standard =
          `P(${fmt(lo)} < Z < ${fmt(hi)})`;

        formula =
          `Φ(${fmt(hi)}) − Φ(${fmt(lo)}) = ` +
          `${fmt(prob, 4)}`;
      }
    }

    prob = Math.max(0, Math.min(1, prob));

    $('sdResultHeading').textContent = heading;
    $('sdDistBadge').textContent = badge;

    $('sdProbText').textContent =
      `${original} = ${fmt(prob, 4)}`;

    $('sdStdText').textContent =
      `Standardized: ${standard}`;

    $('sdFormulaText').textContent = formula;

    drawSDCurve(
      dist,
      df,
      sa,
      sb,
      cond,
      label
    );

  } catch (e) {
    showError(
      'sdProbText',
      `Input error: ${e.message}`
    );

    showError(
      'sdStdText',
      'Please correct the inputs.'
    );

    showError(
      'sdFormulaText',
      'The probability has not been calculated.'
    );

    clearCanvas('sdCanvas');
  }
}

function drawSDCurve(
  dist,
  df,
  a,
  b,
  cond,
  label = 'Z'
) {
  const c = $('sdCanvas');

  if (!c) return;

  const ctx = c.getContext('2d');
  const w = c.width;
  const h = c.height;

  ctx.clearRect(0, 0, w, h);

  const L = 45;
  const R = 45;
  const T = 26;
  const B = 38;

  const pw = w - L - R;
  const ph = h - T - B;

  let min = -4.2;
  let max = 4.2;

  let pdf = x => normalPDF(x);

  if (dist === 't') {
    pdf = x => tPDF(x, df);
  }

  if (dist === 'chi2') {
    min = 0;

    max = Math.max(
      df + 4 * Math.sqrt(2 * df),
      a * 1.25,
      b * 1.25,
      10
    );

    pdf = x => chi2PDF(x, df);
  }

  let peak = 0;

  for (let i = 0; i <= 240; i++) {
    peak = Math.max(
      peak,
      pdf(min + i / 240 * (max - min))
    );
  }

  if (!peak) peak = 0.4;

  const X = x =>
    L + (x - min) / (max - min) * pw;

  const Y = y =>
    T + ph - y / (peak * 1.12) * ph;

  const base = Y(0);

  let from = cond === 'less'
    ? min
    : cond === 'greater'
      ? a
      : Math.min(a, b);

  let to = cond === 'less'
    ? a
    : cond === 'greater'
      ? max
      : Math.max(a, b);

  from = Math.max(min, from);
  to = Math.min(max, to);

  if (to > from) {
    ctx.fillStyle = 'rgba(126, 34, 206, 0.3)';
    ctx.beginPath();
    ctx.moveTo(X(from), base);

    for (let i = 0; i <= 90; i++) {
      const x = from + i / 90 * (to - from);
      ctx.lineTo(X(x), Y(pdf(x)));
    }

    ctx.lineTo(X(to), base);
    ctx.closePath();
    ctx.fill();
  }

  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 2.2;
  ctx.beginPath();

  for (let i = 0; i <= 240; i++) {
    const x = min + i / 240 * (max - min);

    if (i === 0) {
      ctx.moveTo(X(x), Y(pdf(x)));
    } else {
      ctx.lineTo(X(x), Y(pdf(x)));
    }
  }

  ctx.stroke();

  ctx.strokeStyle = '#94a3b8';
  ctx.beginPath();
  ctx.moveTo(L, base);
  ctx.lineTo(w - R, base);
  ctx.stroke();

  ctx.font = 'bold 11px sans-serif';
  ctx.textAlign = 'center';
  ctx.fillStyle = '#6b21a8';

  const marks = cond === 'between'
    ? [Math.min(a, b), Math.max(a, b)]
    : [a];

  marks.forEach((v, i) => {
    const x = X(
      Math.max(min, Math.min(max, v))
    );

    ctx.setLineDash([4, 4]);
    ctx.strokeStyle = '#6b21a8';
    ctx.beginPath();
    ctx.moveTo(x, T + 8);
    ctx.lineTo(x, base);
    ctx.stroke();
    ctx.setLineDash([]);

    const tag = cond === 'between'
      ? `${label}${i + 1}`
      : label;

    ctx.fillText(
      `${tag}=${fmt(v, 2)}`,
      x,
      base + (i ? 29 : 15)
    );
  });
}


// =========================
// 7) Start the application
// =========================

window.addEventListener('DOMContentLoaded', () => {
  calculateCI();
  calculateHT();
  calculateSD();

  const condition = $('sdCond');

  if (condition) {
    toggleSDBounds();
  }
});
