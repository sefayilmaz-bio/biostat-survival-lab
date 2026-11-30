/**
 * SurvLab — Clinical Biostatistics Engine
 * Pure client-side implementation of:
 *   1. Kaplan-Meier Product-Limit Survival Estimator + Greenwood Log-Log 95% CI + RMST
 *   2. Mantel-Haenszel Log-Rank Test (chi-square, exact two-sided p-value) & Peto Hazard Ratio
 *   3. Empirical ROC Curve, Exact AUC (Mann-Whitney U), Hanley-McNeil (1982) SE/CI & Youden's J
 *   4. Schoenfeld (1983) Survival Trial & Two-Sample Continuous Power / Sample Size Curves
 */

const BiostatEngine = (() => {
  // Abramowitz & Stegun 7.1.26 complementary error function (max error < 1.5e-7)
  function erfc(x) {
    const z = Math.abs(x);
    const t = 1 / (1 + 0.5 * z);
    const r = t * Math.exp(
      -z * z - 1.26551223 +
      t * (1.00002368 +
      t * (0.37409196 +
      t * (0.09678418 +
      t * (-0.18628806 +
      t * (0.27886807 +
      t * (-1.13520398 +
      t * (1.48851587 +
      t * (-0.82215223 +
      t * 0.17087277))))))))
    );
    return x >= 0 ? r : 2 - r;
  }

  function normalCDF(z) {
    return 0.5 * erfc(-z / Math.SQRT2);
  }

  function twoSidedNormalP(z) {
    return Math.max(0, Math.min(1, erfc(Math.abs(z) / Math.SQRT2)));
  }

  // Acklam rational approximation for inverse standard normal CDF (precision < 1.15e-9)
  function normalInvCDF(p) {
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                6.680131188771972e+01, -1.328068155288572e+01];
    const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
               -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    const pLow = 0.02425;
    const pHigh = 1 - pLow;
    let q, r;
    if (p < pLow) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
             ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1);
    } else if (p <= pHigh) {
      q = p - 0.5;
      r = q * q;
      return (((((a[0]*r + a[1])*r + a[2])*r + a[3])*r + a[4])*r + a[5]) * q /
             (((((b[0]*r + b[1])*r + b[2])*r + b[3])*r + b[4])*r + 1);
    } else {
      q = Math.sqrt(-2 * Math.log(1 - p));
      return -(((((c[0]*q + c[1])*q + c[2])*q + c[3])*q + c[4])*q + c[5]) /
              ((((d[0]*q + d[1])*q + d[2])*q + d[3])*q + 1);
    }
  }

  // Exact chi-square(df=1) survival p-value: P(X >= x) = erfc(sqrt(x/2))
  function chiSquare1P(chi2) {
    if (chi2 <= 0) return 1.0;
    return Math.max(0, Math.min(1, erfc(Math.sqrt(chi2 / 2))));
  }

  // =========================================================================
  // 1. KAPLAN-MEIER SURVIVAL & LOG-RANK ENGINE
  // =========================================================================

  function parseSurvivalCSV(raw) {
    const lines = String(raw || "").split(/\r?\n/);
    const rows = [];
    for (const line of lines) {
      const t = line.trim();
      if (!t || t.startsWith("#")) continue;
      const parts = t.split(/[,;\t]+/).map(s => s.trim());
      if (parts.length < 3) continue;
      const time = parseFloat(parts[0]);
      const event = parseInt(parts[1], 10);
      const group = parts[2];
      if (!Number.isFinite(time) || time < 0 || (event !== 0 && event !== 1) || !group) continue;
      rows.push({ time, event, group });
    }
    return rows;
  }

  /**
   * Computes Kaplan-Meier step curve, Greenwood log-log 95% CI, median survival, and RMST for one group.
   */
  function computeKaplanMeier(records, tau) {
    const sorted = records.slice().sort((a, b) => a.time - b.time);
    const nTotal = sorted.length;
    const totalEvents = sorted.filter(r => r.event === 1).length;
    const totalCensored = nTotal - totalEvents;

    const timeMap = new Map();
    for (const r of sorted) {
      if (!timeMap.has(r.time)) timeMap.set(r.time, { d: 0, c: 0 });
      const entry = timeMap.get(r.time);
      if (r.event === 1) entry.d++;
      else entry.c++;
    }
    const times = Array.from(timeMap.keys()).sort((a, b) => a - b);

    const curve = [{ time: 0, surv: 1.0, lower: 1.0, upper: 1.0, se: 0, nRisk: nTotal, d: 0, c: 0 }];
    const censoredPoints = [];

    let nRisk = nTotal;
    let surv = 1.0;
    let greenwoodSum = 0.0;
    let rmst = 0.0;
    let prevT = 0.0;
    let prevS = 1.0;
    const z = 1.959963984540054;

    for (const t of times) {
      const { d, c } = timeMap.get(t);
      const segEnd = Math.min(t, tau);
      if (segEnd > prevT) {
        rmst += prevS * (segEnd - prevT);
      }

      if (d > 0 && nRisk > 0) {
        surv *= (1 - d / nRisk);
        if (nRisk > d) {
          greenwoodSum += d / (nRisk * (nRisk - d));
        }
      }

      // Greenwood SE & log-log transformed 95% CI (matching R survfit default)
      const se = surv * Math.sqrt(greenwoodSum);
      let lower = surv;
      let upper = surv;
      if (surv > 0 && surv < 1 && greenwoodSum > 0) {
        const logSurv = Math.log(surv);
        const seLogLog = Math.sqrt(greenwoodSum) / Math.abs(logSurv);
        lower = Math.pow(surv, Math.exp(z * seLogLog));
        upper = Math.pow(surv, Math.exp(-z * seLogLog));
      } else if (surv === 0) {
        lower = 0;
        upper = 0;
      }

      if (c > 0) {
        censoredPoints.push({ time: t, surv, count: c });
      }

      curve.push({
        time: t,
        surv,
        lower: Math.max(0, Math.min(1, lower)),
        upper: Math.max(0, Math.min(1, upper)),
        se,
        nRisk,
        d,
        c
      });

      prevT = t;
      prevS = surv;
      nRisk -= (d + c);
    }

    if (tau > prevT) {
      rmst += prevS * (tau - prevT);
    }

    function crossingTime(field) {
      for (const pt of curve) {
        if (pt[field] <= 0.5) return pt.time;
      }
      return null;
    }

    const median = crossingTime("surv");
    const medianLower = crossingTime("lower");
    const medianUpper = crossingTime("upper");

    function atRiskAt(t) {
      let cnt = 0;
      for (const r of sorted) if (r.time >= t) cnt++;
      return cnt;
    }

    return {
      nTotal,
      totalEvents,
      totalCensored,
      curve,
      censoredPoints,
      median,
      medianLower,
      medianUpper,
      rmst,
      atRiskAt
    };
  }

  /**
   * Two-Group Mantel-Haenszel Log-Rank Test & Peto Hazard Ratio
   */
  function analyzeSurvivalCohort(records) {
    const groupNames = Array.from(new Set(records.map(r => r.group)));
    if (groupNames.length === 0) return null;

    const maxTime = Math.max(...records.map(r => r.time), 1);
    const groups = {};
    for (const g of groupNames.slice(0, 2)) {
      groups[g] = computeKaplanMeier(records.filter(r => r.group === g), maxTime);
    }

    const g1 = groupNames[0];
    const g2 = groupNames[1] || null;
    let logRank = null;

    if (g2) {
      const r1 = records.filter(r => r.group === g1);
      const r2 = records.filter(r => r.group === g2);
      const eventTimes = Array.from(new Set(records.filter(r => r.event === 1).map(r => r.time))).sort((a, b) => a - b);

      let O1 = 0, E1 = 0, V = 0;
      let O2 = 0, E2 = 0;

      for (const t of eventTimes) {
        let n1 = 0, d1 = 0, n2 = 0, d2 = 0;
        for (const r of r1) {
          if (r.time >= t) n1++;
          if (r.time === t && r.event === 1) d1++;
        }
        for (const r of r2) {
          if (r.time >= t) n2++;
          if (r.time === t && r.event === 1) d2++;
        }
        const n = n1 + n2;
        const d = d1 + d2;
        if (n <= 1 || d === 0) continue;

        const e1 = (n1 * d) / n;
        const e2 = (n2 * d) / n;
        const v = (n1 * n2 * d * (n - d)) / (n * n * (n - 1));

        O1 += d1; E1 += e1;
        O2 += d2; E2 += e2;
        V += v;
      }

      const chi2 = V > 0 ? Math.pow(O1 - E1, 2) / V : 0;
      const pValue = chiSquare1P(chi2);
      // Peto / Log-Rank Hazard Ratio (Group 2 vs Group 1 so treatment < 1 when Group 2 fares better)
      const logHR = V > 0 ? (O2 - E2) / V : 0;
      const seLogHR = V > 0 ? 1 / Math.sqrt(V) : 0;
      const hr = Math.exp(logHR);
      const hrLower = Math.exp(logHR - 1.959964 * seLogHR);
      const hrUpper = Math.exp(logHR + 1.959964 * seLogHR);

      logRank = {
        group1: g1,
        group2: g2,
        O1, E1, O2, E2, V,
        chi2,
        pValue,
        hr,
        hrLower,
        hrUpper
      };
    }

    return {
      groupNames: groupNames.slice(0, 2),
      maxTime,
      groups,
      logRank
    };
  }

  // =========================================================================
  // 2. ROC CURVE, AUC (HANLEY-MCNEIL) & YOUDEN'S J DIAGNOSTIC ENGINE
  // =========================================================================

  function parseRocCSV(raw) {
    const lines = String(raw || "").split(/\r?\n/);
    const rows = [];
    for (const line of lines) {
      const t = line.trim();
      if (!t || t.startsWith("#")) continue;
      const parts = t.split(/[,;\t]+/).map(s => s.trim());
      if (parts.length < 2) continue;
      const val = parseFloat(parts[0]);
      const label = parseInt(parts[1], 10);
      if (!Number.isFinite(val) || (label !== 0 && label !== 1)) continue;
      rows.push({ value: val, label });
    }
    return rows;
  }

  function evaluateThreshold(rows, cutoff) {
    let tp = 0, fn = 0, fp = 0, tn = 0;
    for (const r of rows) {
      const pred = r.value >= cutoff ? 1 : 0;
      if (pred === 1 && r.label === 1) tp++;
      else if (pred === 0 && r.label === 1) fn++;
      else if (pred === 1 && r.label === 0) fp++;
      else tn++;
    }
    const sens = tp + fn ? tp / (tp + fn) : 0;
    const spec = tn + fp ? tn / (tn + fp) : 0;
    const ppv = tp + fp ? tp / (tp + fp) : 0;
    const npv = tn + fn ? tn / (tn + fn) : 0;
    const acc = rows.length ? (tp + tn) / rows.length : 0;
    const f1 = (2 * tp + fp + fn) ? (2 * tp) / (2 * tp + fp + fn) : 0;
    const lrPos = spec < 1 ? sens / (1 - spec) : Infinity;
    const lrNeg = spec > 0 ? (1 - sens) / spec : Infinity;
    const youden = sens + spec - 1;
    return { cutoff, tp, fn, fp, tn, sens, spec, fpr: 1 - spec, ppv, npv, acc, f1, lrPos, lrNeg, youden };
  }

  function analyzeROC(rows) {
    const pos = rows.filter(r => r.label === 1);
    const neg = rows.filter(r => r.label === 0);
    const n1 = pos.length;
    const n0 = neg.length;
    if (n1 === 0 || n0 === 0) return null;

    const vals = rows.map(r => r.value);
    const minVal = Math.min(...vals);
    const maxVal = Math.max(...vals);

    const uniqueSorted = Array.from(new Set(vals)).sort((a, b) => b - a);
    const thresholds = [maxVal + (maxVal - minVal) * 0.05 + 1e-6, ...uniqueSorted, minVal - (maxVal - minVal) * 0.05 - 1e-6];

    const points = thresholds.map(th => evaluateThreshold(rows, th));
    points.sort((a, b) => a.fpr - b.fpr || a.sens - b.sens);

    let auc = 0;
    for (let i = 1; i < points.length; i++) {
      auc += (points[i].fpr - points[i - 1].fpr) * (points[i].sens + points[i - 1].sens) * 0.5;
    }

    // Hanley & McNeil (1982) Radiology 143:29-36 Standard Error & 95% CI
    const q1 = auc / (2 - auc);
    const q2 = (2 * auc * auc) / (1 + auc);
    const se = Math.sqrt(
      Math.max(0, (auc * (1 - auc) + (n1 - 1) * (q1 - auc * auc) + (n0 - 1) * (q2 - auc * auc)) / (n1 * n0))
    );
    const ciLower = Math.max(0, auc - 1.959964 * se);
    const ciUpper = Math.min(1, auc + 1.959964 * se);

    const seNull = Math.sqrt((n1 + n0 + 1) / (12 * n1 * n0));
    const zStat = seNull > 0 ? (auc - 0.5) / seNull : 0;
    const pValue = twoSidedNormalP(zStat);

    let bestYouden = points.find(pt => pt.cutoff >= minVal && pt.cutoff <= maxVal) || points[0];
    for (const pt of points) {
      if (pt.cutoff >= minVal && pt.cutoff <= maxVal && pt.youden > bestYouden.youden) {
        bestYouden = pt;
      }
    }

    return {
      nPos: n1,
      nNeg: n0,
      minVal,
      maxVal,
      points,
      auc,
      se,
      ciLower,
      ciUpper,
      zStat,
      pValue,
      bestYouden,
      posVals: pos.map(r => r.value),
      negVals: neg.map(r => r.value)
    };
  }

  // =========================================================================
  // 3. SCHOENFELD (1983) SURVIVAL & TWO-SAMPLE POWER / SAMPLE SIZE ENGINE
  // =========================================================================

  function calcSchoenfeldSampleSize(hr, alpha, power, allocRatio, eventRate) {
    const zAlpha = normalInvCDF(1 - alpha / 2);
    const zBeta = normalInvCDF(power);
    const p = allocRatio / (1 + allocRatio);
    const logHR = Math.log(Math.max(0.05, hr));
    if (Math.abs(logHR) < 1e-6) return null;

    const reqEvents = Math.ceil(Math.pow(zAlpha + zBeta, 2) / (p * (1 - p) * logHR * logHR));
    const totalN = Math.ceil(reqEvents / Math.max(0.05, eventRate));
    const nTreat = Math.ceil(totalN * p);
    const nCtrl = totalN - nTreat;

    const maxN = Math.max(40, Math.round(totalN * 1.8));
    const minN = Math.max(10, Math.round(totalN * 0.2));
    const curve = [];
    const steps = 45;
    for (let i = 0; i <= steps; i++) {
      const n = Math.round(minN + (i / steps) * (maxN - minN));
      const d = n * eventRate;
      const zPow = Math.sqrt(d * p * (1 - p)) * Math.abs(logHR) - zAlpha;
      const pwr = normalCDF(zPow);
      curve.push({ n, events: Math.round(d), power: Math.max(0, Math.min(1, pwr)) });
    }

    return { reqEvents, totalN, nTreat, nCtrl, curve, zAlpha, zBeta };
  }

  function calcContinuousSampleSize(cohenD, alpha, power, allocRatio) {
    const zAlpha = normalInvCDF(1 - alpha / 2);
    const zBeta = normalInvCDF(power);
    const d = Math.max(0.05, Math.abs(cohenD));
    const nCtrl = Math.ceil(((1 + 1 / allocRatio) * Math.pow(zAlpha + zBeta, 2)) / (d * d));
    const nTreat = Math.ceil(nCtrl * allocRatio);
    const totalN = nCtrl + nTreat;

    const maxN = Math.max(40, Math.round(totalN * 1.8));
    const minN = Math.max(10, Math.round(totalN * 0.2));
    const curve = [];
    const steps = 45;
    for (let i = 0; i <= steps; i++) {
      const n = Math.round(minN + (i / steps) * (maxN - minN));
      const n2 = n / (1 + allocRatio);
      const zPow = d * Math.sqrt(n2 / (1 + 1 / allocRatio)) - zAlpha;
      curve.push({ n, power: Math.max(0, Math.min(1, normalCDF(zPow))) });
    }
    return { totalN, nTreat, nCtrl, curve };
  }

  // =========================================================================
  // REALISTIC CLINICAL & BIOMEDICAL PRESET DATASETS
  // =========================================================================

  const SURVIVAL_PRESETS = {
    immuno: {
      name: "Faz III İmmünoterapi vs. Kemoterapi (n=60, Ay)",
      unit: "Ay",
      csv: `# sure_ay, olay(1=olum/progresyon 0=sansurlu), grup
2.1,1,Kemoterapi
3.4,1,Kemoterapi
4.0,1,Kemoterapi
4.8,1,Kemoterapi
5.2,0,Kemoterapi
5.9,1,Kemoterapi
6.5,1,Kemoterapi
7.1,1,Kemoterapi
7.8,1,Kemoterapi
8.4,0,Kemoterapi
9.0,1,Kemoterapi
9.6,1,Kemoterapi
10.2,1,Kemoterapi
11.1,1,Kemoterapi
11.8,0,Kemoterapi
12.4,1,Kemoterapi
13.2,1,Kemoterapi
14.0,1,Kemoterapi
15.1,1,Kemoterapi
16.0,0,Kemoterapi
16.8,1,Kemoterapi
18.2,1,Kemoterapi
19.5,1,Kemoterapi
21.0,0,Kemoterapi
22.4,1,Kemoterapi
24.1,1,Kemoterapi
26.5,0,Kemoterapi
28.0,1,Kemoterapi
31.2,0,Kemoterapi
34.0,0,Kemoterapi
3.8,1,İmmünoterapi
6.2,1,İmmünoterapi
7.9,0,İmmünoterapi
9.4,1,İmmünoterapi
11.5,1,İmmünoterapi
13.0,0,İmmünoterapi
14.6,1,İmmünoterapi
16.2,1,İmmünoterapi
17.8,0,İmmünoterapi
19.1,1,İmmünoterapi
20.5,0,İmmünoterapi
21.8,1,İmmünoterapi
23.4,0,İmmünoterapi
24.9,1,İmmünoterapi
26.2,0,İmmünoterapi
27.5,1,İmmünoterapi
28.8,0,İmmünoterapi
30.1,1,İmmünoterapi
31.6,0,İmmünoterapi
33.0,0,İmmünoterapi
34.4,1,İmmünoterapi
35.8,0,İmmünoterapi
36.5,0,İmmünoterapi
38.0,0,İmmünoterapi
39.2,1,İmmünoterapi
40.5,0,İmmünoterapi
41.8,0,İmmünoterapi
43.0,0,İmmünoterapi
44.2,0,İmmünoterapi
46.0,0,İmmünoterapi`
    },
    brca: {
      name: "BRCA1/2 Mutasyonlu vs. Yabanıl Tip Kohort (n=48, Ay)",
      unit: "Ay",
      csv: `# sure_ay, olay, grup
4.5,1,BRCA_Mutant
6.8,1,BRCA_Mutant
8.2,1,BRCA_Mutant
9.9,0,BRCA_Mutant
11.4,1,BRCA_Mutant
13.0,1,BRCA_Mutant
14.5,1,BRCA_Mutant
16.1,0,BRCA_Mutant
17.4,1,BRCA_Mutant
19.0,1,BRCA_Mutant
20.8,1,BRCA_Mutant
22.3,0,BRCA_Mutant
24.0,1,BRCA_Mutant
26.2,1,BRCA_Mutant
28.1,0,BRCA_Mutant
30.5,1,BRCA_Mutant
32.0,0,BRCA_Mutant
34.4,1,BRCA_Mutant
36.8,0,BRCA_Mutant
39.0,0,BRCA_Mutant
41.5,1,BRCA_Mutant
44.0,0,BRCA_Mutant
46.2,0,BRCA_Mutant
48.0,0,BRCA_Mutant
7.2,1,Yabanıl_Tip
10.5,0,Yabanıl_Tip
13.4,1,Yabanıl_Tip
16.8,0,Yabanıl_Tip
19.5,1,Yabanıl_Tip
22.0,0,Yabanıl_Tip
24.8,1,Yabanıl_Tip
27.1,0,Yabanıl_Tip
29.4,1,Yabanıl_Tip
31.8,0,Yabanıl_Tip
33.5,1,Yabanıl_Tip
35.2,0,Yabanıl_Tip
37.0,0,Yabanıl_Tip
38.9,1,Yabanıl_Tip
40.2,0,Yabanıl_Tip
42.0,0,Yabanıl_Tip
43.6,1,Yabanıl_Tip
45.0,0,Yabanıl_Tip
46.5,0,Yabanıl_Tip
48.0,0,Yabanıl_Tip
49.2,0,Yabanıl_Tip
50.5,0,Yabanıl_Tip
52.0,0,Yabanıl_Tip
54.0,0,Yabanıl_Tip`
    },
    statin: {
      name: "Kardiyovasküler Statin vs. Plasebo (n=56, Hafta)",
      unit: "Hafta",
      csv: `# sure_hafta, olay, grup
6,1,Plasebo
9,1,Plasebo
12,1,Plasebo
15,0,Plasebo
18,1,Plasebo
21,1,Plasebo
24,1,Plasebo
27,1,Plasebo
30,0,Plasebo
33,1,Plasebo
36,1,Plasebo
39,1,Plasebo
42,0,Plasebo
45,1,Plasebo
48,1,Plasebo
52,1,Plasebo
56,0,Plasebo
60,1,Plasebo
64,1,Plasebo
68,0,Plasebo
72,1,Plasebo
76,1,Plasebo
80,0,Plasebo
84,1,Plasebo
88,0,Plasebo
92,1,Plasebo
96,0,Plasebo
104,0,Plasebo
11,1,Statin
19,0,Statin
25,1,Statin
31,0,Statin
37,1,Statin
43,0,Statin
49,1,Statin
54,0,Statin
58,1,Statin
63,0,Statin
67,1,Statin
71,0,Statin
75,1,Statin
79,0,Statin
82,1,Statin
86,0,Statin
89,0,Statin
91,1,Statin
94,0,Statin
96,0,Statin
98,1,Statin
100,0,Statin
102,0,Statin
104,0,Statin
104,0,Statin
104,0,Statin
104,0,Statin
104,0,Statin`
    }
  };

  const ROC_PRESETS = {
    ca199: {
      name: "CA-19-9 Pankreas Biyobelirteci (U/mL, n=56)",
      unit: "U/mL",
      csv: `# biyobelirtec_degeri, tani(1=Hasta 0=Kontrol)
8.4,0
11.2,0
13.5,0
14.8,0
16.1,0
17.9,0
19.2,0
20.5,0
21.8,0
23.0,0
24.6,0
26.1,0
27.4,0
28.9,0
30.2,0
31.5,0
33.0,0
34.8,0
36.2,0
38.5,0
41.0,0
44.2,0
48.5,0
53.0,0
61.4,0
72.8,0
89.0,0
112.5,0
26.4,1
34.1,1
42.8,1
49.5,1
55.2,1
63.0,1
68.4,1
74.9,1
82.1,1
91.5,1
98.0,1
109.4,1
121.0,1
134.6,1
148.2,1
162.5,1
179.0,1
195.4,1
214.0,1
236.8,1
258.0,1
284.5,1
312.0,1
345.2,1
389.0,1
428.5,1
476.0,1
520.0,1`
    },
    troponin: {
      name: "hs-Troponin I Akut MI Tanısı (ng/L, n=52)",
      unit: "ng/L",
      csv: `# hs_troponin_I, tani(1=MI 0=Kontrol)
2.1,0
3.4,0
4.2,0
5.0,0
5.8,0
6.5,0
7.1,0
7.9,0
8.6,0
9.4,0
10.2,0
11.5,0
12.3,0
13.8,0
14.6,0
15.9,0
17.2,0
18.5,0
20.1,0
22.4,0
25.0,0
28.6,0
32.1,0
37.4,0
44.0,0
56.2,0
19.8,1
27.5,1
35.2,1
41.0,1
46.8,1
52.4,1
59.1,1
66.0,1
74.5,1
83.2,1
94.0,1
108.5,1
124.0,1
142.6,1
165.0,1
189.4,1
215.0,1
248.2,1
286.0,1
324.5,1
368.0,1
412.4,1
465.0,1
520.0,1
590.0,1
645.0,1`
    }
  };

  return {
    SURVIVAL_PRESETS,
    ROC_PRESETS,
    parseSurvivalCSV,
    analyzeSurvivalCohort,
    parseRocCSV,
    evaluateThreshold,
    analyzeROC,
    calcSchoenfeldSampleSize,
    calcContinuousSampleSize
  };
})();

if (typeof window !== "undefined") {
  window.BiostatEngine = BiostatEngine;
}
