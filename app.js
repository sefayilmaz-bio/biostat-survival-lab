/**
 * SurvLab — UI Controller & Biostatistics Canvas Renderers
 */
(() => {
  const {
    SURVIVAL_PRESETS,
    ROC_PRESETS,
    parseSurvivalCSV,
    analyzeSurvivalCohort,
    parseRocCSV,
    evaluateThreshold,
    analyzeROC,
    calcSchoenfeldSampleSize,
    calcContinuousSampleSize
  } = window.BiostatEngine;

  const state = {
    activeTab: "surv",
    survUnit: "Ay",
    survResult: null,
    kmPlotBounds: null,
    rocRows: [],
    rocUnit: "U/mL",
    rocResult: null,
    powerMode: "surv",
    powerResult: null
  };

  const el = {
    tabSurv: document.getElementById("tabSurv"),
    tabRoc: document.getElementById("tabRoc"),
    tabPower: document.getElementById("tabPower"),
    paneSurv: document.getElementById("paneSurv"),
    paneRoc: document.getElementById("paneRoc"),
    panePower: document.getElementById("panePower"),

    // Survival
    survPresetSelect: document.getElementById("survPresetSelect"),
    btnLoadSample: document.getElementById("btnLoadSample"),
    survCsvInput: document.getElementById("survCsvInput"),
    kmCountPill: document.getElementById("kmCountPill"),
    chkKmCi: document.getElementById("chkKmCi"),
    chkKmCensor: document.getElementById("chkKmCensor"),
    survAlert: document.getElementById("survAlert"),
    btnRunSurv: document.getElementById("btnRunSurv"),
    kpiLogRankP: document.getElementById("kpiLogRankP"),
    kpiLogRankChi: document.getElementById("kpiLogRankChi"),
    kpiHR: document.getElementById("kpiHR"),
    kpiHRCI: document.getElementById("kpiHRCI"),
    kpiMedian: document.getElementById("kpiMedian"),
    kpiMedianSub: document.getElementById("kpiMedianSub"),
    kpiRMST: document.getElementById("kpiRMST"),
    kpiRMSTDiff: document.getElementById("kpiRMSTDiff"),
    kmCanvas: document.getElementById("kmCanvas"),
    kmTooltip: document.getElementById("kmTooltip"),
    kmSummaryBody: document.getElementById("kmSummaryBody"),
    btnKmPNG: document.getElementById("btnKmPNG"),
    btnKmCSV: document.getElementById("btnKmCSV"),

    // ROC
    rocPresetSelect: document.getElementById("rocPresetSelect"),
    btnLoadRocSample: document.getElementById("btnLoadRocSample"),
    rocCsvInput: document.getElementById("rocCsvInput"),
    rocCountPill: document.getElementById("rocCountPill"),
    rocCutoffSlider: document.getElementById("rocCutoffSlider"),
    rocCutoffVal: document.getElementById("rocCutoffVal"),
    btnSnapYouden: document.getElementById("btnSnapYouden"),
    rocAlert: document.getElementById("rocAlert"),
    btnRunRoc: document.getElementById("btnRunRoc"),
    kpiAUC: document.getElementById("kpiAUC"),
    kpiAUCCI: document.getElementById("kpiAUCCI"),
    kpiRocP: document.getElementById("kpiRocP"),
    kpiRocZ: document.getElementById("kpiRocZ"),
    kpiYouden: document.getElementById("kpiYouden"),
    kpiYoudenJ: document.getElementById("kpiYoudenJ"),
    kpiSensSpec: document.getElementById("kpiSensSpec"),
    kpiAccF1: document.getElementById("kpiAccF1"),
    rocCanvas: document.getElementById("rocCanvas"),
    distCanvas: document.getElementById("distCanvas"),
    cmGrid: document.getElementById("cmGrid"),
    diagStats: document.getElementById("diagStats"),
    btnRocPNG: document.getElementById("btnRocPNG"),
    btnRocCSV: document.getElementById("btnRocCSV"),

    // Power
    pwrModeSurv: document.getElementById("pwrModeSurv"),
    pwrModeCont: document.getElementById("pwrModeCont"),
    hrWrap: document.getElementById("hrWrap"),
    dWrap: document.getElementById("dWrap"),
    eventRateWrap: document.getElementById("eventRateWrap"),
    pwrHR: document.getElementById("pwrHR"),
    pwrHRVal: document.getElementById("pwrHRVal"),
    pwrD: document.getElementById("pwrD"),
    pwrDVal: document.getElementById("pwrDVal"),
    pwrAlpha: document.getElementById("pwrAlpha"),
    pwrTarget: document.getElementById("pwrTarget"),
    pwrAlloc: document.getElementById("pwrAlloc"),
    pwrEventRate: document.getElementById("pwrEventRate"),
    kpiPwrPrimaryLbl: document.getElementById("kpiPwrPrimaryLbl"),
    kpiPwrPrimarySub: document.getElementById("kpiPwrPrimarySub"),
    kpiReqEvents: document.getElementById("kpiReqEvents"),
    kpiTotalN: document.getElementById("kpiTotalN"),
    kpiEventRateSub: document.getElementById("kpiEventRateSub"),
    kpiNTreat: document.getElementById("kpiNTreat"),
    kpiAllocSub: document.getElementById("kpiAllocSub"),
    kpiNCtrl: document.getElementById("kpiNCtrl"),
    kpiAlphaPowerSub: document.getElementById("kpiAlphaPowerSub"),
    powerCanvas: document.getElementById("powerCanvas"),
    btnPowerPNG: document.getElementById("btnPowerPNG")
  };

  function switchTab(tab) {
    state.activeTab = tab;
    el.tabSurv.classList.toggle("active", tab === "surv");
    el.tabRoc.classList.toggle("active", tab === "roc");
    el.tabPower.classList.toggle("active", tab === "power");
    el.tabSurv.setAttribute("aria-selected", String(tab === "surv"));
    el.tabRoc.setAttribute("aria-selected", String(tab === "roc"));
    el.tabPower.setAttribute("aria-selected", String(tab === "power"));
    el.paneSurv.classList.toggle("hidden", tab !== "surv");
    el.paneRoc.classList.toggle("hidden", tab !== "roc");
    el.panePower.classList.toggle("hidden", tab !== "power");

    if (tab === "roc" && !state.rocResult) loadRocPreset("ca199");
    if (tab === "power" && !state.powerResult) runPower();
  }

  function formatP(p) {
    if (p < 0.0001) return p.toExponential(2);
    return p.toFixed(4);
  }

  // =========================================================================
  // MODULE 1: KAPLAN-MEIER & LOG-RANK
  // =========================================================================

  function loadSurvivalPreset(key) {
    const p = SURVIVAL_PRESETS[key] || SURVIVAL_PRESETS.immuno;
    state.survUnit = p.unit;
    el.survCsvInput.value = p.csv;
    runSurvival();
  }

  function runSurvival() {
    const rows = parseSurvivalCSV(el.survCsvInput.value);
    el.kmCountPill.textContent = `${rows.length} hasta`;

    if (rows.length < 4) {
      el.survAlert.textContent = "En az 4 geçerli satır (süre, olay 0/1, grup) girin.";
      el.survAlert.classList.remove("hidden");
      return;
    }
    el.survAlert.classList.add("hidden");

    const res = analyzeSurvivalCohort(rows);
    state.survResult = res;
    if (!res) return;

    const g1 = res.groupNames[0];
    const g2 = res.groupNames[1];
    const km1 = res.groups[g1];
    const km2 = g2 ? res.groups[g2] : null;

    if (res.logRank) {
      el.kpiLogRankP.textContent = formatP(res.logRank.pValue);
      el.kpiLogRankP.style.color = res.logRank.pValue < 0.05 ? "#0f766e" : "#0f172a";
      el.kpiLogRankChi.textContent = `χ² = ${res.logRank.chi2.toFixed(2)} (df = 1)`;

      el.kpiHR.textContent = res.logRank.hr.toFixed(2);
      el.kpiHRCI.textContent = `%95 GA: ${res.logRank.hrLower.toFixed(2)} – ${res.logRank.hrUpper.toFixed(2)}`;
    } else {
      el.kpiLogRankP.textContent = "Tek Grup";
      el.kpiLogRankChi.textContent = "Karşılaştırma için 2. grup ekleyin";
      el.kpiHR.textContent = "—";
      el.kpiHRCI.textContent = "—";
    }

    const m1 = km1.median !== null ? `${km1.median.toFixed(1)}` : "NR";
    const m2 = km2 ? (km2.median !== null ? `${km2.median.toFixed(1)}` : "NR") : "";
    el.kpiMedian.textContent = km2 ? `${m1} vs ${m2} ${state.survUnit}` : `${m1} ${state.survUnit}`;
    el.kpiMedianSub.textContent = km2 ? `${g1} vs ${g2} (NR=Ulaşılmadı)` : g1;

    el.kpiRMST.textContent = km2 ? `${km1.rmst.toFixed(1)} vs ${km2.rmst.toFixed(1)}` : `${km1.rmst.toFixed(1)}`;
    el.kpiRMSTDiff.textContent = km2 ? `ΔRMST: ${(km2.rmst - km1.rmst >= 0 ? "+" : "")}${(km2.rmst - km1.rmst).toFixed(2)} ${state.survUnit}` : `τ = ${res.maxTime.toFixed(1)}`;

    renderKMCanvas(res);
    renderKMSummaryTable(res);
  }

  function renderKMCanvas(res) {
    const canvas = el.kmCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 102, right: 26, top: 32, bottom: 112 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const maxT = res.maxTime * 1.04;
    const xOf = (t) => pad.left + (t / maxT) * plotW;
    const yOf = (s) => pad.top + (1 - Math.max(0, Math.min(1, s))) * plotH;

    state.kmPlotBounds = { pad, plotW, plotH, maxT };

    // Grid
    ctx.strokeStyle = "#eef2f6";
    ctx.lineWidth = 1;
    [0, 0.25, 0.5, 0.75, 1.0].forEach(s => {
      const y = yOf(s);
      ctx.beginPath();
      ctx.moveTo(pad.left, y);
      ctx.lineTo(W - pad.right, y);
      ctx.stroke();

      ctx.fillStyle = "#64748b";
      ctx.font = "10.5px Consolas, monospace";
      ctx.textAlign = "right";
      ctx.fillText(s.toFixed(2), pad.left - 8, y + 3.5);
    });

    // 0.50 median survival reference line
    ctx.save();
    ctx.strokeStyle = "#94a3b8";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(pad.left, yOf(0.5));
    ctx.lineTo(W - pad.right, yOf(0.5));
    ctx.stroke();
    ctx.restore();

    // X-axis ticks (6 clean intervals)
    const nTicks = 5;
    const tickTimes = [];
    for (let i = 0; i <= nTicks; i++) {
      const t = (i / nTicks) * res.maxTime;
      tickTimes.push(t);
      const x = xOf(t);
      ctx.strokeStyle = "#f1f5f9";
      ctx.beginPath();
      ctx.moveTo(x, pad.top);
      ctx.lineTo(x, pad.top + plotH);
      ctx.stroke();

      ctx.fillStyle = "#475569";
      ctx.font = "10.5px Consolas, monospace";
      ctx.textAlign = "center";
      ctx.fillText(t.toFixed(t >= 10 ? 0 : 1), x, pad.top + plotH + 16);
    }

    const colors = [
      { stroke: "#be123c", fill: "rgba(190, 18, 60, 0.13)" },
      { stroke: "#1d4ed8", fill: "rgba(29, 78, 216, 0.13)" }
    ];

    // Draw CI bands first, then step curves, then censor marks
    if (el.chkKmCi.checked) {
      res.groupNames.forEach((gName, idx) => {
        const km = res.groups[gName];
        const col = colors[idx % 2];
        const pts = km.curve;

        ctx.fillStyle = col.fill;
        ctx.beginPath();
        // Upper step boundary left->right
        ctx.moveTo(xOf(pts[0].time), yOf(pts[0].upper));
        for (let i = 1; i < pts.length; i++) {
          ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].upper));
          ctx.lineTo(xOf(pts[i].time), yOf(pts[i].upper));
        }
        // Lower step boundary right->left
        for (let i = pts.length - 1; i >= 1; i--) {
          ctx.lineTo(xOf(pts[i].time), yOf(pts[i].lower));
          ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].lower));
        }
        ctx.lineTo(xOf(pts[0].time), yOf(pts[0].lower));
        ctx.closePath();
        ctx.fill();
      });
    }

    res.groupNames.forEach((gName, idx) => {
      const km = res.groups[gName];
      const col = colors[idx % 2];
      const pts = km.curve;

      ctx.strokeStyle = col.stroke;
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      ctx.moveTo(xOf(pts[0].time), yOf(pts[0].surv));
      for (let i = 1; i < pts.length; i++) {
        ctx.lineTo(xOf(pts[i].time), yOf(pts[i - 1].surv));
        ctx.lineTo(xOf(pts[i].time), yOf(pts[i].surv));
      }
      ctx.stroke();

      if (el.chkKmCensor.checked) {
        ctx.strokeStyle = col.stroke;
        ctx.lineWidth = 1.6;
        for (const cp of km.censoredPoints) {
          const cx = xOf(cp.time);
          const cy = yOf(cp.surv);
          ctx.beginPath();
          ctx.moveTo(cx - 3.5, cy);
          ctx.lineTo(cx + 3.5, cy);
          ctx.moveTo(cx, cy - 3.5);
          ctx.lineTo(cx, cy + 3.5);
          ctx.stroke();
        }
      }
    });

    // Axes frame
    ctx.strokeStyle = "#94a3b8";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, plotW, plotH);

    // Axis titles & Legend
    ctx.fillStyle = "#334155";
    ctx.font = "600 11px Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(`Takip Süresi (${state.survUnit})`, pad.left + plotW / 2, pad.top + plotH + 34);

    ctx.save();
    ctx.translate(16, pad.top + plotH / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText("Sağkalım Olasılığı S(t)", 0, 0);
    ctx.restore();

    // Top Legend
    ctx.textAlign = "left";
    ctx.font = "700 11px Segoe UI, sans-serif";
    let lx = pad.left;
    res.groupNames.forEach((gName, idx) => {
      const col = colors[idx % 2];
      ctx.fillStyle = col.stroke;
      ctx.fillText(`━━ ${gName} (n=${res.groups[gName].nTotal})`, lx, 19);
      lx += 190;
    });

    if (res.logRank) {
      ctx.textAlign = "right";
      ctx.fillStyle = "#0f172a";
      ctx.font = "700 11px Consolas, monospace";
      ctx.fillText(`Log-Rank p = ${formatP(res.logRank.pValue)}  |  HR = ${res.logRank.hr.toFixed(2)}`, W - pad.right, 19);
    }

    // Number at Risk aligned table underneath X-axis
    const riskTopY = pad.top + plotH + 56;
    ctx.fillStyle = "#0f172a";
    ctx.font = "700 10.5px Segoe UI, sans-serif";
    ctx.textAlign = "left";
    ctx.fillText("Risk Altındaki Hasta (No. at Risk)", pad.left, riskTopY - 10);

    ctx.strokeStyle = "#e2e8f0";
    ctx.beginPath();
    ctx.moveTo(pad.left, riskTopY - 4);
    ctx.lineTo(W - pad.right, riskTopY - 4);
    ctx.stroke();

    res.groupNames.forEach((gName, idx) => {
      const yRow = riskTopY + 12 + idx * 18;
      const col = colors[idx % 2];
      ctx.fillStyle = col.stroke;
      ctx.font = "700 10.5px Segoe UI, sans-serif";
      ctx.textAlign = "right";
      let labelTxt = gName;
      while (ctx.measureText(labelTxt).width > pad.left - 24 && labelTxt.length > 3) {
        labelTxt = labelTxt.slice(0, -1);
      }
      if (labelTxt !== gName) labelTxt = labelTxt.slice(0, -1) + "…";
      ctx.fillText(labelTxt, pad.left - 16, yRow);

      ctx.fillStyle = "#334155";
      ctx.font = "10.5px Consolas, monospace";
      ctx.textAlign = "center";
      for (const t of tickTimes) {
        const atRisk = res.groups[gName].atRiskAt(t);
        ctx.fillText(String(atRisk), xOf(t), yRow);
      }
    });
  }

  function renderKMSummaryTable(res) {
    el.kmSummaryBody.innerHTML = res.groupNames.map((gName, idx) => {
      const km = res.groups[gName];
      let exp = "—";
      if (res.logRank) {
        exp = idx === 0 ? res.logRank.E1.toFixed(1) : res.logRank.E2.toFixed(1);
      }
      const medTxt = km.median !== null ? `${km.median.toFixed(1)} ${state.survUnit}` : "Ulaşılmadı (NR)";
      const ciL = km.medianLower !== null ? km.medianLower.toFixed(1) : "NR";
      const ciU = km.medianUpper !== null ? km.medianUpper.toFixed(1) : "NR";
      return `
        <tr>
          <td><strong>${escapeHtml(gName)}</strong></td>
          <td>${km.nTotal}</td>
          <td>${km.totalEvents}</td>
          <td>${km.totalCensored}</td>
          <td>${exp}</td>
          <td>${medTxt} (${ciL} – ${ciU})</td>
          <td>${km.rmst.toFixed(2)} ${state.survUnit}</td>
        </tr>
      `;
    }).join("");
  }

  // Hover tooltip on KM canvas
  el.kmCanvas.addEventListener("mousemove", (evt) => {
    const res = state.survResult;
    const b = state.kmPlotBounds;
    if (!res || !b) return;
    const rect = el.kmCanvas.getBoundingClientRect();
    const mx = (evt.clientX - rect.left) * (el.kmCanvas.width / rect.width);
    const my = (evt.clientY - rect.top) * (el.kmCanvas.height / rect.height);
    if (mx < b.pad.left || mx > b.pad.left + b.plotW || my < b.pad.top || my > b.pad.top + b.plotH) {
      el.kmTooltip.classList.add("hidden");
      return;
    }
    const t = Math.max(0, ((mx - b.pad.left) / b.plotW) * b.maxT);
    const lines = [`<strong>t = ${t.toFixed(1)} ${state.survUnit}</strong>`];
    for (const gName of res.groupNames) {
      const pts = res.groups[gName].curve;
      let pt = pts[0];
      for (const p of pts) {
        if (p.time <= t) pt = p;
        else break;
      }
      const nRisk = res.groups[gName].atRiskAt(t);
      lines.push(`${escapeHtml(gName)}: S=${(pt.surv * 100).toFixed(1)}% (n=${nRisk})`);
    }
    el.kmTooltip.innerHTML = lines.join("<br>");
    el.kmTooltip.style.left = `${Math.min(rect.width - 210, Math.max(8, evt.clientX - rect.left + 12))}px`;
    el.kmTooltip.style.top = `${Math.max(8, evt.clientY - rect.top - 52)}px`;
    el.kmTooltip.classList.remove("hidden");
  });

  el.kmCanvas.addEventListener("mouseleave", () => el.kmTooltip.classList.add("hidden"));

  // =========================================================================
  // MODULE 2: ROC / AUC & THRESHOLD OPTIMIZATION
  // =========================================================================

  function loadRocPreset(key) {
    const p = ROC_PRESETS[key] || ROC_PRESETS.ca199;
    state.rocUnit = p.unit;
    el.rocCsvInput.value = p.csv;
    runROC();
  }

  function runROC() {
    const rows = parseRocCSV(el.rocCsvInput.value);
    state.rocRows = rows;
    el.rocCountPill.textContent = `${rows.length} olgu`;

    const res = analyzeROC(rows);
    if (!res) {
      el.rocAlert.textContent = "En az bir Pozitif (1) ve bir Negatif (0) olgu içeren geçerli satırlar girin.";
      el.rocAlert.classList.remove("hidden");
      return;
    }
    el.rocAlert.classList.add("hidden");
    state.rocResult = res;

    el.rocCutoffSlider.min = res.minVal.toFixed(2);
    el.rocCutoffSlider.max = res.maxVal.toFixed(2);
    el.rocCutoffSlider.step = "0.01";
    el.rocCutoffSlider.value = res.bestYouden.cutoff.toFixed(2);

    el.kpiAUC.textContent = `${res.auc.toFixed(3)}`;
    el.kpiAUCCI.textContent = `%95 GA: ${res.ciLower.toFixed(3)} – ${res.ciUpper.toFixed(3)} (SE ${res.se.toFixed(3)})`;
    el.kpiRocP.textContent = formatP(res.pValue);
    el.kpiRocZ.textContent = `Mann–Whitney z = ${res.zStat.toFixed(2)}`;
    el.kpiYouden.textContent = `${res.bestYouden.cutoff.toFixed(1)} ${state.rocUnit}`;
    el.kpiYoudenJ.textContent = `J = ${res.bestYouden.youden.toFixed(3)} (Sens ${(res.bestYouden.sens * 100).toFixed(0)}%, Spec ${(res.bestYouden.spec * 100).toFixed(0)}%)`;

    updateRocThreshold();
  }

  function updateRocThreshold() {
    const res = state.rocResult;
    if (!res) return;
    const cutoff = parseFloat(el.rocCutoffSlider.value);
    el.rocCutoffVal.textContent = `${cutoff.toFixed(1)} ${state.rocUnit}`;

    const ev = evaluateThreshold(state.rocRows, cutoff);
    el.kpiSensSpec.textContent = `${(ev.sens * 100).toFixed(1)}% / ${(ev.spec * 100).toFixed(1)}%`;
    el.kpiAccF1.textContent = `Doğruluk: ${(ev.acc * 100).toFixed(1)}% · F1: ${ev.f1.toFixed(2)}`;

    renderROCCanvas(res, ev);
    renderDistCanvas(res, cutoff);
    renderConfusionMatrix(ev);
  }

  function renderROCCanvas(res, ev) {
    const canvas = el.rocCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 48, right: 20, top: 24, bottom: 40 };
    const size = Math.min(W - pad.left - pad.right, H - pad.top - pad.bottom);

    const xOf = (fpr) => pad.left + fpr * size;
    const yOf = (tpr) => pad.top + (1 - tpr) * size;

    // Grid
    ctx.strokeStyle = "#eef2f6";
    ctx.lineWidth = 1;
    [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach(v => {
      ctx.beginPath(); ctx.moveTo(xOf(v), pad.top); ctx.lineTo(xOf(v), pad.top + size); ctx.stroke();
      ctx.beginPath(); ctx.moveTo(pad.left, yOf(v)); ctx.lineTo(pad.left + size, yOf(v)); ctx.stroke();

      ctx.fillStyle = "#64748b";
      ctx.font = "10px Consolas, monospace";
      ctx.textAlign = "center";
      ctx.fillText(v.toFixed(1), xOf(v), pad.top + size + 14);
      ctx.textAlign = "right";
      ctx.fillText(v.toFixed(1), pad.left - 7, yOf(v) + 3.5);
    });

    // Diagonal chance line
    ctx.save();
    ctx.strokeStyle = "#94a3b8";
    ctx.setLineDash([4, 4]);
    ctx.beginPath();
    ctx.moveTo(xOf(0), yOf(0));
    ctx.lineTo(xOf(1), yOf(1));
    ctx.stroke();
    ctx.restore();

    // Shaded AUC region
    ctx.fillStyle = "rgba(29, 78, 216, 0.13)";
    ctx.beginPath();
    ctx.moveTo(xOf(0), yOf(0));
    res.points.forEach(p => ctx.lineTo(xOf(p.fpr), yOf(p.sens)));
    ctx.lineTo(xOf(1), yOf(0));
    ctx.closePath();
    ctx.fill();

    // ROC Curve line
    ctx.strokeStyle = "#1d4ed8";
    ctx.lineWidth = 2.6;
    ctx.beginPath();
    res.points.forEach((p, idx) => {
      if (idx === 0) ctx.moveTo(xOf(p.fpr), yOf(p.sens));
      else ctx.lineTo(xOf(p.fpr), yOf(p.sens));
    });
    ctx.stroke();

    // Optimal Youden point (teal)
    ctx.fillStyle = "#0f766e";
    ctx.beginPath();
    ctx.arc(xOf(res.bestYouden.fpr), yOf(res.bestYouden.sens), 5.5, 0, Math.PI * 2);
    ctx.fill();

    // Live slider threshold dot (crimson)
    ctx.fillStyle = "#be123c";
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    ctx.arc(xOf(ev.fpr), yOf(ev.sens), 6, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();

    ctx.strokeStyle = "#94a3b8";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, size, size);

    ctx.fillStyle = "#0f172a";
    ctx.font = "700 11px Consolas, monospace";
    ctx.textAlign = "right";
    ctx.fillText(`AUC = ${res.auc.toFixed(3)}`, pad.left + size - 8, pad.top + size - 12);

    ctx.fillStyle = "#475569";
    ctx.font = "600 10.5px Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText("1 − Özgüllük (Yanlış Pozitif Oranı)", pad.left + size / 2, H - 7);
  }

  function renderDistCanvas(res, cutoff) {
    const canvas = el.distCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 42, right: 18, top: 26, bottom: 40 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const bins = 14;
    const minV = res.minVal;
    const maxV = res.maxVal + 1e-6;
    const binW = (maxV - minV) / bins;

    const negCounts = new Array(bins).fill(0);
    const posCounts = new Array(bins).fill(0);
    for (const v of res.negVals) {
      const idx = Math.min(bins - 1, Math.floor((v - minV) / binW));
      negCounts[idx]++;
    }
    for (const v of res.posVals) {
      const idx = Math.min(bins - 1, Math.floor((v - minV) / binW));
      posCounts[idx]++;
    }

    const maxCnt = Math.max(1, ...negCounts, ...posCounts);
    const colW = plotW / bins;

    for (let i = 0; i < bins; i++) {
      const x = pad.left + i * colW;
      const hNeg = (negCounts[i] / maxCnt) * plotH;
      const hPos = (posCounts[i] / maxCnt) * plotH;

      ctx.fillStyle = "rgba(29, 78, 216, 0.45)";
      ctx.fillRect(x + 2, pad.top + plotH - hNeg, colW * 0.48, hNeg);

      ctx.fillStyle = "rgba(190, 18, 60, 0.48)";
      ctx.fillRect(x + colW * 0.48, pad.top + plotH - hPos, colW * 0.48, hPos);
    }

    // Cutoff vertical dashed line
    const cutX = pad.left + ((cutoff - minV) / (maxV - minV)) * plotW;
    ctx.save();
    ctx.strokeStyle = "#0f766e";
    ctx.lineWidth = 2.2;
    ctx.setLineDash([5, 4]);
    ctx.beginPath();
    ctx.moveTo(cutX, pad.top);
    ctx.lineTo(cutX, pad.top + plotH);
    ctx.stroke();
    ctx.fillStyle = "#0f766e";
    ctx.font = "700 10.5px Consolas, monospace";
    ctx.textAlign = cutX > W * 0.68 ? "right" : "left";
    ctx.fillText(`Eşik ${cutoff.toFixed(1)}`, cutX > W * 0.68 ? cutX - 5 : cutX + 5, pad.top + 13);
    ctx.restore();

    ctx.strokeStyle = "#94a3b8";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, plotW, plotH);

    // X ticks
    ctx.fillStyle = "#64748b";
    ctx.font = "10px Consolas, monospace";
    ctx.textAlign = "center";
    for (let i = 0; i <= 4; i++) {
      const v = minV + (i / 4) * (maxV - minV);
      ctx.fillText(v.toFixed(0), pad.left + (i / 4) * plotW, pad.top + plotH + 15);
    }

    ctx.font = "600 10.5px Segoe UI, sans-serif";
    ctx.textAlign = "left";
    ctx.fillStyle = "#1d4ed8"; ctx.fillText(`■ Kontrol (n=${res.nNeg})`, pad.left, 16);
    ctx.fillStyle = "#be123c"; ctx.fillText(`■ Hasta (n=${res.nPos})`, pad.left + 125, 16);
  }

  function renderConfusionMatrix(ev) {
    el.cmGrid.innerHTML = `
      <div class="cm-cell cm-tp"><span>Doğru Pozitif (TP)</span><strong>${ev.tp}</strong></div>
      <div class="cm-cell cm-fp"><span>Yanlış Pozitif (FP)</span><strong>${ev.fp}</strong></div>
      <div class="cm-cell cm-fn"><span>Yanlış Negatif (FN)</span><strong>${ev.fn}</strong></div>
      <div class="cm-cell cm-tn"><span>Doğru Negatif (TN)</span><strong>${ev.tn}</strong></div>
    `;

    const lrP = Number.isFinite(ev.lrPos) ? ev.lrPos.toFixed(2) : "∞";
    const lrN = Number.isFinite(ev.lrNeg) ? ev.lrNeg.toFixed(2) : "∞";
    el.diagStats.innerHTML = `
      <div class="diag-tile"><span>Duyarlılık (Sens.)</span><strong>${(ev.sens * 100).toFixed(1)}%</strong></div>
      <div class="diag-tile"><span>Özgüllük (Spec.)</span><strong>${(ev.spec * 100).toFixed(1)}%</strong></div>
      <div class="diag-tile"><span>Youden J İndeksi</span><strong>${ev.youden.toFixed(3)}</strong></div>
      <div class="diag-tile"><span>Poz. Öngörü (PPV)</span><strong>${(ev.ppv * 100).toFixed(1)}%</strong></div>
      <div class="diag-tile"><span>Neg. Öngörü (NPV)</span><strong>${(ev.npv * 100).toFixed(1)}%</strong></div>
      <div class="diag-tile"><span>LR+ / LR−</span><strong>${lrP} / ${lrN}</strong></div>
    `;
  }

  // =========================================================================
  // MODULE 3: SCHOENFELD & COHEN'S D POWER / SAMPLE SIZE
  // =========================================================================

  function setPowerMode(mode) {
    state.powerMode = mode;
    el.pwrModeSurv.classList.toggle("active", mode === "surv");
    el.pwrModeCont.classList.toggle("active", mode === "cont");
    el.hrWrap.classList.toggle("hidden", mode !== "surv");
    el.dWrap.classList.toggle("hidden", mode !== "cont");
    el.eventRateWrap.classList.toggle("hidden", mode !== "surv");
    runPower();
  }

  function runPower() {
    const alpha = parseFloat(el.pwrAlpha.value) || 0.05;
    const targetPower = parseFloat(el.pwrTarget.value) || 0.80;
    const alloc = parseFloat(el.pwrAlloc.value) || 1;

    let res;
    if (state.powerMode === "surv") {
      const hr = parseFloat(el.pwrHR.value) || 0.65;
      const eventRate = Math.max(0.1, Math.min(1.0, parseFloat(el.pwrEventRate.value) || 0.70));
      el.pwrHRVal.textContent = hr.toFixed(2);
      res = calcSchoenfeldSampleSize(hr, alpha, targetPower, alloc, eventRate);
      if (!res) return;

      el.kpiPwrPrimaryLbl.textContent = "Gereken Olay Sayısı (D)";
      el.kpiPwrPrimarySub.textContent = "Schoenfeld (1983) formülü";
      el.kpiReqEvents.textContent = String(res.reqEvents);
      el.kpiTotalN.textContent = String(res.totalN);
      el.kpiEventRateSub.textContent = `Olay oranı: %${Math.round(eventRate * 100)}`;
    } else {
      const d = parseFloat(el.pwrD.value) || 0.50;
      el.pwrDVal.textContent = d.toFixed(2);
      res = calcContinuousSampleSize(d, alpha, targetPower, alloc);
      el.kpiPwrPrimaryLbl.textContent = "Etki Büyüklüğü (Cohen's d)";
      el.kpiPwrPrimarySub.textContent = "Standartlaştırılmış ortalama farkı";
      el.kpiReqEvents.textContent = d.toFixed(2);
      el.kpiTotalN.textContent = String(res.totalN);
      el.kpiEventRateSub.textContent = "Çift yönlü t-testi yaklaşımı";
    }

    el.kpiNTreat.textContent = String(res.nTreat);
    el.kpiNCtrl.textContent = String(res.nCtrl);
    el.kpiAllocSub.textContent = `Dağıtım ${alloc}:1`;
    el.kpiAlphaPowerSub.textContent = `α = ${alpha} · Güç = %${Math.round(targetPower * 100)}`;
    state.powerResult = res;

    renderPowerCanvas(res, targetPower);
  }

  function renderPowerCanvas(res, targetPower) {
    const canvas = el.powerCanvas;
    const ctx = canvas.getContext("2d");
    const W = canvas.width;
    const H = canvas.height;

    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, W, H);

    const pad = { left: 56, right: 24, top: 28, bottom: 42 };
    const plotW = W - pad.left - pad.right;
    const plotH = H - pad.top - pad.bottom;

    const pts = res.curve;
    const minN = pts[0].n;
    const maxN = pts[pts.length - 1].n;

    const xOf = (n) => pad.left + ((n - minN) / Math.max(1, maxN - minN)) * plotW;
    const yOf = (p) => pad.top + (1 - p) * plotH;

    // Grid
    ctx.strokeStyle = "#eef2f6";
    ctx.lineWidth = 1;
    [0, 0.2, 0.4, 0.6, 0.8, 1.0].forEach(p => {
      const y = yOf(p);
      ctx.beginPath(); ctx.moveTo(pad.left, y); ctx.lineTo(W - pad.right, y); ctx.stroke();
      ctx.fillStyle = "#64748b";
      ctx.font = "10.5px Consolas, monospace";
      ctx.textAlign = "right";
      ctx.fillText(`${Math.round(p * 100)}%`, pad.left - 8, y + 3.5);
    });

    // Target Power & Required N crosshairs
    const tx = xOf(res.totalN);
    const ty = yOf(targetPower);
    ctx.save();
    ctx.strokeStyle = "#0f766e";
    ctx.setLineDash([5, 4]);
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    ctx.moveTo(pad.left, ty);
    ctx.lineTo(tx, ty);
    ctx.lineTo(tx, pad.top + plotH);
    ctx.stroke();
    ctx.restore();

    // Power curve
    ctx.strokeStyle = "#1d4ed8";
    ctx.lineWidth = 2.8;
    ctx.beginPath();
    pts.forEach((pt, idx) => {
      if (idx === 0) ctx.moveTo(xOf(pt.n), yOf(pt.power));
      else ctx.lineTo(xOf(pt.n), yOf(pt.power));
    });
    ctx.stroke();

    // Target dot
    ctx.fillStyle = "#be123c";
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.arc(tx, ty, 6, 0, Math.PI * 2);
    ctx.fill();
    ctx.stroke();

    const badgeTxt = `N = ${res.totalN} (%${Math.round(targetPower * 100)} güç)`;
    ctx.font = "700 11px Consolas, monospace";
    const tw = ctx.measureText(badgeTxt).width + 14;
    const placeLeft = tx > pad.left + tw + 20;
    const bx = placeLeft ? tx - tw - 10 : tx + 10;
    const by = Math.max(pad.top + 6, ty - 26);
    ctx.fillStyle = "rgba(255, 255, 255, 0.92)";
    ctx.strokeStyle = "#cbd5e1";
    ctx.lineWidth = 1;
    ctx.fillRect(bx, by, tw, 20);
    ctx.strokeRect(bx, by, tw, 20);
    ctx.fillStyle = "#0f172a";
    ctx.textAlign = "left";
    ctx.fillText(badgeTxt, bx + 7, by + 13.5);

    ctx.strokeStyle = "#94a3b8";
    ctx.lineWidth = 1.2;
    ctx.strokeRect(pad.left, pad.top, plotW, plotH);

    // X ticks
    ctx.fillStyle = "#64748b";
    ctx.font = "10.5px Consolas, monospace";
    ctx.textAlign = "center";
    for (let i = 0; i <= 5; i++) {
      const n = Math.round(minN + (i / 5) * (maxN - minN));
      ctx.fillText(String(n), xOf(n), pad.top + plotH + 16);
    }

    ctx.fillStyle = "#334155";
    ctx.font = "600 11px Segoe UI, sans-serif";
    ctx.fillText("Toplam Örneklem Büyüklüğü (N)", pad.left + plotW / 2, H - 7);
  }

  // =========================================================================
  // HELPERS & EXPORTS
  // =========================================================================

  function escapeHtml(s) {
    return String(s).replace(/[&<>"']/g, ch => (
      { "&": "&amp;", "<": "&lt;", ">": "&gt;", "\"": "&quot;", "'": "&#39;" }[ch]
    ));
  }

  function downloadFile(content, filename, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  function downloadCanvasPNG(canvas, filename) {
    const link = document.createElement("a");
    link.download = filename;
    link.href = canvas.toDataURL("image/png");
    document.body.appendChild(link);
    link.click();
    link.remove();
  }

  // Event wiring
  el.tabSurv.addEventListener("click", () => switchTab("surv"));
  el.tabRoc.addEventListener("click", () => switchTab("roc"));
  el.tabPower.addEventListener("click", () => switchTab("power"));

  el.btnLoadSample.addEventListener("click", () => loadSurvivalPreset(el.survPresetSelect.value));
  el.survPresetSelect.addEventListener("change", () => loadSurvivalPreset(el.survPresetSelect.value));
  el.chkKmCi.addEventListener("change", () => { if (state.survResult) renderKMCanvas(state.survResult); });
  el.chkKmCensor.addEventListener("change", () => { if (state.survResult) renderKMCanvas(state.survResult); });
  el.btnRunSurv.addEventListener("click", runSurvival);

  el.btnKmPNG.addEventListener("click", () => downloadCanvasPNG(el.kmCanvas, "survlab_kaplan_meier.png"));
  el.btnKmCSV.addEventListener("click", () => {
    const res = state.survResult;
    if (!res) return;
    let csv = "Group,Time,At_Risk,Events,Censored,Survival_Prob,Lower_95CI,Upper_95CI\n";
    for (const gName of res.groupNames) {
      for (const pt of res.groups[gName].curve) {
        csv += `"${gName}",${pt.time},${pt.nRisk},${pt.d},${pt.c},${pt.surv.toFixed(4)},${pt.lower.toFixed(4)},${pt.upper.toFixed(4)}\n`;
      }
    }
    downloadFile(csv, "survlab_kaplan_meier.csv", "text/csv;charset=utf-8");
  });

  el.btnLoadRocSample.addEventListener("click", () => loadRocPreset(el.rocPresetSelect.value));
  el.rocPresetSelect.addEventListener("change", () => loadRocPreset(el.rocPresetSelect.value));
  el.rocCutoffSlider.addEventListener("input", updateRocThreshold);
  el.btnSnapYouden.addEventListener("click", () => {
    if (!state.rocResult) return;
    el.rocCutoffSlider.value = state.rocResult.bestYouden.cutoff.toFixed(2);
    updateRocThreshold();
  });
  el.btnRunRoc.addEventListener("click", runROC);
  el.btnRocPNG.addEventListener("click", () => downloadCanvasPNG(el.rocCanvas, "survlab_roc_curve.png"));
  el.btnRocCSV.addEventListener("click", () => {
    const res = state.rocResult;
    if (!res) return;
    let csv = `# AUC,${res.auc.toFixed(4)},SE,${res.se.toFixed(4)},95CI_Low,${res.ciLower.toFixed(4)},95CI_High,${res.ciUpper.toFixed(4)}\n`;
    csv += "Cutoff,FPR,Sensitivity,Specificity,Youden_J,TP,FP,FN,TN\n";
    csv += res.points.map(p => `${p.cutoff.toFixed(3)},${p.fpr.toFixed(4)},${p.sens.toFixed(4)},${p.spec.toFixed(4)},${p.youden.toFixed(4)},${p.tp},${p.fp},${p.fn},${p.tn}`).join("\n");
    downloadFile(csv, "survlab_roc_curve.csv", "text/csv;charset=utf-8");
  });

  el.pwrModeSurv.addEventListener("click", () => setPowerMode("surv"));
  el.pwrModeCont.addEventListener("click", () => setPowerMode("cont"));
  el.pwrHR.addEventListener("input", runPower);
  el.pwrD.addEventListener("input", runPower);
  el.pwrAlpha.addEventListener("change", runPower);
  el.pwrTarget.addEventListener("change", runPower);
  el.pwrAlloc.addEventListener("change", runPower);
  el.pwrEventRate.addEventListener("input", runPower);
  el.btnPowerPNG.addEventListener("click", () => downloadCanvasPNG(el.powerCanvas, "survlab_power_curve.png"));

  // Initial load
  loadSurvivalPreset("immuno");
})();
