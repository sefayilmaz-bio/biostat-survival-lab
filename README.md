# SurvLab — Clinical Biostatistics Studio (Kaplan–Meier, Log-Rank, ROC/AUC & Trial Power)

**Live Demo:** [https://sefayilmaz-bio.github.io/biostat-survival-lab/](https://sefayilmaz-bio.github.io/biostat-survival-lab/)

SurvLab is a zero-dependency, client-side clinical biostatistics workbench combining three core biomedical statistical modules in one unified interface: time-to-event survival analysis (**Kaplan–Meier & Mantel–Haenszel Log-Rank**), diagnostic biomarker evaluation (**ROC/AUC & Youden's $J$ threshold optimization**), and clinical trial sample size & statistical power estimation (**Schoenfeld 1983 & Cohen's $d$**).

---

## Features

- **Module 1 — Kaplan–Meier Survival & Log-Rank Test**:
  - Product-limit survival curves $\hat{S}(t)$ with shaded **Greenwood log-log 95% confidence intervals** (matching R `survfit` default), censoring tick marks (`+`), and an aligned **Number at Risk** table rendered directly beneath the time axis.
  - Exact **Mantel–Haenszel Log-Rank** $\chi^2$ and two-sided $p$-value, **Peto Hazard Ratio (HR)** with 95% CI, median survival, and **Restricted Mean Survival Time (RMST)**.
  - Three clinical cohort presets: Phase III Immunotherapy vs. Chemotherapy ($n=60$), *BRCA1/2* Mutant vs. Wild-Type ($n=48$), and Cardiovascular Statin vs. Placebo ($n=56$).
- **Module 2 — ROC Curve, Hanley–McNeil AUC & Interactive Cut-off**:
  - Empirical ROC curve with trapezoidal **AUC**, **Hanley–McNeil (1982)** standard error and 95% CI, and Mann–Whitney $U$ null $p$-value ($H_0: \text{AUC} = 0.5$).
  - Interactive cut-off slider with one-click **Youden's $J$** optimal threshold snapping, live overlapping case/control histogram, and real-time $2 \times 2$ confusion matrix (`TP`, `FP`, `FN`, `TN`, Sensitivity, Specificity, PPV, NPV, Accuracy, F1, $LR^+$, $LR^-$).
  - Two biomarker presets: Pancreatic CA-19-9 ($n=56$) and hs-Troponin I for Acute MI ($n=52$).
- **Module 3 — Clinical Trial Sample Size & Power Curves**:
  - **Schoenfeld (1983)** event-driven survival sample size calculator ($D$ required events, total $N$, arm allocations $1:1$, $2:1$, $3:1$).
  - Two-sample continuous **Cohen's $d$** sample size mode and interactive **Power ($1 - \beta$) vs. Sample Size ($N$)** curve.
- **One-Click Exports**: Export Kaplan–Meier tables and ROC thresholds as `CSV` and publication-ready charts as `PNG`.

---

## Scientific Methodology & Equations

### 1. Kaplan–Meier Estimator & Greenwood Log-Log 95% Confidence Interval

At each ordered event time $t_i$ with $d_i$ events among $n_i$ subjects at risk:

$$\hat{S}(t) = \prod_{t_i \le t} \left(1 - \frac{d_i}{n_i}\right), \qquad \widehat{\text{Var}}\!\big(\hat{S}(t)\big) = \hat{S}(t)^2 \sum_{t_i \le t} \frac{d_i}{n_i (n_i - d_i)}$$

To guarantee confidence bounds stay strictly within $[0, 1]$, SurvLab uses the log-log transformation ($\text{SE}_{\ln(-\ln S)} = \sqrt{\sum d_i / (n_i(n_i-d_i))} / |\ln \hat{S}(t)|$):

$$\text{CI}_{95\%} = \left[\hat{S}(t)^{\exp(+1.96\,\text{SE}_{\ln(-\ln S)})},\; \hat{S}(t)^{\exp(-1.96\,\text{SE}_{\ln(-\ln S)})}\right]$$

### 2. Mantel–Haenszel Log-Rank Test & Peto Hazard Ratio

Summing observed ($O$), expected ($E_{1i} = n_{1i} d_i / n_i$), and hypergeometric variance $V_i = \frac{n_{1i} n_{2i} d_i (n_i - d_i)}{n_i^2 (n_i - 1)}$ across all unique event times:

$$\chi^2_{\text{LR}} = \frac{(O_1 - E_1)^2}{\sum_i V_i} \sim \chi^2_1, \qquad \widehat{\text{HR}} = \exp\!\left(\frac{O_2 - E_2}{\sum_i V_i}\right)$$

### 3. Hanley–McNeil (1982) ROC AUC Standard Error & Youden's $J$

With $n_1$ positive cases, $n_0$ negative controls, $Q_1 = \text{AUC}/(2 - \text{AUC})$, and $Q_2 = 2\,\text{AUC}^2/(1 + \text{AUC})$:

$$\text{SE}(\text{AUC}) = \sqrt{\frac{\text{AUC}(1 - \text{AUC}) + (n_1 - 1)(Q_1 - \text{AUC}^2) + (n_0 - 1)(Q_2 - \text{AUC}^2)}{n_1 n_0}}$$

$$J = \max_{c}\big(\text{Sensitivity}(c) + \text{Specificity}(c) - 1\big)$$

### 4. Schoenfeld (1983) Survival Trial Sample Size

For treatment allocation fraction $p = r / (1 + r)$, two-sided $\alpha$, power $1 - \beta$, expected hazard ratio $\text{HR}$, and overall event probability $P_{\text{event}}$:

$$D = \left\lceil \frac{(z_{1-\alpha/2} + z_{1-\beta})^2}{p(1 - p)(\ln \text{HR})^2} \right\rceil, \qquad N = \left\lceil \frac{D}{P_{\text{event}}} \right\rceil$$

---

## Running Locally

Open `index.html` directly or run a static local HTTP server:

```bash
python -m http.server 8000
```

## License

MIT License — developed by Sefa Yılmaz (`sefayilmaz-bio`).
