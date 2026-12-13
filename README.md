# Hospital Length-of-Stay Statistical Process Monitoring (SPC)

A statistical process control system for inpatient length of stay (LOS): control charts that tell a hospital whether a change in LOS is a real process shift (special cause) or normal day-to-day noise (common cause), and how quickly each chart type catches a real increase.

**Data:** [Microsoft Hospital Length of Stay dataset](https://github.com/microsoft/r-server-hospital-length-of-stay) with 100,000 inpatient admissions across 5 facilities in 2012. *This is synthetic data modeled on real hospital inpatient records.*
**Tools:** Python (pandas, NumPy, SciPy, Matplotlib).

```bash
pip install pandas numpy scipy matplotlib
python analysis.py        # downloads data on first run, writes figures/ and outputs/
```

## 1. X-bar and S charts (Phase I / Phase II)
Each day's admissions at Facility E (30,665 admissions in 2012) form one subgroup. Control limits were set on Jan–Jun (Phase I) and then used to monitor Jul–Dec (Phase II), the way a real SPC rollout works.

![xbar-s](figures/01_xbar_s_chart.png)

**Result:** mean LOS was stable at **5.16 days** with no out-of-control points in either phase. The S chart flagged 2 days of unusual variation, about what 3-sigma limits produce by chance over a year (≈ 1 false alarm/year per chart). **Conclusion:** LOS at this facility is in statistical control, so reducing it requires a process change, not reacting to individual "bad days".

## 2. p-chart for prolonged stays
![p-chart](figures/02_p_chart.png)

**14.9%** of admissions stayed longer than 7 days, with 2 signal days in 366.

## 3. EWMA and CUSUM charts
Shewhart charts miss small, sustained shifts. EWMA (λ = 0.2) and tabular CUSUM (k = 0.5σ, h = 4σ) accumulate evidence over time.

![ewma-cusum](figures/03_ewma_cusum.png)

## 4. Shift-detection study: which chart should the hospital use?
Patient-level data from Phase I was resampled with a deliberately added LOS increase, and I measured the average number of days until each chart signals (400 runs per scenario).

| LOS increase | Shewhart X-bar | EWMA | CUSUM |
|---|---|---|---|
| +0.1 day | 117.5 days | 51.3 | **33.7** |
| +0.2 day | 52.6 | 13.4 | **10.6** |
| +0.3 day | 20.3 | 6.5 | **5.9** |
| +0.5 day | 4.6 | 3.3 | **3.1** |

![detection](figures/05_detection_study.png)

**Result:** for a 0.2-day increase in LOS (≈ 17 extra bed-days per day at this facility), **CUSUM detects it about 5× faster than a standard X-bar chart** (10.6 vs 52.6 days). **Recommendation:** use CUSUM/EWMA for LOS monitoring and keep Shewhart charts for large, sudden changes.
*(With no shift, all three charts ran a similar ~130–160 days between false alarms; runs were capped at 200 days.)*

## 5. Analysis of Means (ANOM) across facilities
![anom](figures/04_anom.png)

| Facility | Mean LOS | Admissions | ANOM signal |
|---|---|---|---|
| A | 3.27 | 29,961 | below |
| B | 3.28 | 29,931 | below |
| C | 4.89 | 4,692 | above |
| D | 4.83 | 4,488 | above |
| E | 5.16 | 30,665 | above |

All five facilities differ significantly from the system average (α = 0.01). Facility E has the highest volume and the longest stays, so it is the priority for improvement (see the companion DMAIC project).

## Files
- `outputs/results.json`: all numbers in this README
- `outputs/detection_study.csv`, `outputs/anom_facilities.csv`
