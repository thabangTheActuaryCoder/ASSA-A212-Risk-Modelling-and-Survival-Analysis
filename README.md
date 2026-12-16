<p align="center">
  <img alt="Khalanga — The Actuary Coder Crest" src="./style/logos/khalanga-crest.png" width="190" />
</p>

<h1 align="center">ASSA Subject A212 — Risk Modelling &amp; Survival Analysis</h1>

<p align="center">
  <strong>Khalanga — The Actuary Coder</strong> · Complete Intermediate Technical Study Notes, Formal Proofs, Visual Diagrams, R Paper B Reference, Python Labs &amp; Beamer Slides · <strong>Actuarial Society of South Africa (ASSA)</strong>
</p>

<p align="center">
  <a href="https://thabangtheactuarycoder.github.io/ASSA-A212-Risk-Modelling-and-Survival-Analysis/"><img src="https://img.shields.io/badge/Course%20Notes%20%26%20Slides-Read%20Online-C31330?style=flat-square" alt="Read Online" /></a>
  <img src="https://img.shields.io/badge/ASSA%20Syllabus-2027%20A212%20(CS2A%20%2B%20CS2B)-4E5A7A?style=flat-square" alt="ASSA 2027 Syllabus" />
  <img src="https://img.shields.io/badge/Stack-Quarto%20%7C%20LaTeX%20%7C%20R%20%7C%20Python-1B7A78?style=flat-square" alt="Stack" />
  <a href="./LICENSE"><img src="https://img.shields.io/badge/License-MIT-C98A2B?style=flat-square" alt="MIT License" /></a>
</p>

<p align="center">
  <em>&ldquo;All models are wrong, but some are useful.&rdquo;</em> &mdash; George E. P. Box
</p>

---

Complete Quarto Book and LaTeX Beamer lecture slide suite for **ASSA Subject A212 — Risk Modelling and Survival Analysis**, aligned 100% to the **2027 ASSA Syllabus** (Paper A / CS2A, 3h 20m online + Paper B / CS2B, 1h 50m R-based practical modelling), the **ActEd CS2 CMP (Chapters 1–20)**, **CS2B R Refresher**, and **2019–2025 CS2A/CS2B Examiners' Reports**.

- **Interactive Study Notes (GitHub Pages):** https://thabangtheactuarycoder.github.io/ASSA-A212-Risk-Modelling-and-Survival-Analysis/
- **Compiled Lecture Slides (PDF):** [`pdf/`](./pdf/)
- **LaTeX Slide Sources:** [`slides/`](./slides/)
- **Quarto Book Sources:** [`notes/`](./notes/)

## ASSA A212 Syllabus Alignment & CS2 CMP Crosswalk

| Deck | Part | 2027 ASSA Syllabus | CS2 CMP | Chapter | Slides PDF |
| :--- | :--- | :--- | :--- | :--- | :---: |
| `L01_Loss_Distributions_Compound` | Part I: Risk Modelling Distributions (20%) | 1.1 – 1.2 | Ch. 13 – 15 | Loss Distributions, Deductibles, Reinsurance & Compound Models | [PDF](./pdf/L01_Loss_Distributions_Compound.pdf) |
| `L02_Copulas_EVT` | Part I: Risk Modelling Distributions (20%) | 1.3 – 1.4 | Ch. 16 – 17 | Copulas & Extreme Value Theory (GEV / GPD) | [PDF](./pdf/L02_Copulas_EVT.pdf) |
| `L03_Time_Series_ARIMA` | Part II: Time Series (20%) | 2.1 – 2.2 | Ch. 18 – 19 | Stationary & Integrated Time Series (AR, MA, ARMA, ARIMA, VAR) | [PDF](./pdf/L03_Time_Series_ARIMA.pdf) |
| `L04_Markov_Chains_NCD` | Part III: Stochastic Processes (25%) | 3.1 – 3.2 | Ch. 1 – 2 | Discrete-Time Markov Chains & Experience Rating (NCD) | [PDF](./pdf/L04_Markov_Chains_NCD.pdf) |
| `L05_Markov_Processes_Kolmogorov` | Part III: Stochastic Processes (25%) | 3.3 | Ch. 3 | Continuous-Time Markov Processes & Kolmogorov Equations | [PDF](./pdf/L05_Markov_Processes_Kolmogorov.pdf) |
| `L06_Survival_KM_Cox` | Part IV: Survival Models (25%) | 4.1 – 4.2 | Ch. 4 – 7 | Survival Models, Censoring, Kaplan–Meier, Nelson–Aalen & Cox PH | [PDF](./pdf/L06_Survival_KM_Cox.pdf) |
| `L07_Exposed_to_Risk_Census` | Part IV: Survival Models (25%) | 4.3 – 4.4 | Ch. 8 – 9 | Exposed-to-Risk, Binomial/Poisson Models & Census Approximations | [PDF](./pdf/L07_Exposed_to_Risk_Census.pdf) |
| `L08_Graduation_Mortality_Projection` | Part IV: Survival Models (25%) | 4.5 – 4.6 | Ch. 10 – 12 | Graduation, Statistical Tests & Mortality Projection (Lee–Carter) | [PDF](./pdf/L08_Graduation_Mortality_Projection.pdf) |
| `L09_Machine_Learning` | Part V: Machine Learning (10%) | 5.1 | Ch. 20 | Machine Learning: Bias–Variance, Regularisation, Trees & Clustering | [PDF](./pdf/L09_Machine_Learning.pdf) |
| `L10_Past_Papers_Paper_B` | Part VI: Past-Paper & Exam Mastery | All (CS2A + CS2B) | Ch. 1–20 + R Refresher | Past-Paper Patterns, MCQ Traps & Paper B (CS2B R Lab) | [PDF](./pdf/L10_Past_Papers_Paper_B.pdf) |

## Building Locally

```bash
# Rebuild all LaTeX Beamer slide PDFs
make -B all

# Render Quarto Book (with Python 3.14 + Jupyter/Matplotlib)
cd notes && QUARTO_PYTHON=/opt/homebrew/bin/python3.14 quarto render
```

## License & Author

Released under the [MIT License](./LICENSE) © 2026–2027 **Thabang Bongani Junior Baloyi** ([baloyibongani1@gmail.com](mailto:baloyibongani1@gmail.com)) · *Khalanga — The Actuary Coder*.
