# WGS-AMR Surveillance Sample Size Calculator

This Streamlit app converts the uploaded Excel calculator into an interactive web app for WGS/metagenomic AMR surveillance sample size planning.

## Scientific publication and citation

[![Publication DOI](https://img.shields.io/badge/DOI-10.14202%2Fvetworld.2026.5404--5428-blue)](https://doi.org/10.14202/vetworld.2026.5404-5428)

If you use this calculator or its methodological framework, please cite:

Debnath PP, Atwill ER, Tyler CR, Jeamsripong S. (2026). Integrated probabilistic framework for sample size determination in genomic surveillance of antimicrobial resistance. Veterinary World, 19(11): 5404–5428.

DOI: https://doi.org/10.14202/vetworld.2026.5404-5428

The Excel calculator (version 1.1) is available as Supplementary File S2 of the article. The published web application revision is `57fed8354307a37ba1992b1b49a56f8781b930e9`.

The detection framework provides assumption-dependent planning estimates; the design-effect adjustment is approximate. The supplementary prevalence and association utilities address separate objectives and were not evaluated by the detection-based simulations.

## Files

- `app.py` — Streamlit app
- `requirements.txt` — Python dependencies

## Run locally

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Main calculator equation

```text
n_Se = ceil(ln(1-C) / ln(1-p×Se))
n_cluster = ceil(n_Se × [1+(m−1)ρ])
n_final = ceil(n_cluster / (1−f))
```

## Preserved calculator components

- Detection calculator
- Prevalence estimation calculator
- Genotype–phenotype association calculator
- Scenario analysis
- One-way prevalence sensitivity analysis
- User guide and equation notes
- CSV and Excel result downloads

## Suggested deployment

You can deploy this app using Streamlit Community Cloud, Hugging Face Spaces, or an institutional server.
