# *Predicting Unmet Healthcare Needs in Ohio: Logistic Regression and Machine Learning*

Nearly **1 in 4 Ohio adults** who needed healthcare reported going without at least one type of healthcare. Can predictive models help identify who is most at risk based on their socioeconomics, demographic profiles, and community circumstances?

**[Read the final paper (PDF)](./Final%20Revised%20Paper.pdf)** | **[View the R code](./code_for_reproduction.R)**

## Project overview

Using data from 37,857 adults in the 2025 Ohio Medicaid Assessment Survey, this study examines how socioeconomic, demographic, and health-related factors predict unmet healthcare needs across three outcomes — any type of care, dental, and mental healthcare.

I developed and evaluated four predictive models in R using survey weights, 10-fold cross-validation, hyperparameter tuning, and classification threshold optimization. I also applied SHAP analysis to interpret individual predictions and identify the strongest predictors.

**Models:** Logistic Regression, Elastic Net, Random Forest, and XGBoost.

## Key findings

- **Model complexity offered little predictive advantage.** All four models achieved approximately 0.83 ROC-AUC and 81% accuracy for predicting any type of unmet healthcare needs, outperforming the majority-class baseline (predicting that everyone has no unmet need) by 5.6 percentage points.
- **Financial hardship was the strongest predictor of overall unmet need.** Adults experiencing severe financial hardship had 3.16 times the adjusted odds of reporting unmet healthcare needs.
- **Insurance coverage was the strongest predictor of unmet dental and mental healthcare** in both tree-based models. Social connectedness also consistently emerged as an important predictor across outcomes.
- **Classification thresholds matter for community outreach.** Lowering the classification threshold from 0.50 to 0.25–0.30 improved F1 scores and helped identify more adults with unmet needs, at the cost of lower overall accuracy.

These findings highlight the potential of predictive analytics to inform targeted community outreach and resource allocation. 
## About

- **Author:** Chongwen Wang
- **Affiliation:** Denison University
- **Course:** DA401 – Senior Research Seminar
- **Tools:** R, tidyverse, glmnet, ranger, XGBoost, fastshap
