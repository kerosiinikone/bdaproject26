# Report (for myself)

- *Motivate the models*
- Weakly informative priors -> bound the estimates + no domain knowledge?
- Acknowledge the modeling choice effectiveness (splines, mo, pooling) with diagnostics, PPC and predictive accuracy scores
- ~Interpret the model 1 conditional effects (WHY USE CONDITIONAL EFFECTS), what seems to indicate (prefacing the CONCLUSIONS part)~
    - Conditional effects translate the log-odds back to the probability scale, revealing the predicted probability (P(k<=3)) and its uncertainty for each covariate
    - It combines the full uncertainty from the intercept (baseline reference) AND the dummy variables (effects)
    - HOWEVER -> conditional effects plots hold all other covariates constant (research question focuses on the effects that significantly change this compared to any baseline)
- Marginal effects, average predictions -> WHY, WHAT DO THEY SHOW?
