# Multiple-imputation pooling of ANOVA

With the option `miPooling`, the classical ANOVA can be run on every completed data set and pooled with `jaspBase::poolJaspAnalysis()`. [`mi-pooling.R`](mi-pooling.R) is a worked example. The [jaspBase guide](https://github.com/jasp-stats/jaspBase/blob/master/guides/mi-pooling.md) describes the pooling, and how tables are annotated for it.

| Table | Pooled results |
|---|---|
| ANOVA | D1 test of the contrasts behind every Type I, II or III test, or a squared pooled t for a term with one degree of freedom. The sums of squares, mean squares and effect sizes are averages. |
| Homogeneity corrections | Welch: D2, an approximation. Not pooled: Brown-Forsythe. |
| Levene's test, Kruskal-Wallis test | D2, if every imputation compares the same groups. Rank effect sizes are averages. |
| Simple main effects | D1, with the error term of the full model. |
| Contrasts, marginal means, standard post hoc tests | Rubin's rules. The multiplicity adjustments use the pooled t and its degrees of freedom. Cohen's d is pooled with its own standard error. |
| Games-Howell, Dunnett | The differences and their standard errors, and t for Dunnett. Not pooled: the simultaneous p-values and intervals. |
| Dunn's test | Averages of the mean ranks and rank-biserial correlations. Not pooled: the tests. |
| Bootstrapped tables | The t-tests, which do not use the bootstrap. Not pooled: the bootstrap estimates and their intervals. |
| Descriptives | Means with Rubin's rules. SDs are roots of the average variance, and the coefficient of variation is the ratio of the pooled SD and mean. |
| Order-restricted models | Averages of the log-likelihoods, penalties, information criteria and estimates. Not pooled: weights, standard errors, intervals and tests. |

Not pooled are also the confidence intervals of effect sizes and the letter-based groups. A footnote in the table gives the reason.

A Type I or II test of a term depends on the other variables in the model. If these are imputed, the tested hypothesis can differ between the imputations, and then the term has no pooled test. Pooling requires complete data and a model in which every coefficient can be estimated.
