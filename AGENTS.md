# Multiple-imputation pooling

jaspBase captures, pools and reports the tables. The analyses in this module only annotate them: see the [jaspBase guide](https://github.com/jasp-stats/jaspBase/blob/master/guides/mi-pooling.md), and [what is pooled for ANOVA](examples/mi-pooling.md).

- Give every column its role with `mi()`, and use the table's `mi()` for what the table cannot show, such as the hypotheses behind the F tests. Register the fitted model with `registerMiModel()`. Do not add pooling code, saved fields or analysis names to this module.
- The analysis options are the same for every completed data set, including model terms, contrast weights and restriction syntax. Do not store or compare them.
- Before adding a check, name what can differ between completed data sets **with the same options**, and which pooled result would then be wrong. Examples are coefficients that cannot be estimated, factor levels, the groups that are compared, the rows of a table, and the hypothesis behind a Type I or II test. For an order-restricted fit, the constraints that bind at the solution can differ. The hypothesis does not.
- Consult the maintainer before extending the pooling record of jaspBase.
- Test with the same options and different completed data, on the ordinary table and the pooled result.
