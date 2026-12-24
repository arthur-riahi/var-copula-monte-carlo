# Copula-based Monte Carlo VaR: S&P 500 and DAX

One-week Value at Risk (VaR) of an equally weighted S&P 500 and DAX portfolio, estimated with AR-GARCH marginals and a Student-t copula. Team project on portfolio risk (2026).

## Result

| Confidence | One-week VaR | Reading |
|---|---|---|
| 95% | -2.32% | 5% chance of losing more than 2.32% in a week |
| 99% | -3.88% | 1% chance of losing more than 3.88% in a week |

## Method

1. **Data.** Weekly closing prices, January 2000 to December 2025, aligned by ISO week. 1,356 log-returns per index.
2. **Diagnostics.** Jarque-Bera rejects normality (excess kurtosis around 7). Ljung-Box and ARCH-LM tests show autocorrelation and volatility clustering.
3. **Marginals.** AR(1)-GARCH(1,1) with Student-t innovations, chosen by AIC and BIC against other AR orders and conditional distributions. Estimated degrees of freedom: 6.49 (S&P 500) and 6.82 (DAX).
4. **Dependence.** Standardised residuals are mapped to pseudo-uniforms and four copulas are compared by AIC and BIC.

| Copula | AIC | BIC |
|---|---|---|
| Student-t (selected) | -1147.1 | -1136.7 |
| Gumbel | -1102.7 | -1097.5 |
| Gaussian | -1096.3 | -1091.1 |
| Clayton | -665.6 | -660.4 |

5. **Simulation.** 100,000 draws from the fitted copula, transformed to innovations, then rebuilt into returns with the next-period GARCH variance and the AR(1) term. VaR is the 1% and 5% empirical quantile of the simulated portfolio return.

## Limitations

- The GARCH specification has no leverage effect.
- The copula is static, while dependence between markets tends to rise in crises, so crisis VaR may be underestimated.
- The estimate is conditional on the latest observations and should be refreshed with new data.

## Reproduce

Packages: `moments`, `tseries`, `FinTS`, `rugarch`, `copula`.

The price files are not included, because they come from a data provider with redistribution limits. Download weekly prices for both indices and save them next to the script as:

- `SP500_clean.csv`: tab-separated, columns `Date` (format `27-Dec-25`) and `Price`
- `DAX.csv`: comma-separated, columns `Date` (format `12/27/2025`) and `Price`

Then run `var_copula_mc.R`. The seed is fixed (`set.seed(42)`).

## Files

- `var_copula_mc.R`: full analysis, from data preparation to VaR
