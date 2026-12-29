# Copula-based Monte Carlo VaR: S&P 500 and DAX
# Team project (2026). Data files are not included, see README.md.



# 1. Data and Log-Returns

library(moments)
library(tseries)
library(FinTS)
library(rugarch)
library(copula)

sp_raw <- read.csv("SP500_clean.csv",sep="\t",
                    header=TRUE, stringsAsFactors=FALSE)
dax_raw <- read.csv("DAX.csv",header=TRUE,
                    stringsAsFactors=FALSE)

dax_raw$Price <- as.numeric(gsub("[,\"]","",dax_raw$Price))

sp_raw$Date <- as.Date(sp_raw$Date, format="%d-%b-%y")
dax_raw$Date <- as.Date(dax_raw$Date,format="%m/%d/%Y")

sp_raw$week <- format(sp_raw$Date,"%G-%V")
dax_raw$week <- format(dax_raw$Date, "%G-%V")

sp_raw <- sp_raw[!duplicated(sp_raw$week),]
dax_raw <- dax_raw[!duplicated(dax_raw$week), ]

merged <- merge(sp_raw[,c("week","Price")],
                dax_raw[, c("week","Price")],
                by="week",
                suffixes=c("_sp","_dax"))
merged <- merged[order(merged$week),]

sp_ret <- diff(log(merged$Price_sp))
dax_ret<- diff(log(merged$Price_dax))
port_ret <- 0.5*sp_ret + 0.5*dax_ret

par(mfrow=c(2,1), mar=c(4,4,2,1))
plot(merged$Price_sp, type="l", col="steelblue",
     main="S&P 500 Weekly Prices",
     ylab="Price",xlab="Observation index")
plot(merged$Price_dax,type="l",col="darkred",
     main="DAX Weekly Prices",
     ylab="Price", xlab="Observation index")

desc_stats <- data.frame(
  Statistic = c("Observations","Mean","Std Dev",
    "Skewness","Excess Kurtosis","Min","Max",
    "Pearson Corr.","Kendall Corr.",
    "Spearman Corr." ),
  SP500 = c(as.character(length(sp_ret)),
    round(mean(sp_ret),6),
    round(sd(sp_ret),6),
    round(skewness(sp_ret),4),
    round(kurtosis(sp_ret)-3, 4),
    round(min(sp_ret),4),
    round(max(sp_ret),4),"---","---","---"),
  DAX = c(as.character(length(dax_ret)),
    round(mean(dax_ret),6),
    round(sd(dax_ret),6),
    round(skewness(dax_ret),4),
    round(kurtosis(dax_ret)-3,4),
    round(min(dax_ret),4),
    round(max(dax_ret),4),"---","---","---"),
  Portfolio = c(as.character(length(port_ret)),
    round(mean(port_ret),6),
    round(sd(port_ret), 6),
    round(skewness(port_ret),4),
    round(kurtosis(port_ret) -3,4),
    round(min(port_ret),4),
    round(max(port_ret), 4),
    round(cor(sp_ret,dax_ret),4),
    round(cor(sp_ret,dax_ret,
              method="kendall"),4),
    round(cor(sp_ret,dax_ret,
              method="spearman"), 4))
)
print(desc_stats)

par(mfrow=c(2,1),mar=c(4,4,2,1))
plot(sp_ret,type="l",col="steelblue",
     main="S&P 500 Weekly Log-Returns",
     ylab="Log-return",xlab="Observation index")
abline(h=0,lty=2,col="grey60")
plot(dax_ret, type="l", col="darkred",
     main="DAX Weekly Log-Returns",
     ylab="Log-return", xlab="Observation index")
abline(h=0, lty=2, col="grey60")


# 2. Diagnostic Checks

jarque.bera.test(sp_ret )
jarque.bera.test( dax_ret)
jarque.bera.test(port_ret)

par(mfrow=c(1,2),mar=c(4,4,3,1))
hist(sp_ret,breaks=40,probability=TRUE,
     col="steelblue",border="white",
     main="S&P 500",xlab="Log-return",ylab="Density")
curve(dnorm(x,mean=mean(sp_ret),sd=sd(sp_ret)),
      add=TRUE, lwd=2, col="black")
hist(dax_ret, breaks=40, probability=TRUE,
     col="darkred",border="white",
     main="DAX",xlab="Log-return",
     ylab="Density")
curve(dnorm(x, mean=mean(dax_ret),sd=sd(dax_ret)),
      add=TRUE,lwd=2,col="black")

par(mfrow=c(1,2), mar=c(4,4,3,1))
qqnorm(sp_ret,main="QQ-plot S&P 500",
       col="steelblue",pch=16,cex=0.6)
qqline(sp_ret, lwd=2)
qqnorm(dax_ret, main="QQ-plot DAX",
       col="darkred", pch=16,cex=0.6)
qqline(dax_ret,lwd=2)

par(mfrow=c(2,2), mar=c(4,4,3,1))
acf(sp_ret, lag.max=30,
    main="ACF - S&P 500 Raw Returns",
    col="steelblue",lwd=2)
acf(dax_ret, lag.max=30,
    main="ACF - DAX Raw Returns",
    col="darkred", lwd=2)
acf(sp_ret^2,lag.max=30,
    main="ACF - S&P 500 Squared Returns",
    col="steelblue", lwd=2)
acf(dax_ret^2, lag.max=30,
    main="ACF - DAX Squared Returns",
    col="darkred",lwd=2)

Box.test(sp_ret, lag = 10, type = "Ljung-Box")
Box.test(dax_ret, lag = 10, type = "Ljung-Box")
Box.test(sp_ret^2, lag = 10, type = "Ljung-Box")
Box.test(dax_ret^2, lag = 10, type = "Ljung-Box")

ArchTest(sp_ret, lags = 5)
ArchTest(dax_ret, lags = 5)


# 3. Marginal Distribution Selection and Fitting

orders <- list(c(0,0), c(1,0), c(2,0), c(3,0))
order_names <- c("GARCH(1,1)", "AR(1)-GARCH(1,1)",
                  "AR(2)-GARCH(1,1)", "AR(3)-GARCH(1,1)")

aic_sp <- numeric(4)
bic_sp <- numeric(4)
aic_dax <- numeric(4)
bic_dax <- numeric(4)

for (i in 1:4) {
  s <- ugarchspec(
    variance.model = list(model = "sGARCH",
                           garchOrder = c(1,1)),
    mean.model = list(armaOrder = orders[[i]],
                       include.mean = TRUE),
    distribution.model = "std")
  f_sp  <- ugarchfit(s, sp_ret, solver = "hybrid")
  f_dax <- ugarchfit(s, dax_ret, solver = "hybrid")
  aic_sp[i]  <- infocriteria(f_sp)[1]
  bic_sp[i]  <- infocriteria(f_sp)[2]
  aic_dax[i] <- infocriteria(f_dax)[1]
  bic_dax[i] <- infocriteria(f_dax)[2]
}

print(data.frame(Model = order_names,
  AIC_SP = round(aic_sp, 4), BIC_SP = round(bic_sp, 4),
  AIC_DAX = round(aic_dax, 4), BIC_DAX = round(bic_dax, 4)))

dists <- c("norm", "std", "sstd",
            "snorm", "ged", "sged")
dist_names <- c("Normal", "Student-t",
                 "Skew Student-t", "Skew Normal",
                 "GED", "Skew GED")

aic_d_sp <- numeric(6)
bic_d_sp <- numeric(6)
aic_d_dax <- numeric(6)
bic_d_dax <- numeric(6)

for (i in 1:6) {
  s <- ugarchspec(
    variance.model = list(model = "sGARCH",
                           garchOrder = c(1,1)),
    mean.model = list(armaOrder = c(1,0),
                       include.mean = TRUE),
    distribution.model = dists[i])
  f_sp  <- ugarchfit(s, sp_ret, solver = "hybrid")
  f_dax <- ugarchfit(s, dax_ret, solver = "hybrid")
  aic_d_sp[i]  <- infocriteria(f_sp)[1]
  bic_d_sp[i]  <- infocriteria(f_sp)[2]
  aic_d_dax[i] <- infocriteria(f_dax)[1]
  bic_d_dax[i] <- infocriteria(f_dax)[2]
}

print(data.frame(Distribution = dist_names,
  AIC_SP = round(aic_d_sp, 4), BIC_SP = round(bic_d_sp, 4),
  AIC_DAX = round(aic_d_dax, 4), BIC_DAX = round(bic_d_dax, 4)))

spec <- ugarchspec(
  variance.model=list(model="sGARCH",
                       garchOrder=c(1,1)),
  mean.model=list(armaOrder=c(1,0),
                   include.mean=TRUE),
  distribution.model="std"
)
fit_sp <- ugarchfit(spec,sp_ret,
                    solver="hybrid")
fit_dax <- ugarchfit(spec, dax_ret,
                      solver="hybrid")

cf_sp <- coef(fit_sp)
cf_dax <- coef(fit_dax)

z_sp <- as.numeric(residuals(fit_sp,standardize=TRUE))
z_dax <- as.numeric(residuals(fit_dax, standardize=TRUE))

nu_sp = as.numeric(cf_sp["shape"])
nu_dax = as.numeric(cf_dax["shape"])

par(mfrow=c(2,2),mar=c(4,4,3,1))
qqnorm(z_sp, main="S&P 500 vs Normal",
       col="steelblue",pch=16,cex=0.5)
qqline(z_sp,lwd=2)
qqnorm(z_dax,main="DAX vs Normal",
       col="darkred",pch=16, cex=0.5)
qqline(z_dax, lwd=2)
qqplot(qt(ppoints(length(z_sp)),df=nu_sp),
       z_sp,main="S&P 500 vs Student-t",
       xlab="Theoretical Quantiles",
       ylab="Sample Quantiles",
       col="steelblue",pch=16,cex=0.5)
probs_ref <- c(0.25,0.75)
qx_sp <- qt(probs_ref, df=nu_sp)
qy_sp <- quantile(z_sp,probs_ref)
slope_sp <- diff(qy_sp)/diff(qx_sp)
int_sp <- qy_sp[1] - slope_sp*qx_sp[1]
abline(int_sp, slope_sp, lwd=2)
qqplot(qt(ppoints(length(z_dax)), df=nu_dax),
       z_dax, main="DAX vs Student-t",
       xlab="Theoretical Quantiles",
       ylab="Sample Quantiles",
       col="darkred", pch=16, cex=0.5)
qx_dax <- qt(probs_ref,df=nu_dax)
qy_dax <- quantile(z_dax, probs_ref)
slope_dax <- diff(qy_dax)/diff(qx_dax)
int_dax <- qy_dax[1]-slope_dax*qx_dax[1]
abline(int_dax,slope_dax,lwd=2)

xlims = range(c(z_sp, z_dax))
ylims = c(0,0.5)
par(mfrow=c(1,2), mar=c(4,4,3,1))
hist(z_sp, breaks=40, probability=TRUE,
     col="steelblue", border="white",
     main="S&P 500 Residuals",
     xlab="Standardised residual",
     xlim=xlims,ylim=ylims)
curve(dt(x, df=nu_sp),
      add=TRUE,lwd=2,col="red")
hist(z_dax, breaks=40,probability=TRUE,
     col="darkred",border="white",
     main="DAX Residuals",
     xlab="Standardised residual",
     xlim=xlims, ylim=ylims)
curve(dt(x,df=nu_dax),
      add=TRUE, lwd=2, col="red")

nu_sp = as.numeric(cf_sp["shape"])
nu_dax = as.numeric(cf_dax["shape"])
u_sp <- pdist("std",q=z_sp,
              mu=0,sigma=1,shape=nu_sp)
u_dax <- pdist("std", q=z_dax,
               mu=0, sigma=1, shape=nu_dax )

par(mfrow=c(1,2),mar=c(4,4,3,1))
hist(u_sp,breaks=30,probability=TRUE,
     col="steelblue",border="white",
     main="Pseudo-Uniforms S&P 500",
     xlab="u",xlim=c(0,1))
abline(h=1, lty=2,lwd=2,col="black")
hist(u_dax, breaks=30,probability=TRUE,
     col="darkred", border="white",
     main="Pseudo-Uniforms DAX",
     xlab="u", xlim=c(0,1))
abline(h=1,lty=2, lwd=2, col="black")


# 4. Copula Selection and Estimation

U <- cbind(u_sp, u_dax)

plot(u_sp, u_dax,pch=16,cex=0.4,
     col=rgb(0,0.5,0,0.4),
     xlab=expression(u[1] ~ "(S&P 500)"),
     ylab=expression(u[2] ~ "(DAX)"),
     main="Pseudo-Uniform Observations")

tau_hat <- cor(u_sp, u_dax, method = "kendall")

fit_norm <- fitCopula(normalCopula(dim=2),
                      U, method="ml")
fit_t <- fitCopula(tCopula(dim=2),
                    U,method="ml")
fit_clay <- fitCopula(claytonCopula(dim=2),
                       U, method="ml")
fit_gum <- fitCopula(gumbelCopula(dim=2),
                      U,method="ml")

print(data.frame(
  Copula=c("Gaussian","Student-t","Clayton","Gumbel"),
  AIC=round(c(AIC(fit_norm),AIC(fit_t),
              AIC(fit_clay),AIC(fit_gum)),1),
  BIC=round(c(BIC(fit_norm),BIC(fit_t),
              BIC(fit_clay), BIC(fit_gum)),1)))

fit_cop <- fit_t


# 5. Monte Carlo Simulation and VaR

set.seed(42)
N = 100000
sim_cop <- rCopula(N, fit_cop@copula)
eps_sp <- qdist("std",p=sim_cop[,1],
                mu=0,sigma=1, shape=nu_sp)
eps_dax <- qdist("std",p=sim_cop[,2],
                 mu=0, sigma=1,shape=nu_dax)

sigma2_sp <- tail(sigma(fit_sp)^2,1)
sigma2_dax <- tail(sigma(fit_dax)^2,1)
resid_sp <- tail(residuals(fit_sp),1)
resid_dax <- tail(residuals(fit_dax), 1)

sigma2_sp_next <- cf_sp["omega"] +
  cf_sp["alpha1"]*as.numeric(resid_sp)^2 +
  cf_sp["beta1"]*as.numeric(sigma2_sp)

sigma2_dax_next <- cf_dax["omega"] +
  cf_dax["alpha1"] *as.numeric(resid_dax)^2+
  cf_dax["beta1"]*as.numeric( sigma2_dax)

last_sp <- tail(sp_ret,1)
last_dax <- tail(dax_ret,1)

# rugarch: mu is the unconditional mean, so the AR term applies to (r - mu)
sim_sp <- as.numeric(cf_sp["mu"]+
  cf_sp["ar1"]*(last_sp - cf_sp["mu"]) +
  sqrt(sigma2_sp_next)*eps_sp)

sim_dax <- as.numeric(cf_dax["mu"] +
  cf_dax["ar1"]*(last_dax - cf_dax["mu"]) +
  sqrt(sigma2_dax_next)*eps_dax)

sim_port <- 0.5*sim_sp + 0.5*sim_dax
VaR_99 <- quantile(sim_port,0.01)
VaR_95 <- quantile(sim_port, 0.05)

VaR_95
VaR_99

hist(sim_port,breaks=200,probability=TRUE,
     col="grey80",border="white",
     main="Simulated Portfolio Returns",
     xlab="Weekly log-return",
     xlim=c(-0.15,0.15))
abline(v=VaR_99,col="red",
       lwd=2, lty=2)
abline(v=VaR_95, col="orange",
       lwd=2,lty=2)
legend("topright",
  legend=c(
    paste0("VaR 99% = ",round(VaR_99,4)),
    paste0("VaR 95% = ", round(VaR_95, 4))),
  col=c("red","orange"),lwd=2,lty=2)
