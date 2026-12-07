## FigureSX_regressiondemo.R: schematic of why the seasonal cycle is removed before testing for trends.
## ILLUSTRATIVE SIMULATION, not lake data: one lake x depth x half-month bin (days 152-166, ~1-15 Jun),
## 1990-2020, one cast per year, with NO true trend. Sampling date drifts from the start to the end of the
## bin, and the seasonal curve is steep there, so the raw yearly values show a false warming trend.
## The seasonal curve is a median (tau = 0.5) quantile regression with a 6-df natural spline fitted over
## all casts (same recipe as the trend scripts); residuals from it remove the date effect.
## Output: figures/figSX_regressiondemo.png (11.5 x 4.4 in). Independent of the other scripts.
suppressMessages({library(ggplot2); library(quantreg); library(splines); library(patchwork)})
set.seed(11)
seas <- function(d) 4 + 20*exp(-((d-215)/55)^2)
alld <- data.frame(yr=rep(1990:2020, each=12))
alld$doy <- round(runif(nrow(alld), 100, 300))
alld$temp <- seas(alld$doy) + rnorm(nrow(alld), 0, 1.2)
fit <- rq(temp ~ ns(doy, df=6), tau=.5, data=alld)
lo <- 152; hi <- 166
yrs <- 1990:2020
# one cast per year in the bin; sampling day drifts from early to late in the bin
b <- data.frame(yr=yrs, doy=round(lo + (hi-lo)*(yrs-1990)/30 + rnorm(31,0,1.2)))
b$doy <- pmin(pmax(b$doy, lo), hi)
b$temp <- seas(b$doy) + rnorm(31, 0, 0.6)
b$fit <- predict(fit, b); b$res <- b$temp - b$fit
g <- data.frame(doy=100:300); g$fit <- predict(fit, g)
sl <- function(y,x){ s <- coef(lm(y~x))[2]*10; p <- summary(lm(y~x))$coefficients[2,4]; sprintf("%+.1f °C/decade (p=%.3f)", s, p)}
th <- theme_minimal(base_size=10) + theme(plot.title=element_text(face="bold", size=10), legend.position="none")
pal <- scale_color_viridis_c(option="plasma", end=.85)
pA <- ggplot() + annotate("rect", xmin=lo, xmax=hi, ymin=-Inf, ymax=Inf, fill="#fdd49e", alpha=.6) +
  geom_line(data=g, aes(doy, fit), linewidth=1.1) +
  geom_point(data=b, aes(doy, temp, color=yr), size=2.2) + pal +
  coord_cartesian(xlim=c(125,195), ylim=c(4,20)) +
  annotate("text", x=lo+7, y=19.2, label="one half-month\nbin", size=3) +
  labs(title="1. Zoom on one half-month bin",
       subtitle="Seasonal curve is steep here (~0.4 °C/day).\nEarly years (dark) sampled at the start of the bin,\nrecent years (yellow) at the end",
       x="Day of year", y="Temperature (°C)") + th
pB <- ggplot(b, aes(yr, temp)) + geom_point(aes(color=yr), size=2.2) + pal +
  geom_smooth(method="lm", se=FALSE, color="firebrick", linewidth=.9, formula=y~x) + scale_y_continuous(expand=expansion(mult=c(.05,.35))) +
  annotate("text", x=1990, y=Inf, hjust=0, vjust=1.2, size=3, color="firebrick", label=paste0("Apparent trend:\n", sl(b$temp,b$yr))) +
  labs(title="2. Raw values by year: FALSE trend", subtitle="No real change, but later sampling date\n= warmer point on the seasonal ramp",
       x="Year", y="Temperature (°C)") + th
pC <- ggplot(b, aes(yr, res)) + geom_hline(yintercept=0) + geom_point(aes(color=yr), size=2.2) + pal +
  geom_smooth(method="lm", se=FALSE, color="grey30", linewidth=.9, formula=y~x) + scale_y_continuous(expand=expansion(mult=c(.05,.35))) +
  annotate("text", x=1990, y=Inf, hjust=0, vjust=1.2, size=3, color="grey20", label=paste0("Trend after removing\nseasonal cycle:\n", sl(b$res,b$yr))) +
  labs(title="3. Residuals by year: trend gone", subtitle="Each point compared to the curve's value\non its own sampling day",
       x="Year", y="Residual (°C)") + th
ggsave("figures/figSX_regressiondemo.png", pA|pB|pC, width=11.5, height=4.4, dpi=150, bg="white")
cat(sl(b$temp,b$yr), "|", sl(b$res,b$yr), "\n")
