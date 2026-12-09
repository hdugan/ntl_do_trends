## Statistics_Ice.R: ice-off statistics for the 7 northern lakes, quoted in the text on early-April
## warming. Prints the statistics to the console and draws one figure (figures/figSX_ice_april_temp.png).
## Input: data/ntl32_v10.csv (NTL-LTER northern ice phenology, ice_off per lake x year, 1982-2025);
##        data/profiles_clean.csv (for the ice-vs-sampling checks).
## Sections:
##   1. Ice-off date: median, trend (Theil-Sen + Mann-Kendall), per lake.
##   2. Distribution, early (1982-1999) vs late (2015-2025): quantiles, spread, tail shares, KS/Wilcoxon.
##   3. Share of April 1-15 lake-days that are ice-free, by period.
##   4. Sampling vs ice: how close to ice-off do casts occur, which years supply April 1-15 casts,
##      and surface temperature under ice vs after ice-off. Sampling is dictated by ice state, so
##      cast-based April 1-15 statistics are skewed toward early-ice years; use the ice-off dates in
##      sections 1-3 (not cast counts) for how often the lake is ice-free.
## "Days after 1 Apr" (a1) is used instead of day-of-year so leap years don't shift the scale.
suppressMessages({library(data.table); library(ggplot2); library(patchwork)})

EARLY <- 1982:1999; LATE <- 2015:2025
lab  <- function(x) format(as.Date("2001-04-01") + x, "%b %d")       # a1 -> "Apr 22"
sen  <- function(y, x) { i <- combn(length(y), 2); median((y[i[2, ]] - y[i[1, ]]) / (x[i[2, ]] - x[i[1, ]])) }
mkp  <- function(x, y) suppressWarnings(cor.test(x, y, method="kendall")$p.value)
per  <- function(y) fcase(y %in% EARLY, "1982-1999", y %in% LATE, "2015-2025", default="2000-2014")

ice <- fread("data/ntl32_v10.csv")
ice <- ice[!is.na(ice_off)]
ice[, a1 := as.integer(ice_off - as.IDate(sprintf("%d-04-01", year)))]   # 0 = 1 Apr
E <- ice[year %in% EARLY]; L <- ice[year %in% LATE]
cat(sprintf("%d lake-years, %d lakes, %d-%d\n", nrow(ice), uniqueN(ice$lakeid), min(ice$year), max(ice$year)))

## ---- 1. median and trend -------------------------------------------------------------------------
cat("\n== 1. Ice-off date ==\n")
cat(sprintf("Median ice-off, all lake-years: %s\n", lab(median(ice$a1))))
print(ice[, .(n=.N, median=lab(median(a1)),
              slope_d_per_decade=round(10*sen(a1, year), 2), p=round(mkp(year, a1), 3)), by=lakeid][order(lakeid)])
ann <- ice[, .(a1=mean(a1)), by=year][order(year)]
cat(sprintf("Lake-mean ice-off trend: %+.2f d/decade, Mann-Kendall p=%.3f\n", 10*sen(ann$a1, ann$year), mkp(ann$year, ann$a1)))

## ---- 2. distribution, early vs late --------------------------------------------------------------
cat(sprintf("\n== 2. Distribution, %d-%d vs %d-%d ==\n", min(EARLY), max(EARLY), min(LATE), max(LATE)))
q <- c(.1, .25, .5, .75, .9)
print(data.table(quantile=q, early=lab(quantile(E$a1, q, type=1)), late=lab(quantile(L$a1, q, type=1))))
cat(sprintf("SD %.1f -> %.1f d;  IQR %.0f -> %.0f d\n", sd(E$a1), sd(L$a1), IQR(E$a1), IQR(L$a1)))
cat(sprintf("Ice-off before 1 Apr: %.0f%% -> %.0f%%\n", 100*mean(E$a1 < 0),  100*mean(L$a1 < 0)))
cat(sprintf("Ice-off by 8 Apr:     %.0f%% -> %.0f%%\n", 100*mean(E$a1 <= 7), 100*mean(L$a1 <= 7)))
cat(sprintf("Ice-off by 15 Apr:    %.0f%% -> %.0f%%\n", 100*mean(E$a1 <= 14), 100*mean(L$a1 <= 14)))
cat(sprintf("Ice-off after 30 Apr: %.0f%% -> %.0f%%\n", 100*mean(E$a1 > 29), 100*mean(L$a1 > 29)))
cat(sprintf("Kolmogorov-Smirnov p=%.3f;  Wilcoxon p=%.3f\n",
            suppressWarnings(ks.test(E$a1, L$a1)$p.value), suppressWarnings(wilcox.test(E$a1, L$a1)$p.value)))
ym <- ice[, .(m=mean(a1)), by=year]
cat("Years with lake-mean ice-off before 11 Apr:", paste(ym[m < 10, year], collapse=", "), "\n")

## ---- 3. share of 1-15 April that is ice-free ------------------------------------------------------
## A lake-day (1..15 Apr) is ice-free if it falls on/after that lake-year's ice-off date.
cat("\n== 3. Share of 1-15 April lake-days that are ice-free ==\n")
free <- function(x) 100 * mean(outer(x, 0:14, "<="))
print(ice[, .(lake_years=.N, pct_ice_free=round(free(a1), 1)), by=.(period=per(year))][order(period)])
print(ice[, .(early=round(free(a1[year %in% EARLY]), 1), late=round(free(a1[year %in% LATE]), 1)), by=lakeid][order(lakeid)])
py <- ice[, .(p=free(a1)), by=year][order(year)]
cat(sprintf("Trend in annual 1-15 Apr ice-free share: %+.1f pct pts/decade, p=%.3f\n", 10*sen(py$p, py$year), mkp(py$year, py$p)))

## ---- 4. sampling vs ice ---------------------------------------------------------------------------
cat("\n== 4. Sampling vs ice state ==\n")
p <- fread("data/profiles_clean.csv")[lakeid %in% unique(ice$lakeid) & year4 >= 1982]
p[, date := as.IDate(sampledate)]
v <- merge(unique(p[, .(lakeid, date, year=year4)]), ice[, .(lakeid, year, ice_off)], by=c("lakeid", "year"))
v[, rel := as.integer(date - ice_off)]            # < 0: before ice-off (ice-covered); >= 0: after
sp <- v[month(date) %in% 3:5]
u  <- sp[rel < 0]
cat(sprintf("Spring (Mar-May) lake-visits: %d, of which %d under ice\n", nrow(sp), nrow(u)))
cat(sprintf("Under-ice visits: median %d d before ice-off; within 14 d: %d; within 7 d: %d; within 3 d: %d; closest: %d d\n",
            as.integer(median(-u$rel)), sum(u$rel >= -14), sum(u$rel >= -7), sum(u$rel >= -3), min(-u$rel)))
f <- sp[rel >= 0][order(rel)][, .SD[1], by=.(lakeid, year)]
cat(sprintf("First visit after ice-off: median %d d after (IQR %d-%d)\n",
            as.integer(median(f$rel)), as.integer(quantile(f$rel, .25)), as.integer(quantile(f$rel, .75))))

a <- v[month(date) == 4 & mday(date) <= 15]
a[, period := per(year)]
cat("\n1-15 Apr visits by period:\n")
print(merge(a[, .(visits=.N, lake_years_sampled=uniqueN(paste(lakeid, year)), pct_after_ice_off=round(100*mean(rel >= 0))), by=period],
            ice[, .(lake_years_total=.N), by=.(period=per(year))], by="period")[order(period)])
ally <- ice[, .(m=mean(a1)), by=year][, has_visit := year %in% a$year]
cat("\nMean ice-off (days after 1 Apr) in years with vs without any 1-15 Apr visit:\n")
print(ally[, .(n_years=.N, mean_ice_off=round(mean(m), 1), as_date=lab(mean(m))), by=has_visit])
cat(sprintf("Years in %d-%d with 1-15 Apr visits: %s\n", min(LATE), max(LATE), paste(ally[year %in% LATE & has_visit, year], collapse=", ")))

## surface (0-1 m) temperature, 1-15 Apr casts, ice-free vs under ice
sw <- merge(p[month(date) == 4 & mday(date) <= 15 & depth <= 1 & is.finite(wtemp),
              .(sw=mean(wtemp)), by=.(lakeid, date, year=year4)],
            ice[, .(lakeid, year, ice_off)], by=c("lakeid", "year"))
sw[, ice_free := date >= ice_off]
cat("\nSurface temperature, 1-15 Apr casts:\n")
print(sw[, .(n=.N, median_C=round(median(sw), 1), mean_C=round(mean(sw), 1)), by=ice_free])
cat(sprintf("Wilcoxon p = %.2g\n", suppressWarnings(wilcox.test(sw ~ ice_free, sw)$p.value)))

## water-column mean per cast: trapezoid-integrated mean over the cast's own sampled depths (needs >= 3 depths spanning >= 1 m,
## the same criterion Figure2 uses to interpolate a cast); temperature and % O2 saturation (NTL-LTER o2sat) separately
colmean <- function(z, y) { k <- is.finite(z) & is.finite(y); z <- z[k]; y <- y[k]
  if (length(z) < 3 || diff(range(z)) < 1) return(NA_real_)
  o <- order(z); z <- z[o]; y <- y[o]; sum(diff(z) * (head(y, -1) + tail(y, -1)) / 2) / diff(range(z)) }
wc <- p[month(date) == 4 & mday(date) <= 15, .(temp=colmean(depth, wtemp), o2sat=colmean(depth, o2sat)), by=.(lakeid, date, year=year4)]
wc <- merge(wc, ice[, .(lakeid, year, ice_off)], by=c("lakeid", "year"))
wc[, `:=`(ice_free=date >= ice_off, rel=as.integer(date - ice_off))]
for (v in c("temp", "o2sat")) {
  d <- wc[is.finite(get(v))]
  cat(sprintf("\nWater-column mean %s, 1-15 Apr casts:\n", if (v == "temp") "temperature (C)" else "O2 saturation (%)"))
  print(d[, .(n=.N, median=round(median(get(v)), 1), mean=round(mean(get(v)), 1)), by=ice_free])
  cat(sprintf("Wilcoxon p = %.2g\n", suppressWarnings(wilcox.test(get(v) ~ ice_free, d)$p.value)))
}

## ---- 5. figure: ice-off timing, and 1-15 Apr water-column temperature and O2 saturation vs ice state --------------------------
## A: ice-off date per lake-year (small grey = one lake; dots/line = lake mean). Light blue above the line =
##    dates after ice-off (open water); grey below = ice-covered. Dashed lines = 1 and 15 Apr. Each X is a profile
##    cast in that window, at its date: Xs below the line were taken under ice (black), above it in open water (dark blue). Casts
##    exist mostly in early-ice years, so cast-based April statistics over-represent them.
## B, C: water-column mean temperature (B) and water-column mean % O2 saturation (C) of every 1-15 Apr cast against
##    its date relative to that lake-year's ice-off (negative = ice-covered). Both step up at ice-off.
COL_ICE <- "#6b6b6b"; COL_OPEN <- "#2b7bba"     # same scheme as panel A: grey = ice-covered, blue = open water
mon_lab <- function(x) format(as.Date("2001-04-01") + x, "%B %d")
yrs <- merge(ice[, .(mean_off=mean(a1)), by=year], unique(a[, .(year, has_cast=TRUE)]), by="year", all.x=TRUE)
yrs[is.na(has_cast), has_cast := FALSE]
th <- theme_minimal(base_size=8) + theme(
  panel.grid.minor=element_blank(), legend.position="bottom", legend.key.height=unit(0.22, "cm"),
  legend.title=element_blank(), legend.text=element_text(size=7), plot.title=element_text(face="bold", size=9.2),
  axis.text=element_text(size=7), axis.title=element_text(size=8),
  axis.ticks=element_line(color="grey30", linewidth=0.3), axis.ticks.length=unit(2, "pt"), axis.minor.ticks.length=rel(1), axis.minor.ticks.x.bottom=element_line(color="grey30", linewidth=0.3), plot.tag=element_text(face="bold", size=11.1))
## background: light blue above the lake-mean ice-off line (dates after ice-off = open water), grey below it (ice-covered)
YLIM <- c(-16, 54)
yrs <- yrs[order(year)]
XLIM <- c(min(yrs$year) - 0.6, max(yrs$year) + 0.6)
ext <- rbind(data.table(year=XLIM[1], mean_off=yrs$mean_off[1]), yrs[, .(year, mean_off)],
             data.table(year=XLIM[2], mean_off=yrs$mean_off[nrow(yrs)]))       # pad so the background reaches the panel edges
bg  <- rbind(ext[, .(year, lo=mean_off, hi=YLIM[2], zone="Open water")], ext[, .(year, lo=YLIM[1], hi=mean_off, zone="Ice-covered")])
casts <- a[, .(year, y=as.integer(date - as.IDate(sprintf("%d-04-01", year))),
               cls=fifelse(rel >= 0, "Profile cast, open water", "Profile cast, ice-covered"))]   # one X per lake-visit in 1-15 Apr
gA <- ggplot() +
  geom_ribbon(data=bg[zone == "Open water"],  aes(year, ymin=lo, ymax=hi), fill="#d6e9f5") +
  geom_ribbon(data=bg[zone == "Ice-covered"], aes(year, ymin=lo, ymax=hi), fill="#e4e4e4") +
  geom_hline(yintercept=c(0, 14), color="#a05a00", linewidth=0.4, linetype="22") +      # 1 Apr and 15 Apr
  annotate("text", x=XLIM[1] + 0.4, y=-6, label="Ice-covered", hjust=0, size=2.64, color="grey35") +
  annotate("text", x=XLIM[1] + 0.4, y=50, label="Open water", hjust=0, size=2.64, color="#3a7ca5") +
  geom_point(data=ice, aes(year, a1), size=0.5, color="grey55", alpha=0.7) +
  geom_line(data=yrs, aes(year, mean_off), color="grey20", linewidth=0.4) +
  geom_point(data=yrs, aes(year, mean_off, shape="Lake-mean ice-off", color="Lake-mean ice-off"), size=1.8) +
  geom_point(data=casts, aes(year, y, shape=cls, color=cls), size=1.9, stroke=0.6, alpha=0.9) +
  scale_shape_manual(values=c("Lake-mean ice-off"=16, "Profile cast, ice-covered"=4, "Profile cast, open water"=4)) +
  scale_color_manual(values=c("Lake-mean ice-off"="grey20", "Profile cast, ice-covered"="black", "Profile cast, open water"="#08306b")) +
  scale_y_continuous(breaks=c(0, 14, 30, 44), labels=mon_lab) +
  scale_x_continuous(breaks=seq(1990, 2020, 10), minor_breaks=seq(1985, 2025, 10), guide=guide_axis(minor.ticks=TRUE)) +  # minor tick halfway between majors
  coord_cartesian(xlim=XLIM, ylim=YLIM, expand=FALSE) +
  labs(x=NULL, y="Date", title="Ice-off date and 1-15 April sampling, northern lakes", tag="A") + th
wc_panel <- function(d, v, ylab, ttl, tag, show_x) ggplot(d[is.finite(get(v))], aes(rel, get(v), color=ice_free)) +
  annotate("rect", xmin=-Inf, xmax=0, ymin=-Inf, ymax=Inf, fill="#e4e4e4", alpha=0.6) +
  annotate("rect", xmin=0, xmax=Inf, ymin=-Inf, ymax=Inf, fill="#d6e9f5", alpha=0.6) +
  geom_vline(xintercept=0, color="grey50", linewidth=0.3, linetype="22") +
  geom_point(size=1.4, alpha=0.75) +
  scale_color_manual(values=c(`FALSE`=COL_ICE, `TRUE`=COL_OPEN), labels=c(`FALSE`="Ice-covered", `TRUE`="After ice-off")) +
  scale_x_continuous(limits=range(wc$rel), breaks=seq(-40, 20, 20), minor_breaks=seq(-50, 20, 10), guide=guide_axis(minor.ticks=TRUE)) +
  labs(x=if (show_x) "Days relative to ice-off (cast date minus ice-off)" else NULL, y=ylab, title=ttl, tag=tag) + th
gB <- wc_panel(wc, "temp",  "Mean temperature (\u00b0C)", "Water-column mean temperature of 1-15 Apr casts", "B", FALSE) +
  theme(legend.position="none")
gC <- wc_panel(wc, "o2sat", "Mean O\u2082 saturation (%)", "Water-column mean dissolved oxygen saturation of 1-15 Apr casts", "C", TRUE)
fig <- gA / gB / gC + plot_layout(heights=c(1, 0.6, 0.6))
ggsave("figures/figSX_ice_april_temp.png", fig, width=6.5, height=6, dpi=500, bg="white")
cat("wrote figures/figSX_ice_april_temp.png\n")

## caption -> shared figures/captions.csv (same convention as the other fig*.R)
cap <- paste0(
  "(A) Ice-off date for each of the 7 northern lakes (small grey points) and the lake mean (dots and line), 1982-2025. Light blue above the line marks dates after ice-off (open water) and grey below it dates when the lake is ice-covered; the dashed lines mark 1 and 15 April. ",
  "Each X is a profile cast taken in that window, plotted at its date, so black Xs (below the line) were taken under ice and dark blue Xs (above it) after ice-off. In 2015-2025 only 2021 and 2024 have casts in the window, both with early ice-off. ",
  "(B) Water-column mean temperature of every 1-15 April cast, against its date relative to that lake-year's ice-off (negative = ice-covered; ",
  sum(is.finite(wc$temp)), " casts, ", sum(!wc[is.finite(temp), ice_free]), " under ice and ", sum(wc[is.finite(temp), ice_free]), " after ice-off). Median ",
  sprintf("%.1f and %.1f", median(wc[is.finite(temp) & !ice_free, temp]), median(wc[is.finite(temp) & ice_free, temp])), " \u00b0C, respectively. ",
  "(C) As B for water-column mean dissolved oxygen saturation (", sum(is.finite(wc$o2sat)), " casts; median ",
  sprintf("%.0f%% and %.0f%%", median(wc[is.finite(o2sat) & !ice_free, o2sat]), median(wc[is.finite(o2sat) & ice_free, o2sat])), "). ",
  "Water-column means are trapezoid-integrated over each cast's sampled depths (casts with fewer than three depths or under 1 m of range excluded), not volume-weighted. ",
  "Because sampling is set by the state of the ice, early-April casts over-represent early-ice years.")
path <- "figures/captions.csv"
old <- if (file.exists(path)) fread(path) else data.table(file=character(), title=character(), caption=character())
fwrite(rbind(old[file != "figures/figSX_ice_april_temp.png"],
             data.table(file="figures/figSX_ice_april_temp.png",
                        title="Ice-off timing and early-April water-column temperature and oxygen saturation in the northern lakes", caption=cap)), path)
cat("wrote", path, "\n")

## ---- 6. southern lakes (Mendota, Monona): ice-off trend ----------------------------------------------
## Input: data/ntl33_v14.csv (Madison lakes ice phenology; record starts 1852-53). Same Theil-Sen + Mann-Kendall
## approach as section 1, over the full record and over the years with profile data (1995-2025). Wingra is excluded.
cat("\n== 6. Southern lakes ice-off trend ==\n")
sice <- fread("data/ntl33_v14.csv")[!is.na(ice_off) & lakeid %in% c("ME", "MO")]
sice[, year := as.integer(format(ice_off, "%Y"))]                      # year in which ice-off occurs
sice[, a1 := as.integer(ice_off - as.IDate(sprintf("%d-04-01", year)))]   # 0 = 1 Apr
SSTART <- c(ME=1995L, MO=1995L)                                        # first year of profile data (profiles_clean.csv)
trend_tab <- function(d) d[, .(n=.N, first=min(year), last=max(year), median=lab(median(a1)),
                               slope_d_per_decade=round(10*sen(a1, year), 2), p=round(mkp(year, a1), 3)), by=lakeid][order(lakeid)]
cat("Full record:\n");  print(trend_tab(sice))
sw <- sice[year >= SSTART[lakeid] & year <= 2025]
cat("\nProfile-data years (1995-2025):\n");  print(trend_tab(sw))
sann <- sw[, .(a1=mean(a1), n=.N), by=year][n == length(SSTART)][order(year)]   # years with all 3 lakes
cat(sprintf("\nSouthern lake-mean ice-off, %d-%d (%d years with both lakes): %+.2f d/decade, Mann-Kendall p=%.3f\n",
            min(sann$year), max(sann$year), nrow(sann), 10*sen(sann$a1, sann$year), mkp(sann$year, sann$a1)))
SE <- sw[year %in% 1995:2005]; SL <- sw[year %in% LATE]
cat(sprintf("Median ice-off 1995-2005 vs %d-%d: %s -> %s;  SD %.1f -> %.1f d;  Wilcoxon p=%.3f, KS p=%.3f\n",
            min(LATE), max(LATE), lab(median(SE$a1)), lab(median(SL$a1)), sd(SE$a1), sd(SL$a1),
            suppressWarnings(wilcox.test(SE$a1, SL$a1)$p.value), suppressWarnings(ks.test(SE$a1, SL$a1)$p.value)))

## ---- 7. Trout Lake (TR): same windows as section 6 ------------------------------------------------------------
## ntl32_v10 starts in 1982, so the full record is 1982-2025; also 1995-2025 to match Mendota/Monona.
cat("\n== 7. Trout Lake ice-off trend ==\n")
tr <- ice[lakeid == "TR"]
cat("Full record vs 1995-2025:\n")
print(rbind(cbind(window="Full record", trend_tab(tr)), cbind(window="1995-2025", trend_tab(tr[year >= 1995]))))
TE <- tr[year %in% 1995:2005]; TL <- tr[year %in% LATE]
cat(sprintf("Median ice-off 1995-2005 vs %d-%d: %s -> %s;  SD %.1f -> %.1f d;  Wilcoxon p=%.3f, KS p=%.3f\n",
            min(LATE), max(LATE), lab(median(TE$a1)), lab(median(TL$a1)), sd(TE$a1), sd(TL$a1),
            suppressWarnings(wilcox.test(TE$a1, TL$a1)$p.value), suppressWarnings(ks.test(TE$a1, TL$a1)$p.value)))
