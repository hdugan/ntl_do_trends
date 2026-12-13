## FigureSX_southern_strat_onset.R: timing of the ONSET of summer stratification in Lakes Mendota and Monona,
## with uncertainty. Spring counterpart of FigureSX_Mendota_turnover.R (same density metric and threshold).
## Onset = the first day after ice-off on which the density difference between bottom water (mean of 18-20 m)
## and surface water (mean of 0-2 m) rises above THR (0.3 kg/m3) and stays above it for the next 30 days
## (so brief spring warm spells that mix out again do not count). Density from temperature
## (rLakeAnalyzer::water.density); profiles interpolated to 0.5 m first.
## Sources:
##   profiles  data/profiles_clean.csv (NTL-LTER; Mendota also 2006-2019 MEMO casts), 1995-2025. Onset is linearly
##             interpolated between the last mixed cast and the first stratified cast, whose dates bound it.
##             If the first cast after ice-off is already stratified, the lower bound is the ice-off date and the
##             best estimate is the midpoint (flagged 'censored').
##   buoy      Mendota only, data/Buoy/ntl130_1_v14.csv, daily means; used only in years when the buoy was in the
##             water while the lake was still mixed (first buoy day below THR), so the crossing is observed.
##   ice       data/ntl33_v14.csv (ice-off dates, lower bound of the onset window)
##   1906      Mendota, data/Juday/Mendota_1906_temp.csv (Birge & Juday), shown for reference only.
## Uncertainty:
##   per year  the bracket [lo, hi] (last mixed / first stratified observation)
##   trend     Theil-Sen slope + Mann-Kendall on the best estimates, and NSIM Monte Carlo draws in which each
##             year's onset is drawn uniformly within its bracket ('bracket' interval), optionally combined with a
##             bootstrap over years ('total' interval). Reported: median slope, 95% intervals, share of draws p<0.05.
##   threshold sensitivity: the same trend at 0.1 and 0.5 kg/m3.
## Outputs (figures/): figSX_southern_strat_onset.png, figSX_southern_strat_onset.csv, captions.csv row.
suppressMessages({library(data.table); library(ggplot2); library(rLakeAnalyzer); library(patchwork)})
set.seed(42)
THR <- 0.3; END <- 196; PERSIST <- 30; NSIM <- 5000
LAKES <- c(ME="Lake Mendota", MO="Lake Monona")

ddiff <- function(z, t){
  ok <- is.finite(t); z <- z[ok]; t <- t[ok]
  if(length(unique(z)) < 3 || min(z) > 1 || max(z) < 18) return(NA_real_)
  zg <- seq(0, 20, 0.5); tt <- approx(z, t, zg, rule=2, ties=mean)$y
  mean(water.density(tt[zg >= 18])) - mean(water.density(tt[zg <= 2])) }

## first persistent rise above thr after ice-off (ioff) and before END
onset <- function(doy, d, ioff, thr=THR){
  o <- order(doy); doy <- doy[o]; d <- d[o]
  k <- doy > ioff & doy < END + PERSIST; doy <- doy[k]; d <- d[k]
  na <- list(on=NA_real_, lo=NA_real_, hi=NA_real_, censored=NA)
  if(length(d) < 2) return(na)
  for(i in seq_along(d)){
    if(doy[i] >= END) break
    if(d[i] >= thr && all(d[doy > doy[i] & doy <= doy[i] + PERSIST] >= thr)){
      if(i == 1) return(list(on=(ioff + doy[1])/2, lo=as.numeric(ioff), hi=as.numeric(doy[1]), censored=TRUE))
      return(list(on=as.numeric(doy[i-1] + (doy[i]-doy[i-1]) * (thr - d[i-1])/(d[i] - d[i-1])),
                  lo=as.numeric(doy[i-1]), hi=as.numeric(doy[i]), censored=FALSE))
    }
  }
  na }

## ---- inputs ----
ice <- fread("data/ntl33_v14.csv")[!is.na(ice_off) & lakeid %in% names(LAKES)]
ice <- ice[, .(lakeid, year=as.integer(format(ice_off, "%Y")), ioff=yday(ice_off))]
ice <- ice[, .(ioff=max(ioff)), by=.(lakeid, year)]            # final ice-off if the record has several

p <- fread("data/profiles_clean.csv")[lakeid %in% names(LAKES) & is.finite(wtemp)]
p[, doy := yday(as.IDate(sampledate))]
pd <- p[, .(d=ddiff(depth, wtemp)), by=.(lakeid, year=year4, doy)][is.finite(d)]
pd <- merge(pd, ice, by=c("lakeid","year"))

b <- fread("data/Buoy/ntl130_1_v14.csv", colClasses=c(flag_wtemp="character"))[is.na(flag_wtemp) | flag_wtemp == ""]
b[, doy := yday(as.IDate(sampledate))]
bd <- b[, .(d=ddiff(depth, wtemp)), by=.(year=year4, doy)][is.finite(d)]
bd <- merge(bd[, lakeid := "ME"], ice, by=c("lakeid","year"))

fit_onsets <- function(thr){
  op <- pd[, onset(doy, d, ioff[1], thr), by=.(lakeid, year)]
  ob <- bd[, { f <- d[which.min(doy)]
              if(f < thr) onset(doy, d, ioff[1], thr) else list(on=NA_real_, lo=NA_real_, hi=NA_real_, censored=NA) },
           by=.(lakeid, year)][is.finite(on)]
  ob[, `:=`(lo=floor(on), hi=ceiling(on))]
  o <- merge(op, ob[, .(lakeid, year, on_b=on, lo_b=lo, hi_b=hi)], by=c("lakeid","year"), all=TRUE)
  ## keep the profile estimate for every year (on_p/lo_p/hi_p/src_p) and the best estimate (buoy where available)
  o[, src_p := fifelse(censored %in% TRUE, "Profiles (censored at ice-off)", "Profiles")]
  o[, `:=`(on_p=on, lo_p=lo, hi_p=hi)]
  o[, src := fifelse(is.finite(on_b), "Buoy (daily)", src_p)]
  o[is.finite(on_b), `:=`(on=on_b, lo=lo_b, hi=hi_b)]
  o <- merge(o[is.finite(on), .(lakeid, year, on, lo, hi, src, on_p, lo_p, hi_p, src_p)], ice, by=c("lakeid","year"), all.x=TRUE)
  o[year >= 1995 & year <= 2025]
}

sen <- function(x, y){ s <- outer(y, y, "-") / outer(x, x, "-"); s <- s[upper.tri(s)]
  m <- median(s[is.finite(s)]); c(slope=m, int=median(y - m*x)) }
mkp <- function(x, y) suppressWarnings(cor.test(x, y, method="kendall", exact=FALSE)$p.value)

trend_unc <- function(o){
  best <- sen(o$year, o$on)
  sim <- t(replicate(NSIM, {
    y <- runif(nrow(o), o$lo, o$hi)                      # bracket uncertainty
    s1 <- unname(sen(o$year, y)[1]); p1 <- mkp(o$year, y)
    i <- sample.int(nrow(o), replace=TRUE)               # + sampling (years) uncertainty
    s2 <- unname(sen(o$year[i], y[i])[1])
    c(s_br=s1, p_br=p1, s_tot=s2) }))
  list(best=best, p=mkp(o$year, o$on), n=nrow(o),
       br=quantile(sim[, "s_br"], c(.025, .5, .975)), p_share=mean(sim[, "p_br"] < 0.05),
       tot=quantile(sim[, "s_tot"], c(.025, .5, .975)), sim=sim)
}

o <- fit_onsets(THR)
res <- lapply(split(o, o$lakeid), trend_unc)
summ <- rbindlist(lapply(names(res), function(l){ r <- res[[l]]
  data.table(lakeid=l, n=r$n, n_censored=o[lakeid==l & src=="Profiles (censored at ice-off)", .N],
             n_buoy=o[lakeid==l & src=="Buoy (daily)", .N],
             median_bracket_d=o[lakeid==l, median(hi - lo)],
             median_onset=o[lakeid==l, median(on)],
             slope=10*r$best[["slope"]], p=r$p,
             bracket_lo=10*r$br[[1]], bracket_hi=10*r$br[[3]], share_p05=r$p_share,
             total_lo=10*r$tot[[1]], total_hi=10*r$tot[[3]]) }))
cat(sprintf("\nStratification onset (threshold %.1f kg/m3), 1995-2025, days per decade (negative = earlier):\n", THR))
print(summ, digits=3)

## Mendota profiles only (also in buoy years), as a check on mixing buoy and profile dates
op_me <- o[lakeid=="ME" & is.finite(on_p), .(lakeid, year, on=on_p, lo=lo_p, hi=hi_p)]
r_p <- trend_unc(op_me)
prof_only <- data.table(lakeid="ME", n=r_p$n, slope=10*r_p$best[["slope"]], p=r_p$p,
                        total_lo=10*r_p$tot[[1]], total_hi=10*r_p$tot[[3]])
cat("\nMendota, profiles only (all years):\n"); print(prof_only, digits=3)
cmp <- o[lakeid=="ME" & src=="Buoy (daily)" & is.finite(on_p), .(year, buoy=on, profile=on_p, diff=on_p - on,
                                                                 inside=on >= lo_p & on <= hi_p)]
cat(sprintf("buoy years: profile minus buoy onset, median %.1f d (range %.1f to %.1f); buoy date inside profile bracket in %d of %d years\n",
            median(cmp$diff), min(cmp$diff), max(cmp$diff), sum(cmp$inside), nrow(cmp)))

## onset relative to ice-off
rel <- o[, .(slope=10*sen(year, on - ioff)[["slope"]], p=mkp(year, on - ioff), med_days_after_iceoff=median(on - ioff)), by=lakeid]
cat("\nOnset minus ice-off (days per decade):\n"); print(rel, digits=3)

## threshold sensitivity
sens <- rbindlist(lapply(c(0.1, 0.3, 0.5), function(th){
  oo <- fit_onsets(th)
  oo[, { s <- sen(year, on); .(thr=th, n=.N, median_onset=median(on), slope=10*s[["slope"]], p=mkp(year, on)) }, by=lakeid] }))
cat("\nThreshold sensitivity:\n"); print(sens, digits=3)

## 1906 reference (Mendota)
j <- fread("data/Juday/Mendota_1906_temp.csv")[is.finite(temp_C)]
jd <- j[, .(d=ddiff(depth_m, temp_C)), by=.(doy=yday)][is.finite(d)]
i06 <- fread("data/ntl33_v14.csv")[lakeid=="ME" & format(ice_off, "%Y")=="1906", yday(ice_off)]
o06 <- if(length(i06)) jd[, onset(doy, d, i06[1])] else list(on=NA_real_)
cat(sprintf("\n1906 Mendota onset: day %.1f (bracket %s-%s), ice-off day %s\n", o06$on, o06$lo, o06$hi, i06[1]))

fwrite(merge(o, summ[, .(lakeid, slope_d_per_decade=slope, p, bracket_lo, bracket_hi, total_lo, total_hi)], by="lakeid"),
       "figures/figSX_southern_strat_onset.csv")
cat("wrote figures/figSX_southern_strat_onset.csv\n")

## ---- figure ----
dlab <- function(x) format(as.Date(x - 1, origin="2001-01-01"), "%b %d")
o[, lake := factor(LAKES[lakeid], LAKES)]
o[, src := factor(src, c("Profiles", "Profiles (censored at ice-off)", "Buoy (daily)"))]
## trend line and 95% band of fitted values from the 'total' Monte Carlo (bracket + bootstrap); intercept
## for each draw anchored through the median year/onset of that lake's best estimates
band <- rbindlist(lapply(names(res), function(l){ r <- res[[l]]; ol <- o[lakeid==l]
  yrs <- seq(min(ol$year), max(ol$year)); xm <- median(ol$year); ym <- r$best[["int"]] + r$best[["slope"]]*xm
  pr <- sapply(yrs, function(x) ym + r$sim[, "s_tot"] * (x - xm))
  data.table(lakeid=l, year=yrs, fit=r$best[["int"]] + r$best[["slope"]]*yrs,
             lo=apply(pr, 2, quantile, .025), hi=apply(pr, 2, quantile, .975)) }))
band[, lake := factor(LAKES[lakeid], LAKES)]
lab <- summ[, .(lake=factor(LAKES[lakeid], LAKES),
  txt=sprintf("%+.1f days per decade (95%% interval %+.1f to %+.1f)", slope, total_lo, total_hi))]
lab[lake==LAKES[["ME"]], txt := paste0(txt, sprintf("\nProfiles only: %+.1f (%+.1f to %+.1f)",
                                                    prof_only$slope, prof_only$total_lo, prof_only$total_hi))]

## ice-off drawn as its own legend entry; 1906 Mendota onset as a dashed reference line
o[, bx := lakeid=="ME" & src=="Buoy (daily)"]                       # buoy years: offset the two estimates
ice_pts <- o[, .(lake, x=year, on=ioff, src="Ice-off")]
prof_pts <- o[is.finite(on_p), .(lake, x=year - 0.2*bx, on=on_p, lo=lo_p, hi=hi_p, src=src_p)]
buoy_pts <- o[src=="Buoy (daily)", .(lake, x=year + 0.2, on, lo, hi, src="Buoy (daily)")]
pts <- rbind(prof_pts[, .(lake, x, on, src)], buoy_pts[, .(lake, x, on, src)], ice_pts)
pts[, src := factor(src, c("Profiles", "Profiles (censored at ice-off)", "Buoy (daily)", "Ice-off"))]
ref06 <- data.table(lake=factor(LAKES[["ME"]], LAKES), on=o06$on)
ybr <- c(60, 74, 91, 105, 121, 135, 152, 166)          # 1 & 15 Mar ... 1 & 15 Jun (non-leap)
g <- ggplot(pts, aes(x, on)) +
  geom_ribbon(data=band, aes(year, ymin=lo, ymax=hi), inherit.aes=FALSE, fill="grey85") +
  geom_line(data=band, aes(year, fit), color="grey25", linewidth=0.6) +
  geom_hline(data=ref06, aes(yintercept=on), linetype="dashed", linewidth=0.4) +
  geom_text(data=ref06, aes(x=2004, y=on, label="1906"), hjust=0.5, vjust=1.4, size=2.8, inherit.aes=FALSE) +
  geom_linerange(data=prof_pts, aes(x, ymin=lo, ymax=hi, color=src), linewidth=0.45, alpha=0.6, show.legend=FALSE, inherit.aes=FALSE) +
  geom_point(aes(color=src, shape=src), size=1.8) +
  geom_text(data=lab, aes(x=1994.5, y=Inf, label=txt), hjust=0, vjust=1.5, size=2.9, inherit.aes=FALSE) +
  scale_color_manual(values=c("#4393c3", "#9ecae1", "#b2182b", "grey60"), drop=FALSE, name=NULL) +
  scale_shape_manual(values=c(16, 1, 15, 2), drop=FALSE, name=NULL) +
  scale_y_continuous(labels=dlab, breaks=ybr) +
  facet_wrap(~lake, nrow=1) +
  labs(x=NULL, y="Date") +
  theme_minimal(base_size=10) +
  theme(panel.grid.minor=element_blank(), strip.text=element_text(face="bold"), legend.position="bottom")
ggsave("figures/figSX_southern_strat_onset.png", g, width=8, height=4, dpi=500, bg="white")
cat("wrote figures/figSX_southern_strat_onset.png\n")

write_captions <- function(new_caps){
  path <- "figures/captions.csv"
  old <- if(file.exists(path)) fread(path) else data.table(file=character(), title=character(), caption=character())
  fwrite(rbind(old[!file %in% new_caps$file], new_caps), path); cat("wrote", path, "\n") }
write_captions(data.table(file="figures/figSX_southern_strat_onset.png",
  title="Onset of summer stratification in Lakes Mendota and Monona",
  caption=paste(
    "Onset of stratification, the first day after ice-off on which the density difference between bottom",
    "(18-20 m) and surface (0-2 m) water exceeds 0.3 kg m-3 and remains above it for 30 days, 1995-2025.",
    "Bars span the last mixed and first stratified observation; open circles mark years in which the first cast",
    "after ice-off was already stratified (window starts at ice-off). Red squares: daily buoy data (Mendota),",
    "used when the buoy was deployed before onset; in those years the profile estimate is shown beside it. Grey triangles: ice-off date. Dashed line (Mendota): 1906 onset from Birge and Juday profiles. Line and band: Theil-Sen trend",
    "and 95% interval from Monte Carlo draws within each year's window combined with a bootstrap over years.")))

## ---- second figure: does the spring density gradient build faster? -------------------------------
## (A) bottom-minus-surface density difference through spring, early (1995-2009) vs late (2010-2025) casts,
##     profiles only for both lakes (same source in both periods), loess per period; threshold lines dashed.
## (B) date each threshold (0.1, 0.3, 0.5 kg/m3) is first crossed persistently, by year, with Theil-Sen trends
##     and 95% intervals (Monte Carlo within brackets + bootstrap over years, as above).
## Output: figures/figSX_southern_strat_thresholds.png (+ captions.csv row)
THRS <- c(0.1, 0.3, 0.5)
thr_cols <- setNames(c("#6baed6", "#2171b5", "#08306b"), sprintf("%.1f", THRS))
oo_all <- rbindlist(lapply(THRS, function(th) fit_onsets(th)[, thr := sprintf("%.1f", th)]))
tr_thr <- oo_all[, { r <- trend_unc(.SD)
  .(slope=10*r$best[["slope"]], int=r$best[["int"]], p=r$p, lo=10*r$tot[[1]], hi=10*r$tot[[3]],
    y0=min(year), y1=max(year)) }, by=.(lakeid, thr)]
cat("\nOnset trend by threshold (days per decade, 95% interval from bracket draws + bootstrap):\n")
print(tr_thr[, .(lakeid, thr, slope, lo, hi, p)], digits=3)

pdA <- pd[year >= 1995 & year <= 2025 & doy >= 91 & doy <= 200]
pdA[, period := factor(fifelse(year <= 2009, "1995–2009", "2010–2025"), c("1995–2009", "2010–2025"))]
pdA[, lake := factor(LAKES[lakeid], LAKES)]
per_cols <- c("1995–2009"="#bdbdbd", "2010–2025"="#b2182b")
## days on which each period's smoothed curve first reaches each threshold (printed, and marked in panel A)
sm <- pdA[, { f <- loess(d ~ doy, span=0.5); x <- 91:200; .(doy=x, fit=predict(f, data.frame(doy=x))) }, by=.(lake, period)]
cross <- sm[, .(thr=THRS, doy=sapply(THRS, function(t) { i <- which(fit >= t); if(length(i)) doy[min(i)] else NA_real_ })),
            by=.(lake, period)]
cat("\nDay the smoothed spring curve reaches each threshold:\n"); print(dcast(cross, lake + thr ~ period, value.var="doy"))
cat("\nSmoothed density difference (kg/m3) on 15 May, 1 Jun, 15 Jun:\n")
print(dcast(sm[doy %in% c(135, 152, 166)], lake + doy ~ period, value.var="fit"), digits=2)

## styled like the ice figure (Statistics_Ice.R): base size 8, bold panel titles, A/B tags, 6.5 in wide
th_sx <- theme_minimal(base_size=8) + theme(
  panel.grid.minor=element_blank(), legend.position="bottom", legend.key.height=unit(0.22, "cm"),
  legend.title=element_blank(), legend.text=element_text(size=7), plot.title=element_text(face="bold", size=9.2),
  axis.text=element_text(size=7), axis.title=element_text(size=8),
  axis.ticks=element_line(color="grey30", linewidth=0.3), axis.ticks.length=unit(2, "pt"),
  plot.tag=element_text(face="bold", size=11.1))
per_cols <- c("1995\u20132009"="#6b6b6b", "2010\u20132025"="#2b7bba")   # grey early, blue late (ice-figure palette)
xbr <- c(91, 121, 152, 182); xlb <- c("Apr 1", "May 1", "Jun 1", "Jul 1")
lake_panel <- function(lk, tag, show_y) {
  ggplot(pdA[lake == LAKES[[lk]]], aes(doy, d, color=period)) +
    geom_hline(yintercept=THRS, linetype="22", linewidth=0.35, color="#a05a00") +
    geom_point(size=0.7, alpha=0.4) +
    geom_line(data=sm[lake == LAKES[[lk]]], aes(doy, fit), linewidth=0.8) +
    geom_point(data=cross[lake == LAKES[[lk]] & is.finite(doy)], aes(doy, thr), size=1.6, shape=21, fill="white", stroke=0.8) +
    { if (show_y) annotate("text", x=92, y=THRS, label=sprintf("%.1f", THRS), hjust=0, vjust=-0.35, size=2.3, color="#a05a00") } +
    scale_color_manual(values=per_cols) +
    scale_x_continuous(breaks=xbr, labels=xlb, limits=c(91, 200), expand=c(0, 0)) +
    coord_cartesian(ylim=c(-0.05, 2.5)) +
    labs(x=NULL, y=if (show_y) "Bottom \u2212 surface density (kg m\u207b\u00b3)" else NULL, title=LAKES[[lk]], tag=tag) +
    th_sx + theme(plot.margin=margin(4, 8, 4, 4))
}
g2 <- (lake_panel("ME", "A", TRUE) | lake_panel("MO", "B", FALSE)) + plot_layout(guides="collect") &
  theme(legend.position="bottom")
ggsave("figures/figSX_southern_strat_thresholds.png", g2, width=6.5, height=3.2, dpi=500, bg="white")
cat("wrote figures/figSX_southern_strat_thresholds.png\n")
write_captions(data.table(file="figures/figSX_southern_strat_thresholds.png",
  title="Spring development of the density gradient in Lakes Mendota and Monona",
  caption=paste(
    "Density difference between bottom (18-20 m) and surface (0-2 m) water in each spring profile in (A) Lake Mendota",
    "and (B) Lake Monona, 1995-2009 (grey) and 2010-2025 (blue), with loess curves. Dashed lines mark 0.1, 0.3 and",
    "0.5 kg m-3, and open circles mark where each curve first reaches them.")))
