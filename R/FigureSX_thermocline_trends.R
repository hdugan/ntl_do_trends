## FigureSX_thermocline_trends.R: long-term TRENDS in thermocline depth and center of buoyancy.
## Companion to FigureSX_thermocline.R (which only draws the seasonal curves by decade).
## Input: data/profiles_clean.csv (from 02_clean_profiles.R).
## Per cast (same eligibility rule as FigureSX_thermocline.R and TableS2_ZoneTrends.R):
##   - the cast must resolve a metalimnion (rLakeAnalyzer::meta.depths top AND bottom) and be positively
##     stratified (surface warmer than bottom); otherwise it has no thermocline and is skipped
##   - thermocline depth = rLakeAnalyzer::thermo.depth (depth of the steepest density gradient)
##   - center of buoyancy = rLakeAnalyzer::center.buoyancy (buoyancy-frequency-weighted mean depth)
## Window 1 April - 31 October (northern lakes from 16 April, as in Figure 2); Crystal Lake 2012-2013
## excluded (whole-lake mixing); Crystal Bog dropped (2.5 m deep: thermocline can take only 3 values).
## Trend method = Figure 2's:
##   - residuals from a median seasonal curve per lake x metric (quantile regression, ns df = 6), so a
##     drift in sampling date within the season cannot register as a trend (thermoclines deepen through
##     summer, so this matters)
##   - one median residual per year per half-month period; a period needs >= 10 years spanning >= 20
##   - Theil-Sen slope (m per decade; positive = DEEPER), Mann-Kendall test, Benjamini-Hochberg q per lake
##   - stratified-season summary: one median residual per year over 1 June - 31 August, same test (p unadjusted)
## Outputs (figures/):
##   figSX_thermocline_trends.png   A: half-month trends (tiles); B: June-August series with Sen lines
##   figSX_thermocline_trends.csv   half-month and June-August trend table
##   captions.csv                   row for the PNG (merge-written)
suppressMessages({library(data.table); library(ggplot2); library(rLakeAnalyzer); library(splines)
                  library(quantreg); library(scales); library(patchwork)})

meta <- data.table(
  lakeid=c("TR","BM","CR","SP","AL","TB","ME","MO"),
  name  =c("Trout","Big Muskellunge","Crystal","Sparkling","Allequash","Trout Bog","Mendota","Monona"),
  group =c("No browning","No browning","Browning","No browning","No browning","Browning","Southern","Southern"),
  zmax  =c(35.7,21.3,20.4,20.0,8.0,7.9,25.3,22.5))
NORTH_IDS <- meta[group != "Southern", lakeid]

prof <- fread("data/profiles_clean.csv")[lakeid %in% meta$lakeid & !is.na(wtemp)]
prof[, `:=`(date=as.Date(sampledate), doy=yday(as.Date(sampledate)), year=year4)]
prof <- prof[doy >= 91 & doy <= 304 & !(lakeid=="CR" & year %in% c(2012,2013))]
prof <- prof[!(lakeid %in% NORTH_IDS & doy < 106)]          # northern lakes start 16 April (ice confound)

## one cast per lake-day (first if replicates share a day are already averaged upstream)
th <- prof[, {
  o <- order(depth); dd <- depth[o]; ww <- wtemp[o]
  keep <- !duplicated(dd); dd <- dd[keep]; ww <- ww[keep]
  if (length(dd) < 3) list(thermo=NA_real_, cb=NA_real_) else {
    md <- tryCatch(meta.depths(ww, dd), error=function(e) c(NA_real_, NA_real_))
    ok <- !any(is.na(md)) && ww[1] > ww[length(ww)]
    if (!ok) list(thermo=NA_real_, cb=NA_real_) else
      list(thermo = tryCatch(thermo.depth(ww, dd), error=function(e) NA_real_),
           cb     = tryCatch(center.buoyancy(ww, dd), error=function(e) NA_real_))
  }
}, by=.(lakeid, date, doy, year)]
tl <- melt(th, id.vars=c("lakeid","date","doy","year"), variable.name="metric", value.name="val")[is.finite(val)]
cat(sprintf("stratified casts with a metric: %d thermocline, %d center of buoyancy\n",
            tl[metric=="thermo", .N], tl[metric=="cb", .N]))

## seasonal detrending (Figure 2's approach)
tl[, resid := {
  fit <- if (.N >= 15) tryCatch(rq(val ~ ns(doy, df=6), tau=0.5), error=function(e) NULL) else NULL
  if (!is.null(fit)) residuals(fit) else val - median(val)
}, by=.(lakeid, metric)]

hedges <- c(91,106,121,136,152,167,182,197,213,228,244,259,274,289,305)   # 1 Apr - 31 Oct
tl[, bi := findInterval(doy, hedges)]
tl <- tl[bi >= 1 & bi < length(hedges)]
tl[, tbin := (hedges[bi] + hedges[bi+1]) / 2]

sen <- function(y, x){ n <- length(y); if (n < 3) return(NA_real_)
  d <- outer(y,y,"-")[lower.tri(diag(n))] / outer(x,x,"-")[lower.tri(diag(n))]
  median(d[is.finite(d)]) }
mk  <- function(x, y) tryCatch(suppressWarnings(cor.test(x, y, method="kendall", exact=FALSE)$p.value),
                               error=function(e) NA_real_)
MIN_YR <- 10; MIN_SPAN <- 20
trend <- function(v, year){
  n <- length(v); sp <- if (n) diff(range(year)) else 0
  if (n >= MIN_YR && sp >= MIN_SPAN) list(slope=sen(v, year)*10, p=mk(year, v), nyr=n)
  else list(slope=NA_real_, p=NA_real_, nyr=n) }

## half-month trends
yr <- tl[, .(v=median(resid)), by=.(lakeid, metric, tbin, year)]
hm <- yr[, trend(v, year), by=.(lakeid, metric, tbin)]
hm[!is.na(p), q := p.adjust(p, method="BH"), by=lakeid]
hm[, sig := !is.na(q) & q < 0.05]

## stratified-season (June-August) trend: one median residual per year
JJA <- c(152, 243)
ss_yr <- tl[doy >= JJA[1] & doy <= JJA[2], .(v=median(resid), raw=median(val), n=.N), by=.(lakeid, metric, year)]
ss <- ss_yr[, trend(v, year), by=.(lakeid, metric)]
ss <- merge(ss, meta, by="lakeid")
ss[, ref := ss_yr[, .(ref=median(raw)), by=.(lakeid, metric)][ss, on=.(lakeid, metric), ref]]
cat("\nJune-August trend (m per decade; + = deeper):\n")
print(dcast(ss, lakeid + name + group ~ metric, value.var=c("slope","p"))[order(group)], digits=2)

out <- rbind(hm[, .(lakeid, metric, window=sprintf("half-month %.1f", tbin), tbin, slope, p, q, nyr)],
             ss[, .(lakeid, metric, window="Jun-Aug", tbin=NA_real_, slope, p, q=NA_real_, nyr)])
out[, metric := fifelse(metric=="thermo", "thermocline_depth", "center_of_buoyancy")]
fwrite(out, "figures/figSX_thermocline_trends.csv")
cat("wrote figures/figSX_thermocline_trends.csv\n")
cat(sprintf("half-month tests: %d, significant (q<0.05): %d\n", hm[!is.na(p), .N], hm[sig==TRUE, .N]))
print(hm[sig==TRUE][order(lakeid, metric, tbin)], digits=2)

## ---- figure ---------------------------------------------------------------------------------
lake_lv <- meta[order(factor(group, c("No browning","Browning","Southern")), -zmax), name]
mlab <- c(thermo="Thermocline depth", cb="Center of buoyancy")
hm <- merge(hm, meta, by="lakeid")
hm[, `:=`(name=factor(name, rev(lake_lv)), mname=factor(mlab[as.character(metric)], mlab))]
hm <- hm[!is.na(slope)]

## diverging, positive (deeper) = purple, negative (shallower) = orange, grey midpoint
puor <- c("#b35806","#e08214","#fdb863","#fee0b6","#f5f5f5","#d8daeb","#b2abd2","#8073ac","#542788")
lim <- 1.5
mtick <- c(91,121,152,182,213,244,274,305)
pA <- ggplot(hm, aes(tbin, name)) +
  geom_tile(aes(fill=slope), width=15, height=0.92) +
  geom_tile(data=hm[sig==TRUE], width=14, height=0.84, fill=NA, color="black", linewidth=0.5) +
  geom_hline(yintercept=c(2.5, 4.5), color="grey40", linewidth=0.3) +
  scale_fill_gradientn(colours=puor, limits=c(-lim, lim), oob=squish,
                       name="m per decade\n(+ = deeper)", breaks=c(-1.5,-0.75,0,0.75,1.5)) +
  scale_x_continuous(breaks=(mtick[-1]+mtick[-length(mtick)])/2, labels=c("Apr","May","Jun","Jul","Aug","Sep","Oct"),
                     limits=c(91,305), expand=c(0,0)) +
  facet_wrap(~mname, nrow=1) +
  labs(x=NULL, y=NULL, title="A  Trend by half-month period") +
  theme_minimal(base_size=10) +
  theme(panel.grid=element_blank(), strip.text=element_text(face="bold"),
        plot.title=element_text(face="bold", size=10.5), legend.position="right",
        legend.title=element_text(size=8), legend.text=element_text(size=7.5))

## B: June-August center of buoyancy, seasonally adjusted (median residual + lake's Jun-Aug median)
sb <- merge(ss_yr[metric=="cb"], ss[metric=="cb", .(lakeid, ref, slope, p, name)], by="lakeid")
sb[, y := v + ref]
fitl <- sb[, { b <- sen(y, year); a <- median(y - b*year)
  .(year=range(year), yhat=a + b*range(year)) }, by=.(lakeid, name, p)]
fitl[, sigp := p < 0.05]
lab <- unique(sb[, .(name, slope, p)])
## slope in the strip title (reversed y-axis makes in-panel text placement unreliable); slope is the
## Sen trend on the residuals, in m per decade, negative = shallower
lab[, strip := sprintf("%s\n%+.2f m per decade%s", name, slope,
                       fifelse(p<0.001,"***",fifelse(p<0.01,"**",fifelse(p<0.05,"*",""))))]
strip_lv <- lab[match(lake_lv, name), strip]
for (d in list(sb, fitl)) d[lab, strip := i.strip, on="name"]
for (d in list(sb, fitl)) d[, strip := factor(strip, strip_lv)]
pB <- ggplot(sb, aes(year, y)) +
  geom_point(size=0.9, color="grey35") +
  geom_line(data=fitl, aes(y=yhat, linetype=sigp), color="#542788", linewidth=0.8) +
  scale_y_reverse() +
  scale_linetype_manual(values=c(`TRUE`="solid", `FALSE`="dashed"), guide="none") +
  facet_wrap(~strip, nrow=2, scales="free_y") +
  labs(x=NULL, y="Center of buoyancy (m)", title="B  June–August center of buoyancy (seasonally adjusted)") +
  theme_minimal(base_size=10) +
  theme(panel.grid.minor=element_blank(), panel.grid.major=element_line(color="grey93"),
        strip.text=element_text(face="bold", size=8.5), plot.title=element_text(face="bold", size=10.5),
        axis.text=element_text(size=7.5))

g <- pA / pB + plot_layout(heights=c(1, 1.35))
ggsave("figures/figSX_thermocline_trends.png", g, width=10, height=8.5, dpi=400, bg="white")
cat("wrote figures/figSX_thermocline_trends.png\n")

write_captions <- function(new_caps) {
  path <- "figures/captions.csv"
  old <- if (file.exists(path)) fread(path) else data.table(file=character(), title=character(), caption=character())
  fwrite(rbind(old[!file %in% new_caps$file], new_caps), path)
  cat("wrote", path, "\n")
}
write_captions(data.table(
  file="figures/figSX_thermocline_trends.png",
  title="Trends in thermocline depth and center of buoyancy",
  caption=paste(
    "(A) Theil-Sen trend (m per decade; positive = deeper) in thermocline depth and center of buoyancy",
    "for each lake and half-month period, from residuals of a median seasonal curve. Outlined tiles are",
    "significant (Mann-Kendall, Benjamini-Hochberg q < 0.05 within each lake). Lines separate lakes without",
    "a browning trend, browning lakes and southern lakes. (B) June-August center of buoyancy for each year",
    "(median seasonal residual plus the lake's June-August median), with Theil-Sen lines (solid where",
    "Mann-Kendall p < 0.05). Only stratified casts with a resolved metalimnion are used. Crystal Bog is not",
    "shown; Crystal Lake 2012-2013 excluded.")))
