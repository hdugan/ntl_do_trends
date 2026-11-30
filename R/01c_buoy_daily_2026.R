## 01c_buoy_daily_2026.R: daily water temperature from the 2026 Lake Mendota buoy record, in the same
## format as the NTL-LTER daily buoy product (data/Buoy/ntl130_1_v14.csv: year4, sampledate, daynum, depth,
## wtemp, flag_wtemp), so scripts can simply rbind the two.
## Input:  data/Buoy/Lake_Mendota_2026-04-01_to_2026-11-25.csv -- 1-minute data, 2026-04-07 to 2026-11-24,
##         thermistors at 0, 0.5, 1, 1.5, 2 and 3-20 m (1-m steps). Timestamps are local time (July surface
##         temperature peaks at ~15-16 h and bottoms out at ~7 h), so days are local calendar days.
## Output: data/Buoy/ntl130_daily_2026.csv
## Daily value = mean of that day's 1-minute readings at each depth, kept only if the day has >= 12 h of
## readings at that depth (drops the partial deployment and retrieval days); flag_wtemp left blank.
## Readings outside 0-35 degC are treated as missing (none in this file).
suppressMessages(library(data.table))
IN  <- "data/Buoy/Lake_Mendota_2026-04-01_to_2026-11-25.csv"
OUT <- "data/Buoy/ntl130_daily_2026.csv"
MIN_OBS <- 12 * 60      # 1-minute readings needed for a daily mean

hdr <- names(fread(IN, nrows=0))
tc  <- grep("^water_temp_.*_c$", hdr, value=TRUE)
d <- fread(IN, select=c("timestamp", tc))
d[, sampledate := as.IDate(substr(timestamp, 1, 10))]
m <- melt(d, id.vars="sampledate", measure.vars=tc, variable.name="col", value.name="wtemp")
m[, depth := as.numeric(sub("_", ".", sub("^water_temp_(.*)m_c$", "\\1", col)))]
m[!is.finite(wtemp) | wtemp < 0 | wtemp > 35, wtemp := NA_real_]
day <- m[, .(wtemp=mean(wtemp, na.rm=TRUE), n=sum(is.finite(wtemp))), by=.(sampledate, depth)]
dropped <- day[n < MIN_OBS, .N, by=sampledate]
day <- day[n >= MIN_OBS]
out <- day[, .(year4=year(sampledate), sampledate, daynum=yday(sampledate), depth, wtemp=round(wtemp, 3),
               flag_wtemp="")]
setorder(out, sampledate, depth)
fwrite(out, OUT)
cat(sprintf("wrote %s: %d days (%s to %s), %d depths; dropped %d partial day(s): %s\n", OUT,
            uniqueN(out$sampledate), min(out$sampledate), max(out$sampledate), uniqueN(out$depth),
            nrow(dropped), paste(dropped$sampledate, collapse=", ")))
