## ----echo = FALSE, message = FALSE--------------------------------------------

# Use tinytex (instead of MiKTex) to generate PDFs. See -Tools -Global options -Sweave. Use tinytex.
# tinytex::install_tinytex()

# Use this code to update packages:
# tinytex::tlmgr_update(self = TRUE, all = TRUE)

library(dplyr); library(flextable); library(knitr); library(officer); library(tidyr)

knitr::opts_chunk$set(collapse = T, comment = "#>")
options(tibble.print_min = 4L, tibble.print_max = 4L)
flextable::set_flextable_defaults(fonts_ignore = TRUE)

## ----echo = FALSE, results = 'asis'-------------------------------------------
tab.df01 <- data.frame(
   sampling = c("Representative","Representative","Two stage representative","Representative","Pooled representative"),
   outcome = c("Pr DF","SSe","SSe","SSe","SSe"),
   detail = c("Imperf Se, perf Sp","Imperf Se, perf Sp","Imperf Se, perf Sp", 
    "Imperf Se, perf Sp, known N","Imperf Se, perf Sp"),
   fun = c("rsu.sspfree.rs","rsu.sssep.rs","rsu.sssep.rs2st","rsu.sssep.rsfreecalc","rsu.sssep.rspool"))

# Create a header key data frame:
hkey.df <- data.frame(col_keys = c("sampling","outcome","detail","fun"),
  h1 = c("Sampling","Outcome","Detail","Function"), stringsAsFactors = FALSE)

# Create table:
caption.t <- "Functions in epiR to estimate sample size using representative population sampling data."
border_h = fp_border(color = "black", width = 1)

ft <- flextable(tab.df01) %>%
  width(j = 1, width = 1.50) %>%
  width(j = 2, width = 1.00) %>%
  width(j = 3, width = 2.00) %>%
  width(j = 4, width = 1.50) %>%
  set_header_df(mapping = hkey.df, key = "col_keys") %>%
  font(j = 4, fontname = "Courier New", part = "body") %>%
  fontsize(size = 9, part = "all") %>%
  bg(bg = "grey80", part = "header") %>%
  hline_top(border = border_h, part = "header") %>%
  hline_bottom(border = border_h, part = "header") %>%
  align(align = "left", part = "all") %>%
  set_caption(caption = caption.t) %>%
  footnote(i = 1, j = 2, value = as_paragraph(" Pr DF: Probability of disease freedom."), ref_symbols = " a", part = "body", inline = FALSE, sep = "; ") %>%
  fontsize(size = 9, part = "footer")
ft

## ----message = FALSE----------------------------------------------------------
library(epiR)
rsu.sssep.rs(N = NA, pstar = 0.05, se.p = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sspfree.rs(N = NA, prior = 0.50, p.intro = 0.01, pstar = 0.05, pfree = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rs(N = 500, pstar = 0.05, se.p = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rsfreecalc(N = 5000, pstar = 0.05, mse.p = 0.95, 
   msp.p = 0.95, se.u = 0.90, sp.u = 0.98, method = "hypergeometric", 
   max.ss = 32000)$summary

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rsfreecalc(N = 5000, pstar = 0.10, mse.p = 0.95, 
   msp.p = 0.95, se.u = 0.90, sp.u = 0.98, method = "hypergeometric", 
   max.ss = 32000)$summary

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rs(N = 20000, pstar = 0.005, se.p = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rs(N = NA, pstar = 0.05, se.p = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rs2st(H = 20000, N = NA, pstar.c = 0.005, pstar.u = 0.05, se.p = 0.95, 
   se.c = 0.95, se.u = 0.90)

## ----echo = FALSE, results = 'asis'-------------------------------------------
tab.df02 <- data.frame(
   sampling = c("Representative","Two stage representative","Representative","Representative","Pooled  representative","Representative","Representative"),
   outcome = c("SSSe","SSSe","SSSe","SSSe","SSSe","SSSe","SSSp"),
   detail = c("Imperf Se, perf Sp","Imperf Se, perf Sp","Imperf Se, perf Sp, mult comp", "Imperf Se, imperf Sp","Imperf Se, perf Sp","Imperf Se, perf Sp","Imperf Sp"),
   fun = c("rsu.sep.rs","rsu.sep.rs2st","rsu.sep.rsmult","rsu.sep.rsfreecalc","rsu.sep.rspool","rsu.sep.rsvarse","rsu.spp.rs"))

# Create a header key data frame:
hkey.df <- data.frame(col_keys = c("sampling","outcome","detail","fun"),
  h1 = c("Sampling","Outcome","Detail","Function"), stringsAsFactors = FALSE)

# Create table:
caption.t <- "Functions in epiR to estimate surveillance system sensitivity (SSSe) using representative population sampling data."
border_h = fp_border(color = "black", width = 1)

ft <- flextable(tab.df02) %>%
  width(j = 1, width = 1.50) %>%
  width(j = 2, width = 1.00) %>%
  width(j = 3, width = 2.00) %>%
  width(j = 4, width = 1.50) %>%
  set_header_df(mapping = hkey.df, key = "col_keys") %>%
  font(j = 4, fontname = "Courier New", part = "body") %>%
  fontsize(size = 9, part = "all") %>%
  bg(bg = "grey80", part = "header") %>%
  hline_top(border = border_h, part = "header") %>%
  hline_bottom(border = border_h, part = "header") %>%
  align(align = "left", part = "all") %>%
  set_caption(caption = caption.t)
ft

## ----message = FALSE----------------------------------------------------------
rsu.sep.rs(N = NA, n = 300, pstar = 0.01, se.u = 0.95)

## ----message = FALSE----------------------------------------------------------
N <- seq(from = 80, to = 100, by = 5)
n <- rep(30, times = length(N))

herd.sep <- rsu.sep.rs(N = N, n = n, pstar = 0.01, se.u = 0.95)
sort(round(herd.sep, digits = 2))

## ----message = FALSE----------------------------------------------------------
# Diagnostic test sensitivities and the number of samples tested at each laboratory:
se.t1 <- 0.80; se.t2 <- 0.70
n.lab1 <- 50; n.lab2 <- 23

# Create a vector of test sensitivities for each sample:
se.all <- c(rep(se.t1, times = n.lab1), rep(se.t2, times = n.lab2))
rsu.sep.rsvarse(N = n.lab1 + n.lab2, pstar = 0.05, se.u = se.all)

## ----echo = FALSE, results = 'asis'-------------------------------------------
tab.df03 <- data.frame(
   sampling = c("Representative","Representative"),
   outcome = c("Pr DF","Equ Pr DF"),
   detail = c("Imperf Se, perf Sp","Imperf Se, perf Sp"),
   fun = c("rsu.pfree.rs","rsu.pfree.equ"))

# Create a header key data frame:
hkey.df <- data.frame(col_keys = c("sampling","outcome","detail","fun"),
  h1 = c("Sampling","Outcome","Detail","Function"), stringsAsFactors = FALSE)

# Create table:
caption.t <- "Functions in epiR to estimate the probability of disease freedom using representative population sampling data."
border_h = fp_border(color = "black", width = 1)

ft <- flextable(tab.df03) %>%
  width(j = 1, width = 1.50) %>%
  width(j = 2, width = 1.00) %>%
  width(j = 3, width = 2.00) %>%
  width(j = 4, width = 1.50) %>%
  set_header_df(mapping = hkey.df, key = "col_keys") %>%
  font(j = 4, fontname = "Courier New", part = "body") %>%
  fontsize(size = 9, part = "all") %>%
  bg(bg = "grey80", part = "header") %>%
  hline_top(border = border_h, part = "header") %>%
  hline_bottom(border = border_h, part = "header") %>%
  align(align = "left", part = "all") %>%
  set_caption(caption = caption.t) %>%
  footnote(i = 1, j = 2, value = as_paragraph(" Pr DF: Probability of disease freedom."), ref_symbols = " a", part = "body", inline = FALSE, sep = "; ") %>%
  fontsize(size = 9, part = "footer")
ft

## ----surv01, warning = FALSE, echo = TRUE, fig.cap = "Line plot showing the probability of disease freedom (red) and the probability of disease introduction (blue) as a function of calendar date.", out.width = "80%", fig.align = "center"----
library(ggplot2); library(lubridate); library(scales)

# Define a vector disease incursion probabilities (January to December):
p.intro <- c(0.01,0.01,0.01,0.02,0.04,0.10,0.10,0.10,0.08,0.06,0.04,0.02)

rval.df <- rsu.pfree.rs(se.p = rep(0.65, times = 12), p.intro = p.intro, 
   prior = 0.50, by.time = TRUE)

# Re-format rval.df ready for for ggplot2:
gdat.df <- data.frame(mnum = rep(1:12, times = 2),
   mchar = rep(seq(as.Date("2020/1/1"), by = "month", length.out = 12), times = 2),                 
   class = c(rep("Disease introduction", times = length(p.intro)), 
             rep("Disease freedom", times = length(p.intro))),
   prob = c(rval.df$PIntro, rval.df$PFree))

# Plot the results:
ggplot(data = gdat.df, aes(x = mchar, y = prob, group = class, col = class)) +
  theme_bw() +
  geom_point() + 
  geom_line() +
  scale_colour_manual(values = c("red", "dark blue")) + 
  scale_x_date(breaks = date_breaks("1 month"), labels = date_format("%b"),
     name = "Month") +
  scale_y_continuous(limits = c(0,1), name = "Probability") +
  geom_hline(aes(yintercept = 0.95), linetype = "dashed", col = "blue") +
  guides(col = guide_legend(title = "")) +
  theme(legend.position = "inside", legend.position.inside = c(0.8,0.5))

## ----echo = FALSE, results = 'asis'-------------------------------------------
tab.df04 <- data.frame(
   sampling = c("Risk-based","Risk-based","Risk-based","Risk-based"),
   outcome = c("SSSe","SSSe","SSSe","SSSe"),
   detail = c("Single Se for RGs, perf Sp","Multiple Se within RGs, perf Sp","Two stage sampling, 1 risk factor","Two stage sampling, 2 risk factors"),
   fun = c("rsu.sssep.rbsrg","rsu.sssep.rbmrg","rsu.sssep.rb2st1rf","rsu.sssep.rb2st2rf"))

# Create a header key data frame:
hkey.df <- data.frame(col_keys = c("sampling","outcome","detail","fun"),
  h1 = c("Sampling","Outcome","Detail","Function"), stringsAsFactors = FALSE)

# Create table:
caption.t <- "Functions in epiR to estimate sample size using risk based sampling data."
border_h = fp_border(color = "black", width = 1)

ft <- flextable(tab.df04) %>%
  width(j = 1, width = 1.50) %>%
  width(j = 2, width = 1.00) %>%
  width(j = 3, width = 2.00) %>%
  width(j = 4, width = 1.50) %>%
  set_header_df(mapping = hkey.df, key = "col_keys") %>%
  font(j = 4, fontname = "Courier New", part = "body") %>%
  fontsize(size = 9, part = "all") %>%
  bg(bg = "grey80", part = "header") %>%
  hline_top(border = border_h, part = "header") %>%
  hline_bottom(border = border_h, part = "header") %>%
  align(align = "left", part = "all") %>%
  set_caption(caption = caption.t) %>%
  footnote(i = 1, j = 3, value = as_paragraph("  RGs: Risk groups."), ref_symbols = " a", part = "body", inline = FALSE, sep = "; ") %>%
  fontsize(size = 9, part = "footer")
ft

## ----message = FALSE----------------------------------------------------------
# Generate a matrix listing the proportions of samples for each test in each 
# risk group (the number of rows equal the number of risk groups, the number 
# of columns equal the number of tests):
m <- rbind(1,1,1); m

rsu.sssep.rbmrg(pstar = 0.01, rr = c(5,3,1), ppr = c(0.1,0.1,0.8),
   spr = c(0.4,0.4,0.2), spr.rg = m, se.p = 0.95, se.u = 0.95)

# The design prevalence (pstar) is 0.01. The relative risks of disease (rr) for 
# dairy, mixed and beef herds are 5, 3, and 1, respectively. The proportions of 
# dairy, mixed and beef herds in the population (ppr) are 0.1, 0.1 and 0.8, 
# respectively. You intend to allocate 0.4, 0.4 and 0.2 of your sampling effort 
# (spr) to dairy, mixed and beef herds, respectively. All herds in each of the 
# three risk groups receive the same test so object m is a one column, three 
# row matrix comprised of 1s.

## ----message = FALSE----------------------------------------------------------
# Generate a matrix listing the proportions of samples for each test in each 
# risk group (the number of rows equal the number of risk groups, the number 
# of columns equal the number of tests):
m <- rbind(c(0.8,0.2), c(0.5,0.5), c(0.7,0.3)); m

rsu.sssep.rbmrg(pstar = 0.01, rr = c(5,3,1), ppr = c(0.1,0.1,0.8),
   spr = c(0.4,0.4,0.2), spr.rg = m, se.p = 0.95, se.u = c(0.92,0.80))

# The design prevalence (pstar) is 0.01. The relative risks of disease (rr) for 
# dairy, mixed and beef herds are 5, 3, and 1, respectively. The proportions of 
# dairy, mixed and beef herds in the population (ppr) are 0.1, 0.1 and 0.8, 
# respectively. You intend to allocate 0.4, 0.4 and 0.2 of your sampling effort 
# (spr) to dairy, mixed and beef herds, respectively. The proportion of dairy, 
# mixed and beef herds receiving the first test is 0.80, 0.50 and 0.70. The 
# proportion of dairy, mixed and beef herds receiving the second test is 
# (1 - 0.80), (1 - 0.50) and (1 - 0.70) i.e., 0.20, 0.50 and 0.30, respectively. 
# Object m is a three row, two column matrix listing these probabilities. 
# The rows of object m must sum to one.

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rbsrg(pstar = 0.01, rr = c(5,3,1), ppr = c(0.10,0.10,0.80), 
   spr = c(0.50,0.30,0.20), se.p = 0.95, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rb2st2rf(rr.c = c(5,3,1), ppr.c = c(0.10,0.20,0.70), 
   spr.c = c(0.40,0.40,0.20),
   pstar.c = 0.02,
   rr.u = c(4,1), ppr.u = c(0.1, 0.9), spr.u = c(1,0),
   pstar.u = 0.10, 
   se.p = 0.95, se.c = 0.95, se.u = 0.95)

## ----echo = FALSE, results = 'asis'-------------------------------------------
tab.df05 <- data.frame(
   sampling = c("Risk-based","Risk-based","Risk-based"),
   outcome = c("SSSe","SSSe","SSSe"),
   detail = c("Varying Se, perf Sp","Varying Se, perf Sp, 1 risk factor","Varying Se, perf Sp, 2 risk factors"),
   fun = c("rsu.sep.rb","rsu.sep.rb1rf","rsu.sep.rb2rf"))

# Create a header key data frame:
hkey.df <- data.frame(col_keys = c("sampling","outcome","detail","fun"),
  h1 = c("Sampling","Outcome","Detail","Function"), stringsAsFactors = FALSE)

# Create table:
caption.t <- "Functions in epiR to estimate surveillance system sensitivity using risk based sampling data."
border_h = fp_border(color = "black", width = 1)

ft <- flextable(tab.df05) %>%
  width(j = 1, width = 1.50) %>%
  width(j = 2, width = 1.00) %>%
  width(j = 3, width = 2.00) %>%
  width(j = 4, width = 1.50) %>%
  set_header_df(mapping = hkey.df, key = "col_keys") %>%
  font(j = 4, fontname = "Courier New", part = "body") %>%
  fontsize(size = 9, part = "all") %>%
  bg(bg = "grey80", part = "header") %>%
  hline_top(border = border_h, part = "header") %>%
  hline_bottom(border = border_h, part = "header") %>%
  align(align = "left", part = "all") %>%
  set_caption(caption = caption.t)
ft

## ----message = FALSE----------------------------------------------------------
# There are 1784 herds in the study area:
H <- 1784

# Twenty of the 1784 herds are sampled. Generate 20 herds of varying size:
set.seed(1234)
hsize <- rlnorm(n = 20, meanlog = log(10), sdlog = log(8))
hsize <- round(hsize + 20, digits = 0)

# Generate a matrix listing the number of growers and finishers in each of the 
# 20 sampled herds. Assume that anywhere between 80% and 95% of the pigs in 
# each herd are growers:
set.seed(1234)
pctg <- runif(n = 20, min = 0.80, max = 0.95)
ngrow <- round(pctg * hsize, digits = 0)
nfini <- hsize - ngrow
N <- cbind(ngrow, nfini)

# Generate a matrix listing the number of grower and finisher pigs sampled from 
# each herd. Fifteen pigs from each herd are sampled. If there's less than 
# 15 pigs we sample the entire herd:
nsgrow <- rep(0, times = 20)
nsfini <- ifelse(nfini <= 15, nfini, 15)
n <- cbind(nsgrow, nsfini)

# The herd-level design prevalence is 0.01 and the individual pig-level design 
# prevalence is 0.05: 
pstar.c <- 0.01
pstar.u <- 0.05

# For herds in the high-risk area the probability being A. hyopneumoniae 
# positive is 3.5 times that of herds in the low-risk area. Ninety percent of 
# herds are in the low risk area and 10% are in the high risk area:
rr.c <- c(3.5,1)
ppr.c <- c(0.1,0.9) 

# We've sampled 15 herds from the high risk area and 5 herds from the low risk 
# area. Above, for vector rr.c, the relative risk for the high risk group is 
# listed first so the vector rg follows this order:
rg <- c(rep(1, times = 15), rep(2, times = 5))

# The probability being A. hyopneumoniae positive for finishers is 5 times that 
# of growers. For the matrices N and n growers are listed first then finishers. 
# Vector rr.u follows the same order:
rr.u <- c(1,5)

# The diagnostic sensitivity of the A. hyopneumoniae ELISA is 0.95:
se.u <- 0.95

tmp.rb2st <- rsu.sep.rb2st(H = H, N = N, n = n, 
   pstar.c = pstar.c, pstar.u = pstar.u,
   rg = rg, rr.c = rr.c, rr.u = rr.u,
   ppr.c = ppr.c, ppr.u = NA,
   se.u = se.u)
tmp.rb2st$se.p

## ----message = FALSE----------------------------------------------------------
# Generate a matrix listing the proportion of growers and finishers in each of 
# the 20 sampled herds:

ppr.u <- cbind(rep(0.9, times = 20), rep(0.1, times = 20))

# Set H (the number of clusters) and N (the number of surveillance units within 
# each cluster) to NA:
tmp.rb2st <- rsu.sep.rb2st(H = NA, N = NA, n = n, 
   pstar.c = pstar.c, pstar.u = pstar.u,
   rg = rg, rr.c = rr.c, rr.u = rr.u,
   ppr.c = ppr.c, ppr.u = ppr.u,
   se.u = se.u)
tmp.rb2st$se.p

## ----message = FALSE----------------------------------------------------------
rsu.sep.pass(step.p = c(0.10,0.20,0.90,0.99), pstar.c = 0.01,
   p.inf.u = 0.98, N = 1000, n = 5, se.u = 0.90)

## ----message = FALSE----------------------------------------------------------
rsu.adjrisk(rr = c(5,1), ppr = c(0.10,0.90))

## ----message = FALSE----------------------------------------------------------
rsu.pstar(N = 193000, n = 7764, se.p = 0.95, se.u = 0.85) * 100000

## ----message = FALSE----------------------------------------------------------
rsu.sep(N = 193000, n = 7764, pstar = 10 / 100000, se.u = 0.85)

## ----message = FALSE----------------------------------------------------------
rsu.sssep.rs(N = 193000, pstar = 10 / 100000, se.p = 0.95, se.u = 0.85)

## ----message = FALSE----------------------------------------------------------
# Se and Sp of RBPT:
rbpt.se500 <- 0.950; rbpt.sp500 <- 0.900
rbpt.se025 <- 0.900; rbpt.sp025 <- 0.750
rbpt.se975 <- 0.990; rbpt.sp975 <- 0.950  
  
# Se and Sp of the Brucella abortus I-ELISA:
elisa.se500 <- 0.931; elisa.sp500 <- 0.999
elisa.se025 <- 0.889; elisa.sp025 <- 0.994
elisa.se975 <- 0.960; elisa.sp975 <- 1.000

# Matrices defining sensitivity and specificity for the two diagnostic tests and 
# covariance between RBPT and I-ELISA test results for disease positive and 
# disease negative individuals:
se <- matrix(c(rbpt.se500, elisa.se500), ncol = 1, byrow = TRUE); se
sp <- matrix(c(rbpt.sp500, elisa.sp500), ncol = 1, byrow = TRUE); sp
tcovar <- epi.tcovar(se1 = rbpt.se500, se2 = elisa.se500, sp1 = rbpt.sp500, 
   sp2 = elisa.sp500, f.pos = 0.5, f.neg = 0.5, scale = "max")

# Lower bound of sensitivity and specificity estimates. Use these for a 
# sensitivity analysis.
# se <- matrix(c(rbpt.se025, elisa.se025), ncol = 1, byrow = TRUE)
# sp <- matrix(c(rbpt.sp025, elisa.sp025), ncol = 1, byrow = TRUE)
# tcovar.025 <- epi.tcovar(se1 = rbpt.se025, se2 = elisa.se025, 
#   sp1 = rbpt.sp025, sp2 = elisa.sp025, f.pos = 0.5, f.neg = 0.5, 
#   scale = "max")

# Upper bound of sensitivity and specificity estimates. Use these for a 
# sensitivity analysis.
# se <- matrix(c(rbpt.se975, elisa.se975), ncol = 1, byrow = TRUE)
# sp <- matrix(c(rbpt.sp975, elisa.sp975), ncol = 1, byrow = TRUE)
# tcovar.975 <- epi.tcovar(se1 = rbpt.se975, se2 = elisa.se975, 
#   sp1 = rbpt.sp975, sp2 = elisa.sp975, f.pos = 0.5, f.neg = 0.5, 
#   scale = "max")

test.perf <- rsu.dxtest(se = se, sp = sp, covar.pos = tcovar$pos$covar, 
   covar.neg = tcovar$neg$covar, tconf.int = 0.95, method = "exact", 
   interpretation = "series", conf.int = 0.95, nsim = 999)  
test.perf

test.se <- test.perf$dependent$est[test.perf$dependent$test == "se"]
test.sp <- test.perf$dependent$est[test.perf$dependent$test == "sp"]

# Assume that for B. abortus positive herds the within herd prevalence is 
# relatively high at 0.15:
whprev <- 0.15

# Vector of typical herd sizes:
hsize <- c(5,10,50,100)

# Generate a data frame to return the number of animals to sample and the 
# expected HSe and HSp for each herd:
rval.df <- data.frame(hsize = hsize, D = NA, n = NA, HSe = NA, HSp = NA)
rval.df

# What is the expected number of disease positive cattle for each herd of a 
# given size, based on whprev:
rval.df$D <- pmax(1, ceiling(whprev * rval.df$hsize - 1e-8)); rval.df$D

# Number of animals to sample per herd to return a HSe of at least 0.95:
rval.df$n <- mapply(function(N){
  for (n in seq_len(N)){
    HSe <- epi.herdtest(se = test.se, sp = test.sp, P = whprev, N = N, n = n, 
       k = 1)$herd$HSe
    if (HSe >= 0.95) return(as.numeric(n))
  }
  as.numeric(N)
}, rval.df$hsize)

# Herd sensitivity for the specified number of animals sampled:
rval.df$HSe <- mapply(function(N, n){
  if (is.na(n)) return(NA_real_)
  epi.herdtest(se = test.se, sp = test.sp, P = whprev, N = N, n = n, 
     k = 1)$herd$HSe
}, rval.df$hsize, rval.df$n)
rval.df

# Function rsu.sep.rsfreecalc returns the same result for herd sensitivity, HSe: 
N <- rval.df$hsize[rval.df$hsize == 100]
n <- rval.df$n[rval.df$hsize == 100]
rsu.sep.rsfreecalc(N = N, n = n, c = 1, pstar = whprev, se.u = test.se, 
   sp.u = test.sp)

# Herd specificity for the specified number of animals sampled:
rval.df$HSp <- mapply(function(N, n){
  if (is.na(n)) return(NA_real_)
  epi.herdtest(se = test.se, sp = test.sp, P = whprev, N = N, n = n, 
     k = 1)$herd$HSp
}, rval.df$hsize, rval.df$n)
rval.df

# Function rsu.spp.rs returns a similar (but not exactly the same) result for 
# herd specificity, HSp:
N <- rval.df$hsize[rval.df$hsize == 100]
n <- rval.df$n[rval.df$hsize == 100]
rsu.spp.rs(N = N, n = n, c = 1, sp.u = test.sp)

# Use function epi.herdtest if you believe that each test succeeds or fails 
# independently, both for diseased and healthy animals. Use function rsu.spp.rs 
# if you have good reason to think that false positives are a fixed property of 
# particular animals.

# Set the summary estimate of HSe weighted by the proportion of herds of each 
# size in the population:
rval.df$hprop <- c(0.45,0.30,0.20,0.05); sum(rval.df$hprop)

hse.pop <- sum(rval.df$hprop * rval.df$HSe); hse.pop
# Herd sensitivity is 0.9405642.

hsp.pop <- sum(rval.df$hprop * rval.df$HSp); hsp.pop
# Herd specificity is 0.9949004.

## ----message = FALSE----------------------------------------------------------
# Between herd prevalence:
bhprev <- 0.5

# Calculate the number of herds to be sampled and tested. The total number of 
# herds is unknown so set N = NA:
nherd.test <- epi.sssimpleestb(N = NA, Py = bhprev, epsilon = 0.05, 
   error = "absolute", se = hse.pop, sp = hsp.pop, nfractional = FALSE, 
   conf.level = 0.95)
nherd.test

## ----message = FALSE----------------------------------------------------------
# A total of 438 herds will be sampled. Estimate the number of tested herds in 
# the 5, 10, 50 and 100 herd size categories:

rval.df$ntherd <- round(rval.df$hprop * nherd.test, digits = 0)
rval.df

# Estimated number of RBPT (screening) tests:
rval.df$nRBPT <- rval.df$ntherd * rval.df$n

# The number of I-ELISA (confirmatory) tests equals the number of animals that 
# screen positive. Because the result of the RBPT decides who gets confirmed, 
# the covariance between the tests does not change the number of confirmatory 
# tests. It only changes how many of them come back positive.

# What is the probability that an infected animal screens positive:
spos.infp <- whprev * se[1] + (1 - whprev) * (1 - sp[1])

# What is the probability that a non-infected animal screens positive:
spos.infn <- 1 - sp[1]

# Probability of screening positive:
spos <- bhprev * spos.infp + (1 - bhprev) * spos.infn

rval.df$nELISA <- ceiling(rval.df$nRBPT * spos)
rval.df

# Estimates of the total number of RBPT and I-ELISA tests:
sum(rval.df$nRBPT)
sum(rval.df$nELISA)

# It would be wise to increase our sample size estimates by 10 to 15% to account 
# for loses during sampling, transport and processing:
ceiling(sum(rval.df$nRBPT) * c(1.10, 1.15))
ceiling(sum(rval.df$nELISA) * c(1.10, 1.15))

