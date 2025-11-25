#' @name PREDICTv4.1.1
#' @title Updated PREDICT Breast Cancer Prognosis and Treatment Benefit Model (v4.1.1)
#'
#' @description
#' PREDICTv4.1.1 computes individualized breast cancer survival predictions and
#' chemotherapy benefit estimates based on a patient’s demographic, tumor, and
#' treatment characteristics. This version incorporates recalibrated
#' ancestry-specific risk adjustments using contemporary U.S. data and provides
#' optional integration of Oncotype DX recurrence scores for enhanced prediction
#' in ER-positive disease.
#'
#' @import tidyverse
#' @import dplyr
#' @import tibble
#'
#' @param year Year of diagnosis.
#' @param ancestry Patient race/ethnicity. One of:
#'   \code{"White"}, \code{"Hispanic"}, \code{"Black"},
#'   \code{"Am. Indian"}, \code{"Asian/Pacific"}.
#' @param age Age at diagnosis.
#' @param smoker Smoking history indicator (0/1).
#' @param er Estrogen receptor status (0/1).
#' @param pr Progesterone receptor status (0/1).
#' @param her2 HER2 receptor status (0/1).
#' @param ki67 Ki-67 proliferation marker (0/1).
#' @param size Tumor size in millimeters.
#' @param grade Tumor grade (1–3).
#' @param screen Screening status (0 = symptomatic, 1 = screening).
#' @param nodes Number of positive lymph nodes.
#' @param radio Indicator for radiotherapy (0/1).
#' @param heart.gy Mean heart dose during radiotherapy (Gy).
#' @param horm Indicator for hormone therapy (0/1).
#' @param gen Radiotherapy generation (1, 2, 3).
#' @param traz Indicator for trastuzumab therapy (0/1).
#' @param bis Indicator for bisphosphonates (0/1).
#' @param grs Oncotype DX recurrence score (0–100).
#' @param censor Years of follow-up for prediction (5, 10, or 15).
#'
#' @export
#'
#' @examples
#' data(toyData)
#'
#' year      <- toyData$year[1]
#' ancestry  <- toyData$ancestry[1]
#' age       <- toyData$age[1]
#' smoker    <- toyData$smoker[1]
#' er        <- toyData$er[1]
#' pr        <- toyData$pr[1]
#' her2      <- toyData$her2[1]
#' ki67      <- toyData$ki67[1]
#' size      <- toyData$size[1]
#' grade     <- toyData$grade[1]
#' screen    <- toyData$screen[1]
#' nodes     <- toyData$nodes[1]
#' radio     <- toyData$radio[1]
#' heart.gy  <- toyData$heart_gy[1]
#' horm      <- toyData$horm[1]
#' gen       <- toyData$gen[1]
#' traz      <- toyData$traz[1]
#' bis       <- toyData$bis[1]
#' grs       <- toyData$grs[1]
#'
#'
#' PREDICTv4.1.1(
#'   year = year,
#'   ancestry = ancestry,
#'   age = age,
#'   smoker = smoker,
#'   er = er,
#'   pr = pr,
#'   her2 = her2,
#'   ki67 = ki67,
#'   size = size,
#'   grade = grade,
#'   screen = screen,
#'   nodes = nodes,
#'   radio = radio,
#'   heart.gy = heart.gy,
#'   horm = horm,
#'   gen = gen,
#'   traz = traz,
#'   bis = bis,
#'   grs = grs,
#'   censor = 10
#' )


PREDICTv4.1.1 <- function(ancestry="Black", year=2017, age=50, screen=0, size=20, grade=2, nodes=2,
                         er=1, her2=0, ki67=1, pr=1,
                         generation=3, horm=5, traz=0, bis=1, radio=1, heart.gy=4,
                         smoker=1, grs=21, censor=15) {

  ancestry_coeffs <- get0("ancestry_coeffs", envir = asNamespace("PREDICTv4.1.1"))
  coeffs          <- get0("coeffs",          envir = asNamespace("PREDICTv4.1.1"))

  anc_row <- ancestry_coeffs[ancestry_coeffs$ancestry == ancestry, ]

  anc0 <- anc_row$anc0
  anc1 <- anc_row$anc1

  # --- ER- / breast-cancer parameters (0 = ER-negative) ---
  age0.1    <- coeffs$age0.1
  age0.2    <- coeffs$age0.2
  size0.1   <- coeffs$size0.1
  size0.2   <- coeffs$size0.2
  nodes0.1  <- coeffs$nodes0.1
  nodes0.2  <- coeffs$nodes0.2
  grade0    <- coeffs$grade0
  screen0   <- coeffs$screen0
  year.gp0  <- coeffs$year.gp0

  # --- ER+ / breast-cancer parameters (1 = ER-positive) ---
  age1.1    <- coeffs$age1.1
  age1.2    <- coeffs$age1.2
  size1.1   <- coeffs$size1.1
  size1.2   <- coeffs$size1.2
  nodes1.1  <- coeffs$nodes1.1
  nodes1.2  <- coeffs$nodes1.2
  grade1    <- coeffs$grade1
  screen1   <- coeffs$screen1
  year.gp1  <- coeffs$year.gp1

  # --- Other-cause mortality (all ages) ---
  age.oth.1 <- coeffs$age.oth.1
  age.oth.2 <- coeffs$age.oth.2
  year.gp.oth <- coeffs$year.gp.oth

  # --- Baseline hazards ---
  bh0.i     <- coeffs$bh0.i
  bh0.1     <- coeffs$bh0.1
  bh0.2     <- coeffs$bh0.2

  bh1.i     <- coeffs$bh1.i
  bh1.1     <- coeffs$bh1.1
  bh1.2     <- coeffs$bh1.2

  bh.oth.i  <- coeffs$bh.oth.i
  bh.oth.1  <- coeffs$bh.oth.1
  bh.oth.2  <- coeffs$bh.oth.2

  # --- Other parameters ---
  r_breast  <- coeffs$r_breast
  c_other   <- coeffs$c_other
  r_other   <- coeffs$r_other

  smoker_beta_0 <- coeffs$smoker_beta_0
  smoker_beta_1 <- coeffs$smoker_beta_1

  base_br_adj_0 <- coeffs$base_br_adj_0
  base_br_adj_1 <- coeffs$base_br_adj_1
  base_oth_adj_0 <- coeffs$base_oth_adj_0
  base_oth_adj_1 <- coeffs$base_oth_adj_1

  is.wholenumber <-
    function(x, tol = .Machine$double.eps^0.5)  abs(x - round(x)) < tol

  censor <- censor
  if (is.wholenumber(censor)) { time <- 1:censor
  } else { time <- c(1:floor(censor), censor)
  }

  age.offset <- age - 24
  year.gp <- if_else(year<2011, 1, 0)
  #grs <- if_else(is.na(grs), 21, grs)

  # Generate the coefficients
  age.mfp.1   <- if_else(er==1, (age.offset/100)^.5, (age.offset/100)^3)
  age.beta.1  <- if_else(er==1, age1.1, age0.1)
  age.mfp.2   <- if_else(er==1, (age.offset/100), 0)
  age.beta.2  <- if_else(er==1, age1.2, age0.2)
  size.mfp.1  <- if_else(er==1, (size/10)^.5, log(size/10))
  size.beta.1 <- if_else(er==1, size1.1, size0.1)
  size.mfp.2  <- if_else(er==1, (size/10), 0)
  size.beta.2 <- if_else(er==1, size1.2, size0.2)
  nodes.mfp.1   <- if_else(er==1, log(nodes + 1), log(nodes + 1))
  nodes.beta.1  <- if_else(er==1, nodes1.1, nodes0.1)
  nodes.mfp.2   <- if_else(er==1, 0, 0)
  nodes.beta.2  <- if_else(er==1, nodes1.2, nodes0.2)
  grade.beta  <- if_else(er==1, grade1, grade0)
  screen.beta <- if_else(er==1, screen1, screen0)
  year.br.beta  <- if_else(er==1, year.gp1, year.gp0)
  anc.beta    <- if_else(er==1, anc1, anc0)

  ## HER2 time varying effect for ER positive disease
  her2.beta   <- case_when(her2==1 & er==1 ~ c(0.608, .532, .457, .382, .307, .231, .156, .081, .006, 0, 0, 0, 0, 0, 0),
                           her2==0 & er==1 ~ c(-.053, -.046, -.040, -.033, -.027, -.020, -.014, -.007, 0, 0, 0, 0, 0, 0, 0),
                           her2==1 & er==0 ~ 0.2316,
                           her2==0 & er==0 ~ -0.08589,
                           TRUE ~ 0)
  ki67.beta   <- case_when(ki67==1 & er==1 ~ 0.14904,
                           ki67==0 & er==1 ~ -0.11333,
                           TRUE ~0 )
  pr.beta    <- case_when(pr==1 & er==1 ~ -0.0619,
                          pr==0 & er==1 ~ 0.2624,
                          pr==1 & er==0 ~ -0.2231,
                          pr==0 & er==0 ~ 0.0296,
                          TRUE ~0)

  grs.beta <- if_else(er==0, 0,
                      if_else(is.na(grs), 0, -0.35610498 +
                                0.016989559*grs +
                                0.07830981*pmax(grs-16,0) -
                                0.093456076*pmax(grs-26,0) - log(1.45)))

  ## --- smoking adjustment ------------------------------------------------
  smoker.beta <- if_else(smoker==9, 0, if_else(smoker==0, smoker_beta_0, smoker_beta_1)) # Assume smoking RR of 2 and 10% population smokers

  ## ----baseline_adjust-----------------------------------------------------
  base.br.adj <- if_else(er==0, base_br_adj_0, base_br_adj_1)
  base.oth.adj <- if_else(er==0, base_oth_adj_0, base_oth_adj_1)

  ## ----prognostic indices -----
  # Other mortality prognostic index (mi)
  c.oth <- if_else(generation==0, 0, log(c_other)) # winton fix, for easier comparisons with cljs code
  r.oth <- if_else(radio==0, 0, log(r_other)*heart.gy)
  mi <-  age.oth.1*(age.offset/100)^-0.5 + age.oth.2*(age.offset/100)^2  +
    year.gp.oth*year.gp + smoker.beta + base.oth.adj

  # Breast cancer mortality prognostic index (pi)
  pi <- anc.beta + age.beta.1*age.mfp.1 + age.beta.2*age.mfp.2 +
    size.beta.1*size.mfp.1 + size.beta.2*size.mfp.2 +
    nodes.beta.1*nodes.mfp.1 + nodes.beta.2*nodes.mfp.2 +
    grade.beta*grade + screen.beta*screen + year.br.beta*year.gp +
    her2.beta + ki67.beta + pr.beta + base.br.adj + grs.beta
  pi <- pi[1:length(time)]

  # Treatment coefficients
  c     <- if_else(generation==0, 0, if_else(generation==2, -.248, -.446))
  h <- (case_when(er==0 ~ rep(0, 15 ),
                  er==1 & horm==0 ~ rep(0, 15),
                  er==1 & horm==5 ~  rep(-.3857, 15),
                  er==1 & horm==10 ~ c(rep(-.3857, 10), rep(-.6867, 5))))[1:length(time)]
  r     <- if_else(radio==1, log(r_breast), 0)
  t     <- rep(if_else(her2==1 & traz==1, -.3567, 0), length(time))
  b     <- rep(if_else(bis==1, -0.198, 0), length(time))

  # Treatment combined
  rx <- tibble(s=rep(0, length(time)), rx = r + h + c + t + b)
  pi.rx <- rx + pi
  mi.rx <- tibble(s = rep(mi, length(time)),
                  mi.rx = rep(mi + c.oth + r.oth, length(time))) #
  cols <- ncol(rx)

  # Non breast cancer mortality
  # Generate cumulative baseline other mortality
  base.m.cum.oth <- exp(bh.oth.i+ bh.oth.1*(log(time/10)) + bh.oth.2*((time/10)^2))

  # Generate annual baseline other mortality
  base.m.oth <- base.m.cum.oth
  for (i in 2:length(time)) {
    base.m.oth[i] <- base.m.cum.oth[i] - base.m.cum.oth[i-1] }

  # Generate the annual other cancer specific mortality rate
  m.oth <- base.m.oth*exp(mi.rx)

  # Calculate the cumulative other cancer mortality rate
  m.cum.oth <- apply(m.oth, 2, cumsum)

  # Calculate the cumulative breast cancer survival
  s.cum.oth <- exp(- m.cum.oth)
  m.cum.oth <- 1 - s.cum.oth

  m.oth <- m.cum.oth
  for (j in 1:cols) {
    for (i in 2:length(time)) {
      m.oth[i,j] <- m.cum.oth[i,j] - m.cum.oth[i-1,j]
    }
  }

  ## ------------------------------------------------------------------------
  # Generate cumulative baseline breast mortality
  base.m.cum.br <- if (er==1) {
    exp( bh1.i + bh1.1*(time/10)^-.5 + bh1.2*(time/10)^-.5*log(time/10) )
  } else {exp( bh0.i + bh0.1*log(time/10) + bh0.2*(log((time/10))^2) )
  }

  # Generate annual baseline breast mortality
  base.m.br <- base.m.cum.br
  for (i in 2:length(time)) {
    base.m.br[i] <- base.m.cum.br[i] - base.m.cum.br[i-1] }

  # Generate the annual breast cancer specific mortality rate
  m.br <- base.m.br*exp(pi.rx)

  # Calculate the cumulative breast cancer mortality rate
  m.cum.br <- apply(m.br, 2, cumsum)

  # Calculate the cumulative breast cancer survival
  s.cum.br <- exp(-m.cum.br)
  m.cum.br <- 1- s.cum.br
  m.br <- m.cum.br
  for (j in 1:cols) {
    for (i in 2:length(time)) {
      m.br[i,j] <- m.cum.br[i,j] - m.cum.br[i-1,j]
    }
  }

  # Cumulative all cause mortality conditional on surviving breast and all cause mortality
  m.cum.all <- 1 - s.cum.oth*s.cum.br
  s.cum.all <- 100 - 100*m.cum.all

  # Annual all cause mortality
  m.all <- m.cum.all
  for (j in 1:cols) {
    for (i in 2:length(time)) {
      m.all[i,j] <- m.cum.all[i,j] - m.cum.all[i-1,j]
    }
  }

  ## ------------------------------------------------------------------------
  # Proportion of all cause mortality that is breast cancer
  prop.br      <- m.br/(m.br + m.oth)
  pred.m.br    <- prop.br*m.all
  pred.cum.br  <- apply(pred.m.br, 2, cumsum)
  pred.m.oth   <- m.all - pred.m.br
  pred.cum.oth <- apply(pred.m.oth, 2, cumsum)
  pred.cum.all <- pred.cum.br + pred.cum.oth

  output <- tibble(br.s.4.1.1 =pred.cum.br[length(time), 1],
                   br.rx.4.1.1 = pred.cum.br[length(time), 2],
                   oth.s.4.1.1 =pred.cum.oth[length(time), 1],
                   oth.rx.4.1.1 = pred.cum.oth[length(time), 2]) |>
    mutate(benefit4.1.1 = (br.s.4.1.1 + oth.s.4.1.1) - (br.rx.4.1.1 + oth.rx.4.1.1))

  return(output)
}
