#' How the predicted treatment effect depends on the assumed incubation period.
#'
#' Therapeutic simulations use t = 0 as symptom onset and reach it by advancing
#' the infection-time model without drug for pars$symptom_onset_day days. That
#' parameter is not identifiable: no observation in the calibration set carries
#' information about it, because the trial reports outcomes from randomisation,
#' not from infection. It nevertheless fixes where t = 0 sits on the modelled
#' course, and therefore how much of the viral expansion is still ahead of a
#' treatment that starts on day 1.
#'
#' This script quantifies that dependence. At each candidate onset the three
#' HFRS mortality weights are rescaled so that the representative placebo
#' patient still reproduces the 8.547% placebo mortality of the Huggins trial
#' (10 of 117), which is the model's one scalar calibration target. Mortality is
#' linear in those weights, so the rescaling is a pure scale on the absolute
#' risks and leaves every relative risk reduction unchanged; the comparison
#' below is therefore between models that all meet the calibration target
#' exactly, and differs only in the assumed incubation period.
#'
#' Two quantities are then reported against the onset:
#'
#'   (a) the post-onset timing observables that were NOT used in calibration,
#'       against the clinical observations in supplementary table S3; and
#'
#'   (b) the day-1 relative risk reduction achievable by ribavirin, both at the
#'       shipped potency and at the structural ceiling, obtained by setting
#'       Emax_RBV -> 1 and EC50_RBV -> 0, that is a hypothetical agent that
#'       blocks viral replication completely and instantly from day 1. The
#'       ceiling does not depend on any drug parameter, so a reader who rejects
#'       the shipped pharmacodynamics still has to accept it.
#'
#' The result is the central structural finding of the article: the timing
#' observables and the trial's own ribavirin arm require incompatible values of
#' this one parameter, and the gap cannot be closed by any antiviral potency.
#'
#' Run from the project root: Rscript R/burnin_sensitivity.R

if (!file.exists("DESCRIPTION") || !dir.exists("model")) {
  stop("run this from the project root: Rscript R/burnin_sensitivity.R")
}

suppressPackageStartupMessages({
  library(deSolve)
  library(ggplot2)
  library(gridExtra)
})

source("model/hantavirus_qsp.R")
source("model/parameters.R")
source("R/pk_models.R")
source("R/pd_models.R")
source("R/simulate_trial.R")
source("R/analysis.R")

# --- the calibration target and the trial's own arms -------------------------
OBS_DEATHS   <- 10
OBS_N        <- 117
OBS_MORT     <- OBS_DEATHS / OBS_N          # 8.547%
RBV_DEATHS   <- 3
RBV_N        <- 125
RBV_MORT     <- RBV_DEATHS / RBV_N          # 2.400%
TRIAL_RRR    <- 100 * (OBS_MORT - RBV_MORT) / OBS_MORT   # 71.9% unadjusted

# Observed post-onset timings cited in supplementary table S3.
OBS_PLT_NADIR    <- c(4, 1, 6)    # median, range low, range high  [25]
OBS_CD8_PEAK_MAX <- 14            # "within the first two weeks"   [20]
OBS_VCLEAR       <- c(9, 16)      # [19] and [26]

ONSETS <- c(4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16)
V_CLEARED <- 1e4                  # the establishment threshold used throughout

p_base <- get_parameters()

rows <- vector("list", length(ONSETS))
for (i in seq_along(ONSETS)) {
  onset <- ONSETS[i]
  message(sprintf("[%d/%d] symptom_onset_day = %g", i, length(ONSETS), onset))

  p <- p_base
  p$symptom_onset_day <- onset

  # Rescale the weights so the calibration target is met at this onset.
  p$w_K_HFRS <- 0.12; p$w_L_HFRS <- 0.02; p$w_C_HFRS <- 0.05
  probe   <- simulate_patient(p, "placebo", t_start = 0, t_end = 21)
  m_raw   <- extract_endpoints_from_simulation(probe, p, "HFRS")$mortality_prob
  w_scale <- OBS_MORT / m_raw
  p$w_K_HFRS <- 0.12 * w_scale
  p$w_L_HFRS <- 0.02 * w_scale
  p$w_C_HFRS <- 0.05 * w_scale

  # 42-day placebo trace for the timing observables, 21-day window for the
  # endpoints, matching the primary analysis.
  pl  <- simulate_patient(p, "placebo", t_start = 0, t_end = 42)
  ep  <- extract_endpoints_from_simulation(pl[pl$time <= 21, ], p, "HFRS")
  below <- pl$time[pl$V < V_CLEARED]

  # Ribavirin at the assumed potency, and the structural ceiling.
  rbv <- extract_endpoints_from_simulation(
    simulate_patient(p, "ribavirin", t_start = 1, t_end = 21), p,
    "HFRS")$mortality_prob
  q <- p
  q$Emax_RBV <- 1 - 1e-9
  q$EC50_RBV <- 1e-9
  ceil <- extract_endpoints_from_simulation(
    simulate_patient(q, "ribavirin", t_start = 1, t_end = 21), q,
    "HFRS")$mortality_prob

  rows[[i]] <- data.frame(
    symptom_onset_day = onset,
    weight_scale      = w_scale,
    placebo_mortality = ep$mortality_prob,
    dialysis_prob     = ep$dialysis_prob,
    plt_nadir_day     = pl$time[which.min(pl$PLT)],
    plt_nadir_value   = min(pl$PLT),
    renal_peak        = max(pl$K),
    viral_peak        = max(pl$V),
    viral_clear_day   = if (length(below)) min(below) else NA_real_,
    cd8_peak_day      = pl$time[which.max(pl$CD8_E)],
    target_frac_onset = build_symptom_onset_state(p)[["T"]] / p$T_0,
    ribavirin_mortality = rbv,
    ribavirin_rrr     = 100 * (ep$mortality_prob - rbv) / ep$mortality_prob,
    ceiling_rrr       = 100 * (ep$mortality_prob - ceil) / ep$mortality_prob
  )
}
res <- do.call(rbind, rows)

dir.create("outputs", showWarnings = FALSE, recursive = TRUE)
write.csv(res, "outputs/burnin_sensitivity.csv", row.names = FALSE)
cat("\nWrote outputs/burnin_sensitivity.csv\n\n")
print(format(res, digits = 4), row.names = FALSE)

# --- which onsets satisfy which constraint -----------------------------------
in_plt   <- res$symptom_onset_day[res$plt_nadir_day >= OBS_PLT_NADIR[2] &
                                  res$plt_nadir_day <= OBS_PLT_NADIR[3]]
in_cd8   <- res$symptom_onset_day[res$cd8_peak_day <= OBS_CD8_PEAK_MAX]
in_vclr  <- res$symptom_onset_day[!is.na(res$viral_clear_day) &
                                  res$viral_clear_day <= OBS_VCLEAR[2]]
in_trial <- res$symptom_onset_day[res$ceiling_rrr >= TRIAL_RRR]

cat(sprintf("\nCalibration target met at every onset: placebo mortality %.4f to %.4f%%\n",
            100 * min(res$placebo_mortality), 100 * max(res$placebo_mortality)))
cat(sprintf("Onsets consistent with the platelet nadir window (day %g to %g): %s\n",
            OBS_PLT_NADIR[2], OBS_PLT_NADIR[3],
            if (length(in_plt)) paste(in_plt, collapse = ", ") else "none"))
cat(sprintf("Onsets consistent with a CD8+ peak by day %g: %s\n", OBS_CD8_PEAK_MAX,
            if (length(in_cd8)) paste(in_cd8, collapse = ", ") else "none"))
cat(sprintf("Onsets consistent with clearance by day %g: %s\n", OBS_VCLEAR[2],
            if (length(in_vclr)) paste(in_vclr, collapse = ", ") else "none"))
cat(sprintf("Onsets at which ANY antiviral could reach the trial's %.1f%% reduction: %s\n",
            TRIAL_RRR,
            if (length(in_trial)) paste(in_trial, collapse = ", ") else "none"))
overlap <- intersect(in_plt, in_trial)
cat(sprintf("Overlap between the platelet-nadir window and the trial's effect: %s\n",
            if (length(overlap)) paste(overlap, collapse = ", ") else "EMPTY"))

# --- figure -------------------------------------------------------------------
theme_q <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.title = element_blank())

timing <- rbind(
  data.frame(onset = res$symptom_onset_day, day = res$plt_nadir_day,
             what = "Platelet nadir"),
  data.frame(onset = res$symptom_onset_day, day = res$cd8_peak_day,
             what = "CD8+ effector peak"),
  data.frame(onset = res$symptom_onset_day, day = res$viral_clear_day,
             what = "Viraemia below 10^4")
)

pa <- ggplot(timing, aes(onset, day, colour = what, shape = what)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
           ymin = OBS_PLT_NADIR[2], ymax = OBS_PLT_NADIR[3],
           alpha = 0.12, fill = "#2166ac") +
  annotate("text", x = min(ONSETS), y = OBS_PLT_NADIR[3],
           label = "reported platelet nadir window", hjust = 0, vjust = -0.5,
           size = 2.9, colour = "#2166ac") +
  geom_hline(yintercept = OBS_CD8_PEAK_MAX, linetype = "dashed",
             colour = "#b2182b", linewidth = 0.4) +
  annotate("text", x = max(ONSETS), y = OBS_CD8_PEAK_MAX,
           label = "CD8+ peak reported by day 14", hjust = 1, vjust = -0.6,
           size = 2.9, colour = "#b2182b") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.9) +
  scale_x_continuous(breaks = ONSETS) +
  labs(x = "Assumed infection-to-symptom-onset interval (days)",
       y = "Days after symptom onset",
       title = "(a) Post-onset timing, not used in calibration") +
  theme_q

effect <- rbind(
  data.frame(onset = res$symptom_onset_day, rrr = res$ceiling_rrr,
             what = "Structural ceiling (complete block from day 1)"),
  data.frame(onset = res$symptom_onset_day, rrr = res$ribavirin_rrr,
             what = "Ribavirin at the assumed potency")
)

pb <- ggplot(effect, aes(onset, rrr, colour = what, shape = what)) +
  geom_hline(yintercept = TRIAL_RRR, linetype = "dashed",
             colour = "#b2182b", linewidth = 0.4) +
  annotate("text", x = max(ONSETS), y = TRIAL_RRR,
           label = sprintf("trial, unadjusted (%.0f%%)", TRIAL_RRR),
           hjust = 1, vjust = -0.6, size = 2.9, colour = "#b2182b") +
  geom_line(linewidth = 0.5) + geom_point(size = 1.9) +
  scale_x_continuous(breaks = ONSETS) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = "Assumed infection-to-symptom-onset interval (days)",
       y = "Day-1 relative risk reduction (%)",
       title = "(b) Achievable treatment effect") +
  theme_q

png("outputs/burnin_sensitivity.png", width = 2750, height = 3000, res = 300)
grid.arrange(pa, pb, ncol = 1)
invisible(dev.off())
cat("\nWrote outputs/burnin_sensitivity.png\n")
