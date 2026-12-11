// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace {

struct Counts {
  Counts(double time, arma::uword nar) : time(time), nar(nar) {}

  double time;
  arma::uword nar;
  arma::uword censor = 0;
  arma::uword event = 0;
  arma::uword death = 0;

  double event_rate() const { return static_cast<double>(event) / nar; }
  double hazard() const { return static_cast<double>(event + death) / nar; }
  double remaining() const { return static_cast<double>(nar - event - death) / nar; }
};

struct EventTable {
  std::vector<Counts> rows;
  std::vector<arma::uword> observation_row;
};

EventTable BuildEventTable(const arma::vec& status, const arma::vec& time) {
  const arma::uword n = time.n_elem;
  if (n == 0 || status.n_elem != n) {
    Rcpp::stop("Supply non-empty time and status vectors of equal length.");
  }
  for (arma::uword i = 0; i < n; ++i) {
    if (!std::isfinite(time(i)) || time(i) < 0.0) {
      Rcpp::stop("Observation times must be finite and non-negative.");
    }
    if (status(i) != 0.0 && status(i) != 1.0 && status(i) != 2.0) {
      Rcpp::stop("Status must be coded as 0, 1, or 2.");
    }
  }

  std::vector<arma::uword> order(n);
  std::iota(order.begin(), order.end(), arma::uword(0));
  if (!std::is_sorted(time.begin(), time.end())) {
    std::sort(order.begin(), order.end(),
      [&](arma::uword left, arma::uword right) { return time(left) < time(right); });
  }

  EventTable table;
  table.rows.push_back({0.0, n});
  table.observation_row.resize(n);
  for (arma::uword pos = 0; pos < n; ++pos) {
    const arma::uword i = order[pos];
    if (time(i) != table.rows.back().time) {
      table.rows.push_back({time(i), n - pos});
    }
    Counts& row = table.rows.back();
    table.observation_row[i] = table.rows.size() - 1;
    row.censor += status(i) == 0.0;
    row.event += status(i) == 1.0;
    row.death += status(i) == 2.0;
  }
  return table;
}

struct AJUpdate {
  double survival_left;
  double jump_event;
  double jump_death;
  double risk_variance;
};

struct AJState {
  double survival = 1.0;
  double incidence = 0.0;
  double competing_incidence = 0.0;
  double var_survival = 0.0;
  double cov_survival_incidence = 0.0;
  double var_incidence = 0.0;

  AJUpdate advance(const Counts& row, bool calc_variance) {
    const double h1 = row.event_rate();
    const double remaining = row.remaining();
    const double jump_event = survival * h1;
    const double jump_death = survival * (static_cast<double>(row.death) / row.nar);
    const double variance_scale = survival * survival / row.nar;

    if (calc_variance) {
      // Propagate the covariance of (S, F1) through the product-limit update.
      // The target and total hazard increments share the target event count.
      var_incidence += h1 * (h1 * var_survival + 2.0 * cov_survival_incidence) +
        variance_scale * h1 * (1.0 - h1);
      cov_survival_incidence = remaining *
        (cov_survival_incidence + h1 * var_survival - variance_scale * h1);
      var_survival = remaining *
        (remaining * var_survival + variance_scale * row.hazard());
    }

    const AJUpdate update = {survival, jump_event, jump_death,
                             std::max(0.0, var_incidence)};
    incidence += jump_event;
    competing_incidence += jump_death;
    survival *= remaining;
    return update;
  }
};

Rcpp::DataFrame FormatCounts(const EventTable& table) {
  const arma::uword m = table.rows.size();
  Rcpp::NumericVector time(m), nar(m), censor(m), event(m), death(m);
  for (arma::uword j = 0; j < m; ++j) {
    const Counts& row = table.rows[j];
    time[j] = row.time;
    nar[j] = row.nar;
    censor[j] = row.censor;
    event[j] = row.event;
    death[j] = row.death;
  }
  return Rcpp::DataFrame::create(Rcpp::_["time"] = time, Rcpp::_["censor"] = censor,
    Rcpp::_["event"] = event, Rcpp::_["death"] = death, Rcpp::_["nar"] = nar);
}

struct SummaryFit {
  double estimate = 0.0;
  arma::vec influence;
};

SummaryFit FitSummary(const EventTable& table, const arma::vec& status,
                      double tau, bool area, bool calc_influence) {
  if (!std::isfinite(tau) || tau < 0.0) {
    Rcpp::stop("The evaluation time must be finite and non-negative.");
  }

  const auto past_last = std::upper_bound(table.rows.begin(), table.rows.end(), tau,
    [](double t, const Counts& row) { return t < row.time; });
  const arma::uword m = past_last - table.rows.begin();
  arma::vec survival_left(calc_influence ? m : 0);
  SummaryFit fit;
  AJState state;
  for (arma::uword j = 0; j < m; ++j) {
    const Counts& row = table.rows[j];
    const AJUpdate update = state.advance(row, false);
    const double weight = area ? tau - row.time : 1.0;
    fit.estimate += weight * update.jump_event;
    if (calc_influence) {
      survival_left(j) = update.survival_left;
    }
  }
  if (!calc_influence) {
    return fit;
  }

  // Future incidence per unit survival just after each time. Differentiating
  // this way avoids dividing by the survival factor when a tied jump is one.
  arma::vec target_coeff(m), total_coeff(m), risk_prefix(m);
  double future = 0.0;
  for (arma::uword j = m; j-- > 0;) {
    const Counts& row = table.rows[j];
    const double weight = area ? tau - row.time : 1.0;
    target_coeff(j) = weight * survival_left(j) / row.nar;
    total_coeff(j) = -future * survival_left(j) / row.nar;
    future = weight * row.event_rate() + row.remaining() * future;
  }

  double prefix = 0.0;
  for (arma::uword j = 0; j < m; ++j) {
    const Counts& row = table.rows[j];
    prefix += target_coeff(j) * row.event_rate() + total_coeff(j) * row.hazard();
    risk_prefix(j) = prefix;
  }

  fit.influence.set_size(status.n_elem);
  const double scale = std::sqrt(static_cast<double>(status.n_elem));
  for (arma::uword i = 0; i < status.n_elem; ++i) {
    const arma::uword exit = table.observation_row[i];
    double derivative = -risk_prefix(std::min(exit, m - 1));
    if (exit < m) {
      derivative += (status(i) == 1.0 ? target_coeff(exit) : 0.0) +
        (status(i) != 0.0 ? total_coeff(exit) : 0.0);
    }
    fit.influence(i) = scale * derivative;
  }
  return fit;
}

} // namespace

//' Tabulate Events
//'
//' Tabulate the number at risk and the number of events at each unique
//' observation time.
//' @param status Status, coded as 0 for censoring, 1 for the event of interest,
//'   and 2 for a competing event.
//' @param time Non-negative observation times.
//' @return Data frame of censoring, event, competing event and risk-set counts.
//' @export
// [[Rcpp::export]]
Rcpp::DataFrame TabulateEvents(const arma::vec& status, const arma::vec& time) {
  return FormatCounts(BuildEventTable(status, time));
}

//' Calculate CIC
//'
//' @param status Status, coded as 0 for censoring, 1 for the event of interest,
//'   and 2 for a competing event.
//' @param time Non-negative observation times.
//' @return Data frame with the Aalen–Johansen curves and tie-aware pointwise
//'   variance and standard error for the target cumulative incidence curve.
//' @export
// [[Rcpp::export]]
Rcpp::DataFrame CalcCIC(const arma::vec& status, const arma::vec& time) {
  const EventTable table = BuildEventTable(status, time);
  const arma::uword m = table.rows.size();
  Rcpp::NumericVector rate_event(m), rate_death(m), hazard(m), survival_left(m),
    cic_event(m), cic_death(m), variance(m), se(m);

  AJState state;
  for (arma::uword j = 0; j < m; ++j) {
    const Counts& row = table.rows[j];
    const AJUpdate update = state.advance(row, true);
    rate_event[j] = row.event_rate();
    rate_death[j] = static_cast<double>(row.death) / row.nar;
    hazard[j] = row.hazard();
    survival_left[j] = update.survival_left;
    cic_event[j] = state.incidence;
    cic_death[j] = state.competing_incidence;
    variance[j] = update.risk_variance;
    se[j] = std::sqrt(update.risk_variance);
  }

  // Append to a list to avoid revalidating the data frame after each column.
  Rcpp::List out = FormatCounts(table);
  out.push_back(rate_event, "rate_event");
  out.push_back(rate_death, "rate_death");
  out.push_back(hazard, "haz_total");
  out.push_back(survival_left, "surv_init");
  out.push_back(cic_event, "cic_event");
  out.push_back(cic_death, "cic_death");
  out.push_back(variance, "var_cic_event");
  out.push_back(se, "se_cic_event");
  return Rcpp::DataFrame(out);
}

//' Influence CIC
//'
//' @param status Status, coded as 0 for censoring, 1 for the event of interest,
//'   and 2 for a competing event.
//' @param time Non-negative observation times.
//' @param trunc_time Time at which to evaluate the influence function. Must be
//'   within observed follow-up unless estimated event-free survival is zero.
//' @return Subject contributions in input order. These equal the empirical
//'   weight derivatives multiplied by \eqn{\sqrt{n}}. Their mean square
//'   estimates the variance of the fitted cumulative incidence.
//' @export
// [[Rcpp::export]]
arma::vec InfluenceCIC(const arma::vec& status, const arma::vec& time, double trunc_time) {
  const EventTable table = BuildEventTable(status, time);
  const Counts& last = table.rows.back();
  if (std::isfinite(trunc_time) && trunc_time > last.time && last.censor > 0) {
    Rcpp::stop("The evaluation time exceeds observed follow-up with remaining event-free survival.");
  }
  return FitSummary(table, status, trunc_time, false, true).influence;
}

// [[Rcpp::export]]
Rcpp::NumericVector CICSummaryCpp(const arma::vec& status, const arma::vec& time,
                                double tau, bool area, bool calc_variance) {
  const SummaryFit fit = FitSummary(BuildEventTable(status, time), status,
                                    tau, area, calc_variance);
  const double variance = calc_variance ?
    arma::dot(fit.influence, fit.influence) / time.n_elem : NA_REAL;
  return Rcpp::NumericVector::create(fit.estimate, variance);
}
