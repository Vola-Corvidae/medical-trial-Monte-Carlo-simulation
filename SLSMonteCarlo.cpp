#include "Config.h"
#include "MsgQueue.h"

#include <boost/random/mersenne_twister.hpp>
#include <boost/random/weibull_distribution.hpp>
#include <boost/random/uniform_real_distribution.hpp>
#include <boost/random/exponential_distribution.hpp>
#include <boost/math/special_functions/gamma.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/weibull.hpp>
#include <boost/math/distributions/chi_squared.hpp>
#include <boost/math/distributions/beta.hpp>
#include <boost/math/distributions/lognormal.hpp>

#include <stdio.h>
#include <cmath>
#include <numbers>
#include <numeric>
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <iomanip>
#include <variant>
#include <fstream>
#include <random>
#include <atomic>
#include <thread>
#include <chrono>
#include <limits>
#include <tuple>
#include <sstream>
#include <string>
#include <memory>
#include <stdexcept>

enum Arm
{
   Bat,
   Gps
};
constexpr size_t arms = 2;

struct AtCalendarTime { double time; };
struct AtEventCount { size_t count; };
using AnalysisTrigger = std::variant<AtCalendarTime, AtEventCount>;

const size_t maxPatientsPerArm = 63;
constexpr size_t numShapeBat = 7;
constexpr size_t numShapeGps = 7;
enum class CpType { OPS_EFFECT, DESIGN_EFFECT };
enum class SuccessTestType { HR_TEST, PVALUE_TEST };

struct Parameters
{
   // simulation
   bool   calcPower;
   bool   gpsCureFrac;
   size_t numSimulations;
   double minCondPowerFutility;
   double timeAtIa1;
   double timeAtIa2;
   double graceFilter1;
   double medianFollowUpTimeIa1;
   double graceMedianFollowUpTime;

   // Lost to follow-up: annual probability per patient, indexed by Arm
   std::array<double, arms> ltfuAnnualProb;

   CpType cpTestType;
   double designPower;
   size_t eventsIaAll;
   size_t eventsFaAll;
   SuccessTestType successTest;
   double pLimitFa;
   double hrLimitFa;
   double pLimitIa;
   double hrLimitIa;

   // Recruitment
   double timePhase1;
   size_t patientsPhase1;
   double timePhase2;
   size_t patientsPhase2;
   double timePhase3;
   size_t patientsPhase3;
   double timeEnrollment;

   // Grid
   double stepMos;
   double startMosBat;
   double startMosGps;
   double stepShape;
   double startShape;
   double stepCureFrac;

   // Priors
   double median_control_prior;
   double std_control_prior;
   double median_treatment_prior;
   double std_treatment_prior;
   double alphaPrior;
   double betaPrior;
   double medianBatMuPriorScale;
   double medianBatSigmaPriorScale;
   double medianGpsMuPriorScale;
   double medianGpsSigmaPriorScale;

   // Known event counts
   double timeDec25; size_t eventsDec25; size_t graceDec25;
   double timeMay26; size_t eventsMay26; size_t graceMay26;
   double timeOct26; size_t eventsOct26; size_t graceOct26;
};

static CpType parseCpType(const std::string& s)
{
   if (s == "OPS_EFFECT")    return CpType::OPS_EFFECT;
   if (s == "DESIGN_EFFECT") return CpType::DESIGN_EFFECT;
   throw std::runtime_error("Unknown cpTestType: " + s);
}

static SuccessTestType parseSuccessTestType(const std::string& s)
{
   if (s == "HR_TEST")    return SuccessTestType::HR_TEST;
   if (s == "PVALUE_TEST") return SuccessTestType::PVALUE_TEST;
   throw std::runtime_error("Unknown successTestType: " + s);
}

static Parameters loadParameters(const Config& cfg)
{
   Parameters p;

   p.calcPower = cfg.getBool("calcPower");
   p.gpsCureFrac = cfg.getBool("gpsCureFrac");
   p.numSimulations = cfg.getSize("numSimulations");
   p.minCondPowerFutility = cfg.getDouble("minCondPowerFutility");
   p.timeAtIa1 = cfg.getDouble("timeAtIa1");
   p.timeAtIa2 = cfg.getDouble("timeAtIa2");
   p.graceFilter1 = cfg.getDouble("graceFilter1");
   p.medianFollowUpTimeIa1 = cfg.getDouble("medianFollowUpTimeIa1");
   p.graceMedianFollowUpTime = cfg.getDouble("graceMedianFollowUpTime");

   p.ltfuAnnualProb[Arm::Bat] = cfg.getDouble("ltfuBat");
   p.ltfuAnnualProb[Arm::Gps] = cfg.getDouble("ltfuGps");
   for (const double q : p.ltfuAnnualProb)
      if (!(q >= 0.0 && q < 1.0))
         throw std::invalid_argument("ltfuBat / ltfuGps must be in [0, 1)");

   p.cpTestType = parseCpType(cfg.getString("cpTestType"));
   p.designPower = cfg.getDouble("designPower");
   p.eventsIaAll = cfg.getSize("eventsIaAll");
   p.eventsFaAll = cfg.getSize("eventsFaAll");
   p.successTest = parseSuccessTestType(cfg.getString("successTestType"));
   p.pLimitFa = cfg.getDouble("pLimitFa");
   p.hrLimitFa = cfg.getDouble("hrLimitFa");
   p.pLimitIa = cfg.getDouble("pLimitIa");
   p.hrLimitIa = cfg.getDouble("hrLimitIa");

   p.timePhase1 = cfg.getDouble("timePhase1");
   p.patientsPhase1 = cfg.getSize("patientsPhase1");
   p.timePhase2 = cfg.getDouble("timePhase2");
   p.patientsPhase2 = cfg.getSize("patientsPhase2");
   p.timePhase3 = cfg.getDouble("timePhase3");
   p.patientsPhase3 = cfg.getSize("patientsPhase3");
   p.timeEnrollment = p.timePhase3;

   p.stepMos = cfg.getDouble("stepMos");
   p.startMosBat = cfg.getDouble("startMosBat");
   p.startMosGps = cfg.getDouble("startMosGps");
   p.stepShape = cfg.getDouble("stepShape");
   p.startShape = cfg.getDouble("startShape");
   p.stepCureFrac = cfg.getDouble("stepCureFrac");

   p.median_control_prior = cfg.getDouble("median_control_prior");
   p.std_control_prior = cfg.getDouble("std_control_prior");
   p.median_treatment_prior = cfg.getDouble("median_treatment_prior");
   p.std_treatment_prior = cfg.getDouble("std_treatment_prior");
   p.alphaPrior = cfg.getDouble("alphaPrior");
   p.betaPrior = cfg.getDouble("betaPrior");
   p.medianBatMuPriorScale = cfg.getDouble("medianBatMuPriorScale");
   p.medianBatSigmaPriorScale = cfg.getDouble("medianBatSigmaPriorScale");
   p.medianGpsMuPriorScale = cfg.getDouble("medianGpsMuPriorScale");
   p.medianGpsSigmaPriorScale = cfg.getDouble("medianGpsSigmaPriorScale");

   p.timeDec25 = cfg.getDouble("timeDec25");
   p.eventsDec25 = cfg.getSize("eventsDec25");
   p.graceDec25 = cfg.getSize("graceDec25");
   p.timeMay26 = cfg.getDouble("timeMay26");
   p.eventsMay26 = cfg.getSize("eventsMay26");
   p.graceMay26 = cfg.getSize("graceMay26");
   p.timeOct26 = cfg.getDouble("timeOct26");
   p.eventsOct26 = cfg.getSize("eventsOct26");
   p.graceOct26 = cfg.getSize("graceOct26");

   return p;
}

struct SimulationResult
{
   bool valid;
   double pVal;
   double mOsBat;
   double mOsGps;
   double hr;
   std::array<double, arms> ltfu;   // patients per arm lost to follow-up until the final analysis
};

bool randomBool(double p, boost::random::mt19937& rng)
{
   boost::random::uniform_real_distribution<double> dist(0.0, 1.0);
   return dist(rng) <= p;
}

double randomExp(double lambda, boost::random::mt19937& rng)
{
   boost::random::exponential_distribution<double> dist(lambda);
   return dist(rng);
}

double random_uniform(double lower, double upper, boost::random::mt19937& rng) {
   boost::random::uniform_real_distribution<double> dist(lower, upper);
   return dist(rng);
}

double weibull_random(double scale, double shape, boost::random::mt19937& rng) {
   boost::random::weibull_distribution<double> dist(shape, scale);
   return dist(rng);
}

constexpr double monthsPerYear = 12.0;

// Constant monthly dropout rate (exponential) from the annual LTFU probability:
//   1 - exp(-12 * rate) = pAnnual  =>  rate = -ln(1 - pAnnual) / 12
inline double ltfuRatePerMonth(double annualProb)
{
   if (annualProb <= 0.0) return 0.0;
   return -std::log1p(-annualProb) / monthsPerYear;
}

// Event is observed only if it occurs before the patient is lost to follow-up
// (cured patients have an infinite survival time and never have an event)
inline bool hasEvent(double survivalTime, double lossTime)
{
   return std::isfinite(survivalTime) && survivalTime <= lossTime;
}

double beta_cdf(double lo, double hi, double alpha, double beta) {
   boost::math::beta_distribution dist(alpha, beta);
   return boost::math::cdf(dist, hi) - boost::math::cdf(dist, lo);
}

double lognormal_pdf(double x, double mu, double sigma) {
   if (x <= 0) return 0.0;
   boost::math::lognormal dist(mu, sigma);
   return boost::math::pdf(dist, x);
}

double lognormal_cdf(double lo, double hi, double mu, double sigma) {
   boost::math::lognormal dist(mu, sigma);
   return boost::math::cdf(dist, hi) - boost::math::cdf(dist, lo);
}

// Convert MEDIAN and standard deviation of a log-normal distribution to (mu, sigma).
//   median = exp(mu),  Var = median^2 * u * (u - 1)  with u = exp(sigma^2)
//   => u^2 - u - (std/median)^2 = 0  =>  u = (1 + sqrt(1 + 4 r^2)) / 2,  r = std/median
void lognormal_params(double median, double std, double* mu, double* sigma) {
   if (!(median > 0.0) || !(std > 0.0))
      throw std::invalid_argument("lognormal_params: median and std must be positive");
   const double r = std / median;
   const double u = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * r * r));
   *sigma = std::sqrt(std::log(u));
   *mu = std::log(median);
}

double chiSquaredToPvalue(double chiSquaredValue, double degreesOfFreedom)
{
   if (degreesOfFreedom <= 0) {
      throw std::invalid_argument("Degrees of freedom must be positive");
   }

   boost::math::chi_squared dist(degreesOfFreedom);
   return boost::math::cdf(complement(dist, chiSquaredValue));
}

// Once per simulation: all exit times of both arms, sorted (O(n), since the arms are already sorted)
std::array<double, maxPatientsPerArm* arms> mergedEventTimes(const std::array<std::array<double, maxPatientsPerArm>, arms>& exitTimes)
{
   std::array<double, maxPatientsPerArm* arms> all;
   std::merge(exitTimes[0].begin(), exitTimes[0].end(),
      exitTimes[1].begin(), exitTimes[1].end(), all.begin());
   return all;
}

// Number of events up to and including calendar time T (O(log n))
inline size_t eventsUpTo(const std::array<double, maxPatientsPerArm* arms>& sortedTimes, double T)
{
   return static_cast<size_t>(
      std::upper_bound(sortedTimes.begin(), sortedTimes.end(), T + 1e-10) - sortedTimes.begin());
}

// Calendar time of the n-th event (n is 1-based)
inline double timeOfNthEvent(const std::array<double, maxPatientsPerArm* arms>& sortedTimes, size_t n)
{
   return sortedTimes.at(n - 1);
}

// Event count at T lies in [target - grace, target + grace]
inline bool eventsInWindow(const std::array<double, maxPatientsPerArm* arms>& sortedTimes, double T, size_t target, size_t grace)
{
   const size_t n = eventsUpTo(sortedTimes, T);
   return n + grace >= target && n <= target + grace;   // avoids size_t underflow
}

struct LogRankComponents {
   double O1 = 0.0;
   double E1 = 0.0;
   double V = 0.0;
   size_t totalEvents = 0;
   double timeOfAnalysis;
};

std::array<std::array<double, maxPatientsPerArm>, arms>  sortedExitTimes(
   const std::array<double, maxPatientsPerArm* arms>& survivalTimes,
   const std::array<double, maxPatientsPerArm* arms>& enrollmentTimes)
{
   constexpr size_t totalPatients = maxPatientsPerArm * arms;
   std::array<std::array<double, maxPatientsPerArm>, arms> exitTimes;
   // Patients without an event (e.g. cured) get +inf -> they end up at the back after sorting
   for (auto& e : exitTimes) e.fill(std::numeric_limits<double>::infinity());

   for (size_t i = 0; i < totalPatients; ++i) {
      if (!std::isfinite(survivalTimes[i])) [[unlikely]] continue;
      int arm = (i < maxPatientsPerArm) ? 0 : 1;
      exitTimes[arm][i % maxPatientsPerArm] = enrollmentTimes[i] + survivalTimes[i];
   }

   for (size_t a = 0; a < arms; ++a)
      std::sort(exitTimes[a].begin(), exitTimes[a].end());
   return exitTimes;
}

// survivalTimes: observed event times (+inf = no event, i.e. cured or lost to follow-up)
// lossTimes:     time since randomization at which the patient is lost to follow-up (+inf = never)
LogRankComponents computeLogRankComponents(
   const std::array<double, maxPatientsPerArm* arms>& survivalTimes,
   const std::array<double, maxPatientsPerArm* arms>& enrollmentTimes,
   const std::array<double, maxPatientsPerArm* arms>& lossTimes,
   const std::array<double, maxPatientsPerArm* arms>& exitTimes,
   AnalysisTrigger trigger)
{
   LogRankComponents out{};

   // 1) Data cut T (calendar time)
   double T;
   if (std::holds_alternative<AtEventCount>(trigger)) {
      const size_t target = std::get<AtEventCount>(trigger).count;
      T = (target == 0 || target > exitTimes.size()) ? exitTimes.back() : exitTimes[target - 1];
   }
   else {
      T = std::get<AtCalendarTime>(trigger).time;
   }
   out.timeOfAnalysis = T;
   if (!std::isfinite(T))      // data cut never reached (too few events)
      return out;

   // 2) (time since randomization, event, arm) for each recruited patient
   struct Obs { double time; bool event; size_t arm; };
   std::array<Obs, maxPatientsPerArm* arms> obs;
   size_t m = 0;
   size_t n[2] = { 0, 0 };
   for (size_t i = 0; i < survivalTimes.size(); ++i) {
      // Infinite survival time (cured / lost) => censored (at the loss time or the data cut)
      if (enrollmentTimes[i] >= T) continue;
      const size_t arm = (i < maxPatientsPerArm) ? 0 : 1;
      const bool event = enrollmentTimes[i] + survivalTimes[i] <= T + 1e-10;
      const double time = event ? survivalTimes[i] : std::min(lossTimes[i], T - enrollmentTimes[i]);
      obs[m++] = { time, event, arm };
      ++n[arm];
   }
   std::sort(obs.begin(), obs.begin() + m,
      [](const Obs& a, const Obs& b) { return a.time < b.time; });

   // 3) Log-rank
   for (size_t k = 0; k < m; ) {
      const double t = obs[k].time;
      size_t d[2] = { 0, 0 }, c[2] = { 0, 0 };
      for (; k < m && obs[k].time == t; ++k)
         (obs[k].event ? d : c)[obs[k].arm]++;

      const size_t D = d[0] + d[1];
      out.totalEvents += D;

      const double N = static_cast<double>(n[0] + n[1]);
      if (D > 0 && N > 1) {
         const double Dd = static_cast<double>(D);
         out.O1 += d[1];
         out.E1 += n[1] * Dd / N;                 // Arm 1 = Gps
         out.V += static_cast<double>(n[0]) * n[1] * Dd * (N - Dd) / (N * N * (N - 1.0));
      }
      for (size_t a = 0; a < 2; ++a) n[a] -= d[a] + c[a];
   }
   return out;
}

double logRankStatistic(const LogRankComponents& lrStat)
{
   if (lrStat.V < 1e-12)
      return 0.0;
   return (lrStat.O1 - lrStat.E1) * (lrStat.O1 - lrStat.E1) / lrStat.V;
}

double calculateHazardRatio(
   const LogRankComponents& C)
{
   if (C.V < 1e-12 || C.totalEvents == 0)
      return 1.0;

   double logHR = (C.O1 - C.E1) / C.V;
   return std::exp(logHR);
}

// Number of patients per arm who were lost to follow-up up to the calendar time T:
// recruited, no event so far, and the dropout time has already passed.
// Patients who had their event before dropping out are not counted.
std::array<double, arms> countLostToFollowUp(
   const std::array<double, maxPatientsPerArm* arms>& observedTimes,
   const std::array<double, maxPatientsPerArm* arms>& enrollmentTimes,
   const std::array<double, maxPatientsPerArm* arms>& lossTimes,
   const double T)
{
   std::array<double, arms> lost = { 0.0, 0.0 };
   for (size_t i = 0; i < observedTimes.size(); ++i) {
      if (enrollmentTimes[i] >= T) continue;                            // not yet recruited
      if (enrollmentTimes[i] + observedTimes[i] <= T + 1e-10) continue; // event occurred
      if (enrollmentTimes[i] + lossTimes[i] <= T + 1e-10)
         lost[i / maxPatientsPerArm] += 1.0;
   }
   return lost;
}

// KM median from (time, event) pairs. Returns +inf if the KM curve does not reach 0.5.
static double kaplanMeierMedian(std::vector<std::pair<double, bool>>& obs)
{
   std::sort(obs.begin(), obs.end(),
      [](const auto& a, const auto& b) { return a.first < b.first; });

   size_t atRisk = obs.size();
   double surv = 1.0;
   for (size_t k = 0; k < obs.size(); ) {
      const double t = obs[k].first;
      size_t d = 0, c = 0;
      for (; k < obs.size() && obs[k].first == t; ++k)
         (obs[k].second ? d : c)++;
      if (d > 0) {
         surv *= 1.0 - static_cast<double>(d) / static_cast<double>(atRisk);
         if (surv <= 0.5) return t;
      }
      atRisk -= d + c;
   }
   return std::numeric_limits<double>::infinity();
}

std::array<double, 2> computeMedianSurvivalTwoArms(
   const std::array<double, maxPatientsPerArm* arms>& survivalTimes,
   const std::array<double, maxPatientsPerArm* arms>& enrollmentTimes,
   const std::array<double, maxPatientsPerArm* arms>& lossTimes,
   const double timeOfAnalysis)
{
   std::array<std::vector<std::pair<double, bool>>, arms> obs;
   for (auto& o : obs) o.reserve(maxPatientsPerArm);

   for (size_t i = 0; i < survivalTimes.size(); ++i) {
      if (enrollmentTimes[i] >= timeOfAnalysis) continue;       // not yet recruited
      const size_t arm = (i < maxPatientsPerArm) ? 0 : 1;
      const double censorTime = timeOfAnalysis - enrollmentTimes[i];
      const bool event = survivalTimes[i] <= censorTime;
      obs[arm].emplace_back(event ? survivalTimes[i] : std::min(censorTime, lossTimes[i]), event);
   }
   return { kaplanMeierMedian(obs[0]), kaplanMeierMedian(obs[1]) };
}


double calculateMedianFollowUpTime(
   const std::array<double, maxPatientsPerArm* arms>& survivalTimes,
   const std::array<double, maxPatientsPerArm* arms>& enrollmentTimes,
   const std::array<double, maxPatientsPerArm* arms>& lossTimes,
   AnalysisTrigger trigger)
{
   constexpr size_t totalPatients = maxPatientsPerArm * arms;

   std::array<double, totalPatients> eventCalendarTimes{};
   size_t eventCount = 0;

   for (size_t i = 0; i < totalPatients; ++i) {
      if (!std::isfinite(survivalTimes[i])) continue;
      double eventTime = enrollmentTimes[i] + survivalTimes[i];
      eventCalendarTimes[eventCount++] = eventTime;
   }

   if (eventCount == 0) return 0.0;

   std::sort(eventCalendarTimes.begin(), eventCalendarTimes.begin() + eventCount);

   double timeOfAnalysis = 0.0;
   if (std::holds_alternative<AtEventCount>(trigger)) {
      size_t target = std::get<AtEventCount>(trigger).count;
      if (target == 0 || target > eventCount) {
         timeOfAnalysis = eventCalendarTimes[eventCount - 1];
      }
      else {
         timeOfAnalysis = eventCalendarTimes[target - 1];
      }
   }
   else {
      timeOfAnalysis = std::get<AtCalendarTime>(trigger).time;
   }

   alignas(64) static thread_local std::array<double, totalPatients> followUpBuffer{};
   size_t validCount = 0;

   for (size_t i = 0; i < totalPatients; ++i) {
      double entry = enrollmentTimes[i];

      // Patient must have been recruited before or at the time of analysis.
      if (entry >= timeOfAnalysis + 1e-10) continue;

      double observedTime = survivalTimes[i];
      double censoredAt = timeOfAnalysis - entry;

      double followUp = std::min({ observedTime, censoredAt, lossTimes[i] });
      if (followUp > 0.0) {
         followUpBuffer[validCount++] = followUp;
      }
   }

   if (validCount == 0)
      return 0.0;

   // Calculate the median (partial sorting is sufficient)
   // We only need the median, nth_element is faster than full sort
   size_t mid = validCount / 2;

   std::nth_element(followUpBuffer.begin(), followUpBuffer.begin() + mid, followUpBuffer.begin() + validCount);

   if (validCount % 2 == 1) {
      return followUpBuffer[mid];
   }
   else {
      // nth_element guarantees: everything in [0, mid) <= followUpBuffer[mid]
      const double val2 = followUpBuffer[mid];
      const double val1 = *std::max_element(followUpBuffer.begin(), followUpBuffer.begin() + mid);
      return (val1 + val2) * 0.5;
   }
}

double calcConditionalPowerObsEffect(const double chiSquare, const size_t nIa, const size_t nCont, const double alpha)
{
   const double nF = static_cast<double>(nCont + nIa);
   const double zAlpha = boost::math::quantile(boost::math::normal_distribution<double>(0.0, 1.0), 1.0 - alpha / 2.0);
   if (chiSquare <= 0 || !std::isfinite(chiSquare) || nIa <= 0 || nF <= nIa) {
      return 0.0;
   }
   const double zIa = sqrt(chiSquare);
   double t = nIa / nF;
   const double z = (zIa / sqrt(t) - zAlpha) / sqrt(1 - t);
   static boost::math::normal_distribution<double> standardNormalDist(0.0, 1.0);
   return boost::math::cdf(standardNormalDist, z);
}

double calcConditionalPowerDesignEffect(const double chiSquare, const size_t nIa, const size_t nCont,
   const double alpha, const double designPower)
{
   const double nF = static_cast<double>(nCont + nIa);
   if (chiSquare <= 0 || !std::isfinite(chiSquare) || nIa <= 0 || nF <= nIa) {
      return 0.0;
   }

   static const boost::math::normal_distribution<double> standardNormalDist(0.0, 1.0);
   const double zAlpha = boost::math::quantile(standardNormalDist, 1.0 - alpha / 2.0);
   const double zBeta = boost::math::quantile(standardNormalDist, designPower);
   const double theta = zAlpha + zBeta;

   const double t = nIa / nF;
   const double zIa = (chiSquare > 0.0) ? sqrt(chiSquare) : 0.0;

   const double z = (zIa * sqrt(t) + theta * (1.0 - t) - zAlpha) / sqrt(1.0 - t);
   return boost::math::cdf(standardNormalDist, z);
}

double calcConditionalPower(const Parameters& p, const double chiSquare, const size_t nIa, const size_t nCont,
   const double alpha)
{
   if (p.cpTestType == CpType::DESIGN_EFFECT)
      return calcConditionalPowerDesignEffect(chiSquare, nIa, nCont, alpha, p.designPower);
   return calcConditionalPowerObsEffect(chiSquare, nIa, nCont, alpha);
}

// Generates enrollment times with 3 phases of different recruitment rates
void generatePhasedEnrollmentTimes(
   const Parameters& p,
   std::array<double, maxPatientsPerArm* arms>& enrollmentTimes,
   boost::random::mt19937& rng)
{
   constexpr size_t totalPatients = maxPatientsPerArm * arms;
   std::array<double, totalPatients> allEnrollmentTimes;
   size_t currentPatient = 0;

   // Helper function: uniform distribution within a phase
   auto addPhase = [&](double startTime, double endTime, size_t numPatients) {
      if (numPatients == 0) return;
      for (size_t i = 0; i < numPatients; ++i) {
         allEnrollmentTimes[currentPatient] = random_uniform(startTime, endTime, rng);
         currentPatient++;
      }
      };

   if (p.patientsPhase1 / 2 + p.patientsPhase2 / 2 + p.patientsPhase3 / 2 != maxPatientsPerArm)
      throw std::invalid_argument("patientsPhase1 / 2 + patientsPhase2 / 2 + patientsPhase3 / 2 != maxPatientsPerArm");
   // Phase 1: very slow
   addPhase(0.0, p.timePhase1, p.patientsPhase1 / 2);   // per arm

   // Phase 2: strongly accelerated
   addPhase(p.timePhase1, p.timePhase2, p.patientsPhase2 / 2);

   // Phase 3: moderate until completion
   addPhase(p.timePhase2, p.timePhase3, p.patientsPhase3 / 2);
   // Phase 1: very slow
   addPhase(0.0, p.timePhase1, p.patientsPhase1 / 2);   // per arm

   // Phase 2: strongly accelerated
   addPhase(p.timePhase1, p.timePhase2, p.patientsPhase2 / 2);

   // Phase 3: moderate until completion
   addPhase(p.timePhase2, p.timePhase3, p.patientsPhase3 / 2);

   // Split across both arms (randomized assignment)
   for (size_t i = 0; i < totalPatients; ++i) {
      enrollmentTimes[i] = allEnrollmentTimes[i];
   }
}

SimulationResult simulateInstance(
   const Parameters& p,
   const std::array<double, arms>& medianSurvival,
   const std::array<double, arms>& shape,
   const std::array<size_t, arms>& numPatients,
   boost::random::mt19937& rng)
{
   SimulationResult retVal;
   retVal.valid = false;
   retVal.pVal = -1.0;
   retVal.mOsBat = -1.0;
   retVal.mOsGps = -1.0;
   retVal.hr = -1.0;
   retVal.ltfu = { 0.0, 0.0 };
   // Initialize patients
   std::array<double, maxPatientsPerArm* arms> survivalTimes;
   for (size_t a = 0; a < arms; ++a) {
      if (a == 0 || !p.gpsCureFrac) {
         double scale = medianSurvival[a] / std::pow(std::log(2), 1.0 / shape[a]);
         for (size_t i = 0; i < numPatients[a]; ++i) {
            size_t idx = a == 0 ? i : (maxPatientsPerArm + i);
            survivalTimes[idx] = weibull_random(scale, shape[a], rng);
         }
      }
      else {
         const double q = (1.0 + shape[a]) / 2.0;
         // median is interpreted as median of uncured fraction to enable curefractions above 0.5
         const double t_q = medianSurvival[a] * -1.0 * log(q) / log(2.0);
         double lambda = log((1.0 - shape[a]) / (q - shape[a])) / t_q;
         for (size_t i = 0; i < numPatients[a]; ++i) {
            size_t idx = a == 0 ? i : (maxPatientsPerArm + i);
            survivalTimes[idx] = randomBool(shape[a], rng) ? std::numeric_limits<double>::infinity() : randomExp(lambda, rng);
         }
      }
   }
   std::array<double, maxPatientsPerArm* arms> enrollmentTimes;
   generatePhasedEnrollmentTimes(p, enrollmentTimes, rng);

   // Lost to follow-up: independent exponential dropout time per patient (time since randomization).
   // With probability 0 no random numbers are drawn, so the results are identical to the model without LTFU.
   std::array<double, maxPatientsPerArm* arms> lossTimes;
   lossTimes.fill(std::numeric_limits<double>::infinity());
   for (size_t a = 0; a < arms; ++a) {
      const double rate = ltfuRatePerMonth(p.ltfuAnnualProb[a]);
      if (rate <= 0.0) continue;
      for (size_t i = 0; i < numPatients[a]; ++i)
         lossTimes[a * maxPatientsPerArm + i] = randomExp(rate, rng);
   }

   // Observed event times: +inf if cured or if the patient is lost to follow-up before the event
   std::array<double, maxPatientsPerArm* arms> observedTimes;
   for (size_t i = 0; i < observedTimes.size(); ++i)
      observedTimes[i] = hasEvent(survivalTimes[i], lossTimes[i]) ? survivalTimes[i] : std::numeric_limits<double>::infinity();

   auto exitTimes = sortedExitTimes(observedTimes, enrollmentTimes);
   const auto allEvents = mergedEventTimes(exitTimes);

   if (!p.calcPower) {
      // Filter 1: time of the 60th event
      const double tIa1 = timeOfNthEvent(allEvents, p.eventsIaAll);
      if (std::abs(tIa1 - (p.timeAtIa1 + p.timeEnrollment)) > p.graceFilter1)
         return retVal;

      // Filter 2-4: known event counts (the most restrictive, therefore first)
      if (!eventsInWindow(allEvents, p.timeDec25 + p.timeEnrollment, p.eventsDec25, p.graceDec25)) return retVal;
      if (!eventsInWindow(allEvents, p.timeMay26 + p.timeEnrollment, p.eventsMay26, p.graceMay26)) return retVal;
      if (!eventsInWindow(allEvents, p.timeOct26 + p.timeEnrollment, p.eventsOct26, p.graceOct26)) return retVal;

      const size_t eventsIa2 = eventsUpTo(allEvents, p.timeAtIa2 + p.timeEnrollment);
      if (eventsIa2 >= p.eventsFaAll) return retVal;

      auto medianFollowUpTime = calculateMedianFollowUpTime(observedTimes, enrollmentTimes, lossTimes, AtEventCount{ p.eventsIaAll });
      if (medianFollowUpTime < p.medianFollowUpTimeIa1 - p.graceMedianFollowUpTime)
         return retVal;
      if (medianFollowUpTime > p.medianFollowUpTimeIa1 + p.graceMedianFollowUpTime)
         return retVal;

      auto lrStatsIa = computeLogRankComponents(observedTimes, enrollmentTimes, lossTimes, allEvents, AtEventCount{ p.eventsIaAll });
      auto chiSquaredIa = logRankStatistic(lrStatsIa);
      if (lrStatsIa.totalEvents != p.eventsIaAll) {
         std::cout << "Error, events Ia: " << lrStatsIa.totalEvents << std::endl;
         throw std::logic_error("wrong computation");
      }
      // chi^2 is symmetric, so we have to check for hr > 1 separately
      double hrIa = calculateHazardRatio(lrStatsIa);
      if (hrIa > 1.0)
         return retVal;
      double condPowerIa = calcConditionalPower(p, chiSquaredIa, p.eventsIaAll, p.eventsFaAll - p.eventsIaAll, p.pLimitFa);
      if (condPowerIa < p.minCondPowerFutility)
         return retVal;

      // filter 5: not halted for efficacy at IA1
      double pIa = chiSquaredToPvalue(chiSquaredIa, 1);
      if (((hrIa < p.hrLimitIa) && p.successTest == SuccessTestType::HR_TEST)
         || ((pIa < p.pLimitIa) && p.successTest == SuccessTestType::PVALUE_TEST))
         return retVal;

      // filter 6: not halted for futility at IA2
      auto lrStatsIa2 = computeLogRankComponents(observedTimes, enrollmentTimes, lossTimes, allEvents, AtCalendarTime{ p.timeAtIa2 + p.timeEnrollment });
      auto chiSquaredIa2 = logRankStatistic(lrStatsIa2);
      double hrIa2 = calculateHazardRatio(lrStatsIa2);
      if (hrIa2 > 1.0)
         return retVal;
      condPowerIa = calcConditionalPower(p, chiSquaredIa2, lrStatsIa2.totalEvents, (p.eventsFaAll - lrStatsIa2.totalEvents), p.pLimitFa);
      if (condPowerIa < p.minCondPowerFutility) {
         return retVal;
      }
   }

   // Final analysis needs eventsFaAll events (with cure fraction or LTFU they may never occur)
   if (!std::isfinite(timeOfNthEvent(allEvents, p.eventsFaAll)))
      return retVal;

   // Perform log-rank test
   auto lrStatsFa = computeLogRankComponents(observedTimes, enrollmentTimes, lossTimes, allEvents, AtEventCount{ p.eventsFaAll });
   auto mOsEmpiric = computeMedianSurvivalTwoArms(observedTimes, enrollmentTimes, lossTimes, lrStatsFa.timeOfAnalysis);
   const auto ltfu = countLostToFollowUp(observedTimes, enrollmentTimes, lossTimes, lrStatsFa.timeOfAnalysis);
   double hr = calculateHazardRatio(lrStatsFa);
   if (hr > 1.0)
      return { true, 1.0, mOsEmpiric[0], mOsEmpiric[1], hr, ltfu };

   auto chiSquare = logRankStatistic(lrStatsFa);
   if (lrStatsFa.totalEvents != p.eventsFaAll) {
      std::cout << "Error, events Fa: " << lrStatsFa.totalEvents << std::endl;
      throw std::logic_error("wrong computation");
   }
   double pValue = chiSquaredToPvalue(chiSquare, 1);
   return { true, pValue, mOsEmpiric[0], mOsEmpiric[1], hr, ltfu };
}

// Running sums over the finite values of one quantity (inf = median not reached).
// All samples of a grid cell share the same weight, so no individual values are needed.
struct CellSum
{
   size_t n = 0;         // all values
   size_t nFinite = 0;   // finite values
   double sum = 0.0;     // sum of the finite values

   void add(double x)
   {
      ++n;
      if (!std::isfinite(x)) return;
      ++nFinite;
      sum += x;
   }
};

struct Result
{
   // Aggregates (always filled)
   CellSum sumOsBat;
   CellSum sumOsGps;
   CellSum sumHr;
   std::array<CellSum, arms> sumLtfu;

   // Individual samples (only filled if they are written to the CSV file, i.e. calcPower = false)
   std::vector<double> mOsBat;
   std::vector<double> mOsGps;
   std::vector<double> hr;
   std::vector<double> pVal;
   std::array<std::vector<double>, arms> ltfu;
   size_t t;
   size_t c;
   size_t s;

   double successRate;
   double validRate;
};

class WorkerAnswer
{
public:
   enum class ID
   {
      Results,
      Failure
   };

   ID id;
   Result result;
   size_t worker;
};

class WorkerMsg
{
public:
   enum class ID
   {
      NewTask,
      StopExecution
   };

   ID id;
   size_t t;
   size_t c;
   size_t s;
   std::array<double, arms> medianSurvival;
   std::array<double, arms> shape;
   std::array<size_t, arms> numPatients;
};

class Scheduler
{
public:
   void sendResult(Result&&, size_t);
   void admitFailure();
   std::shared_ptr<WorkerAnswer> waitForResult() {
      return queue.getMsg();
   }
private:
   MsgQueue<WorkerAnswer> queue;
};

void Scheduler::sendResult(Result&& res, size_t worker)
{
   auto msg = std::make_shared<WorkerAnswer>();
   msg->id = WorkerAnswer::ID::Results;
   msg->result = std::move(res);
   msg->worker = worker;
   queue.postMsg(msg);
}

void Scheduler::admitFailure()
{
   auto msg = std::make_shared<WorkerAnswer>();
   msg->id = WorkerAnswer::ID::Failure;
   queue.postMsg(msg);
}

class WorkerThread
{
public:
   WorkerThread(const Parameters& p, unsigned int, Scheduler&);
   void SendTask(const std::array<double, arms>& medianSurvival,
      const std::array<double, arms>& shape,
      const std::array<size_t, arms>& numPatients, size_t t, size_t c, size_t s);
   void Stop();
   void ForceStop();

private:
   Result HandleTask(const Parameters& p, std::shared_ptr<WorkerMsg>) const;
   std::thread thread;
   const Parameters& p;
   MsgQueue<WorkerMsg> queue;
   Scheduler& scheduler;
   unsigned int threadId;
   mutable boost::random::mt19937 rng;
   std::atomic<bool> keepRunning;
};

WorkerThread::WorkerThread(const Parameters& p_, unsigned int id, Scheduler& sched)
   : p(p_), scheduler(sched), threadId(id), keepRunning(true)
{
   unsigned int threadSpecificSeed = 772184u + threadId * 94324u;
   rng = boost::random::mt19937(threadSpecificSeed);
   auto msgLoop = [&]()
      {
         while (keepRunning)
         {
            auto msg = queue.getMsg();
            switch (msg->id)
            {
            case WorkerMsg::ID::NewTask:
            {
               try {
                  auto result = HandleTask(p, msg);
                  scheduler.sendResult(std::move(result), threadId);
               }
               catch (...) {
                  scheduler.admitFailure();
               }
               break;
            }
            case WorkerMsg::ID::StopExecution:
               return;
            }
         }
      };
   thread = std::thread(msgLoop);
}

void WorkerThread::SendTask(const std::array<double, arms>& medianSurvival,
   const std::array<double, arms>& shape,
   const std::array<size_t, arms>& numPatients, size_t t, size_t c, size_t s)
{
   auto msg = std::make_shared<WorkerMsg>();
   msg->id = WorkerMsg::ID::NewTask;
   msg->medianSurvival = medianSurvival;
   msg->shape = shape;
   msg->numPatients = numPatients;
   msg->t = t;
   msg->c = c;
   msg->s = s;
   queue.postMsg(msg);
}

void WorkerThread::Stop()
{
   auto msg = std::make_shared<WorkerMsg>();
   msg->id = WorkerMsg::ID::StopExecution;
   queue.postMsg(msg);

   if (thread.joinable())
      thread.join();
}

void WorkerThread::ForceStop()
{
   keepRunning = false;
   auto msg = std::make_shared<WorkerMsg>();
   msg->id = WorkerMsg::ID::StopExecution;
   queue.postMsg(msg);
   if (thread.joinable())
      thread.join();
}

Result WorkerThread::HandleTask(const Parameters& p, std::shared_ptr<WorkerMsg> msg) const
{
   Result result;
   result.t = msg->t;
   result.c = msg->c;
   result.s = msg->s;
   size_t successCount = 0;
   size_t simulationsCount = 0;
   for (size_t sim = 0; sim < p.numSimulations; sim++) {
      auto simRes = simulateInstance(
         p,
         msg->medianSurvival,
         msg->shape,
         msg->numPatients,
         rng
      );

      if (simRes.valid
         && (((simRes.hr < p.hrLimitFa) && p.successTest == SuccessTestType::HR_TEST)
            || ((simRes.pVal < p.pLimitFa) && p.successTest == SuccessTestType::PVALUE_TEST)))
         successCount++;
      if (simRes.valid) {
         simulationsCount++;
         result.sumOsBat.add(simRes.mOsBat);
         result.sumOsGps.add(simRes.mOsGps);
         result.sumHr.add(simRes.hr);
         for (size_t a = 0; a < arms; ++a)
            result.sumLtfu[a].add(simRes.ltfu[a]);
         if (p.calcPower) continue;   // individual samples are not needed

         result.mOsBat.push_back(simRes.mOsBat);
         result.mOsGps.push_back(simRes.mOsGps);
         result.hr.push_back(simRes.hr);
         result.pVal.push_back(simRes.pVal);
         for (size_t a = 0; a < arms; ++a)
            result.ltfu[a].push_back(simRes.ltfu[a]);
      }
   }

   result.successRate = (simulationsCount > 0) ? static_cast<double>(successCount) / static_cast<double>(simulationsCount) : 0.0;
   result.validRate = (p.numSimulations > 0) ? static_cast<double>(simulationsCount) / static_cast<double>(p.numSimulations) : 0.0;

   return result;
}

struct WeightedMean { double mean; double fracNotReached; double ess; };

// Weighted mean over the finite values (inf = median not reached), accumulated cell by cell.
// ess = effective sample size (sum w)^2 / sum w^2.
class WeightedAccumulator
{
public:
   void add(const CellSum& c, double w)
   {
      const double nf = static_cast<double>(c.nFinite);
      swAll += w * static_cast<double>(c.n);
      sw += w * nf;
      swx += w * c.sum;
      sw2 += w * w * nf;
   }

   WeightedMean result() const
   {
      WeightedMean r{ std::numeric_limits<double>::quiet_NaN(), 1.0, 0.0 };
      if (swAll > 0.0) r.fracNotReached = 1.0 - sw / swAll;
      if (sw > 0.0) { r.mean = swx / sw; r.ess = sw * sw / sw2; }
      return r;
   }

private:
   double swAll = 0.0, sw = 0.0, swx = 0.0, sw2 = 0.0;
};

static void printProgressBar(size_t current, size_t total, size_t width = 40)
{
   if (total == 0) return;
   static auto start = std::chrono::steady_clock::now();
   const double frac = static_cast<double>(current) / static_cast<double>(total);
   const size_t filled = static_cast<size_t>(frac * width);

   auto elapsed = std::chrono::duration<double>(
      std::chrono::steady_clock::now() - start).count();
   double eta = (current > 0) ? elapsed / current * (total - current) : 0.0;

   std::ostringstream oss;
   oss << "\r[";
   for (size_t k = 0; k < width; ++k)
      oss << (k < filled ? '#' : '-');
   oss << "] " << std::fixed << std::setprecision(1) << (frac * 100.0) << "% ("
      << current << "/" << total << ") ETA "
      << std::setprecision(0) << eta << "s";

   static size_t lastLen = 0;
   std::string line = oss.str();
   if (line.size() < lastLen)
      line.append(lastLen - line.size(), ' ');
   lastLen = line.size();

   std::cout << line << std::flush;
}

void runSimulation(const Parameters& p)
{
   constexpr std::array<size_t, arms> numTestsControl = { 25, 40 };

   // Grid cells are [lo, lo + step). The prior mass is the integral over the whole cell,
   // simulation is performed at the cell midpoint (otherwise all parameters would be too small by half a step size).
   const double stepShapeBat = p.stepShape;
   const double stepShapeGps = p.gpsCureFrac ? p.stepCureFrac : p.stepShape;
   const double startShapeGps = p.gpsCureFrac ? 0.0 : p.startShape;

   auto loMosBat = [&](size_t i) { return i * p.stepMos + p.startMosBat; };
   auto loMosGps = [&](size_t i) { return i * p.stepMos + p.startMosGps; };
   auto loShapeBat = [&](size_t i) { return i * stepShapeBat + p.startShape; };
   auto loShapeGps = [&](size_t i) { return i * stepShapeGps + startShapeGps; };

   auto calcMedianSoBat = [&](size_t i) { return loMosBat(i) + 0.5 * p.stepMos; };
   auto calcMedianSoGps = [&](size_t i) { return loMosGps(i) + 0.5 * p.stepMos; };
   auto getShapeBat = [&](size_t i) { return loShapeBat(i) + 0.5 * stepShapeBat; };
   auto getShapeGps = [&](size_t i) { return loShapeGps(i) + 0.5 * stepShapeGps; };

   std::vector<double> shapeValsBat(numShapeBat), shapeValsGps(numShapeGps);
   for (size_t i = 0; i < numShapeBat; i++) shapeValsBat[i] = getShapeBat(i);
   for (size_t i = 0; i < numShapeGps; i++) shapeValsGps[i] = getShapeGps(i);

   constexpr size_t shapeSupArraySize = numShapeBat * numShapeGps;

   // Calculate mu and sigma for log-normal distribution (median / std as given in the config)
   double mu_control, sigma_control, mu_treatment, sigma_treatment;
   lognormal_params(p.median_control_prior, p.std_control_prior, &mu_control, &sigma_control);
   lognormal_params(p.median_treatment_prior, p.std_treatment_prior, &mu_treatment, &sigma_treatment);

   // 4D grids: medianGps (t) x medianBat (c) x (shapeBat x shapeGps) (s)
   static std::array<std::array<std::array<double, shapeSupArraySize>, numTestsControl[Arm::Bat]>, numTestsControl[Arm::Gps]> successRate = {};
   static std::array<std::array<std::array<double, shapeSupArraySize>, numTestsControl[Arm::Bat]>, numTestsControl[Arm::Gps]> validRate = {};
   static std::array<std::array<std::array<double, shapeSupArraySize>, numTestsControl[Arm::Bat]>, numTestsControl[Arm::Gps]> pMosPrior{};
   double total_weight = 0.0;
   WeightedAccumulator accOsBat, accOsGps, accHr;
   std::array<WeightedAccumulator, arms> accLtfu;   // lost to follow-up per arm until the final analysis
   size_t acceptedSamples = 0;

   for (size_t t = 0; t < numTestsControl[Arm::Gps]; t++) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; c++) {
         const double prior_control = lognormal_cdf(loMosBat(c), loMosBat(c) + p.stepMos, mu_control, sigma_control);
         const double prior_treatment = lognormal_cdf(loMosGps(t), loMosGps(t) + p.stepMos, mu_treatment, sigma_treatment);
         for (size_t s = 0; s < shapeSupArraySize; ++s) {
            const size_t sb = s / numShapeGps;
            const size_t sg = s % numShapeGps;
            double priorShapeGps;
            if (p.gpsCureFrac)
               priorShapeGps = beta_cdf(loShapeGps(sg), loShapeGps(sg) + stepShapeGps, p.alphaPrior, p.betaPrior);
            else
               priorShapeGps = lognormal_cdf(loShapeGps(sg), loShapeGps(sg) + stepShapeGps, p.medianGpsMuPriorScale, p.medianGpsSigmaPriorScale);
            const double priorShapeBat = lognormal_cdf(loShapeBat(sb), loShapeBat(sb) + stepShapeBat, p.medianBatMuPriorScale, p.medianBatSigmaPriorScale);
            pMosPrior[t][c][s] = prior_control * prior_treatment * priorShapeBat * priorShapeGps;
            total_weight += pMosPrior[t][c][s];
         }
      }
   }

   if (total_weight <= 0.0) {
      std::cerr << "Error: Total weight is 0, no valid priors." << std::endl;
      return;
   }

   const std::array<size_t, arms> numPatients = { maxPatientsPerArm, maxPatientsPerArm };

   // Individual samples are streamed to disk as soon as a cell is finished
   std::ofstream csvFileOsHr;
   if (!p.calcPower) {
      csvFileOsHr.open("simulation_Os_Hr.csv");
      if (!csvFileOsHr.is_open()) {
         std::cerr << "Error while opening result file" << std::endl;
         return;
      }
      csvFileOsHr << "mOsBat,mOsGps,HR,pVal,weight,ltfuBat,ltfuGps\n";
   }

   Scheduler scheduler;
   size_t hc = std::thread::hardware_concurrency();
   size_t numWorkers = std::max<size_t>(1, hc > 1 ? hc - 1 : 1);
   std::vector<std::unique_ptr<WorkerThread>> workers;
   workers.reserve(numWorkers);
   for (unsigned int i = 0; i < numWorkers; ++i) {
      workers.emplace_back(std::make_unique<WorkerThread>(p, i, scheduler));
   }

   size_t taskCounter = 0;
   const size_t totalTasks = numTestsControl[Arm::Gps] * numTestsControl[Arm::Bat] * shapeSupArraySize;

   // Simulation over 4D grid
   for (size_t t = 0; t < numTestsControl[Arm::Gps]; t++) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; c++) {
         size_t sb = 0;
         size_t sg = 0;
         for (size_t s = 0; s < shapeSupArraySize; ++s) {
            std::array<double, arms> medianSurvival;
            medianSurvival[Arm::Bat] = calcMedianSoBat(c);
            medianSurvival[Arm::Gps] = calcMedianSoGps(t);

            sb = s / numShapeGps;
            sg = s % numShapeGps;
            std::array<double, arms> shape = { getShapeBat(sb), getShapeGps(sg) };

            size_t wid = taskCounter % numWorkers;
            workers[wid]->SendTask(medianSurvival, shape, numPatients, t, c, s);
            ++taskCounter;
         }
      }
   }

   for (size_t i = 0; i < totalTasks; ++i) {
      auto ans = scheduler.waitForResult();
      if (ans->id == WorkerAnswer::ID::Failure) {
         std::cerr << "Worker failure detected!\n";
         for (auto& w : workers) {
            w->ForceStop();
         }
         throw std::runtime_error("calculation failed");;
      }

      const Result& res = ans->result;

      successRate[res.t][res.c][res.s] = res.successRate;
      validRate[res.t][res.c][res.s] = res.validRate;

      const double w = pMosPrior[res.t][res.c][res.s];
      accOsBat.add(res.sumOsBat, w);
      accOsGps.add(res.sumOsGps, w);
      accHr.add(res.sumHr, w);
      for (size_t a = 0; a < arms; ++a)
         accLtfu[a].add(res.sumLtfu[a], w);
      acceptedSamples += res.sumHr.n;

      for (size_t k = 0; k < res.hr.size(); ++k) {
         csvFileOsHr << res.mOsBat[k] << ","
            << res.mOsGps[k] << ","
            << res.hr[k] << ","
            << res.pVal[k] << ","
            << w << ","
            << res.ltfu[Arm::Bat][k] << ","
            << res.ltfu[Arm::Gps][k]
            << "\n";
      }
      printProgressBar(i + 1, totalTasks);
   }
   // first line after progress bar
   std::cout << std::endl;

   for (auto& w : workers) {
      w->Stop();
   }

   // pValid (marginal probability that the scenario is "valid")
   double pValid = 0.0;
   for (size_t t = 0; t < numTestsControl[Arm::Gps]; t++) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; c++) {
         for (size_t s = 0; s < shapeSupArraySize; ++s) {
            pValid += validRate[t][c][s] * pMosPrior[t][c][s];
         }
      }
   }

   // Posterior on 4D grid
   static std::array<std::array<std::array<double, shapeSupArraySize>, numTestsControl[Arm::Bat]>, numTestsControl[Arm::Gps]> pMosPost = {};
   for (size_t t = 0; t < numTestsControl[Arm::Gps]; t++) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; c++) {
         for (size_t s = 0; s < shapeSupArraySize; ++s) {
            if (pValid > 0.0)
               pMosPost[t][c][s] = validRate[t][c][s] * pMosPrior[t][c][s] / pValid;
            else
               pMosPost[t][c][s] = 0.0;
         }
      }
   }

   std::cout << "Parameters of the log-normal priors:" << std::endl;
   std::cout << "Control: median = " << std::fixed << std::setprecision(1) << p.median_control_prior
      << ", Std = " << p.std_control_prior
      << " -> mu = " << std::fixed << std::setprecision(4) << mu_control
      << ", sigma = " << sigma_control << std::endl;
   std::cout << "Treatment: median = " << std::fixed << std::setprecision(1) << p.median_treatment_prior
      << ", Std = " << p.std_treatment_prior
      << " -> mu = " << std::fixed << std::setprecision(4) << mu_treatment
      << ", sigma = " << sigma_treatment << std::endl;

   std::ofstream csvFile("simulation_results.csv");
   if (!csvFile.is_open()) {
      std::cerr << "Error while opening result file" << std::endl;
      return;
   }

   csvFile << "MedianBat,MedianGps,ShapeBat,ShapeGps,SuccessRate,ValidRate,PosteriorWeight\n";
   for (size_t t = 0; t < numTestsControl[Arm::Gps]; ++t) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; ++c) {
         for (size_t sb = 0; sb < numShapeBat; ++sb) {
            for (size_t sg = 0; sg < numShapeGps; ++sg) {
               size_t s = sb * numShapeGps + sg;
               csvFile << calcMedianSoBat(c) << ","
                  << calcMedianSoGps(t) << ","
                  << shapeValsBat[sb % numShapeBat] << ","
                  << shapeValsGps[sg % numShapeGps] << ","
                  << successRate[t][c][s] << ","
                  << validRate[t][c][s] << ","
                  << pMosPost[t][c][s] << "\n";
            }
         }
      }
   }

   // Total weighted probability of success
   double pSuccess = 0.0;
   double pMosPostSum = 0.0;
   for (size_t t = 0; t < numTestsControl[Arm::Gps]; t++) {
      for (size_t c = 0; c < numTestsControl[Arm::Bat]; c++) {
         for (size_t s = 0; s < shapeSupArraySize; ++s) {
            pSuccess += successRate[t][c][s] * pMosPost[t][c][s];
            pMosPostSum += pMosPost[t][c][s];
         }
      }
   }
   pSuccess = (pMosPostSum > 0) ? pSuccess / pMosPostSum : 0.0;
   const auto mOsBat = accOsBat.result();
   const auto mOsGps = accOsGps.result();
   const auto meanHr = accHr.result();
   printf("\nTotal prior mass (grid coverage): %.6f\n", total_weight);
   printf("Total model evidence (unnormalised): %.6g\n", pValid);
   printf("P(valid) = evidence / prior mass: %.6g\n", pValid / total_weight);
   printf("Total weighted probability of success: %.6f\n", pSuccess);
   printf("Accepted samples: %zu (effective sample size: %.1f)\n", acceptedSamples, meanHr.ess);
   printf("mOs Bat (weighted, finite only): %.6f  [median not reached: %.2f%%]\n", mOsBat.mean, 100.0 * mOsBat.fracNotReached);
   printf("mOs Gps (weighted, finite only): %.6f  [median not reached: %.2f%%]\n", mOsGps.mean, 100.0 * mOsGps.fracNotReached);
   printf("mean HR (weighted): %.6f\n", meanHr.mean);
   const auto ltfuBat = accLtfu[Arm::Bat].result();
   const auto ltfuGps = accLtfu[Arm::Gps].result();
   printf("Lost to follow-up until event %zu (weighted mean per arm, of %zu patients):\n", p.eventsFaAll, maxPatientsPerArm);
   printf("  Bat: %.2f (%.1f%%)\n", ltfuBat.mean, 100.0 * ltfuBat.mean / static_cast<double>(maxPatientsPerArm));
   printf("  Gps: %.2f (%.1f%%)\n", ltfuGps.mean, 100.0 * ltfuGps.mean / static_cast<double>(maxPatientsPerArm));
}

int main(int argc, char** argv)
{
   try {
      if (argc < 2) {
         std::cerr << "Usage: " << argv[0] << " <config-file>\n";
         return 1;
      }
      const std::string configPath = argv[1];
      Config cfg(configPath);
      Parameters params = loadParameters(cfg);
      runSimulation(params);
   }
   catch (const std::exception& e) {
      std::cerr << "Error: " << e.what() << "\n";
      return 1;
   }
   return 0;
}
