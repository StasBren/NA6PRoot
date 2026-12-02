// NA60+ K2A-v2a: EXPLICIT EXPERIMENTAL radius-only response proposal.
// The original K2AStrip evaluator, frozen S-ladder kernel and 2100V archive
// are UNCHANGED.  No S0 validation exists yet for out-of-grid-radius ions.
//
// Any proposal is labelled NON-PRODUCTION, with an absolute integrated-charge
// budget. This does NOT bound instantaneous current, per-strip timing,
// threshold crossings or non-linear space charge. Do not use proposed signals
// as validated detector readout or measured efficiency.
// Versioned stand-alone C++17 header; no ROOT or Garfield dependencies.
#pragma once

#include "../k2a-inline/K2AStripEvaluator.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace K2AV2 {
constexpr const char* kVersion = "K2A-v2a exploratory radius-only 20261202";

struct Policy {
  // These budgets are engineering STUDY gates, not detector requirements.
  // For ideal electrostatic weighting potentials 0<=phi<=1,
  // |induced charge integrated from start to end on one plane| <= q_omitted,
  // giving a conservative summed-two-plane charge budget <= 2*q_omitted.
  // The model does NOT claim an instantaneous-current or shaped-hit bound.
  double max_fraction_of_total_Q = 1.0e-5;
  double max_UV_integrated_charge_bound_fC = 0.010;
  bool allow_experimental_radius_omission = false;  // FAIL CLOSED by default
};

enum class Decision {
  EXACT_V1,              // bit-exact K2A result, no approximation added
  EXPERIMENTAL_RADIUS,   // intentionally NOT a validated response
  BLOCKED_POLICY_OFF,    // original K2A rejected; experimental mode is off
  BLOCKED_OTHER_DOMAIN,  // unsupported wire, strip D, invalid input etc.
  BLOCKED_NO_RETAINED,   // cannot produce a nonempty well-defined source
  BLOCKED_CHARGE_BUDGET, // omitted Q exceeds conservative study limits
  BLOCKED_SHIFT_CHANGED, // removing tiny cloud would change integer strip assignment
  BLOCKED_EVAL_FAILURE,  // reduced event still refused by original K2A evaluator
};

inline const char* DecisionName(Decision v) {
  switch(v) {
    case Decision::EXACT_V1: return "EXACT_V1";
    case Decision::EXPERIMENTAL_RADIUS: return "EXPERIMENTAL_RADIUS_NOT_VALIDATED";
    case Decision::BLOCKED_POLICY_OFF: return "BLOCKED_POLICY_OFF";
    case Decision::BLOCKED_OTHER_DOMAIN: return "BLOCKED_OTHER_DOMAIN";
    case Decision::BLOCKED_NO_RETAINED: return "BLOCKED_NO_RETAINED";
    case Decision::BLOCKED_CHARGE_BUDGET: return "BLOCKED_CHARGE_BUDGET";
    case Decision::BLOCKED_SHIFT_CHANGED: return "BLOCKED_SHIFT_CHANGED";
    case Decision::BLOCKED_EVAL_FAILURE: return "BLOCKED_EVAL_FAILURE";
  }
  return "UNKNOWN";
}

struct Result {
  Decision decision = Decision::BLOCKED_OTHER_DOMAIN;
  bool has_signal = false;
  bool validated_v1_signal = false;  // true ONLY for exact v1-accepted events
  bool proposal_only = false;        // true for a nonvalidated radius omission
  std::uint32_t original_status = K2AStrip::OK;
  std::uint32_t reduced_status = K2AStrip::OK;
  std::string original_status_names;
  double total_ion_birth_Q_fC = 0.0;
  double retained_ion_birth_Q_fC = 0.0;
  double omitted_ion_birth_Q_fC = 0.0;
  double omitted_fraction = 0.0;
  double conservative_UV_integrated_charge_bound_fC = 0.0;
  int n_clouds_input = 0, n_clouds_omitted = 0;
  int changed_shifts_if_recomputed = 0;
  std::vector<std::pair<int,int>> omitted_primary_wire;
  K2AStrip::Result signal;   // waveform available only when has_signal=true
};

class Evaluator {
 public:
  Evaluator(const K2AStrip::Evaluator& original, Policy policy)
      : original_(original), policy_(policy) {
    if (!std::isfinite(policy.max_fraction_of_total_Q) ||
        !std::isfinite(policy.max_UV_integrated_charge_bound_fC) ||
        !(policy.max_fraction_of_total_Q > 0) ||
        !(policy.max_UV_integrated_charge_bound_fC > 0) ||
        policy.max_fraction_of_total_Q >= 1)
      throw std::runtime_error("K2A-v2a: invalid bound policy");
  }

  Result Evaluate(const K2AInline::Event& event) const {
    Result out;
    out.n_clouds_input = int(event.clouds.size());
    auto v1 = original_.Evaluate(event);
    out.original_status = v1.status;
    out.original_status_names = K2AStrip::StatusNames(v1.status);
    out.total_ion_birth_Q_fC = v1.charge_fC;

    // Required property: EXACT bitwise v1 signal for EVERY previously usable
    // event, independently of whether the experimental policy is enabled.
    if (v1.usable) {
      out.decision = Decision::EXACT_V1;
      out.has_signal = true;
      out.validated_v1_signal = true;
      out.retained_ion_birth_Q_fC = v1.charge_fC;
      out.reduced_status = v1.status;
      out.signal = std::move(v1);
      return out;
    }
    if (!policy_.allow_experimental_radius_omission) {
      out.decision = Decision::BLOCKED_POLICY_OFF;
      return out;
    }

    const std::uint32_t radius = K2AStrip::R_EFF_ABOVE_GRID |
                                 K2AStrip::R_EFF_BELOW_GRID;
    const std::uint32_t blocking = v1.status & K2AStrip::kBlocking;
    if (!(blocking & radius) || (blocking & ~radius) ||
        !event.UsableForCathodeSignal()) {
      out.decision = Decision::BLOCKED_OTHER_DOMAIN;
      return out;
    }

    // IMPORTANT: recentering must be evaluated on the FULL source before
    // any candidate omission. This preserves each original primary's
    // physically assigned U/V strip coordinate. In particular, do not
    // recenter on the reduced cloud set and silently shift the signal.
    std::map<int,std::pair<int,int>> original_shifts;
    for (const auto& shift : v1.shifts) {
      if (shift.undefined) {
        out.decision = Decision::BLOCKED_OTHER_DOMAIN;
        return out;
      }
      if (!original_shifts.emplace(
             shift.primary,std::make_pair(shift.m_U,shift.m_V)).second)
        throw std::runtime_error("K2A-v2a duplicate primary shift");
    }

    K2AInline::Event reduced = event;
    reduced.clouds.clear();
    double missing = 0.0;
    for (std::size_t i=0; i<event.clouds.size(); ++i) {
      const auto st = v1.clouds.at(i).status;
      if (st & radius) {
        // No other blocking reason may accompany even a negligible cloud.
        if (st & (K2AStrip::kBlocking & ~radius)) {
          out.decision = Decision::BLOCKED_OTHER_DOMAIN;
          return out;
        }
        const double q = event.clouds[i].N_fC;
        if (!(q>0) || !std::isfinite(q)) {
          out.decision = Decision::BLOCKED_OTHER_DOMAIN;
          return out;
        }
        missing += q;
        ++out.n_clouds_omitted;
        out.omitted_primary_wire.push_back(
            {event.clouds[i].primary,event.clouds[i].wire});
      } else {
        reduced.clouds.push_back(event.clouds[i]);
      }
    }
    out.omitted_ion_birth_Q_fC = missing;
    out.retained_ion_birth_Q_fC = v1.charge_fC-missing;
    if (!std::isfinite(missing) || !(v1.charge_fC>0)) {
      out.decision = Decision::BLOCKED_OTHER_DOMAIN;
      return out;
    }
    out.omitted_fraction = missing/v1.charge_fC;
    out.conservative_UV_integrated_charge_bound_fC=2.0*missing;
    if (out.omitted_fraction > policy_.max_fraction_of_total_Q ||
        out.conservative_UV_integrated_charge_bound_fC >
          policy_.max_UV_integrated_charge_bound_fC) {
      out.decision = Decision::BLOCKED_CHARGE_BUDGET;
      return out;
    }
    if (reduced.clouds.empty()) {
      out.decision = Decision::BLOCKED_NO_RETAINED;
      return out;
    }

    auto trial=original_.Evaluate(reduced,&original_shifts);
    out.reduced_status=trial.status;
    out.changed_shifts_if_recomputed=trial.shifts_differing_from_computed;
    if (!trial.usable) {
      out.decision = Decision::BLOCKED_EVAL_FAILURE;
      return out;
    }
    // A near strip tie can lead to a different grouping after dropping
    // even tiny Q. Fail closed until an S0/weighting-field parity analysis.
    if (trial.shifts_differing_from_computed) {
      out.decision=Decision::BLOCKED_SHIFT_CHANGED;
      return out;
    }
    // Keep raw v1 status and charge budget in Result even though trial
    // signal naturally contains only the retained clouds.
    out.decision=Decision::EXPERIMENTAL_RADIUS;
    out.has_signal=true;
    out.proposal_only=true;
    out.validated_v1_signal=false;
    trial.model="K2A-v2a-EXPERIMENTAL-radius-omission-NOT-VALIDATED";
    out.signal=std::move(trial);
    return out;
  }
 private:
  const K2AStrip::Evaluator& original_;
  Policy policy_;
};
}  // namespace K2AV2
