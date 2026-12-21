#pragma once
#include "job.hpp"
#include "json.hpp"
#include <cmath>
#include <string>

// ==========================================================================
// ACCEPTANCE CRITERIA -- deterministic pass/fail/unknown evaluation
// ==========================================================================

namespace acceptance {

inline const char* metric_unit(const std::string& metric) {
    if (metric == "max_displacement_m") return "m";
    if (metric == "max_von_mises_pa") return "Pa";
    if (metric == "min_frequency_hz" || metric == "max_frequency_hz") return "Hz";
    if (metric == "min_temperature_k" || metric == "max_temperature_k") return "K";
    if (metric == "critical_load_factor") return "1";
    if (metric == "max_eq_plastic_strain") return "1";
    if (metric == "max_penetration_m") return "m";
    return "";
}

inline json::Value evaluate(const job::Job& j, const json::Value& results,
                            const std::string& verification_verdict) {
    json::Value o = json::Value::object();
    o.set("status", json::Value::string(j.has_acceptance ? "evaluated" : "descriptive"));
    o.set("criteria_supplied", json::Value::boolean(j.has_acceptance));
    o.set("source", json::Value::string(j.has_acceptance ? j.acceptance_source
                                                         : "none"));
    json::Value criteria = json::Value::array();
    if (!j.has_acceptance) {
        o.set("outcome", json::Value::string("unknown"));
        o.set("criteria", std::move(criteria));
        o.set("message", json::Value::string(
            "No acceptance criteria were supplied. This analysis is descriptive and does not "
            "establish adequacy, fitness for service, certification or compliance with any limit."));
        return o;
    }

    bool any_missing = false;
    bool any_fail = false;
    for (const auto& lim : j.acceptance_limits) {
        json::Value c = json::Value::object();
        c.set("id", json::Value::string(lim.id));
        c.set("metric", json::Value::string(lim.metric));
        c.set("op", json::Value::string(lim.op));
        c.set("limit", json::Value::number(lim.value));
        c.set("unit", json::Value::string(metric_unit(lim.metric)));
        const json::Value* v = results.find(lim.metric);
        if (!v || !v->is_number() || !std::isfinite(v->as_double())) {
            c.set("value", json::Value::null());
            c.set("satisfied", json::Value::boolean(false));
            c.set("evaluable", json::Value::boolean(false));
            any_missing = true;
            criteria.push(std::move(c));
            continue;
        }
        const double val = v->as_double();
        bool sat = false;
        double margin = 0.0;
        if (lim.op == "<=") {
            sat = val <= lim.value;
            margin = lim.value - val;
        } else if (lim.op == ">=") {
            sat = val >= lim.value;
            margin = val - lim.value;
        } else if (lim.op == "<") {
            sat = val < lim.value;
            margin = lim.value - val;
        } else if (lim.op == ">") {
            sat = val > lim.value;
            margin = val - lim.value;
        }
        c.set("value", json::Value::number(val));
        c.set("margin", json::Value::number(margin));
        c.set("satisfied", json::Value::boolean(sat));
        c.set("evaluable", json::Value::boolean(true));
        if (!sat) any_fail = true;
        criteria.push(std::move(c));
    }
    o.set("criteria", std::move(criteria));

    std::string outcome = "unknown";
    std::string message;
    if (verification_verdict == "failed") {
        outcome = "unknown";
        message = "Verification failed; acceptance cannot be established.";
    } else if (any_missing) {
        outcome = "unknown";
        message = "One or more acceptance criteria reference a missing result metric.";
    } else if (any_fail) {
        outcome = "fail";
        message = "One or more acceptance criteria were not satisfied.";
    } else {
        outcome = "pass";
        message = "All acceptance criteria were satisfied for a verified result.";
    }
    o.set("outcome", json::Value::string(outcome));
    o.set("message", json::Value::string(message));
    return o;
}

}  // namespace acceptance
