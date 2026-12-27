#pragma once

#include <common/EigenTypes.h>
#include <planners/insat/opt/HopTimeAllocator.hpp>
#include <vector>
#include <array>
#include <stdexcept>
#include <algorithm>
#include <cmath>

namespace ps
{
    struct MotionLimits
    {
        double speed;
        double acceleration;
        double jerk;
    };

    struct FlightTiming
    {
        // Columns correspond to trajectory samples. Rows are t, v_xyz, a_xyz, j_xyz.
        Eigen::Matrix<double, 10, Eigen::Dynamic> samples;
        MotionLimits bounds{};
        std::vector<double> segment_times;
        std::vector<Eigen::Vector3d> knot_velocities;
        bool repaired = false;
        double seed_objective = 0;
        double stretch = 1;
        double jerk_integral = 0;
        double snap_integral = 0;
        double max_c3_gap = 0;
        bool is_min_snap = false;
        double prefix_integral = 0;
        double prefix_duration = 0;

        // Full S -> C -> G trajectory objective J:
        //   Quintic : int ||jerk(t)||^2 dt + gamma * T
        //   MinSnap : int ||snap(t)||^2 dt + gamma * T
        double objective(double gamma) const
        {
            const double smoothness = is_min_snap ? snap_integral : jerk_integral;
            return smoothness + gamma * samples(0, samples.cols() - 1);
        }
    };

    // Fixed-duration quintics with prescribed acceleration at knots and rest at both ends.
    // The free interior velocities minimize the integrated squared jerk.
    template<int Dim>
    class QuinticPath
    {
        using Point = Eigen::Matrix<double, Dim, 1>;
        std::vector<Point> knots_;
        std::vector<Point> velocities_;
        std::vector<double> durations_;
        std::vector<Point> accelerations_;
        size_t via_;
        double spacing_;
        bool parallel_windows_ = false;
        bool constrain_normal_velocity_ = false;
        bool use_hop_time_ = false;
        double hop_gamma_ = 0.0;
        std::vector<double> yaws_;
        Point start_velocity_ = Point::Zero();
        Point goal_velocity_ = Point::Zero();

        double knotScale(size_t k, double scale) const
        {
            return (k < accelerations_.size() && accelerations_[k].squaredNorm() > 0.0) ? 1.0 : scale;
        }

        // The endpoint accelerations fix the second and fourth velocity controls.
        std::array<Point, 5> velocityControls(size_t i, double scale) const
        {
            const double t = durations_[i];
            const Point left = knotScale(i, scale) * velocities_[i];
            const Point right = knotScale(i + 1, scale) * velocities_[i + 1];
            const Point second = left + t * accelerations_[i] / 4;
            const Point fourth = right - t * accelerations_[i + 1] / 4;
            const Point middle = 5 * (knots_[i + 1] - knots_[i]) / t - left - second - fourth - right;
            return {left, second, middle, fourth, right};
        }

        int sampleCount(size_t i, double scale) const
        {
            double speed = 0;
            for (const auto& v : velocityControls(i, scale))
                speed = std::max(speed, v.norm());
            return std::max(1, static_cast<int>(std::ceil(durations_[i] * speed / spacing_)));
        }

        // Derivatives of a Bezier curve lie in the convex hull of their controls.
        // Work in physical time so the bounds hold between samples as well.
        void timeFlight(double scale, const MotionLimits& limits, FlightTiming& flight) const
        {
            if (!(limits.speed > 0 && limits.acceleration > 0 && limits.jerk > 0))
                throw std::invalid_argument("Motion limits must be positive");
            MotionLimits bounds{};
            Eigen::Index count = 1;
            for (size_t i = 0; i < durations_.size(); ++i)
                count += sampleCount(i, scale);
            flight.samples.resize(10, count);
            Eigen::Index column = 0;
            double elapsed = 0;
            flight.jerk_integral = flight.prefix_integral = flight.prefix_duration = 0;
            for (size_t i = 0; i < durations_.size(); ++i)
            {
                const double duration = durations_[i];
                const auto velocity = velocityControls(i, scale);
                std::array<Point, 4> acceleration;
                std::array<Point, 3> jerk;
                for (size_t k = 0; k < acceleration.size(); ++k)
                    acceleration[k] = 4 * (velocity[k + 1] - velocity[k]) / duration;
                for (size_t k = 0; k < jerk.size(); ++k)
                    jerk[k] = 3 * (acceleration[k + 1] - acceleration[k]) / duration;

                // Exact Gram matrix of the three quadratic Bernstein jerk controls.
                const auto& a = jerk[0];
                const auto& b = jerk[1];
                const auto& c = jerk[2];
                flight.jerk_integral += duration / 15.0 *
                    (3 * a.squaredNorm() + 2 * b.squaredNorm() + 3 * c.squaredNorm()
                     + 3 * a.dot(b) + a.dot(c) + 3 * b.dot(c));
                if (i + 1 == via_)
                {
                    flight.prefix_integral = flight.jerk_integral;
                    flight.prefix_duration = elapsed + duration;
                }

                auto maxNorm = [](const auto& controls, double& maximum) {
                    for (const auto& control : controls)
                        maximum = std::max(maximum, control.norm());
                };
                double seg_bez_v = 0.0, seg_bez_a = 0.0, seg_bez_j = 0.0;
                maxNorm(velocity, seg_bez_v);
                maxNorm(acceleration, seg_bez_a);
                maxNorm(jerk, seg_bez_j);
                bounds.jerk = std::max(bounds.jerk, seg_bez_j);

                const int steps = sampleCount(i, scale);
                const double dt = duration / steps;
                const bool refine_bound = seg_bez_a > limits.acceleration;
                double seg_smp_v2 = refine_bound ? velocity.front().squaredNorm() : 0.0;
                double seg_smp_a2 = refine_bound ? acceleration.front().squaredNorm() : 0.0;
                // At a shared knot report the incoming segment's one-sided jerk.
                for (int j = i == 0 ? 0 : 1; j <= steps; ++j)
                {
                    const double u = double(j) / steps;
                    auto evaluate = [u](auto controls) -> Point {
                        for (size_t n = controls.size(); n > 1; --n)
                            for (size_t k = 0; k + 1 < n; ++k)
                                controls[k] = (1 - u) * controls[k] + u * controls[k + 1];
                        return controls.front();
                    };
                    const Point v_val = evaluate(velocity);
                    const Point a_val = evaluate(acceleration);
                    const Point j_val = evaluate(jerk);
                    if (refine_bound)
                    {
                        seg_smp_v2 = std::max(seg_smp_v2, v_val.squaredNorm());
                        seg_smp_a2 = std::max(seg_smp_a2, a_val.squaredNorm());
                    }
                    flight.samples.col(column++) << elapsed + u * duration, v_val, a_val, j_val;
                }
                const double seg_a_bound = refine_bound
                    ? std::min(seg_bez_a, std::sqrt(seg_smp_a2) + 0.5 * seg_bez_j * dt)
                    : seg_bez_a;
                const double seg_v_bound = refine_bound
                    ? std::min(seg_bez_v, std::sqrt(seg_smp_v2) + 0.5 * seg_a_bound * dt)
                    : seg_bez_v;
                bounds.acceleration = std::max(bounds.acceleration, seg_a_bound);
                bounds.speed = std::max(bounds.speed, seg_v_bound);
                elapsed += duration;
            }

            // One common time scale preserves both geometry and knot continuity.
            const double factor = std::max({1.0, bounds.speed / limits.speed,
                std::sqrt(bounds.acceleration / limits.acceleration),
                std::cbrt(bounds.jerk / limits.jerk)});
            flight.knot_velocities.clear();
            for (const auto& velocity : velocities_)
                flight.knot_velocities.push_back(velocity * (scale / factor));
            flight.segment_times = durations_;
            for (auto& duration : flight.segment_times)
                duration *= factor;
            flight.stretch = factor;
            // Squared jerk scales as T^-6 and the integration measure as T.
            flight.jerk_integral /= std::pow(factor, 5);
            flight.prefix_integral /= std::pow(factor, 5);
            flight.prefix_duration *= factor;
            flight.samples.row(0) *= factor;
            flight.samples.middleRows<3>(1) /= factor;
            flight.samples.middleRows<3>(4) /= factor * factor;
            flight.samples.bottomRows<3>() /= factor * factor * factor;
            flight.bounds = {bounds.speed / factor, bounds.acceleration / (factor * factor),
                             bounds.jerk / (factor * factor * factor)};
        }

        void solveVelocities(double stretch = 1, const std::vector<double>& times = {})
        {
            const size_t n = knots_.size();
            durations_.clear();
            velocities_.assign(n, Point::Zero());
            if (n < 2)
                return;
            std::vector<double> hop_times;
            if constexpr (Dim == 3)
            {
                if (times.empty() && use_hop_time_)
                {
                    std::vector<bool> fix_accel(n, true);
                    hop_times = hop_time::allocateDurations(
                        knots_, fix_accel, accelerations_, hop_gamma_, 3, stretch, 0.1);
                }
            }
            std::vector<double> diagonal(n), off(n);
            // Integrating the quintic Hermite basis gives the tridiagonal
            // velocity system with diagonal 192/T^3 and coupling 168/T^3.
            for (size_t i = 0; i + 1 < n; ++i)
            {
                const Point delta = knots_[i + 1] - knots_[i];
                // The interior leg has no stop at either end. Give it a higher
                // nominal speed before enforcing the common derivative limits.
                const bool cruise = parallel_windows_ && i > 0 && i + 2 < n &&
                    (accelerations_[i].squaredNorm() > 0.0 || accelerations_[i + 1].squaredNorm() > 0.0);
                const double duration = !times.empty()
                    ? times[i]
                    : (!hop_times.empty()
                           ? hop_times[i]
                           : stretch * std::max(0.1, delta.norm() / (cruise ? 50.0 : 25.0)));
                durations_.push_back(duration);
                const double weight = 1.0 / std::pow(duration, 3);
                diagonal[i] += 192 * weight;
                diagonal[i + 1] += 192 * weight;
                off[i] = 168 * weight;
                const Point rhs = 360 * weight * delta / duration;
                // Cross terms of the integrated squared jerk with fixed accelerations.
                const Point a = accelerations_[i] / (duration * duration);
                const Point b = accelerations_[i + 1] / (duration * duration);
                velocities_[i] += rhs - 36 * a + 24 * b;
                velocities_[i + 1] += rhs - 24 * a + 36 * b;
            }
            velocities_.front() = start_velocity_;
            velocities_.back() = goal_velocity_;
            if (n < 3)
                return;
            // Eliminate known boundary velocities from the interior tridiagonal equations.
            velocities_[1] -= off[0] * velocities_.front();
            velocities_[n - 2] -= off[n - 2] * velocities_.back();
            for (size_t i = 2; i + 1 < n; ++i)
            {
                const double factor = off[i - 1] / diagonal[i - 1];
                diagonal[i] -= factor * off[i - 1];
                velocities_[i] -= factor * velocities_[i - 1];
            }
            for (size_t i = n - 2; i > 0; --i)
            {
                velocities_[i] -= off[i] * velocities_[i + 1];
                velocities_[i] /= diagonal[i];
            }
            // Align crossing velocity with each attitude-constrained window normal,
            // while leaving unconstrained 3D obstacle-avoidance waypoints free to curve.
            if constexpr (Dim == 3)
            {
                if (constrain_normal_velocity_)
                {
                    for (size_t i = 1; i + 1 < n; ++i)
                    {
                        if (accelerations_[i].squaredNorm() > 0.0)
                        {
                            const double yaw = i < yaws_.size() ? yaws_[i] : 0.0;
                            const double cy = std::cos(yaw), sy = std::sin(yaw);
                            const auto align = [&](Point& v) {
                                const double vn = cy * v.x() + sy * v.y();
                                v = Point(vn * cy, vn * sy, 0.0);
                            };
                            align(velocities_[i]);
                            // If preceded by a straight normal lead-in waypoint, align lead-in velocity too.
                            if (i > 1 && accelerations_[i - 1].squaredNorm() == 0.0)
                            {
                                const Point d_in = knots_[i] - knots_[i - 1];
                                const Point normal(cy, sy, 0.0);
                                if (d_in.norm() > 1e-6 && (d_in - d_in.dot(normal) * normal).norm() < 1e-6)
                                    align(velocities_[i - 1]);
                            }
                        }
                    }
                }
            }
        }

    public:
        void setEndpointVelocities(const Point& start_velocity, const Point& goal_velocity)
        {
            start_velocity_ = start_velocity;
            goal_velocity_ = goal_velocity;
        }

        // Preserve collinear window centers and their prescribed accelerations.
        QuinticPath(const std::vector<Point>& knots, const std::vector<Point>& accelerations,
                    size_t via, double spacing, bool constrain_normal_velocity = true,
                    std::vector<double> yaws = {}, bool parallel_cruise = true)
            : knots_(knots), accelerations_(accelerations), via_(via), spacing_(spacing),
              parallel_windows_(parallel_cruise), constrain_normal_velocity_(constrain_normal_velocity),
              yaws_(std::move(yaws))
        {
            if (knots.size() < 2 || knots.size() != accelerations.size() ||
                via >= knots.size() || !(spacing > 0))
                throw std::invalid_argument("Invalid constrained waypoint sequence");
        }

        QuinticPath(const MatDf& prefix, const std::vector<double>& goal, double spacing = 0.5,
                    bool keep_all_knots = false)
            : spacing_(spacing)
        {
            if (!(spacing > 0) || prefix.rows() != Dim || prefix.cols() < 1 || goal.size() != Dim)
                throw std::invalid_argument("Waypoint dimensions must match the trajectory");
            // Retain turns and the exact candidate C, skipping collinear samples unless requested.
            knots_.push_back(prefix.col(0));
            for (Eigen::Index i = 1; i + 1 < prefix.cols(); ++i)
            {
                const Point a = prefix.col(i) - knots_.back();
                const Point b = prefix.col(i + 1) - prefix.col(i);
                if (keep_all_knots || a.dot(b) < 0 ||
                    (a.norm() > 0 && (b - a * (a.dot(b) / a.squaredNorm())).norm() > 1e-8))
                    knots_.push_back(prefix.col(i));
            }
            if (knots_.back() != prefix.col(prefix.cols() - 1))
                knots_.push_back(prefix.col(prefix.cols() - 1));
            via_ = knots_.size() - 1;
            const Point end = Eigen::Map<const Point>(goal.data());
            if (end != knots_.back())
                knots_.push_back(end);
            accelerations_.assign(knots_.size(), Point::Zero());
            if (knots_.size() > 1)
                solveVelocities();
        }

        // Uniform time scaling would rotate the thrust vector at C. Re-solve
        // with physical accelerations fixed until no further scaling is needed.
        // Enable or disable pure-Eigen HOP time-optimal initial duration allocation (order=3, min-jerk).
        void setHopTimeAllocation(bool enable, double gamma = 0.0)
        {
            use_hop_time_ = enable;
            hop_gamma_ = gamma;
        }

        template<typename Feasible>
        bool sampleConstrained(const Point& acceleration, Feasible feasible, MatDf& full,
                               Eigen::Index& via, const MotionLimits& limits, FlightTiming& timing,
                               double yaw = 0.0)
        {
            if (acceleration.norm() > limits.acceleration)
                return false;
            accelerations_[via_] = acceleration;
            if (via_ < yaws_.size())
                yaws_[via_] = yaw;
            bool any_accel = false;
            for (const auto& acc : accelerations_)
                if (acc.squaredNorm() > 0.0)
                    any_accel = true;
            if (!any_accel)
            {
                solveVelocities(1.0);
                return sample(feasible, full, via, &limits, &timing);
            }
            double stretch = 1;
            for (int attempt = 0; attempt < 12 && stretch <= 30.0; ++attempt)
            {
                solveVelocities(stretch);
                if (!sample(feasible, full, via, &limits, &timing))
                    return false;
                if (timing.stretch == 1)
                {
                    timing.stretch = stretch;
                    return true;
                }
                stretch *= timing.stretch * 1.02;
            }
            return false;
        }

        template<typename Feasible>
        bool sampleConstrained(const std::vector<std::pair<Point, Point>>& waypoint_accelerations,
                               Feasible feasible, MatDf& full, Eigen::Index& via,
                               const MotionLimits& limits, FlightTiming& timing)
        {
            std::fill(accelerations_.begin(), accelerations_.end(), Point::Zero());
            for (const auto& [waypoint, acceleration] : waypoint_accelerations)
            {
                if (acceleration.norm() > limits.acceleration)
                    return false;
                for (size_t i = 0; i < knots_.size(); ++i)
                {
                    if ((knots_[i] - waypoint).squaredNorm() < 1e-12)
                        accelerations_[i] = acceleration;
                }
            }
            double stretch = 1;
            for (int attempt = 0; attempt < 12 && stretch <= 30.0; ++attempt)
            {
                solveVelocities(stretch);
                if (!sample(feasible, full, via, &limits, &timing))
                    return false;
                if (timing.stretch == 1)
                {
                    timing.stretch = stretch;
                    return true;
                }
                stretch *= timing.stretch * 1.02;
            }
            return false;
        }

        // Retain the parent polynomial through the splice, including its velocity.
        // Knot positions and accelerations already come from the accepted search chain.
        template<typename Feasible>
        bool repair(const std::vector<double>& times, const std::vector<Point>& velocities,
                    const MotionLimits& limits, Feasible feasible, MatDf& points,
                    Eigen::Index& via, FlightTiming& timing)
        {
            if (times.empty() || times.size() + 1 != via_ || velocities.size() != via_)
                return false;
            const double speed = (knots_[1] - knots_[0]).norm() / times.front();
            if (speed <= 0)
                return false;
            for (double factor : {1.0, 1.1, 0.9})
            {
                auto trial = times;
                for (size_t i = via_; i < knots_.size(); ++i)
                {
                    const double distance = (knots_[i] - knots_[i - 1]).norm();
                    const double cruise = i + 1 < knots_.size() ? 2.0 : 1.0;
                    trial.push_back(std::max(0.1, factor * distance / (speed * cruise)));
                }
                solveVelocities(1, trial);
                std::copy(velocities.begin(), velocities.end(), velocities_.begin());
                if (sample(feasible, points, via, &limits, &timing, true) && timing.stretch == 1)
                {
                    timing.repaired = true;
                    return true;
                }
            }
            return false;
        }

        // Direct search in log durations. Every trial re-solves the velocity
        // system with fixed physical accelerations. Keep a feasible incumbent.
        template<typename Feasible, typename CheckFlight>
        void refineTimes(double gamma, const MotionLimits& limits, Feasible feasible,
                         CheckFlight check, MatDf& points, Eigen::Index& via, FlightTiming& best)
        {
            const bool repaired = best.repaired;
            const double seed = best.objective(gamma);
            auto times = best.segment_times;
            const double initial_stretch = best.stretch;
            for (double step : {0.20, 0.10, 0.05, 0.025, 0.0125, 0.00625})
            {
                // Include a common time change to handle coupled active constraints.
                for (size_t axis = 0; axis <= times.size(); ++axis)
                {
                    const auto origin = times;
                    for (double direction : {-1.0, 1.0})
                    {
                        auto trial = origin;
                        for (size_t i = 0; i < trial.size(); ++i)
                            if (axis == i || axis == trial.size())
                                trial[i] *= std::exp(direction * step);
                        solveVelocities(1, trial);
                        MatDf candidate;
                        Eigen::Index crossing;
                        FlightTiming timing;
                        if (!sample(feasible, candidate, crossing, &limits, &timing) ||
                            timing.stretch != 1 || timing.objective(gamma) >= best.objective(gamma) ||
                            !check(candidate, timing))
                            continue;
                        times = std::move(trial);
                        points = std::move(candidate);
                        via = crossing;
                        best = std::move(timing);
                    }
                }
            }
            solveVelocities(1, times);
            best.repaired = repaired;
            best.seed_objective = seed;
            best.stretch = initial_stretch;
        }

        template<typename Feasible>
        bool sample(Feasible feasible, MatDf& full, Eigen::Index& via,
                    const MotionLimits* limits = nullptr, FlightTiming* timing = nullptr, bool preserve_velocity = false) const
        {
            if (durations_.empty())
                return false;
            // Back off the shared velocities if smoothing cuts through an obstacle.
            for (double scale : {1.0, 0.5, 0.25, 0.125, 0.0})
            {
                if (preserve_velocity && scale != 1)
                    break;
                std::vector<Point> samples{knots_.front()};
                via = 0;
                for (size_t i = 0; i < durations_.size(); ++i)
                {
                    const Point delta = knots_[i + 1] - knots_[i];
                    const Point left = knotScale(i, scale) * durations_[i] * velocities_[i];
                    const Point right = knotScale(i + 1, scale) * durations_[i] * velocities_[i + 1];
                    const int steps = sampleCount(i, scale);
                    for (int j = 1; j < steps; ++j)
                    {
                        const double u = static_cast<double>(j) / steps;
                        const double u3 = u*u*u;
                        samples.push_back(knots_[i] + delta * (u3 * (10 + u * (-15 + 6*u)))
                            + left * (u + u3 * (-6 + u * (8 - 3*u)))
                            + right * (u3 * (-4 + u * (7 - 3*u)))
                            + 0.5 * durations_[i] * durations_[i] * u*u * (1-u)*(1-u)
                                * ((1-u) * accelerations_[i] + u * accelerations_[i + 1]));
                    }
                    samples.push_back(knots_[i + 1]);
                    if (i + 1 == via_)
                        via = samples.size() - 1;
                }
                full.resize(Dim, samples.size());
                for (size_t i = 0; i < samples.size(); ++i)
                    full.col(i) = samples[i];
                if (feasible(full))
                {
                    if constexpr (Dim == 3)
                    {
                        if (limits && timing)
                            timeFlight(scale, *limits, *timing);
                    }
                    return true;
                }
            }
            return false;
        }
    };
}
