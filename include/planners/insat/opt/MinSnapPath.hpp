#pragma once

#include <common/EigenTypes.h>
#include <planners/insat/opt/HopTimeAllocator.hpp>
#include <planners/insat/opt/IpoptMinSnap.hpp>
#include <planners/insat/opt/NloptMinSnap.hpp>
#include <Eigen/Cholesky>
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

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
        bool is_min_snap = true;
        double prefix_integral = 0;
        double prefix_duration = 0;

        // Full S -> C -> G trajectory objective (INSAT 2021 Eq. 3 / Eq. 10):
        // J = int ||jerk(t)||^2 dt + gamma * T.
        double objective(double gamma) const
        {
            return jerk_integral + gamma * samples(0, samples.cols() - 1);
        }
    };

    // Closed-form equality-constrained Minimum-Snap QP (degree 7, C^3 continuous).
    // Minimizes sum_k \int_0^{T_k} ||p_k^{(4)}(t)||^2 dt over fixed waypoint positions
    // and optional prescribed waypoint accelerations/heading-aligned crossing velocities,
    // with free interior derivatives solved via Eigen LDLT.
    template <int Dim = 3>
    class MinSnapPath
    {
    public:
        using Point = Eigen::Matrix<double, Dim, 1>;
        using Coeffs = Eigen::Matrix<double, 8, Dim>;

    private:
        std::vector<Point> knots_;
        std::vector<double> durations_;
        std::vector<bool> fix_accel_;
        std::vector<Point> fixed_accel_;
        std::vector<double> yaws_;
        size_t via_ = 0;
        double spacing_ = 0.5;
        bool multi_waypoint_ = false;
        bool constrain_normal_velocity_ = false;
        bool use_hop_time_ = false;
        double hop_gamma_ = 0.0;
        int ipopt_mode_ = 0; // 0: pure Eigen, 1: IPOPT joint (z_p + T), 2: IPOPT fixed-T (HOP + IPOPT)
        Point start_velocity_ = Point::Zero();
        Point goal_velocity_ = Point::Zero();

        Eigen::VectorXd d0_;      // Fixed part of flattened [p_i, v_i, a_i, j_i] vector (size 4*Dim*n)
        Eigen::VectorXd delta_d_; // Optimal free part M * z_P^* (size 4*Dim*n)
        Eigen::MatrixXd last_M_;  // Cached basis matrix M for IPOPT warm-start
        Eigen::VectorXd last_zp_; // Cached free variables z_p^* for IPOPT warm-start
        std::vector<Coeffs> coeffs_;
        double snap_integral_ = 0.0;
        double jerk_integral_ = 0.0;
        double prefix_snap_ = 0.0;
        double prefix_duration_ = 0.0;
        bool solved_ = false;
        std::vector<double> last_segment_stretch_;

        static double binom(int n, int k)
        {
            if (k < 0 || k > n)
                return 0.0;
            if (k == 0 || k == n)
                return 1.0;
            double res = 1.0;
            for (int i = 1; i <= k; ++i)
                res = res * double(n - k + i) / double(i);
            return res;
        }

        // Exact continuous-time upper bound on ||sum_{m=0}^Order b_m u^m|| for u in [0, 1]
        // via conversion from monomial basis to Bernstein/Bezier control points.
        template <int Order>
        static double bezierMaxNorm(const std::array<Point, Order + 1> &mono)
        {
            double best = 0.0;
            for (int r = 0; r <= Order; ++r)
            {
                Point ctrl = Point::Zero();
                for (int m = 0; m <= r; ++m)
                    ctrl += (binom(r, m) / binom(Order, m)) * mono[m];
                best = std::max(best, ctrl.norm());
            }
            return best;
        }

        static double segmentSpeedBound(const Coeffs &c, double T)
        {
            double vmax = 0.0;
            for (int j = 0; j <= 16; ++j)
                vmax = std::max(vmax, evalDeriv(c, j / 16.0, T, 1).norm());
            return std::max(vmax, 1e-3);
        }

        // Tight, continuous-time rigorous upper bounds over [0, T] combining dense sample
        // maxima with cubic-snap Bernstein convex-hull Taylor remainders over dt = T / steps.
        static double segmentSnapBound(const Coeffs &c, double T)
        {
            std::array<Point, 4> s_mono;
            const double invT4 = 1.0 / (T * T * T * T);
            for (int m = 0; m <= 3; ++m)
                s_mono[m] = double((m + 4) * (m + 3) * (m + 2) * (m + 1)) * invT4 * c.row(m + 4).transpose();
            return bezierMaxNorm<3>(s_mono);
        }

        static Eigen::Matrix<double, 8, 8> normalizedSnapGram()
        {
            Eigen::Matrix<double, 8, 8> Q = Eigen::Matrix<double, 8, 8>::Zero();
            for (int i = 4; i < 8; ++i)
            {
                const double fi = double(i) * (i - 1) * (i - 2) * (i - 3);
                for (int j = 4; j < 8; ++j)
                {
                    const double fj = double(j) * (j - 1) * (j - 2) * (j - 3);
                    Q(i, j) = fi * fj / double(i + j - 7);
                }
            }
            return Q;
        }

        static Eigen::Matrix<double, 8, 8> normalizedJerkGram()
        {
            Eigen::Matrix<double, 8, 8> Q = Eigen::Matrix<double, 8, 8>::Zero();
            for (int i = 3; i < 8; ++i)
            {
                const double fi = double(i) * (i - 1) * (i - 2);
                for (int j = 3; j < 8; ++j)
                {
                    const double fj = double(j) * (j - 1) * (j - 2);
                    Q(i, j) = fi * fj / double(i + j - 5);
                }
            }
            return Q;
        }

        static Eigen::Matrix<double, 8, 8> endpointMap(double T)
        {
            Eigen::Matrix<double, 8, 8> A = Eigen::Matrix<double, 8, 8>::Zero();
            const double invT = 1.0 / T;
            const double invT2 = invT * invT;
            const double invT3 = invT2 * invT;
            A(0, 0) = 1.0;
            A(1, 1) = invT;
            A(2, 2) = 2.0 * invT2;
            A(3, 3) = 6.0 * invT3;
            for (int j = 0; j < 8; ++j)
            {
                A(4, j) = 1.0;
                if (j >= 1)
                    A(5, j) = double(j) * invT;
                if (j >= 2)
                    A(6, j) = double(j * (j - 1)) * invT2;
                if (j >= 3)
                    A(7, j) = double(j * (j - 1) * (j - 2)) * invT3;
            }
            return A;
        }

        static Point evalDeriv(const Coeffs &c, double u, double T, int order)
        {
            Point val = Point::Zero();
            double scale = 1.0;
            for (int o = 0; o < order; ++o)
                scale /= T;
            double upow = 1.0;
            for (int j = order; j < 8; ++j)
            {
                double factor = 1.0;
                for (int o = 0; o < order; ++o)
                    factor *= double(j - o);
                val += (factor * upow) * c.row(j).transpose();
                upow *= u;
            }
            return scale * val;
        }

        // Assign heuristic initial durations T_i for each segment before solving the fixed-time QP.
        // stretch scales all segments uniformly when sampleConstrained() retries after limit violations.
        void initDefaultDurations(double stretch = 1.0)
        {
            // Total number of waypoints (knots); n waypoints form n - 1 segments.
            const size_t n = knots_.size();
            // Clear any durations computed in a previous attempt.
            durations_.clear();
            // Need at least 2 waypoints to form 1 segment.
            if (n < 2)
                return;
            // Pre-allocate space for n - 1 segment durations.
            durations_.reserve(n - 1);
            // Optional HOP time-optimal horizon selection (replaces the dist/25|50 heuristic).
            if constexpr (Dim == 3)
            {
                if (use_hop_time_)
                {
                    durations_ = hop_time::allocateDurations(
                        knots_, fix_accel_, fixed_accel_, hop_gamma_, 3, stretch, 0.1);
                    return;
                }
            }
            // Loop over each adjacent waypoint pair (knots_[i] -> knots_[i + 1]).
            for (size_t i = 0; i + 1 < n; ++i)
            {
                // Straight-line Euclidean distance of segment i (meters).
                const double dist = (knots_[i + 1] - knots_[i]).norm();

                // True only if: multi-waypoint mode, interior segment (not first/last),
                // and either endpoint has a fixed nonzero acceleration (e.g., tilted window pass).
                const bool cruise = multi_waypoint_ && i > 0 && i + 2 < n &&
                                    ((fix_accel_[i] && fixed_accel_[i].squaredNorm() > 0.0) ||
                                     (fix_accel_[i + 1] && fixed_accel_[i + 1].squaredNorm() > 0.0));
                // Estimate T_i = dist / v_ref (50 m/s for interior cruise, 25 m/s otherwise),
                // clamp to at least 0.1 s (avoid division by zero / ill-conditioned QP), then apply stretch.
                durations_.push_back(stretch * std::max(0.1, dist / (cruise ? 50.0 : 25.0)));
            }
        }

        // Convert d(scale) into per-segment coefficients & integrals, preserving cruise velocity
        // & C^3 derivatives at attitude-constrained (window) knots while damping free 3D turn knots.
        void buildCoeffs(double scale, std::vector<Coeffs> &out_coeffs,
                         double &out_snap, double &out_jerk,
                         double &out_prefix_snap, double &out_prefix_dur,
                         std::vector<Eigen::Vector3d> &out_knot_vels) const
        {
            const size_t n = knots_.size();
            const size_t m = n - 1;
            Eigen::VectorXd d = d0_;
            for (size_t i = 0; i < n; ++i)
            {
                const double ks = (fix_accel_[i] && fixed_accel_[i].squaredNorm() > 0.0) ? 1.0 : scale;
                d.segment(4 * Dim * i, 4 * Dim) += ks * delta_d_.segment(4 * Dim * i, 4 * Dim);
            }
            const Eigen::Matrix<double, 8, 8> Q_snap = normalizedSnapGram();
            const Eigen::Matrix<double, 8, 8> Q_jerk = normalizedJerkGram();

            out_coeffs.resize(m);
            out_snap = 0.0;
            out_jerk = 0.0;
            out_prefix_snap = 0.0;
            out_prefix_dur = 0.0;
            out_knot_vels.assign(n, Eigen::Vector3d::Zero());

            for (size_t i = 0; i < n; ++i)
            {
                for (int dim = 0; dim < std::min(3, Dim); ++dim)
                    out_knot_vels[i][dim] = d[4 * Dim * i + Dim * 1 + dim];
            }

            for (size_t k = 0; k < m; ++k)
            {
                const double T = durations_[k];
                const Eigen::Matrix<double, 8, 8> A_inv = endpointMap(T).inverse();
                Eigen::Matrix<double, 8, Dim> dk;
                for (int r = 0; r < 4; ++r)
                {
                    for (int dim = 0; dim < Dim; ++dim)
                    {
                        dk(r, dim) = d[4 * Dim * k + Dim * r + dim];
                        dk(4 + r, dim) = d[4 * Dim * (k + 1) + Dim * r + dim];
                    }
                }
                out_coeffs[k] = A_inv * dk;
                const double ws = 1.0 / std::pow(T, 7);
                const double wj = 1.0 / std::pow(T, 5);
                double seg_snap = 0.0;
                double seg_jerk = 0.0;
                for (int dim = 0; dim < Dim; ++dim)
                {
                    const Eigen::Matrix<double, 8, 1> cd = out_coeffs[k].col(dim);
                    seg_snap += ws * (cd.transpose() * Q_snap * cd).value();
                    seg_jerk += wj * (cd.transpose() * Q_jerk * cd).value();
                }
                out_snap += seg_snap;
                out_jerk += seg_jerk;
                if (k < via_)
                {
                    out_prefix_snap += seg_jerk;
                    out_prefix_dur += T;
                }
            }
        }

    public:
        MinSnapPath(const std::vector<Point> &knots,
                    const std::vector<double> &durations = {})
            : knots_(knots),
              fix_accel_(knots.size(), false),
              fixed_accel_(knots.size(), Point::Zero()),
              yaws_(knots.size(), 0.0),
              via_(knots.size() >= 2 ? knots.size() - 1 : 0)
        {
            if (knots_.size() < 2)
                throw std::invalid_argument("MinSnapPath requires at least 2 knots");
            if (!durations.empty())
            {
                if (durations.size() != knots_.size() - 1)
                    throw std::invalid_argument("Duration count must match segment count");
                for (double t : durations)
                    if (!(t > 0.0) || !std::isfinite(t))
                        throw std::invalid_argument("Segment durations must be positive and finite");
                durations_ = durations;
            }
            else
            {
                durations_.reserve(knots_.size() - 1);
                for (size_t k = 0; k + 1 < knots_.size(); ++k)
                    durations_.push_back(std::max(0.2, (knots_[k + 1] - knots_[k]).norm() / 5.0));
            }
        }

        // Constrained multi-waypoint constructor matching QuinticPath.
        MinSnapPath(const std::vector<Point> &knots, const std::vector<Point> &accelerations,
                    size_t via, double spacing, bool constrain_normal_velocity = true,
                    std::vector<double> yaws = {}, bool parallel_cruise = true)
            : knots_(knots),
              fix_accel_(knots.size(), false),
              fixed_accel_(accelerations),
              yaws_(std::move(yaws)),
              via_(via),
              spacing_(spacing),
              multi_waypoint_(parallel_cruise),
              constrain_normal_velocity_(constrain_normal_velocity)
        {
            if (knots.size() < 2 || knots.size() != accelerations.size() ||
                via >= knots.size() || !(spacing > 0.0))
                throw std::invalid_argument("Invalid constrained MinSnap waypoint sequence");
            yaws_.resize(knots_.size(), 0.0);
            for (size_t i = 0; i < knots_.size(); ++i)
            {
                if (i == 0 || i + 1 == knots_.size() || accelerations[i].squaredNorm() > 0.0)
                    fix_accel_[i] = true;
            }
            initDefaultDurations(1.0);
        }

        // Prefix + goal constructor matching QuinticPath (compresses collinear samples).
        MinSnapPath(const MatDf &prefix, const std::vector<double> &goal, double spacing = 0.5)
            : spacing_(spacing)
        {
            if (!(spacing > 0.0) || prefix.rows() != Dim || prefix.cols() < 1 || goal.size() != Dim)
                throw std::invalid_argument("Waypoint dimensions must match the trajectory");
            knots_.push_back(prefix.col(0));
            for (Eigen::Index i = 1; i + 1 < prefix.cols(); ++i)
            {
                const Point a = prefix.col(i) - knots_.back();
                const Point b = prefix.col(i + 1) - prefix.col(i);
                if (a.dot(b) < 0 || (a.norm() > 0 && (b - a * (a.dot(b) / a.squaredNorm())).norm() > 1e-8))
                    knots_.push_back(prefix.col(i));
            }
            if (knots_.back() != prefix.col(prefix.cols() - 1))
                knots_.push_back(prefix.col(prefix.cols() - 1));
            via_ = knots_.size() - 1;
            const Point end = Eigen::Map<const Point>(goal.data());
            if (end != knots_.back())
                knots_.push_back(end);
            fix_accel_.assign(knots_.size(), false);
            fixed_accel_.assign(knots_.size(), Point::Zero());
            yaws_.assign(knots_.size(), 0.0);
            if (knots_.size() > 1)
            {
                initDefaultDurations(1.0);
                solve();
            }
        }

        void setEndpointVelocities(const Point &start_velocity, const Point &goal_velocity)
        {
            start_velocity_ = start_velocity;
            goal_velocity_ = goal_velocity;
            solved_ = false;
        }

        void setWaypointAcceleration(size_t knot_index, const Point &accel, double yaw = 0.0)
        {
            if (knot_index >= knots_.size())
                throw std::out_of_range("Waypoint index out of range");
            fix_accel_[knot_index] = true;
            fixed_accel_[knot_index] = accel;
            if (knot_index < yaws_.size())
                yaws_[knot_index] = yaw;
            solved_ = false;
        }

        void setDurations(const std::vector<double> &durations)
        {
            if (durations.size() != knots_.size() - 1)
                throw std::invalid_argument("Duration count mismatch");
            durations_ = durations;
            solved_ = false;
        }

        bool solve()
        {
            const size_t n = knots_.size();
            if (n < 2)
                return false;
            const size_t m = n - 1;
            const size_t total_dofs = 4 * Dim * n; // Layout per knot i: [p(Dim), v(Dim), a(Dim), j(Dim)]

            struct BasisEntry
            {
                int row;
                int col;
                double value;
            };
            d0_ = Eigen::VectorXd::Zero(total_dofs);
            std::vector<BasisEntry> basis; // Sparse columns of M

            size_t col = 0;
            auto addUnitCol = [&](size_t row)
            {
                basis.push_back({static_cast<int>(row), static_cast<int>(col++), 1.0});
            };

            for (size_t i = 0; i < n; ++i)
            {
                const size_t base = 4 * Dim * i;
                // Position p_i is always fixed.
                for (int dim = 0; dim < Dim; ++dim)
                    d0_[base + dim] = knots_[i][dim];

                if (i == 0 || i == n - 1)
                {
                    const Point &v_end = (i == 0) ? start_velocity_ : goal_velocity_;
                    for (int dim = 0; dim < Dim; ++dim)
                    {
                        d0_[base + Dim * 1 + dim] = v_end[dim];
                        if (fix_accel_[i])
                            d0_[base + Dim * 2 + dim] = fixed_accel_[i][dim];
                    }
                    continue;
                }

                // Interior velocity v_i:
                const bool lock_normal = (Dim == 3) && constrain_normal_velocity_ &&
                                         fix_accel_[i] && fixed_accel_[i].squaredNorm() > 0.0;
                if (lock_normal)
                {
                    const double yaw = i < yaws_.size() ? yaws_[i] : 0.0;
                    basis.push_back({static_cast<int>(base + Dim * 1 + 0), static_cast<int>(col), std::cos(yaw)});
                    basis.push_back({static_cast<int>(base + Dim * 1 + 1), static_cast<int>(col), std::sin(yaw)});
                    ++col;
                }
                else
                {
                    for (int dim = 0; dim < Dim; ++dim)
                        addUnitCol(base + Dim * 1 + dim);
                }

                // Interior acceleration a_i:
                if (fix_accel_[i])
                {
                    for (int dim = 0; dim < Dim; ++dim)
                        d0_[base + Dim * 2 + dim] = fixed_accel_[i][dim];
                }
                else
                {
                    for (int dim = 0; dim < Dim; ++dim)
                        addUnitCol(base + Dim * 2 + dim);
                }

                // Interior jerk j_i is always free and shared -> C^3 continuous!
                for (int dim = 0; dim < Dim; ++dim)
                    addUnitCol(base + Dim * 3 + dim);
            }

            // Assemble 1D Minimum-Jerk Hessian (INSAT 2021 Eq. 3/7), then lift to 3D block Hessian H_full.
            const Eigen::Matrix<double, 8, 8> Q_jerk = normalizedJerkGram();
            Eigen::MatrixXd H_full = Eigen::MatrixXd::Zero(total_dofs, total_dofs);
            for (size_t k = 0; k < m; ++k)
            {
                const double T = durations_[k];
                const Eigen::Matrix<double, 8, 8> A_inv = endpointMap(T).inverse();
                const double weight = 1.0 / std::pow(T, 5);
                const Eigen::Matrix<double, 8, 8> Hk = weight * (A_inv.transpose() * Q_jerk * A_inv);
                for (int r1 = 0; r1 < 8; ++r1)
                {
                    const size_t knot1 = k + (r1 >= 4 ? 1 : 0);
                    const int ord1 = r1 % 4;
                    for (int r2 = 0; r2 < 8; ++r2)
                    {
                        const size_t knot2 = k + (r2 >= 4 ? 1 : 0);
                        const int ord2 = r2 % 4;
                        const double val = Hk(r1, r2);
                        for (int dim = 0; dim < Dim; ++dim)
                        {
                            H_full(4 * Dim * knot1 + Dim * ord1 + dim,
                                   4 * Dim * knot2 + Dim * ord2 + dim) += val;
                        }
                    }
                }
            }
            H_full = 0.5 * (H_full + H_full.transpose());

            delta_d_ = Eigen::VectorXd::Zero(total_dofs);
            last_M_.resize(total_dofs, col);
            last_M_.setZero();
            last_zp_.resize(col);
            last_zp_.setZero();
            if (col > 0)
            {
                for (const auto &t : basis)
                    last_M_(t.row, t.col) += t.value;

                Eigen::MatrixXd R_pp = last_M_.transpose() * H_full * last_M_;
                R_pp = 0.5 * (R_pp + R_pp.transpose());
                const Eigen::VectorXd rhs = -last_M_.transpose() * (H_full * d0_);
                Eigen::LDLT<Eigen::MatrixXd> ldlt(R_pp);
                if (ldlt.info() != Eigen::Success)
                    return false;
                const Eigen::VectorXd z_p = ldlt.solve(rhs);
                if (!z_p.allFinite())
                    return false;
                last_zp_ = z_p;
                delta_d_ = last_M_ * z_p;
            }

            std::vector<Eigen::Vector3d> dummy_vels;
            buildCoeffs(1.0, coeffs_, snap_integral_, jerk_integral_,
                        prefix_snap_, prefix_duration_, dummy_vels);
            solved_ = true;
            return true;
        }

        double snapIntegral() const { return snap_integral_; }
        double jerkIntegral() const { return jerk_integral_; }
        const std::vector<double> &durations() const { return durations_; }
        const std::vector<Coeffs> &coeffs() const { return coeffs_; }

        Point evaluate(size_t seg, double u, int order = 0) const
        {
            return evalDeriv(coeffs_.at(seg), u, durations_.at(seg), order);
        }

        double maxC3Gap() const
        {
            double gap = 0.0;
            for (size_t k = 0; k + 1 < coeffs_.size(); ++k)
            {
                for (int order = 0; order <= 3; ++order)
                {
                    const Point left = evalDeriv(coeffs_[k], 1.0, durations_[k], order);
                    const Point right = evalDeriv(coeffs_[k + 1], 0.0, durations_[k + 1], order);
                    gap = std::max(gap, (left - right).norm());
                }
            }
            return gap;
        }

        // Sample with obstacle backoff (preserving exact C^3 continuity & fixed accelerations)
        // and optional continuous-time Bezier derivative scaling.
        template <typename Feasible>
        bool sample(Feasible feasible, MatDf &full, Eigen::Index &via,
                    const MotionLimits *limits = nullptr, FlightTiming *timing = nullptr,
                    bool preserve_velocity = false)
        {
            // 1. Ensure segment durations exist and solve the fixed-time Minimum-Snap QP if needed.
            if (durations_.empty())
                return false;
            if (!solved_ && !solve())
                return false;

            // 2. Obstacle-backoff loop: if the full QP curve hits an obstacle, progressively damp
            //    free-knot derivatives toward 0 so the trajectory pulls closer to the straight polyline.
            for (double scale : {1.0, 0.5, 0.25, 0.125, 0.0})
            {
                // When preserving knot velocities (e.g., during time refinement), only allow scale == 1.0.
                if (preserve_velocity && scale != 1.0)
                    break;

                // Convert the scaled QP solution into per-segment degree-7 polynomial coefficients
                // and compute snap/jerk integrals (total and prefix up to via_).
                std::vector<Coeffs> trial_coeffs;
                double snap_int = 0.0, jerk_int = 0.0, pre_snap = 0.0, pre_dur = 0.0;
                std::vector<Eigen::Vector3d> knot_vels;
                buildCoeffs(scale, trial_coeffs, snap_int, jerk_int, pre_snap, pre_dur, knot_vels);

                // Choose sampling count per segment from max(estimated arc length, chord) / spacing_,
                // with a minimum of 32 steps per segment for accurate collision & derivative checks.
                std::vector<int> step_counts(durations_.size());
                Eigen::Index total_cols = 1;
                for (size_t k = 0; k < durations_.size(); ++k)
                {
                    const double vmax = segmentSpeedBound(trial_coeffs[k], durations_[k]);
                    const double chord = (knots_[k + 1] - knots_[k]).norm();
                    step_counts[k] = std::max(32, static_cast<int>(
                                                      std::ceil(std::max(durations_[k] * vmax, chord) / spacing_)));
                    total_cols += step_counts[k];
                }

                // Evaluate positions (0th derivative) along every segment into matrix `full`,
                // and record the column index of the intermediate waypoint `via_`.
                full.resize(Dim, total_cols);
                via = 0;
                Eigen::Index col_idx = 0;
                full.col(col_idx++) = knots_.front();
                for (size_t k = 0; k < durations_.size(); ++k)
                {
                    const int steps = step_counts[k];
                    for (int j = 1; j < steps; ++j)
                    {
                        const double u = static_cast<double>(j) / steps;
                        full.col(col_idx++) = evalDeriv(trial_coeffs[k], u, durations_[k], 0);
                    }
                    full.col(col_idx++) = knots_[k + 1];
                    if (k + 1 == via_)
                        via = col_idx - 1;
                }

                // Reject colliding curves and retry with a smaller `scale`.
                if (!feasible(full))
                    continue;

                // Commit the first collision-free polynomial coefficients and integrals.
                coeffs_ = std::move(trial_coeffs);
                snap_integral_ = snap_int;
                jerk_integral_ = jerk_int;
                prefix_snap_ = pre_snap;
                prefix_duration_ = pre_dur;

                // 3. For 3D flight with limits/timing requested: evaluate derivatives, compute
                //    continuous-time upper bounds, and apply uniform time stretching if over limits.
                if constexpr (Dim == 3)
                {
                    if (limits && timing)
                    {
                        if (!(limits->speed > 0 && limits->acceleration > 0 && limits->jerk > 0))
                            throw std::invalid_argument("Motion limits must be positive");
                        MotionLimits bounds{};
                        last_segment_stretch_.assign(durations_.size(), 1.0);
                        // Layout of timing->samples (10 x total_cols): [t, vx, vy, vz, ax, ay, az, jx, jy, jz].
                        timing->samples.resize(10, total_cols);
                        Eigen::Index s_col = 0;
                        double elapsed = 0.0;
                        for (size_t k = 0; k < durations_.size(); ++k)
                        {
                            const double T = durations_[k];
                            const int steps = step_counts[k];
                            const double dt = T / steps;
                            // Analytic upper bound on snap norm in segment k, used to bound inter-sample peaks.
                            const double smax = segmentSnapBound(coeffs_[k], T);
                            double seg_v = 0.0, seg_a = 0.0, seg_j = 0.0;
                            for (int j = (k == 0 ? 0 : 1); j <= steps; ++j)
                            {
                                const double u = static_cast<double>(j) / steps;
                                const Point v = evalDeriv(coeffs_[k], u, T, 1);
                                const Point a = evalDeriv(coeffs_[k], u, T, 2);
                                const Point jk = evalDeriv(coeffs_[k], u, T, 3);
                                // For segments after the first, also include the left endpoint (u = 0) in peak tracking.
                                if (j == 1 && k > 0)
                                {
                                    seg_v = std::max(seg_v, evalDeriv(coeffs_[k], 0.0, T, 1).norm());
                                    seg_a = std::max(seg_a, evalDeriv(coeffs_[k], 0.0, T, 2).norm());
                                    seg_j = std::max(seg_j, evalDeriv(coeffs_[k], 0.0, T, 3).norm());
                                }
                                seg_v = std::max(seg_v, v.norm());
                                seg_a = std::max(seg_a, a.norm());
                                seg_j = std::max(seg_j, jk.norm());
                                timing->samples.col(s_col++) << elapsed + u * T, v, a, jk;
                            }
                            // Conservative inter-sample bounds: peak <= max_sampled + 0.5 * max_next_deriv * dt.
                            const double j_bound = seg_j + 0.5 * smax * dt;
                            const double a_bound = seg_a + 0.5 * j_bound * dt;
                            const double v_bound = seg_v + 0.5 * a_bound * dt;
                            last_segment_stretch_[k] = std::max({1.0,
                                                                 v_bound / limits->speed,
                                                                 std::sqrt(a_bound / limits->acceleration),
                                                                 std::cbrt(j_bound / limits->jerk)});
                            bounds.jerk = std::max(bounds.jerk, j_bound);
                            bounds.acceleration = std::max(bounds.acceleration, a_bound);
                            bounds.speed = std::max(bounds.speed, v_bound);
                            elapsed += T;
                        }

                        // 4. Minimum uniform time stretch factor >= 1.0 so v, a, j all satisfy limits:
                        //    stretching time by f scales v by 1/f, a by 1/f^2, j by 1/f^3.
                        const double factor = std::max({1.0,
                                                        bounds.speed / limits->speed,
                                                        std::sqrt(bounds.acceleration / limits->acceleration),
                                                        std::cbrt(bounds.jerk / limits->jerk)});
                        const double f2 = factor * factor;
                        const double f3 = f2 * factor;
                        const double f5 = f3 * f2;
                        const double f7 = f5 * f2;

                        // Scale timestamps, derivatives, bounds, integrals, and segment durations consistently.
                        // Integral of ||jerk||^2 dt scales by 1/f^5; integral of ||snap||^2 dt scales by 1/f^7.
                        timing->is_min_snap = true;
                        timing->stretch = factor;
                        timing->samples.row(0) *= factor;
                        timing->samples.middleRows<3>(1) /= factor;
                        timing->samples.middleRows<3>(4) /= f2;
                        timing->samples.bottomRows<3>() /= f3;
                        timing->bounds = {bounds.speed / factor, bounds.acceleration / f2, bounds.jerk / f3};
                        timing->snap_integral = snap_integral_ / f7;
                        timing->jerk_integral = jerk_integral_ / f5;
                        timing->prefix_integral = prefix_snap_ / f5;
                        timing->prefix_duration = prefix_duration_ * factor;
                        timing->max_c3_gap = maxC3Gap();
                        timing->segment_times.resize(durations_.size());
                        for (size_t k = 0; k < durations_.size(); ++k)
                            timing->segment_times[k] = factor * durations_[k];
                        timing->knot_velocities = std::move(knot_vels);
                        for (auto &v : timing->knot_velocities)
                            v /= factor;
                    }
                }
                return true;
            }
            // All backoff scales collided with obstacles.
            return false;
        }

        // Enable or disable pure-Eigen HOP time-optimal initial duration allocation.
        void setHopTimeAllocation(bool enable, double gamma = 0.0)
        {
            use_hop_time_ = enable;
            hop_gamma_ = gamma;
            solved_ = false;
        }

        // Select optional NLP backend:
        //   0 = pure-Eigen closed-form MinSnap QP (default)
        //   1 = IPOPT joint NLP optimizing both z_p and segment durations T_k
        //   2 = IPOPT fixed-T NLP optimizing z_p with HOP-allocated durations T_k
        //   3 = NLopt LD_SLSQP joint NLP (lock-free, thread-safe)
        //   4 = NLopt LD_SLSQP fixed-T NLP (HOP + SLSQP, lock-free)
        void setIpoptMode(int mode)
        {
            ipopt_mode_ = mode;
            solved_ = false;
        }

        // Try refining the current warm-started MinSnap solution with IPOPT or NLopt SLSQP.
        // Returns true if the NLP solver produced a valid solution and updated coeffs_/durations_.
        bool refineWithIpopt(const MotionLimits &limits)
        {
            if constexpr (Dim == 3)
            {
                if (ipopt_mode_ == 3 || ipopt_mode_ == 4)
                {
#ifdef HAVE_NLOPT
                    if (!solved_ || durations_.empty())
                        return false;
                    nlopt_opt::NloptSolveConfig cfg;
                    cfg.optimize_time = (ipopt_mode_ == 3);
                    cfg.gamma = hop_gamma_;
                    cfg.v_max = limits.speed;
                    cfg.a_max = limits.acceleration;
                    cfg.j_max = limits.jerk;
                    const auto res = nlopt_opt::solveMinSnap(
                        d0_, last_M_, last_zp_, durations_, normalizedSnapGram(), cfg);
                    if (!res.success || res.durations.size() != durations_.size())
                        return false;
                    durations_ = res.durations;
                    last_zp_ = res.z_p;
                    if (last_M_.cols() > 0)
                        delta_d_ = last_M_ * last_zp_;
                    else
                        delta_d_ = Eigen::VectorXd::Zero(d0_.size());
                    std::vector<Eigen::Vector3d> dummy_vels;
                    buildCoeffs(1.0, coeffs_, snap_integral_, jerk_integral_,
                                prefix_snap_, prefix_duration_, dummy_vels);
                    solved_ = true;
                    return true;
#else
                    (void)limits;
                    return false;
#endif
                }
#ifdef HAVE_IPOPT
                if (ipopt_mode_ <= 0 || !solved_ || durations_.empty())
                    return false;
                ipopt_opt::IpoptSolveConfig cfg;
                cfg.optimize_time = (ipopt_mode_ == 1);
                cfg.gamma = hop_gamma_;
                cfg.v_max = limits.speed;
                cfg.a_max = limits.acceleration;
                cfg.j_max = limits.jerk;
                const auto res = ipopt_opt::solveMinSnap(
                    d0_, last_M_, last_zp_, durations_, normalizedSnapGram(), cfg);
                if (!res.success || res.durations.size() != durations_.size())
                    return false;
                durations_ = res.durations;
                last_zp_ = res.z_p;
                if (last_M_.cols() > 0)
                    delta_d_ = last_M_ * last_zp_;
                else
                    delta_d_ = Eigen::VectorXd::Zero(d0_.size());
                std::vector<Eigen::Vector3d> dummy_vels;
                buildCoeffs(1.0, coeffs_, snap_integral_, jerk_integral_,
                            prefix_snap_, prefix_duration_, dummy_vels);
                solved_ = true;
                return true;
#else
                (void)limits;
                return false;
#endif
            }
            (void)limits;
            return false;
        }

        // Evaluate closed-form Minimum-Jerk QP cost J(T) = J_control(T) + gamma * sum(T_k)
        // for INSAT 2021 Eq. (10) outer gradient descent on segment durations T_k.
        bool evalJerkObjectiveAtDurations(const std::vector<double> &trial_T, double gamma, double &out_obj)
        {
            const auto saved_d = durations_;
            const auto saved_c = coeffs_;
            const auto saved_zp = last_zp_;
            const auto saved_dd = delta_d_;
            const double saved_s = snap_integral_;
            const double saved_j = jerk_integral_;
            const double saved_ps = prefix_snap_;
            const double saved_pd = prefix_duration_;
            const bool saved_solved = solved_;

            durations_ = trial_T;
            solved_ = false;
            const bool ok = solve();
            double sum_t = 0.0;
            for (double t : trial_T)
                sum_t += t;
            out_obj = ok ? (jerk_integral_ + gamma * sum_t) : 1e30;

            durations_ = saved_d;
            coeffs_ = saved_c;
            last_zp_ = saved_zp;
            delta_d_ = saved_dd;
            snap_integral_ = saved_s;
            jerk_integral_ = saved_j;
            prefix_snap_ = saved_ps;
            prefix_duration_ = saved_pd;
            solved_ = saved_solved;
            return ok;
        }

        // INSAT 2021 Eq. (10) baseline: gradient descent on segment durations T_k
        // with closed-form inner Minimum-Jerk QP evaluation J_control(T) = c^T A^{-T} H A^{-1} c.
        template <typename Feasible>
        void optimizeDurationsGradientDescent(double gamma, const MotionLimits &limits,
                                              Feasible feasible, MatDf &full,
                                              Eigen::Index &via, FlightTiming &best,
                                              int max_iters = 8)
        {
            if (gamma <= 0.0 || durations_.empty())
                return;
            std::vector<double> times = best.segment_times;
            if (times.size() != durations_.size())
                times = durations_;
            double best_obj = best.objective(gamma);
            const double saved_stretch = best.stretch;
            const bool saved_repaired = best.repaired;
            const size_t m = times.size();
            std::vector<double> grad(m, 0.0);
            std::vector<double> trial(m, 0.0);

            for (int iter = 0; iter < max_iters; ++iter)
            {
                double base_qp_obj = 0.0;
                if (!evalJerkObjectiveAtDurations(times, gamma, base_qp_obj))
                    break;

                double g_norm2 = 0.0;
                for (size_t k = 0; k < m; ++k)
                {
                    const double h = std::max(1e-3, 1e-3 * times[k]);
                    trial = times;
                    trial[k] += h;
                    double fp = 0.0;
                    if (!evalJerkObjectiveAtDurations(trial, gamma, fp))
                    {
                        grad[k] = 0.0;
                        continue;
                    }
                    grad[k] = (fp - base_qp_obj) / h;
                    g_norm2 += grad[k] * grad[k];
                }
                const double g_norm = std::sqrt(g_norm2);
                if (g_norm < 1e-2 || !std::isfinite(g_norm))
                    break;

                bool accepted = false;
                for (double step : {0.35, 0.175, 0.0875, 0.04375})
                {
                    // Normalized step in time proportional to current segment duration.
                    for (size_t k = 0; k < m; ++k)
                    {
                        const double dir = -grad[k] / g_norm;
                        trial[k] = std::max(0.1, times[k] + step * times[k] * dir);
                    }
                    durations_ = trial;
                    solved_ = false;
                    MatDf cand;
                    Eigen::Index cand_via = 0;
                    FlightTiming cand_timing;
                    if (!sample(feasible, cand, cand_via, &limits, &cand_timing) ||
                        cand_timing.stretch != 1.0)
                        continue;
                    const double cand_obj = cand_timing.objective(gamma);
                    if (cand_obj + 1e-3 < best_obj)
                    {
                        best_obj = cand_obj;
                        times = trial;
                        full = std::move(cand);
                        via = cand_via;
                        best = std::move(cand_timing);
                        accepted = true;
                        break;
                    }
                }
                if (!accepted)
                    break;
            }
            durations_ = times;
            solved_ = false;
            solve();
            best.stretch = saved_stretch;
            best.repaired = saved_repaired;
        }

        // Closed-form global horizon refinement for J(alpha) = jerk / alpha^5 + gamma * alpha * T.
        // Setting dJ/dalpha = 0 gives alpha* = (5 * jerk / (gamma * T))^(1/6).
        // Accepts the refined trajectory only if collision-free, dynamically feasible, and strictly lower J.
        template <typename Feasible>
        void applyClosedFormHorizonScale(Feasible feasible, MatDf &full, Eigen::Index &via,
                                         const MotionLimits &limits, FlightTiming &timing)
        {
            if (!use_hop_time_ || hop_gamma_ <= 0.0 || timing.jerk_integral <= 0.0 || timing.samples.cols() == 0)
                return;
            const double T = timing.samples(0, timing.samples.cols() - 1);
            if (T <= 1e-6)
                return;
            const double alpha = std::clamp(
                std::pow((5.0 * timing.jerk_integral) / (hop_gamma_ * T), 1.0 / 6.0), 0.25, 4.0);
            if (std::abs(alpha - 1.0) < 0.03)
                return;

            const auto saved_durations = durations_;
            const double saved_obj = timing.objective(hop_gamma_);
            for (double &d : durations_)
                d = std::max(0.1, d * alpha);
            solved_ = false;

            MatDf trial_full;
            Eigen::Index trial_via = 0;
            FlightTiming trial_timing;
            if (sample(feasible, trial_full, trial_via, &limits, &trial_timing) &&
                trial_timing.stretch == 1.0 &&
                trial_timing.objective(hop_gamma_) < saved_obj)
            {
                trial_timing.stretch = timing.stretch;
                trial_timing.repaired = timing.repaired;
                full = std::move(trial_full);
                via = trial_via;
                timing = std::move(trial_timing);
            }
            else
            {
                durations_ = saved_durations;
                solved_ = false;
                solve();
            }
        }

        // Constrained solver that iterates durations until timing.stretch == 1 so prescribed
        // physical accelerations (roll/pitch/yaw attitudes) are never rotated by time scaling.
        template <typename Feasible>
        bool sampleConstrained(const Point &acceleration, Feasible feasible, MatDf &full,
                               Eigen::Index &via, const MotionLimits &limits, FlightTiming &timing,
                               double yaw = 0.0)
        {
            // 1. Reject immediately if candidate C's required acceleration already exceeds limits.
            if (acceleration.norm() > limits.acceleration)
                return false;

            // 2. Lock C's physical acceleration (and yaw) into the QP equality constraints,
            //    and verify every previously fixed window waypoint is also within limits.
            setWaypointAcceleration(via_, acceleration, yaw);
            bool any_accel = false;
            for (size_t i = 0; i < knots_.size(); ++i)
            {
                // Early reject: if any fixed waypoint acceleration exceeds limits, no duration scaling can fix it.
                if (fix_accel_[i] && fixed_accel_[i].norm() > limits.acceleration)
                    return false;
                // Track whether any waypoint requests a nonzero tilt (cannot use post-hoc uniform time scaling).
                if (fix_accel_[i] && fixed_accel_[i].squaredNorm() > 0.0)
                    any_accel = true;
            }

            // 3. Fast path: if all waypoints are level (all target accelerations are zero),
            //    one solve + uniform time scaling inside sample() will keep all thrust directions vertical.
            if (!any_accel && ipopt_mode_ == 0)
            {
                initDefaultDurations(1.0);
                solved_ = false;
                return sample(feasible, full, via, &limits, &timing);
            }

            // Optional NLP mode (1/3: joint z_p + T, 2/4: fixed-T HOP + NLP).
            if constexpr (Dim == 3)
            {
                if (ipopt_mode_ == 1 || ipopt_mode_ == 3)
                {
                    // Start joint NLP from a physically sensible duration guess (v_avg ~ 5 m/s)
                    // instead of dist/25 (which has huge snap ~ 1/T^7).
                    durations_.clear();
                    durations_.reserve(knots_.size() - 1);
                    for (size_t k = 0; k + 1 < knots_.size(); ++k)
                        durations_.push_back(std::max(0.2, (knots_[k + 1] - knots_[k]).norm() / 5.0));
                    solved_ = false;
                    if (!solve())
                        return false;
                    if (!refineWithIpopt(limits))
                        return false;
                    return sample(feasible, full, via, &limits, &timing, true);
                }
                if (ipopt_mode_ == 2 || ipopt_mode_ == 4)
                {
                    // Fixed-T mode: allocate durations with HOP, raise min_h if needed, then solve z_p with IPOPT.
                    const auto curves = hop_time::buildAllCurves(
                        knots_, fix_accel_, fixed_accel_, hop_gamma_, 4, 0.1);
                    durations_.resize(curves.size());
                    for (size_t k = 0; k < curves.size(); ++k)
                        durations_[k] = curves[k].pickBest(1, 0.1);
                    double stretch = 1.0;
                    for (int attempt = 0; attempt < 6; ++attempt)
                    {
                        solved_ = false;
                        if (!solve())
                            return false;
                        if (refineWithIpopt(limits) && sample(feasible, full, via, &limits, &timing, true))
                        {
                            timing.stretch = stretch;
                            return true;
                        }
                        if (!sample(feasible, full, via, &limits, &timing))
                            return false;
                        if (timing.stretch == 1.0)
                        {
                            timing.stretch = stretch;
                            return true;
                        }
                        double max_seg = 1.0;
                        bool raised = false;
                        for (size_t k = 0; k < durations_.size(); ++k)
                        {
                            const double sf = (k < last_segment_stretch_.size()) ? last_segment_stretch_[k] : timing.stretch;
                            if (sf > 1.0)
                            {
                                const double target_T = durations_[k] * sf * 1.02;
                                const int next_min_h = static_cast<int>(std::ceil(target_T / curves[k].dt));
                                durations_[k] = (next_min_h <= curves[k].max_h) ? curves[k].pickBest(next_min_h, 0.1) : target_T;
                                max_seg = std::max(max_seg, sf * 1.02);
                                raised = true;
                            }
                        }
                        if (!raised)
                            break;
                        stretch *= max_seg;
                    }
                    return false;
                }
            }

            // 4. Iterative re-solve loop:
            //    - HOP mode: adapt only the offending segment durations via per-segment feasibility factors
            //      (keeps already-feasible cruise segments crisp instead of globally stretching all segments).
            //    - BASE mode: uniformly scale nominal segment durations by `stretch`.
            double stretch = 1.0;
            if constexpr (Dim == 3)
            {
                if (use_hop_time_)
                {
                    // Build each segment's HOP cost curve ONCE (order 3: minimum-jerk) and reuse when raising min_h.
                    const auto curves = hop_time::buildAllCurves(
                        knots_, fix_accel_, fixed_accel_, hop_gamma_, 3, 0.1);
                    durations_.resize(curves.size());
                    for (size_t k = 0; k < curves.size(); ++k)
                        durations_[k] = curves[k].pickBest(1, 0.1);
                    for (int attempt = 0; attempt < 14; ++attempt)
                    {
                        solved_ = false;
                        if (!sample(feasible, full, via, &limits, &timing))
                            return false;
                        if (timing.stretch == 1.0)
                        {
                            timing.stretch = stretch;
                            applyClosedFormHorizonScale(feasible, full, via, limits, timing);
                            return true;
                        }
                        double max_seg = 1.0;
                        bool raised = false;
                        for (size_t k = 0; k < durations_.size(); ++k)
                        {
                            const double sf = (k < last_segment_stretch_.size()) ? last_segment_stretch_[k] : timing.stretch;
                            if (sf > 1.0)
                            {
                                const double target_T = durations_[k] * sf * 1.02;
                                const int next_min_h = static_cast<int>(std::ceil(target_T / curves[k].dt));
                                if (next_min_h <= curves[k].max_h)
                                    durations_[k] = curves[k].pickBest(next_min_h, 0.1);
                                else
                                    durations_[k] = target_T;
                                max_seg = std::max(max_seg, sf * 1.02);
                                raised = true;
                            }
                        }
                        if (!raised)
                            break;
                        stretch *= max_seg;
                        if (stretch > 30.0)
                            return false;
                    }
                    return false;
                }
            }
            for (int attempt = 0; attempt < 14 && stretch <= 30.0; ++attempt)
            {
                initDefaultDurations(stretch);
                solved_ = false;
                if (!sample(feasible, full, via, &limits, &timing))
                    return false;
                if (timing.stretch == 1.0)
                {
                    // Record the total stretch factor used to reach a dynamically feasible QP solution.
                    timing.stretch = stretch;
                    if (!use_hop_time_ && ipopt_mode_ == 0 && hop_gamma_ > 0.0)
                        optimizeDurationsGradientDescent(hop_gamma_, limits, feasible, full, via, timing);
                    return true;
                }
                stretch *= timing.stretch * 1.02;
            }
            return false;
        }

        // Standalone convenience overload preserving backward compatibility.
        bool sample(double spacing, const MotionLimits &limits, MatDf &positions, FlightTiming &timing)
        {
            spacing_ = spacing;
            Eigen::Index via = static_cast<Eigen::Index>(via_);
            double stretch = 1.0;
            const std::vector<double> base_durations = durations_;
            for (int attempt = 0; attempt < 14; ++attempt)
            {
                for (size_t k = 0; k < durations_.size(); ++k)
                    durations_[k] = base_durations[k] * stretch;
                solved_ = false;
                if (!sample([](MatDf &)
                            { return true; }, positions, via, &limits, &timing))
                    return false;
                if (timing.stretch == 1.0)
                {
                    timing.stretch = stretch;
                    return true;
                }
                stretch *= timing.stretch * 1.02;
            }
            return false;
        }

        // Paper-style prefix warm-start: reuse cached durations for the ancestor prefix
        // (segments 0..prefix_times.size()-1), and allocate only the new tail segments
        // (anc -> C -> G) using HOP (seeded with the ancestor's exit velocity) or heuristic.
        // Solves the full C^3-continuous Minimum-Snap QP with exact attitude constraints.
        template <typename Feasible>
        bool sampleWithPrefixWarmStart(const std::vector<double> &prefix_times,
                                       const std::vector<Eigen::Vector3d> &prefix_velocities,
                                       const Point &acceleration, Feasible feasible, MatDf &full,
                                       Eigen::Index &via, const MotionLimits &limits,
                                       FlightTiming &timing, double yaw = 0.0)
        {
            if (ipopt_mode_ > 0 || prefix_times.empty() || prefix_times.size() >= knots_.size())
                return sampleConstrained(acceleration, feasible, full, via, limits, timing, yaw);
            if (acceleration.norm() > limits.acceleration)
                return false;

            setWaypointAcceleration(via_, acceleration, yaw);
            for (size_t i = 0; i < knots_.size(); ++i)
            {
                if (fix_accel_[i] && fixed_accel_[i].norm() > limits.acceleration)
                    return false;
            }

            const size_t n = knots_.size();
            const size_t p_segs = prefix_times.size();
            // Build base tail durations once (caching HOP cost curves when enabled).
            std::vector<double> base_tail;
            std::vector<hop_time::SegmentCurve> tail_curves;
            base_tail.reserve(n - 1 - p_segs);
            const Eigen::Vector3d anc_vel = (prefix_velocities.size() > p_segs)
                                                ? prefix_velocities[p_segs]
                                                : Eigen::Vector3d::Zero();
            for (size_t i = p_segs; i + 1 < n; ++i)
            {
                if constexpr (Dim == 3)
                {
                    if (use_hop_time_)
                    {
                        const Eigen::Vector3d v0 = (i == p_segs) ? anc_vel : Eigen::Vector3d::Zero();
                        const Eigen::Vector3d a0 = fix_accel_[i] ? fixed_accel_[i] : Eigen::Vector3d::Zero();
                        const Eigen::Vector3d a1 = fix_accel_[i + 1] ? fixed_accel_[i + 1] : Eigen::Vector3d::Zero();
                        tail_curves.push_back(hop_time::buildSegmentCurve(
                            knots_[i], knots_[i + 1], v0, Eigen::Vector3d::Zero(), a0, a1,
                            hop_gamma_, 3, 0.1));
                        base_tail.push_back(tail_curves.back().pickBest(1, 0.1));
                        continue;
                    }
                }
                const double dist = (knots_[i + 1] - knots_[i]).norm();
                base_tail.push_back(std::max(0.1, dist / 25.0));
            }

            if constexpr (Dim == 3)
            {
                if (use_hop_time_)
                {
                    durations_.resize(n - 1);
                    for (size_t i = 0; i < p_segs; ++i)
                        durations_[i] = prefix_times[i];
                    for (size_t i = p_segs; i + 1 < n; ++i)
                        durations_[i] = base_tail[i - p_segs];
                    double max_scale = 1.0;
                    for (int attempt = 0; attempt < 8 && max_scale <= 30.0; ++attempt)
                    {
                        solved_ = false;
                        if (!sample(feasible, full, via, &limits, &timing))
                            return false;
                        if (timing.stretch == 1.0)
                        {
                            timing.stretch = max_scale;
                            timing.repaired = true;
                            applyClosedFormHorizonScale(feasible, full, via, limits, timing);
                            return true;
                        }
                        double step_max = 1.0;
                        for (size_t k = 0; k < durations_.size(); ++k)
                        {
                            const double sf = (k < last_segment_stretch_.size()) ? last_segment_stretch_[k] : timing.stretch;
                            if (sf > 1.0)
                            {
                                const double target_T = durations_[k] * sf * 1.02;
                                if (k >= p_segs)
                                {
                                    const auto &curve = tail_curves[k - p_segs];
                                    const int next_min_h = static_cast<int>(std::ceil(target_T / curve.dt));
                                    durations_[k] = (next_min_h <= curve.max_h) ? curve.pickBest(next_min_h, 0.1) : target_T;
                                }
                                else
                                {
                                    durations_[k] = target_T;
                                }
                                step_max = std::max(step_max, sf * 1.02);
                            }
                        }
                        max_scale *= step_max;
                    }
                    return false;
                }
            }

            double tail_stretch = 1.0;
            for (int attempt = 0; attempt < 8 && tail_stretch <= 30.0; ++attempt)
            {
                durations_.resize(n - 1);
                for (size_t i = 0; i < p_segs; ++i)
                    durations_[i] = prefix_times[i];
                for (size_t i = p_segs; i + 1 < n; ++i)
                    durations_[i] = tail_stretch * base_tail[i - p_segs];
                solved_ = false;
                if (!sample(feasible, full, via, &limits, &timing))
                    return false;
                if (timing.stretch == 1.0)
                {
                    timing.stretch = tail_stretch;
                    timing.repaired = true;
                    if (!use_hop_time_ && ipopt_mode_ == 0 && hop_gamma_ > 0.0)
                        optimizeDurationsGradientDescent(hop_gamma_, limits, feasible, full, via, timing);
                    return true;
                }
                tail_stretch *= timing.stretch * 1.02;
            }
            return false;
        }

    };
}
