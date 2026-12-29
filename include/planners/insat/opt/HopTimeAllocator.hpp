#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace ps
{
    // Standalone pure-Eigen time-optimal horizon selector extracted from HOP's
    // propagator_cost_curve() + select_horizon() (no AL, no DDP dependencies).
    //
    // Uses fixed-size stack matrices (no heap allocation) and caches the LTI
    // (P_0(t), A^{-t}) propagator table once per integrator order, so evaluating
    // the exact 3-axis LQR cost curve takes only lightweight matrix-vector multiplies.
    namespace hop_time
    {
        template <int Order>
        using MatN = Eigen::Matrix<double, Order, Order>;

        template <int Order>
        using VecN = Eigen::Matrix<double, Order, 1>;

        template <int Order>
        inline MatN<Order> symmetrize(const MatN<Order> &m)
        {
            return 0.5 * (m + m.transpose());
        }

        template <int Order>
        inline MatN<Order> choleskyInverse(const MatN<Order> &m)
        {
            const MatN<Order> sym = symmetrize<Order>(m);
            Eigen::LLT<MatN<Order>> llt(sym);
            if (llt.info() == Eigen::Success)
                return llt.solve(MatN<Order>::Identity());

            const double scale = std::max(1.0, sym.diagonal().cwiseAbs().maxCoeff());
            double jitter = 1e-12 * scale;
            for (int attempt = 0; attempt < 8; ++attempt)
            {
                Eigen::LLT<MatN<Order>> reg(sym + jitter * MatN<Order>::Identity());
                if (reg.info() == Eigen::Success)
                    return reg.solve(MatN<Order>::Identity());
                jitter *= 10.0;
            }
            return sym.completeOrthogonalDecomposition().pseudoInverse();
        }

        // Exact discrete transition matrices (A, B) for a 1D integrator chain of order N
        // with step dt: state = [p, v, a, (j)], control u = jerk (N=3) or snap (N=4).
        template <int Order>
        inline void buildIntegratorChain(double dt, MatN<Order> &A, VecN<Order> &B)
        {
            A = MatN<Order>::Identity();
            B = VecN<Order>::Zero();
            for (int i = 0; i < Order; ++i)
            {
                double fact = 1.0;
                double dt_pow = 1.0;
                for (int j = i + 1; j < Order; ++j)
                {
                    fact *= static_cast<double>(j - i);
                    dt_pow *= dt;
                    A(i, j) = dt_pow / fact;
                }
                fact *= static_cast<double>(Order - i);
                dt_pow *= dt;
                B[i] = dt_pow / fact;
            }
        }

        // Precomputed HOP propagator table for fixed (Order, dt, max_horizon).
        // Because the 3 quadrotor axes share identical LTI dynamics and weights,
        // P_0(t) and A^{-t} only need to be computed ONCE across all axes and calls.
        template <int Order, int MaxHorizon = 120>
        struct PropagatorTable
        {
            double dt;
            std::array<MatN<Order>, MaxHorizon> P0;
            std::array<MatN<Order>, MaxHorizon> A_inv_pow;

            explicit PropagatorTable(double step_dt) : dt(step_dt)
            {
                MatN<Order> A;
                VecN<Order> B;
                buildIntegratorChain<Order>(dt, A, B);

                // Small positive-definite Q keeps local_e = Q^{-1} well-conditioned while
                // letting R = 2*dt match the continuous integral of ||u||^2 dt.
                const MatN<Order> Q = 1e-4 * MatN<Order>::Identity();
                const double R_inv = 1.0 / (2.0 * dt);
                const MatN<Order> terminal = 1e3 * MatN<Order>::Identity();

                const MatN<Order> local_e = choleskyInverse<Order>(Q);
                const MatN<Order> local_f = local_e * A.transpose();
                const MatN<Order> local_g = symmetrize<Order>(
                    A * local_e * A.transpose() + (R_inv * (B * B.transpose())));
                const MatN<Order> terminal_inv = choleskyInverse<Order>(terminal);
                const MatN<Order> A_inv = A.inverse();

                MatN<Order> agg_e = local_e;
                MatN<Order> agg_f = local_f;
                MatN<Order> agg_g = local_g;
                MatN<Order> a_inv_p = MatN<Order>::Identity();

                for (int t = 1; t <= MaxHorizon; ++t)
                {
                    if (t > 1)
                    {
                        const MatN<Order> inv = choleskyInverse<Order>(local_e + agg_g);
                        agg_e = symmetrize<Order>(agg_e - agg_f * inv * agg_f.transpose());
                        agg_f = agg_f * inv * local_f;
                        agg_g = symmetrize<Order>(local_g - local_f.transpose() * inv * local_f);
                    }
                    a_inv_p = a_inv_p * A_inv;
                    const MatN<Order> inv_term = choleskyInverse<Order>(terminal_inv + agg_g);
                    const MatN<Order> x0_cov = symmetrize<Order>(agg_e - agg_f * inv_term * agg_f.transpose());
                    P0[static_cast<size_t>(t - 1)] = choleskyInverse<Order>(x0_cov);
                    A_inv_pow[static_cast<size_t>(t - 1)] = a_inv_p;
                }
            }
        };

        template <int Order>
        inline const PropagatorTable<Order, 120> &getDefaultTable()
        {
            static const PropagatorTable<Order, 120> table(0.05);
            return table;
        }

        // Cached per-segment HOP cost curve J(h) = J_LQR(h) + gamma * (h * dt).
        // When a segment violates dynamics limits, we raise min_h and re-select the
        // optimal horizon directly from the cached curve without recomputing matrices.
        struct SegmentCurve
        {
            double dt = 0.05;
            int min_h = 1;
            int max_h = 120;
            std::array<double, 120> costs{};

            double pickBest(int lower_h, double min_duration = 0.1) const
            {
                const int lo = std::clamp(lower_h, min_h, max_h);
                int best_h = lo;
                double best_cost = std::numeric_limits<double>::infinity();
                for (int h = lo; h <= max_h; ++h)
                {
                    const double c = costs[static_cast<size_t>(h - 1)];
                    if (c < best_cost)
                    {
                        best_cost = c;
                        best_h = h;
                    }
                }
                return std::max(min_duration, best_h * dt);
            }
        };

        template <int Order>
        inline SegmentCurve buildSegmentCurveImpl(
            const Eigen::Vector3d &p0,
            const Eigen::Vector3d &p1,
            const Eigen::Vector3d &v0,
            const Eigen::Vector3d &v1,
            const Eigen::Vector3d &a0,
            const Eigen::Vector3d &a1,
            double gamma,
            double min_duration)
        {
            SegmentCurve out;
            const auto &table = getDefaultTable<Order>();
            const double dt = table.dt;
            out.dt = dt;
            const double dist = (p0 - p1).norm();
            out.min_h = std::max(1, static_cast<int>(std::ceil(min_duration / dt)));
            // Cap the search horizon using a realistic minimum cruise speed (~3.0 m/s)
            // so short lattice steps do not crawl and inflate g(C).
            const double dist_cap = std::max(min_duration + 0.3, dist / 3.0);
            out.max_h = std::min(120, std::max(out.min_h + 1, static_cast<int>(std::ceil(dist_cap / dt))));
            out.costs.fill(std::numeric_limits<double>::infinity());

            if (dist < 1e-6 && (v0 - v1).norm() < 1e-6 && (a0 - a1).norm() < 1e-6)
            {
                out.costs[static_cast<size_t>(out.min_h - 1)] = 0.0;
                return out;
            }

            const double time_weight = gamma > 0.0 ? gamma : (Order == 4 ? 100.0 : 10.0);

            std::array<VecN<Order>, 3> x0, xf;
            for (int axis = 0; axis < 3; ++axis)
            {
                x0[axis].setZero();
                xf[axis].setZero();
                x0[axis][0] = p0[axis];
                xf[axis][0] = p1[axis];
                if constexpr (Order >= 2)
                {
                    x0[axis][1] = v0[axis];
                    xf[axis][1] = v1[axis];
                }
                if constexpr (Order >= 3)
                {
                    x0[axis][2] = a0[axis];
                    xf[axis][2] = a1[axis];
                }
            }

            for (int h = out.min_h; h <= out.max_h; ++h)
            {
                const size_t idx = static_cast<size_t>(h - 1);
                const auto &P = table.P0[idx];
                const auto &Ai = table.A_inv_pow[idx];
                double cost = time_weight * (h * dt);
                for (int axis = 0; axis < 3; ++axis)
                {
                    const VecN<Order> e0 = x0[axis] - Ai * xf[axis];
                    cost += 0.5 * e0.dot(P * e0);
                }
                out.costs[idx] = cost;
            }
            return out;
        }

        inline SegmentCurve buildSegmentCurve(
            const Eigen::Vector3d &p0,
            const Eigen::Vector3d &p1,
            const Eigen::Vector3d &v0,
            const Eigen::Vector3d &v1,
            const Eigen::Vector3d &a0,
            const Eigen::Vector3d &a1,
            double gamma,
            int order = 4,
            double min_duration = 0.1)
        {
            if (order == 3)
                return buildSegmentCurveImpl<3>(p0, p1, v0, v1, a0, a1, gamma, min_duration);
            return buildSegmentCurveImpl<4>(p0, p1, v0, v1, a0, a1, gamma, min_duration);
        }

        // Select optimal duration T* for a single 3D segment using decoupled 1D HOP curves.
        //   order : 3 for Quintic (min-jerk), 4 for MinSnap (min-snap)
        inline double selectSegmentDuration(
            const Eigen::Vector3d &p0,
            const Eigen::Vector3d &p1,
            const Eigen::Vector3d &v0,
            const Eigen::Vector3d &v1,
            const Eigen::Vector3d &a0,
            const Eigen::Vector3d &a1,
            double gamma,
            int order = 4,
            double min_duration = 0.1)
        {
            return buildSegmentCurve(p0, p1, v0, v1, a0, a1, gamma, order, min_duration)
                .pickBest(1, min_duration);
        }

        // Build cached HOP cost curves for all adjacent pairs in `knots` (with tangent cruise prior).
        inline std::vector<SegmentCurve> buildAllCurves(
            const std::vector<Eigen::Vector3d> &knots,
            const std::vector<bool> &fix_accel,
            const std::vector<Eigen::Vector3d> &fixed_accel,
            double gamma,
            int order = 4,
            double min_duration = 0.1,
            const std::vector<Eigen::Vector3d> &knot_velocities = {})
        {
            const size_t n = knots.size();
            std::vector<SegmentCurve> curves;
            if (n < 2)
                return curves;

            std::vector<Eigen::Vector3d> vels(n, Eigen::Vector3d::Zero());
            if (knot_velocities.size() == n)
            {
                vels = knot_velocities;
            }
            else
            {
                for (size_t i = 1; i + 1 < n; ++i)
                {
                    const Eigen::Vector3d seg_in = knots[i] - knots[i - 1];
                    const Eigen::Vector3d seg_out = knots[i + 1] - knots[i];
                    const double len_in = seg_in.norm();
                    const double len_out = seg_out.norm();
                    if (len_in < 1e-6 || len_out < 1e-6)
                        continue;
                    const Eigen::Vector3d d_in = seg_in / len_in;
                    const Eigen::Vector3d d_out = seg_out / len_out;
                    const double align = d_in.dot(d_out);
                    if (align <= 0.0)
                        continue;
                    const Eigen::Vector3d tangent = d_in + d_out;
                    const double t_norm = tangent.norm();
                    if (t_norm < 1e-6)
                        continue;
                    const double seg_avg = 0.5 * (len_in + len_out);
                    const double v_mag = std::clamp(seg_avg / 3.0, 2.0, 8.0) * align;
                    vels[i] = (tangent / t_norm) * v_mag;
                }
            }

            curves.reserve(n - 1);
            for (size_t i = 0; i + 1 < n; ++i)
            {
                const Eigen::Vector3d a0 = (i < fix_accel.size() && fix_accel[i])
                                               ? fixed_accel[i]
                                               : Eigen::Vector3d::Zero();
                const Eigen::Vector3d a1 = (i + 1 < fix_accel.size() && fix_accel[i + 1])
                                               ? fixed_accel[i + 1]
                                               : Eigen::Vector3d::Zero();
                curves.push_back(buildSegmentCurve(
                    knots[i], knots[i + 1], vels[i], vels[i + 1], a0, a1, gamma, order, min_duration));
            }
            return curves;
        }

        // Compute optimal initial durations for every adjacent pair in `knots`,
        // optionally incorporating continuous knot velocities. When `knot_velocities`
        // is empty (first pass), interior waypoints with aligned incoming/outgoing
        // segments receive a geometric tangent cruise prior so HOP does not treat
        // through-flight waypoints as stop-and-go maneuvers.
        inline std::vector<double> allocateDurations(
            const std::vector<Eigen::Vector3d> &knots,
            const std::vector<bool> &fix_accel,
            const std::vector<Eigen::Vector3d> &fixed_accel,
            double gamma,
            int order = 4,
            double stretch = 1.0,
            double min_duration = 0.1,
            const std::vector<Eigen::Vector3d> &knot_velocities = {})
        {
            const size_t n = knots.size();
            std::vector<double> durations;
            if (n < 2)
                return durations;

            // Build endpoint velocity array: exact QP velocities when provided,
            // otherwise geometric tangent cruise prior at interior waypoints.
            std::vector<Eigen::Vector3d> vels(n, Eigen::Vector3d::Zero());
            if (knot_velocities.size() == n)
            {
                vels = knot_velocities;
            }
            else
            {
                for (size_t i = 1; i + 1 < n; ++i)
                {
                    const Eigen::Vector3d seg_in = knots[i] - knots[i - 1];
                    const Eigen::Vector3d seg_out = knots[i + 1] - knots[i];
                    const double len_in = seg_in.norm();
                    const double len_out = seg_out.norm();
                    if (len_in < 1e-6 || len_out < 1e-6)
                        continue;
                    const Eigen::Vector3d d_in = seg_in / len_in;
                    const Eigen::Vector3d d_out = seg_out / len_out;
                    const double align = d_in.dot(d_out);
                    if (align <= 0.0)
                        continue;
                    const Eigen::Vector3d tangent = d_in + d_out;
                    const double t_norm = tangent.norm();
                    if (t_norm < 1e-6)
                        continue;
                    const double seg_avg = 0.5 * (len_in + len_out);
                    const double v_mag = std::clamp(seg_avg / 3.0, 2.0, 8.0) * align;
                    vels[i] = (tangent / t_norm) * v_mag;
                }
            }

            durations.reserve(n - 1);
            for (size_t i = 0; i + 1 < n; ++i)
            {
                const Eigen::Vector3d a0 = (i < fix_accel.size() && fix_accel[i])
                                               ? fixed_accel[i]
                                               : Eigen::Vector3d::Zero();
                const Eigen::Vector3d a1 = (i + 1 < fix_accel.size() && fix_accel[i + 1])
                                               ? fixed_accel[i + 1]
                                               : Eigen::Vector3d::Zero();
                const double T = selectSegmentDuration(
                    knots[i], knots[i + 1], vels[i], vels[i + 1], a0, a1, gamma, order, min_duration);
                durations.push_back(stretch * T);
            }
            return durations;
        }
    } // namespace hop_time
} // namespace ps
