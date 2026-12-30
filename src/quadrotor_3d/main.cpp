#include <planners/insat/opt/QuadrotorFlatness.hpp>
#include <planners/insat/opt/MinSnapPath.hpp>
#include <planners/insat/InsatPlanner.hpp>
#include <planners/insat/PinsatPlanner.hpp>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>

namespace
{
    using namespace ps;
    using Point = Eigen::Vector3d;
    const Point start(0, 0, 2);
    constexpr double radians = 0.017453292519943295;

    struct Window
    {
        static constexpr double x = 10;
        static constexpr double spacing = 15;
        static constexpr double half_depth = 0.02;
        static constexpr double half_width = 0.249;
        static constexpr double half_height = 0.4;
        static constexpr double radius = 0.25;
        static constexpr double thickness = 0.06;

        // Support of an oblate ellipsoid along an axis, given the absolute
        // component of its body z axis in that direction.
        static double extent(double component)
        {
            return std::sqrt(radius * radius - (radius * radius - thickness * thickness) * component * component);
        }

        static bool clear(const MatDf &points, const FlightTiming &flight, double x,
                          double cy = 0, double cz = 2)
        {
            const auto &data = flight.samples;
            if (points.cols() < 2 || points.cols() != data.cols())
                return false;
            for (Eigen::Index i = 1; i < points.cols(); ++i)
            {
                const double dt = data(0, i) - data(0, i - 1);
                // The center deviates from its chord by at most A dt^2 / 8.
                const double deviation = flight.bounds.acceleration * dt * dt / 8;
                const Point a = points.col(i - 1);
                const Point b = points.col(i);
                const double reach = half_depth + radius + deviation;
                if (std::max(a.x(), b.x()) < x - reach || std::min(a.x(), b.x()) > x + reach)
                    continue;

                // Jerk bounds the change in specific thrust over the whole interval.
                const Point force = data.col(i - 1).segment<3>(4) + Quadrotor::gravity * Point::UnitZ();
                const double change = flight.bounds.jerk * dt;
                const auto projected = [&](int axis)
                {
                    const double lower = std::max(0.0, std::abs(force[axis]) - change) / (force.norm() + change);
                    return extent(lower) + deviation;
                };
                if (std::max(std::abs(a.y() - cy), std::abs(b.y() - cy)) + projected(1) >= half_width ||
                    std::max(std::abs(a.z() - cz), std::abs(b.z() - cz)) + projected(2) >= half_height)
                    return false;
            }
            return true;
        }

        // Continuous-time oblate-ellipsoid check for a window rotated by yaw_w about world z.
        static bool clearOblique(const MatDf &points, const FlightTiming &flight,
                                 const Point &center, double yaw_w)
        {
            const auto &data = flight.samples;
            if (points.cols() < 2 || points.cols() != data.cols())
                return false;
            const double cy = std::cos(yaw_w), sy = std::sin(yaw_w);
            const Point normal(cy, sy, 0.0);
            const Point tangent(-sy, cy, 0.0);
            for (Eigen::Index i = 1; i < points.cols(); ++i)
            {
                const double dt = data(0, i) - data(0, i - 1);
                const double deviation = flight.bounds.acceleration * dt * dt / 8;
                const Point a_loc = points.col(i - 1) - center;
                const Point b_loc = points.col(i) - center;
                const double an = a_loc.dot(normal), bn = b_loc.dot(normal);
                const double reach = half_depth + radius + deviation;
                if (std::max(an, bn) < -reach || std::min(an, bn) > reach)
                    continue;

                const Point force = data.col(i - 1).segment<3>(4) + Quadrotor::gravity * Point::UnitZ();
                const double change = flight.bounds.jerk * dt;
                const auto projected = [&](const Point &axis)
                {
                    const double comp = std::abs(force.dot(axis));
                    const double lower = std::max(0.0, comp - change) / (force.norm() + change);
                    return extent(lower) + deviation;
                };
                const double at = a_loc.dot(tangent), bt = b_loc.dot(tangent);
                if (std::max(std::abs(at), std::abs(bt)) + projected(tangent) >= half_width ||
                    std::max(std::abs(a_loc.z()), std::abs(b_loc.z())) + projected(Point::UnitZ()) >= half_height)
                    return false;
            }
            return true;
        }
    };

    Point position(const StateVarsType &state)
    {
        return Eigen::Map<const Point>(state.data());
    }

    StateVarsType coordinates(const Point &point)
    {
        return {point.x(), point.y(), point.z()};
    }

    // The wall occupies x in [23, 27] across the entire flight corridor.
    // Clip each sampled segment to the slab and check its lowest altitude.
    bool clearSegment(const Point &a, const Point &b)
    {
        const double dx = b.x() - a.x();
        if (dx == 0)
            return a.x() < 23 || a.x() > 27 || std::min(a.z(), b.z()) > 12;
        double enter = (23 - a.x()) / dx;
        double leave = (27 - a.x()) / dx;
        if (enter > leave)
            std::swap(enter, leave);
        enter = std::max(0.0, enter);
        leave = std::min(1.0, leave);
        const double dz = b.z() - a.z();
        return enter > leave || a.z() + std::min(enter * dz, leave * dz) > 12;
    }

    struct Box3D
    {
        Point lo;
        Point hi;
    };

    bool segmentHitsBox(const Point &a, const Point &b, const Box3D &box, double inflate = Window::radius)
    {
        double tmin = 0.0, tmax = 1.0;
        for (int axis = 0; axis < 3; ++axis)
        {
            const double mn = box.lo[axis] - inflate;
            const double mx = box.hi[axis] + inflate;
            const double d = b[axis] - a[axis];
            if (std::abs(d) < 1e-12)
            {
                if (a[axis] < mn || a[axis] > mx)
                    return false;
            }
            else
            {
                double t1 = (mn - a[axis]) / d;
                double t2 = (mx - a[axis]) / d;
                if (t1 > t2)
                    std::swap(t1, t2);
                tmin = std::max(tmin, t1);
                tmax = std::min(tmax, t2);
                if (tmin > tmax)
                    return false;
            }
        }
        return tmin <= tmax;
    }

    // Cluttered 3D corridor: front pillar, mid-left block, overhead beam, and a dividing
    // wall at x = 40 whose only opening is a narrow slit window centered at (40, 10, 7).
    struct ClutteredCourse
    {
        static constexpr double wall_x = 40.0;
        static constexpr double win_y = 10.0;
        static constexpr double win_z = 7.0;

        static const std::array<Box3D, 3> &obstacles()
        {
            static const std::array<Box3D, 3> boxes{{
                {Point(7.0, -6.0, 0.0), Point(12.5, 2.5, 15.0)},
                {Point(18.0, 4.8, 0.0), Point(23.0, 16.0, 9.5)},
                {Point(26.5, -6.0, 9.5), Point(29.5, 16.0, 20.0)},
            }};
            return boxes;
        }

        static bool inCorridor(const Point &p)
        {
            return p.x() >= 0.0 && p.x() <= 55.0 &&
                   p.y() >= -5.0 && p.y() <= 15.0 &&
                   p.z() >= 0.0 && p.z() <= 17.5;
        }

        static bool clearSegment3D(const Point &a, const Point &b)
        {
            for (const auto &box : obstacles())
                if (segmentHitsBox(a, b, box))
                    return false;

            // Dividing wall slab at x in [35 - reach, 35 + reach]: both entry and exit of the
            // clipped segment inside the wall slab must stay within the window aperture.
            const double reach = Window::half_depth + Window::radius;
            const double mn_x = wall_x - reach, mx_x = wall_x + reach;
            if (std::max(a.x(), b.x()) >= mn_x && std::min(a.x(), b.x()) <= mx_x)
            {
                const double dx = b.x() - a.x();
                double t0 = 0.0, t1 = 1.0;
                if (std::abs(dx) >= 1e-12)
                {
                    t0 = (mn_x - a.x()) / dx;
                    t1 = (mx_x - a.x()) / dx;
                    if (t0 > t1)
                        std::swap(t0, t1);
                    t0 = std::clamp(t0, 0.0, 1.0);
                    t1 = std::clamp(t1, 0.0, 1.0);
                }
                for (double t : {t0, t1})
                {
                    const Point p = a + t * (b - a);
                    if (std::abs(p.y() - win_y) >= 0.20 || std::abs(p.z() - win_z) >= 0.20)
                        return false;
                }
            }
            return true;
        }
    };

    // Config-driven custom 3D scene (loaded via --config with scenario = custom).
    struct CustomScene
    {
        static Eigen::Matrix3d rpyMatrix(double roll, double pitch, double yaw)
        {
            const double cr = std::cos(roll), sr = std::sin(roll);
            const double cp = std::cos(pitch), sp = std::sin(pitch);
            const double cy = std::cos(yaw), sy = std::sin(yaw);
            Eigen::Matrix3d R;
            R << cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr,
                 sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr,
                 -sp,     cp * sr,                cp * cr;
            return R;
        }

        struct OBB
        {
            Box3D local;
            Point center;
            Eigen::Matrix3d R = Eigen::Matrix3d::Identity();
            bool rotated = false;
        };

        struct Cylinder
        {
            double x, y, z0, z1, r;
        };
        struct Aperture
        {
            Point center;
            double half_w, half_h, yaw_rad, pitch_rad = 0.0, roll_rad = 0.0;
        };

        bool enabled = false;
        Point start_pos{0.0, 0.0, 2.0};
        Point goal_pos{40.0, 10.0, 6.0};
        Point lo{-5.0, -10.0, 0.0};
        Point hi{55.0, 20.0, 18.0};
        double step = 5.0;
        std::vector<OBB> boxes;
        std::vector<Cylinder> cylinders;
        std::vector<Aperture> windows;

        static CustomScene &instance()
        {
            static CustomScene scene;
            return scene;
        }

        bool inBounds(const Point &p) const
        {
            return p.x() >= lo.x() && p.x() <= hi.x() &&
                   p.y() >= lo.y() && p.y() <= hi.y() &&
                   p.z() >= lo.z() && p.z() <= hi.z();
        }

        static bool segmentHitsCylinder(const Point &a, const Point &b, const Cylinder &c)
        {
            // Check Z overlap first, then closest distance in XY plane against inflated radius.
            const double dz = b.z() - a.z();
            double t0 = 0.0, t1 = 1.0;
            if (std::abs(dz) < 1e-12)
            {
                if (a.z() < c.z0 - Window::thickness || a.z() > c.z1 + Window::thickness)
                    return false;
            }
            else
            {
                double tz0 = (c.z0 - Window::thickness - a.z()) / dz;
                double tz1 = (c.z1 + Window::thickness - a.z()) / dz;
                if (tz0 > tz1) std::swap(tz0, tz1);
                t0 = std::max(t0, tz0);
                t1 = std::min(t1, tz1);
                if (t0 > t1) return false;
            }
            const double ax = a.x() - c.x, ay = a.y() - c.y;
            const double dx = b.x() - a.x(), dy = b.y() - a.y();
            const double seg_len2 = dx * dx + dy * dy;
            double tc = t0;
            if (seg_len2 > 1e-12)
                tc = std::clamp(-(ax * dx + ay * dy) / seg_len2, t0, t1);
            const double px = ax + tc * dx, py = ay + tc * dy;
            const double r_inf = c.r + Window::radius;
            return (px * px + py * py) <= r_inf * r_inf;
        }

        static bool segmentClearsAperture(const Point &a, const Point &b, const Aperture &w)
        {
            const Eigen::Matrix3d R = rpyMatrix(w.roll_rad, w.pitch_rad, w.yaw_rad);
            const Point normal = R.col(0);
            const Point tangent_y = R.col(1);
            const Point tangent_z = R.col(2);
            const double da = (a - w.center).dot(normal);
            const double db = (b - w.center).dot(normal);
            const double reach = Window::half_depth + 0.05;
            if (std::max(da, db) < -reach || std::min(da, db) > reach)
                return true;
            // Crossing the rotated 3D wall plane: check local aperture bounds at intersection.
            const double denom = db - da;
            const double t = (std::abs(denom) > 1e-12) ? std::clamp(-da / denom, 0.0, 1.0) : 0.5;
            const Point p = a + t * (b - a);
            const Point rel = p - w.center;
            return std::abs(rel.dot(tangent_y)) <= w.half_w && std::abs(rel.dot(tangent_z)) <= w.half_h;
        }

        bool clearSegment(const Point &a, const Point &b) const
        {
            for (const auto &obb : boxes)
            {
                if (!obb.rotated)
                {
                    if (segmentHitsBox(a, b, obb.local))
                        return false;
                }
                else
                {
                    const Eigen::Matrix3d Rt = obb.R.transpose();
                    const Point al = Rt * (a - obb.center) + obb.center;
                    const Point bl = Rt * (b - obb.center) + obb.center;
                    if (segmentHitsBox(al, bl, obb.local))
                        return false;
                }
            }
            for (const auto &cyl : cylinders)
                if (segmentHitsCylinder(a, b, cyl))
                    return false;
            for (const auto &win : windows)
                if (!segmentClearsAperture(a, b, win))
                    return false;
            return true;
        }
    };

    // Rotated dividing wall through center with normal (cos yaw_w, sin yaw_w, 0);
    // only trajectories passing near the rotated aperture may cross the wall plane.
    bool clearObliqueWallSegment(const Point &a, const Point &b, const Point &center, double yaw_w)
    {
        const Point normal(std::cos(yaw_w), std::sin(yaw_w), 0.0);
        const Point tangent(-std::sin(yaw_w), std::cos(yaw_w), 0.0);
        const double an = (a - center).dot(normal);
        const double bn = (b - center).dot(normal);
        const double reach = Window::half_depth + Window::radius;
        if (std::max(an, bn) < -reach || std::min(an, bn) > reach)
            return true;
        const double dn = bn - an;
        const double t = std::abs(dn) < 1e-12 ? 0.5 : std::clamp(-an / dn, 0.0, 1.0);
        const Point cross_loc = (a + t * (b - a)) - center;
        return std::abs(cross_loc.dot(tangent)) < 0.6 && std::abs(cross_loc.z()) < 0.6;
    }

    bool inBounds(const Point &p)
    {
        return p.x() >= -5 && p.x() <= 65 && p.y() >= -10 && p.y() <= 30 &&
               p.z() >= 0 && p.z() <= 25;
    }

    class FlightAction final : public InsatAction
    {
        // --- 1. Action delta applied to the current state ---
        Point offset_;      // 3D position step (m): next_pos = curr_pos + offset_.
        int roll_index_;    // Discrete roll index in {-1, 0, +1}; successor roll = roll_index_ * angle_step_ (5D/6D only).
        int pitch_index_;   // Discrete pitch index in {-1, 0, +1}; successor pitch = pitch_index_ * angle_step_ (5D/6D only).
        int yaw_index_;     // Discrete yaw index in {-1, 0, +1}; only checked to forbid nonzero yaw at goal_ (6D only).
        double angle_step_; // Angular resolution (rad) per roll/pitch index step.
        double yaw_value_;  // Explicit yaw angle (rad) written into successor state[5] (6D --oblique only).

        // --- 2. Scenario flags controlling bounds & collision checks ---
        bool window_;    // If true, skips the default x in [23, 27] wall check (used by all window modes).
        bool course_;    // --course: enables grid-pose pre-checks at misaligned windows (x=20, 40).
        bool oblique_;   // --oblique: checks rotated dividing wall via clearObliqueWallSegment().
        bool cluttered_; // --cluttered: uses ClutteredCourse corridor bounds and 3D boxes + wall check.

        // --- 3. Fixed scenario geometry ---
        Point goal_;                           // Goal position (m); enforces level attitude at goal and distinguishes --windows (x=45).
        Point oblique_center_{10.0, 0.0, 2.0}; // Center (m) of the rotated wall opening (--oblique only).
        double oblique_yaw_ = 0.0;             // Normal direction yaw (rad) of the rotated wall about world z (--oblique only).

        bool validPoint(const Point &p) const
        {
            if (CustomScene::instance().enabled)
                return CustomScene::instance().inBounds(p);
            return cluttered_ ? ClutteredCourse::inCorridor(p) : inBounds(p);
        }

        bool validSegment(const Point &a, const Point &b) const
        {
            if (CustomScene::instance().enabled)
                return CustomScene::instance().clearSegment(a, b);
            if (cluttered_)
                return ClutteredCourse::clearSegment3D(a, b);
            if (oblique_)
                return clearObliqueWallSegment(a, b, oblique_center_, oblique_yaw_);
            return window_ || clearSegment(a, b);
        }

    public:
        FlightAction(Point offset, int roll, int pitch, bool window, Point goal, double angle,
                     bool course = false, bool oblique = false, int yaw_index = 0, double yaw_value = 0.0,
                     bool cluttered = false, double oblique_yaw = 0.0)
            : InsatAction("flight"), offset_(offset), roll_index_(roll), pitch_index_(pitch),
              yaw_index_(yaw_index), window_(window), course_(course), oblique_(oblique),
              cluttered_(cluttered), goal_(goal), angle_step_(angle), yaw_value_(yaw_value),
              oblique_yaw_(oblique_yaw) {}

        bool CheckPreconditions(const StateVarsType &state) override
        {
            return validPoint(position(state) + offset_);
        }

        ActionSuccessor GetSuccessor(const StateVarsType &state, int) override
        {
            const Point from = position(state);
            const Point next = from + offset_;
            if (!validPoint(next) || !validSegment(from, next))
                return {false, {}};
            auto candidate = coordinates(next);
            if (state.size() >= 5)
            {
                if (next == goal_ && (roll_index_ || pitch_index_ || yaw_index_))
                    return {false, {}};
                candidate.push_back(roll_index_ * angle_step_);
                candidate.push_back(pitch_index_ * angle_step_);
                if (state.size() == 6)
                    candidate.push_back(yaw_value_);
            }
            // Note: oblique_ and cluttered_ use zero angle hardcoding here; invalid roll/pitch/yaw
            // poses at narrow windows are eliminated purely by continuous-time ellipsoid collision checks.
            if (course_)
            {
                const bool first_w = next.x() == 20;
                const bool second_w = next.x() == 40;
                if (first_w && (std::abs(next.y()) + Window::extent(std::sin(candidate[3])) >= Window::half_width ||
                                std::abs(next.z() - 2) >= Window::half_height))
                    return {false, {}};
                if (second_w && (std::abs(next.y() - 1) + Window::extent(std::sin(candidate[3])) >= Window::half_width ||
                                 std::abs(next.z() - 4) >= Window::half_height))
                    return {false, {}};
            }
            else if (!oblique_ && !cluttered_)
            {
                const bool at_window = goal_.x() == 3 * Window::spacing
                                           ? next.x() == Window::spacing || next.x() == 2 * Window::spacing
                                           : next.x() == Window::x;
                if (window_ && at_window &&
                    (std::abs(next.y()) + Window::extent(std::sin(candidate[3])) >= Window::half_width ||
                     std::abs(next.z() - 2) >= Window::half_height))
                    return {false, {}};
            }
            return {true, {{candidate, offset_.norm()}}};
        }

        bool isFeasible(MatDf &samples, int) const override
        {
            if (samples.cols() == 0 || !samples.allFinite())
                return false;
            for (Eigen::Index i = 0; i < samples.cols(); ++i)
            {
                if (!validPoint(samples.col(i)) ||
                    (i > 0 && !validSegment(samples.col(i - 1), samples.col(i))))
                    return false;
            }
            return true;
        }

        // The straight prefix seeds the joint S -> C -> G polynomial optimization.
        TrajType optimize(const StateVarsType &from, const StateVarsType &to, int) const override
        {
            TrajType result;
            const Point a = position(from);
            const Point b = position(to);
            if (!validPoint(a) || !validPoint(b) || !validSegment(a, b))
                return result;
            const int count = std::max(1, int(std::ceil((b - a).norm() / 0.5)));
            result.disc_traj_.resize(3, count + 1);
            for (int i = 0; i < count; ++i)
                result.disc_traj_.col(i) = a + (b - a) * (double(i) / count);
            result.disc_traj_.col(count) = b;
            return result;
        }

        double getCost(const TrajType &trajectory, int) const override
        {
            const auto &samples = trajectory.disc_traj_;
            double length = 0;
            for (Eigen::Index i = 1; i < samples.cols(); ++i)
                length += (samples.col(i) - samples.col(i - 1)).norm();
            return length;
        }

        bool use_min_snap_ = false;
        bool use_hop_time_ = false;
        double hop_gamma_ = 0.0;
        int ipopt_mode_ = 0;
        MotionLimits pinsat_limits_{};
        bool pinsat_configured_ = false;

        void configurePinsat(bool use_min_snap, bool use_hop_time, double hop_gamma, const MotionLimits &limits, int ipopt_mode = 0)
        {
            use_min_snap_ = use_min_snap;
            use_hop_time_ = use_hop_time;
            hop_gamma_ = hop_gamma;
            ipopt_mode_ = ipopt_mode;
            pinsat_limits_ = limits;
            pinsat_configured_ = true;
        }

        // Thread-safe spline evaluation used by PinsatPlanner::expandEdge().
        TrajType evalPinsatSpline(const MatDf &prefix, const MatDf &inc_traj) const
        {
            TrajType result;
            if (inc_traj.cols() < 2)
                return result;
            std::vector<Point> knots;
            std::vector<Point> accels;
            std::vector<double> yaws;
            if (prefix.cols() >= 2)
            {
                knots.push_back(prefix.col(0));
                knots.push_back(inc_traj.col(0));
                knots.push_back(inc_traj.rightCols(1));
                accels.assign(3, Point::Zero());
                yaws.assign(3, 0.0);
            }
            else
            {
                knots.push_back(inc_traj.col(0));
                knots.push_back(inc_traj.rightCols(1));
                accels.assign(2, Point::Zero());
                yaws.assign(2, 0.0);
            }
            auto feasible = [this](MatDf &pts) { return isFeasible(pts, 0); };
            MatDf full;
            Eigen::Index via = 0;
            FlightTiming timing;
            bool ok = false;
            MinSnapPath<3> path(knots, accels, knots.size() - 1, 0.5, false, yaws, false);
            path.setHopTimeAllocation(use_hop_time_, hop_gamma_);
            path.setIpoptMode(ipopt_mode_);
            ok = path.sampleConstrained(Point::Zero(), feasible, full, via,
                                        pinsat_limits_, timing, 0.0);
            if (ok && full.cols() > 2)
                result.disc_traj_ = std::move(full);
            return result;
        }

        TrajType warmOptimize(const TrajType &inc_traj, int) const override
        {
            if (!pinsat_configured_)
                throw std::logic_error("Use lookahead");
            MatDf empty;
            return evalPinsatSpline(empty, inc_traj.disc_traj_);
        }
        TrajType warmOptimize(const TrajType &prefix, const TrajType &inc_traj, int) const override
        {
            if (!pinsat_configured_)
                throw std::logic_error("Use lookahead");
            return evalPinsatSpline(prefix.disc_traj_, inc_traj.disc_traj_);
        }
        TrajType optimize(const TrajType &, const StateVarsType &, const StateVarsType &, int) override
        {
            throw std::logic_error("Use lookahead");
        }
        TrajType optimize(const TrajType &, const std::vector<StateVarsType> &, const StateVarsType &, int) override
        {
            throw std::logic_error("Use lookahead");
        }
    };
}

int main(int argc, char **argv)
{
    /*
     * Reading Map (single unified pipeline for 3D / 5D / 6D modes):
     *   Module 1 : Parse CLI flags / --config file (--gamma, --hop-time, --pinsat, --threads, mode)
     *   Module 2 : Select scenario & derive start/goal, step, angle_step, clearWindows
     *   Module 3 : Define Quadrotor parameters & conservative MotionLimits
     *   Module 4 : Configure InsatPlanner options & SetFlightChecker
     *   Module 5 : Build discrete action set (3D / 5D / 6D depending on scenario)
     *   Module 6 : Set state/edge key generators, heuristic, start & lookahead goal
     *   Module 7 : Run planner.Plan() and validate returned plan/trajectory
     *              -> Core planning lives in src/planners/insat/InsatPlanner.cpp:
     *                 Plan() -> expandState() -> updateState() -> generateLookaheadPrefix()
     *   Module 8 : Check window clearance, MinSnap C^3 continuity, and motion bounds
     *   Module 9 : Recover flight commands via QuadrotorFlatness & check actuator limits
     *   Module 10: Emit CSV (position, optional time derivatives & control commands)
     */

    // Module 1: Parse command-line options.
    bool use_min_snap = true;
    bool repair = false;
    bool hop_time = false;
    bool use_pinsat = false;
    bool dump_csv = false;
    int ipopt_mode = 0; // 0: pure Eigen, 1: --ipopt-joint, 2: --ipopt-fixed
    int num_threads = 4;
    double timeout_override = -1.0;
    double gamma = 0;
    std::string mode;

    for (int i = 1; i < argc; ++i)
    {
        const std::string arg = argv[i];
        if (arg == "--min-snap")
            use_min_snap = true;
        else if (arg == "--repair")
            repair = true;
        else if (arg == "--hop-time")
        {
            hop_time = true;
            ipopt_mode = 0;
        }
        else if (arg == "--ipopt" || arg == "--ipopt-joint")
        {
            if (!ipopt_opt::isAvailable())
            {
                std::cerr << "IPOPT support not compiled in. Install coinor-libipopt-dev and rebuild.\n";
                return 1;
            }
            ipopt_mode = 1;
            hop_time = false;
        }
        else if (arg == "--ipopt-fixed")
        {
            if (!ipopt_opt::isAvailable())
            {
                std::cerr << "IPOPT support not compiled in. Install coinor-libipopt-dev and rebuild.\n";
                return 1;
            }
            ipopt_mode = 2;
            hop_time = true;
        }
        else if (arg == "--nlopt" || arg == "--nlopt-joint")
        {
            if (!nlopt_opt::isAvailable())
            {
                std::cerr << "NLopt support not compiled in. Install libnlopt-cxx-dev and rebuild.\n";
                return 1;
            }
            ipopt_mode = 3;
            hop_time = false;
        }
        else if (arg == "--nlopt-fixed")
        {
            if (!nlopt_opt::isAvailable())
            {
                std::cerr << "NLopt support not compiled in. Install libnlopt-cxx-dev and rebuild.\n";
                return 1;
            }
            ipopt_mode = 4;
            hop_time = true;
        }
        else if (arg == "--pinsat")
            use_pinsat = true;
        else if (arg == "--dump-csv")
            dump_csv = true;
        else if (arg == "--insat")
            use_pinsat = false;
        else if (arg == "--threads")
        {
            if (i + 1 >= argc)
            {
                std::cerr << "Expected positive integer thread count.\n";
                return 1;
            }
            num_threads = std::max(1, std::atoi(argv[++i]));
        }
        else if (arg == "--timeout")
        {
            if (i + 1 >= argc)
            {
                std::cerr << "Expected positive timeout in seconds.\n";
                return 1;
            }
            timeout_override = std::strtod(argv[++i], nullptr);
        }
        else if (arg == "--config")
        {
            if (i + 1 >= argc)
            {
                std::cerr << "Expected a config file path after --config.\n";
                return 1;
            }
            std::ifstream cfg(argv[++i]);
            if (!cfg.is_open())
            {
                std::cerr << "Failed to open config file: " << argv[i] << "\n";
                return 1;
            }
            auto trim = [](std::string s) {
                const auto a = s.find_first_not_of(" \t\r\n");
                if (a == std::string::npos) return std::string{};
                const auto b = s.find_last_not_of(" \t\r\n");
                return s.substr(a, b - a + 1);
            };
            auto parseBool = [](const std::string &v) {
                return v == "1" || v == "true" || v == "yes" || v == "on";
            };
            std::string line;
            while (std::getline(cfg, line))
            {
                const auto hash = line.find('#');
                if (hash != std::string::npos) line = line.substr(0, hash);
                const auto eq = line.find('=');
                if (eq == std::string::npos) continue;
                const std::string key = trim(line.substr(0, eq));
                const std::string val = trim(line.substr(eq + 1));
                if (key == "scenario")
                    mode = (val.empty() || val == "default") ? "" : ("--" + val);
                else if (key == "planner")
                    use_pinsat = (val == "pinsat");
                else if (key == "threads")
                    num_threads = std::max(1, std::atoi(val.c_str()));
                else if (key == "hop_time")
                    hop_time = parseBool(val);
                else if (key == "gamma")
                    gamma = std::strtod(val.c_str(), nullptr);
                else if (key == "start")
                {
                    std::istringstream iss(val);
                    double x, y, z;
                    if (iss >> x >> y >> z)
                        CustomScene::instance().start_pos = Point(x, y, z);
                }
                else if (key == "goal")
                {
                    std::istringstream iss(val);
                    double x, y, z;
                    if (iss >> x >> y >> z)
                        CustomScene::instance().goal_pos = Point(x, y, z);
                }
                else if (key == "bounds")
                {
                    std::istringstream iss(val);
                    double x0, x1, y0, y1, z0, z1;
                    if (iss >> x0 >> x1 >> y0 >> y1 >> z0 >> z1)
                    {
                        CustomScene::instance().lo = Point(x0, y0, z0);
                        CustomScene::instance().hi = Point(x1, y1, z1);
                    }
                }
                else if (key == "step")
                    CustomScene::instance().step = std::max(0.5, std::strtod(val.c_str(), nullptr));
                else if (key == "box")
                {
                    std::istringstream iss(val);
                    double x0, y0, z0, x1, y1, z1, roll_d = 0.0, pitch_d = 0.0, yaw_d = 0.0;
                    if (iss >> x0 >> y0 >> z0 >> x1 >> y1 >> z1)
                    {
                        CustomScene::OBB obb;
                        obb.local = {Point(x0, y0, z0), Point(x1, y1, z1)};
                        obb.center = 0.5 * (obb.local.lo + obb.local.hi);
                        if (iss >> roll_d >> pitch_d >> yaw_d)
                        {
                            obb.rotated = (std::abs(roll_d) > 1e-9 || std::abs(pitch_d) > 1e-9 || std::abs(yaw_d) > 1e-9);
                            if (obb.rotated)
                                obb.R = CustomScene::rpyMatrix(roll_d * radians, pitch_d * radians, yaw_d * radians);
                        }
                        CustomScene::instance().boxes.push_back(obb);
                    }
                }
                else if (key == "cylinder")
                {
                    std::istringstream iss(val);
                    double x, y, z0, z1, r;
                    if (iss >> x >> y >> z0 >> z1 >> r)
                        CustomScene::instance().cylinders.push_back({x, y, z0, z1, r});
                }
                else if (key == "window")
                {
                    std::istringstream iss(val);
                    double x, y, z, hw = 0.6, hh = 0.6, yaw_d = 0.0, pitch_d = 0.0, roll_d = 0.0;
                    if (iss >> x >> y >> z)
                    {
                        iss >> hw >> hh >> yaw_d >> pitch_d >> roll_d;
                        CustomScene::instance().windows.push_back(
                            {Point(x, y, z), hw, hh, yaw_d * radians, pitch_d * radians, roll_d * radians});
                    }
                }
                else if (key == "repair")
                    repair = parseBool(val);
            }
        }
        else if (arg == "--gamma")
        {
            if (i + 1 >= argc)
            {
                std::cerr << "Expected a finite positive time weight.\n";
                return 1;
            }
            char *end = nullptr;
            gamma = std::strtod(argv[++i], &end);
            if (*end || !std::isfinite(gamma) || gamma <= 0)
            {
                std::cerr << "Expected a finite positive time weight.\n";
                return 1;
            }
        }
        else if (mode.empty())
            mode = arg;
        else
        {
            mode = "INVALID";
            break;
        }
    }

    // Module 2: Select the scenario and derive its planning parameters.
    const bool custom_scene = mode == "--custom";
    CustomScene::instance().enabled = custom_scene;
    const bool cluttered = mode == "--cluttered";
    const bool oblique = mode == "--oblique";
    const bool yaw_mode = mode == "--yaw";
    const bool course = mode == "--course";
    const bool multiple = mode == "--windows";
    const bool single_window = mode == "--window";
    const bool window = cluttered || course || multiple || single_window;
    const bool has_window = window || oblique;
    const double oblique_yaw = 30.0 * radians;
    const Point oblique_normal(std::cos(oblique_yaw), std::sin(oblique_yaw), 0.0);
    const Point oblique_center(10.0, 0.0, 2.0);
    const auto clearWindows = [multiple, course, cluttered, oblique, oblique_center, oblique_yaw](
                                  const MatDf &samples, const FlightTiming &flight)
    {
        if (oblique)
            return Window::clearOblique(samples, flight, oblique_center, oblique_yaw);
        if (cluttered)
            return Window::clear(samples, flight, ClutteredCourse::wall_x,
                                 ClutteredCourse::win_y, ClutteredCourse::win_z);
        if (course)
            return Window::clear(samples, flight, 20, 0, 2) &&
                   Window::clear(samples, flight, 40, 1, 4);
        return Window::clear(samples, flight, multiple ? Window::spacing : Window::x) &&
               (!multiple || Window::clear(samples, flight, 2 * Window::spacing));
    };
    const bool attitude = has_window || yaw_mode || mode == "--attitude";
    const Point scenario_start = custom_scene ? CustomScene::instance().start_pos
                                              : (oblique ? (oblique_center - 10.0 * oblique_normal) : start);
    const Point goal = custom_scene ? CustomScene::instance().goal_pos
                                    : (oblique ? (oblique_center + 10.0 * oblique_normal)
                                               : (cluttered ? Point(50, 10, 7)
                                                            : (course ? Point(60, 1, 4)
                                                                      : (window ? Point(multiple ? 3 * Window::spacing : 20, 0, 2) : Point(50, 20, 2)))));
    const double step = custom_scene ? CustomScene::instance().step
                                     : (course ? 2 : (multiple ? Window::spacing : (single_window ? 10 : 5)));
    const double angle_step = (cluttered ? 18 : (has_window ? 12 : 5)) * radians;
    const bool commands = attitude || use_min_snap || mode == "--flatness";
    const bool timed = commands || mode == "--timed" || custom_scene;
    const bool valid_mode = mode.empty() || timed;
    if (!valid_mode || (repair && !multiple && !course) ||
        (gamma > 0 && !attitude && !custom_scene))
    {
        std::cerr << "Usage: run_insat_nav_3d [--config file] [--timed | --flatness | --attitude | --yaw | --oblique | --window | --windows | --course | --cluttered] [--gamma positive_weight] [--hop-time] [--pinsat [--threads N]]\n";
        return 1;
    }
    // Default BASE (no --hop-time / no --ipopt / no --nlopt) uses the exact INSAT 2021 Eq. (10)
    // pure-Eigen baseline: outer gradient descent on segment durations T_i + inner closed-form QP.
    const double effective_gamma = (oblique && gamma <= 0) ? 10.0 : gamma;

    // Module 3: Define the example vehicle and its motion limits.
    // Illustrative Euclidean norm limits in m/s, m/s^2 and m/s^3.
    // Example vehicle: kg, N, N, radians and rad/s.
    const Quadrotor vehicle{1.0, 2.0, 18.0, std::acos(-1.0) / 6, 2.0};
    const MotionLimits limits = vehicle.constrain({10, 6, 20});

    // Module 4: Configure the planner and any scenario-specific flight checker.
    const double spacing = cluttered || oblique ? 0.02 : (window ? 0.01 : 0.5);
    const double timeout_sec = (timeout_override > 0.0) ? timeout_override : (cluttered ? 15.0 : 5.0);
    InsatPlanner planner({{"heuristic_weight", cluttered ? 3.0 : 2.0}, {"timeout", timeout_sec}, {"quintic", !use_min_snap}, {"min_snap", use_min_snap}, {"repair_prefix", repair}, {"time_weight", effective_gamma}, {"hop_time", hop_time}, {"ipopt_mode", double(ipopt_mode)}, {"parallel_windows", multiple}, {"multi_attitude", course || cluttered}, {"shortcut_ancestors", cluttered}, {"flight_spacing", spacing}});
    if (has_window)
    {
        // Compare a level traversal against the narrow opening.
        MatDf straight(3, 2);
        if (cluttered)
            straight << Point(25, 10, 7), goal;
        else
            straight << scenario_start, goal;
        FlightTiming level;
        level.samples.setZero(10, 2);
        level.samples(0, 1) = 2;
        if (clearWindows(straight, level))
            return 6;
        std::cerr << (oblique ? "Oblique level traversal blocked: body width "
                              : "Level traversal blocked: body width ")
                  << 2 * Window::radius << " m, opening " << 2 * Window::half_width << " m"
                  << (oblique ? " (yaw_w = 30 deg)" : "") << std::endl;
        planner.SetFlightChecker(clearWindows);
    }

    // Module 5: Build the available actions for the selected scenario.
    std::vector<ActionPtrType> actions;
    const int range = attitude ? 1 : 0;
    if (oblique)
    {
        // 6D (x, y, z, roll, pitch, yaw) search with zero hardcoded angle pruning;
        // invalid poses at the rotated window are eliminated by continuous-time ellipsoid checks.
        for (int roll = -1; roll <= 1; ++roll)
            for (int pitch = -1; pitch <= 1; ++pitch)
                for (int yi = -1; yi <= 1; ++yi)
                    actions.push_back(std::make_shared<FlightAction>(
                        10.0 * oblique_normal, roll, pitch, true, goal, angle_step,
                        false, true, yi, yi * oblique_yaw, false, oblique_yaw));
    }
    else if (course)
    {
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z)
                for (int roll = -range; roll <= range; ++roll)
                    for (int pitch = -range; pitch <= range; ++pitch)
                        actions.push_back(std::make_shared<FlightAction>(
                            Point(20, y, 2 * z), roll, pitch,
                            window, goal, angle_step, course));
    }
    else if (cluttered)
    {
        // Full 26-connected 3D spatial grid + forward roll search, zero coordinate hardcoding.
        for (int x = -1; x <= 1; ++x)
            for (int y = -1; y <= 1; ++y)
                for (int z = -1; z <= 1; ++z)
                    if (x || y || z)
                        for (int roll = (x > 0 ? -1 : 0); roll <= (x > 0 ? 1 : 0); ++roll)
                            actions.push_back(std::make_shared<FlightAction>(
                                step * Point(x, y, z), roll, 0,
                                true, goal, angle_step, false, false, 0, 0.0, true));
    }
    else
    {
        for (int x = -1; x <= 1; ++x)
            for (int y = -1; y <= 1; ++y)
                for (int z = -1; z <= 1; ++z)
                    if (x || y || z)
                        for (int roll = -range; roll <= range; ++roll)
                            for (int pitch = -range; pitch <= range; ++pitch)
                                actions.push_back(std::make_shared<FlightAction>(step * Point(x, y, z), roll, pitch,
                                                                                 window, goal, angle_step, course));
    }

    // Module 6: Configure state/edge identity, heuristic, and search endpoints.
    planner.SetFlightLimits(limits);
    planner.SetActions(actions);
    planner.SetStateMapKeyGenerator([angle_step, oblique, scenario_start, oblique_normal, oblique_yaw](
                                        const StateVarsType &s)
                                    {
        if (oblique)
        {
            const size_t xi = size_t(std::lround((position(s) - scenario_start).dot(oblique_normal) / 10.0) + 2);
            const size_t ri = size_t(1 + std::lround(s[3] / angle_step));
            const size_t pi = size_t(1 + std::lround(s[4] / angle_step));
            const size_t yi = size_t(1 + std::lround(s[5] / oblique_yaw));
            return ((xi * 3 + ri) * 3 + pi) * 3 + yi;
        }
        // Collision-free 7-bit lattice coordinate packing across [-16, 111].
        size_t key = (size_t(std::lround(s[0]) + 16) << 14) |
                     (size_t(std::lround(s[1]) + 16) << 7) |
                     size_t(std::lround(s[2]));
        for (size_t i = 3; i < s.size(); ++i)
            key = 3 * key + size_t(1 + std::lround(s[i] / angle_step));
        return key; });
    planner.SetEdgeKeyGenerator([](const EdgePtrType &edge)
                                { return edge->edge_id_; });
    // The time term alone is bounded below by gamma * distance / maximum speed.
    planner.SetHeuristicGenerator([goal, effective_gamma, limits](const StateVarsType &s)
                                  {
        const double distance = (goal - position(s)).norm();
        return effective_gamma > 0 ? effective_gamma * distance / limits.speed : distance; });
    auto initial = coordinates(scenario_start);
    auto target = coordinates(goal);
    if (oblique)
    {
        initial.resize(6, 0);
        target.resize(6, 0);
    }
    else if (attitude && !yaw_mode)
    {
        initial.resize(5, 0);
        target.resize(5, 0);
    }
    planner.SetStartState(initial);
    planner.SetLookaheadGoal(target);

    if (use_pinsat)
    {
        std::vector<ActionPtrType> pinsat_actions;
        pinsat_actions.reserve(actions.size());
        for (auto &a : actions)
        {
            auto *fa = dynamic_cast<FlightAction *>(a.get());
            if (fa)
                fa->configurePinsat(use_min_snap, hop_time, effective_gamma, limits, ipopt_mode);
            pinsat_actions.push_back(a);
        }
        PinsatPlanner pinsat({{"heuristic_weight", cluttered ? 3.0 : 2.0},
                              {"timeout", timeout_sec},
                              {"num_threads", num_threads},
                              {"smart_opt", false},
                              {"adaptive_opt", false},
                              {"flight_mode", true},
                              {"min_snap", use_min_snap},
                              {"hop_time", hop_time},
                              {"ipopt_mode", double(ipopt_mode)},
                              {"shortcut_ancestors", cluttered},
                              {"flight_spacing", spacing},
                              {"time_weight", effective_gamma}});
        pinsat.SetFlightLimits(limits);
        if (window)
            pinsat.SetFlightChecker(clearWindows);
        pinsat.SetLookaheadGoal(target);
        pinsat.SetActions(pinsat_actions);
        pinsat.SetStateMapKeyGenerator([angle_step, oblique, scenario_start, oblique_normal, oblique_yaw](
                                           const StateVarsType &s)
                                       {
            if (oblique)
            {
                const size_t xi = size_t(std::lround((position(s) - scenario_start).dot(oblique_normal) / 10.0) + 2);
                const size_t ri = size_t(1 + std::lround(s[3] / angle_step));
                const size_t pi = size_t(1 + std::lround(s[4] / angle_step));
                const size_t yi = size_t(1 + std::lround(s[5] / oblique_yaw));
                return ((xi * 3 + ri) * 3 + pi) * 3 + yi;
            }
            size_t key = (size_t(std::lround(s[0]) + 16) << 14) |
                         (size_t(std::lround(s[1]) + 16) << 7) |
                         size_t(std::lround(s[2]));
            for (size_t i = 3; i < s.size(); ++i)
                key = 3 * key + size_t(1 + std::lround(s[i] / angle_step));
            return key; });
        pinsat.SetEdgeKeyGenerator([](const EdgePtrType &edge)
                                   { return edge->edge_id_; });
        pinsat.SetHeuristicGenerator([goal, effective_gamma, limits](const StateVarsType &s)
                                     {
            const double distance = (goal - position(s)).norm();
            return effective_gamma > 0 ? effective_gamma * distance / limits.speed : distance; });
        pinsat.SetStartState(initial);
        pinsat.SetGoalChecker([goal](const StateVarsType &s)
                              { return (position(s) - goal).norm() < 0.5; });
        const auto t0 = std::chrono::steady_clock::now();
        if (!pinsat.Plan())
        {
            std::cerr << "PINSAT: No feasible trajectory found\n";
            return 1;
        }
        const double ms = std::chrono::duration<double, std::milli>(
                              std::chrono::steady_clock::now() - t0)
                              .count();
        auto p_traj = pinsat.getSolutionTraj();
        const auto p_stats = pinsat.GetStats();
        const auto &p_timing = pinsat.GetFlightTiming();
        const double p_len = std::dynamic_pointer_cast<FlightAction>(actions.front())->getCost(p_traj, 0);
        const double p_dur = p_timing.samples.cols() > 0 ? p_timing.samples(0, p_timing.samples.cols() - 1) : 0.0;
        const double p_obj = effective_gamma > 0 ? p_timing.objective(effective_gamma) : 0.0;
        std::cout << "PINSAT (" << num_threads << " threads, "
                  << (ipopt_mode == 1 ? "IPOPT-Joint"
                      : (ipopt_mode == 2 ? "HOP+IPOPT-Fixed"
                         : (ipopt_mode == 3 ? "NLopt-SLSQP-Joint"
                            : (ipopt_mode == 4 ? "HOP+NLopt-Fixed" : "MinJerk"))))
                  << (hop_time ? ", HOP" : ", BASE-GradDesc")
                  << ") | time = " << ms << " ms"
                  << " | expansions = " << p_stats.num_state_expansions_
                  << " | evaluated = " << p_stats.num_evaluated_edges_
                  << " | length = " << p_len
                  << " | T = " << p_dur
                  << " | J = " << p_obj
                  << " | scale = " << p_timing.stretch
                  << " | cols = " << p_traj.disc_traj_.cols()
                  << "\n";
        if (dump_csv && p_traj.disc_traj_.cols() > 0 && p_timing.samples.cols() == p_traj.disc_traj_.cols())
        {
            const auto &pts = p_traj.disc_traj_;
            const auto &sm = p_timing.samples;
            std::cout << "t,x,y,z,vx,vy,vz,ax,ay,az,jx,jy,jz,roll,pitch,yaw,thrust,wx,wy,wz\n";
            for (Eigen::Index i = 0; i < pts.cols(); ++i)
            {
                const Eigen::Vector3d a = sm.block<3, 1>(4, i);
                const Eigen::Vector3d j = sm.block<3, 1>(7, i);
                const auto cmd = vehicle.command(a, j);
                std::cout << sm(0, i) << ',' << pts(0, i) << ',' << pts(1, i) << ',' << pts(2, i)
                          << ',' << sm(1, i) << ',' << sm(2, i) << ',' << sm(3, i)
                          << ',' << a.x() << ',' << a.y() << ',' << a.z()
                          << ',' << j.x() << ',' << j.y() << ',' << j.z()
                          << ',' << cmd.roll << ',' << cmd.pitch << ",0," << cmd.thrust
                          << ',' << cmd.body_rate.x() << ',' << cmd.body_rate.y() << ',' << cmd.body_rate.z() << '\n';
            }
        }
        return 0;
    }

    // Module 7: Run INSAT and validate the returned geometric and timed trajectory.
    if (!planner.Plan())
    {
        std::cerr << "No feasible trajectory found\n";
        return 1;
    }

    auto trajectory = planner.getSolutionTraj();
    auto &samples = trajectory.disc_traj_;
    const auto plan = planner.GetPlan();
    const auto stats = planner.GetStats();
    const auto action = std::static_pointer_cast<FlightAction>(actions.front());
    const auto &flight = planner.GetFlightTiming();
    const double length = action->getCost(trajectory, 0);
    if (flight.samples.cols() == 0)
        return 2;
    const double expected = effective_gamma > 0 ? flight.objective(effective_gamma) : length;
    if (plan.size() < 2 || !action->isFeasible(samples, 0) ||
        !samples.col(0).isApprox(scenario_start, 1e-12) ||
        !samples.rightCols(1).isApprox(goal, 1e-12) ||
        std::abs(expected - stats.path_cost_) > 1e-8)
        return 2;

    const auto &via = plan.back().incoming_action_ptr_ ? plan.back() : plan[plan.size() - 2];
    std::cerr << "C = " << position(via.state_).transpose()
              << " | expansions = " << stats.num_state_expansions_
              << " | length = " << length << '\n';
    if (effective_gamma > 0)
        std::cerr << std::setprecision(12) << "gamma = " << effective_gamma
                  << " | integrated squared jerk = " << flight.jerk_integral
                  << " | g(C) = " << flight.prefix_integral + effective_gamma * flight.prefix_duration
                  << " | J = " << stats.path_cost_ << std::endl;
    if (repair)
        std::cerr << "Parent prefix seed: " << (flight.repaired ? "accepted" : "cold fallback") << std::endl;

    // Module 8: Check scenario clearance, polynomial continuity, and motion bounds.
    if (has_window && !clearWindows(samples, flight))
        return 7;
    if (use_min_snap)
    {
        if (!flight.is_min_snap || flight.max_c3_gap > 1e-6)
            return 10;
        std::cerr << "Interleaved MinSnap (degree 7, C^3) | snap = " << flight.snap_integral
                  << " | jerk = " << flight.jerk_integral
                  << " | max C^3 gap = " << flight.max_c3_gap << '\n';
    }
    if (cluttered && stats.num_state_expansions_ <= 5)
        return 11;
    const auto &data = flight.samples;
    if (data.cols() != samples.cols() || !data.allFinite() ||
        flight.bounds.speed > limits.speed + 1e-9 ||
        flight.bounds.acceleration > limits.acceleration + 1e-9 ||
        flight.bounds.jerk > limits.jerk + 1e-9)
        return 3;
    std::cerr << "Duration (s) = " << data(0, data.cols() - 1)
              << " | initial time scale = " << flight.stretch
              << " | speed, acceleration, jerk bounds = " << flight.bounds.speed << ", "
              << flight.bounds.acceleration << ", " << flight.bounds.jerk << '\n';

    // Module 9: Generate flight commands and check attitude, window crossings, and actuator limits.
    std::vector<FlightCommand> controls;
    std::vector<double> yaws(data.cols(), 0.0);
    controls.reserve(data.cols());
    double peak_rate = 0, peak_tilt = 0, min_thrust = DINF, max_thrust = 0;
    const double total_T = data(0, data.cols() - 1);
    const double target_yaw = 45.0 * radians;
    const double oblique_crossing_yaw = oblique ? via.state_[5] : 0.0;
    for (Eigen::Index i = 0; i < data.cols(); ++i)
    {
        double yaw = oblique_crossing_yaw, yaw_rate = 0.0;
        if (yaw_mode && total_T > 0.0)
        {
            const double u = data(0, i) / total_T;
            const double u2 = u * u, u3 = u2 * u;
            yaw = target_yaw * (10.0 * u3 - 15.0 * u3 * u + 6.0 * u3 * u2);
            yaw_rate = target_yaw * (30.0 * u2 - 60.0 * u3 + 30.0 * u3 * u) / total_T;
        }
        yaws[i] = yaw;
        const auto control = (yaw_mode || oblique)
                                 ? vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>(), yaw, yaw_rate)
                                 : vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>());
        if (i == 0 && yaw_mode)
        {
            const auto zero_yaw = vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>(), 0.0, 0.0);
            const auto ref = vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>());
            if (std::abs(zero_yaw.roll - ref.roll) > 1e-10 ||
                std::abs(zero_yaw.pitch - ref.pitch) > 1e-10 ||
                std::abs(zero_yaw.thrust - ref.thrust) > 1e-10 ||
                (zero_yaw.body_rate - ref.body_rate).norm() > 1e-10)
                return 8;
        }
        const double tilt = std::acos(std::cos(control.roll) * std::cos(control.pitch));
        peak_tilt = std::max(peak_tilt, tilt);
        peak_rate = std::max(peak_rate, control.body_rate.norm());
        min_thrust = std::min(min_thrust, control.thrust);
        max_thrust = std::max(max_thrust, control.thrust);
        controls.push_back(control);
    }
    if (attitude && !yaw_mode)
    {
        Eigen::Index index;
        (samples.colwise() - position(via.state_)).colwise().squaredNorm().minCoeff(&index);
        if (!samples.col(index).isApprox(position(via.state_)) ||
            std::abs(controls[index].roll - via.state_[3]) > 1e-8 ||
            std::abs(controls[index].pitch - via.state_[4]) > 1e-8 ||
            (oblique && std::abs(via.state_[5] - oblique_yaw) > 1e-8))
            return 5;
        std::cerr << "Verified C roll/pitch" << (oblique ? "/yaw" : "") << " (deg) = "
                  << via.state_[3] / radians << ", " << via.state_[4] / radians;
        if (oblique)
            std::cerr << ", " << via.state_[5] / radians;
        std::cerr << std::endl;
    }
    if (multiple)
    {
        for (double x : {Window::spacing, 2 * Window::spacing})
        {
            Eigen::Index index;
            if ((samples.row(0).array() - x).abs().minCoeff(&index) > 1e-8)
                return 8;
            const auto crossing = std::find_if(plan.begin(), plan.end(),
                                               [x](const auto &entry)
                                               { return entry.state_[0] == x; });
            if (crossing == plan.end() || std::abs(controls[index].roll - crossing->state_[3]) > 1e-8 ||
                std::abs(controls[index].pitch - crossing->state_[4]) > 1e-8)
                return 9;
            std::cerr << "Window x = " << x << " | t = " << data(0, index)
                      << " | roll (deg) = " << controls[index].roll / radians
                      << " | vx = " << data(1, index) << std::endl;
        }
    }
    if (peak_rate > vehicle.max_rate + 1e-9 || peak_tilt > vehicle.max_tilt + 1e-9 ||
        min_thrust < vehicle.min_thrust - 1e-9 || max_thrust > vehicle.max_thrust + 1e-9)
        return 4;
    std::cerr << "Thrust (N) = [" << min_thrust << ", " << max_thrust
              << "] | max tilt (deg) = " << peak_tilt * 180 / std::acos(-1.0)
              << " | max body rate (rad/s) = " << peak_rate << '\n';

    // Module 10: Emit the trajectory and optional time/control columns as CSV.
    std::cout << (timed ? "t,x,y,z,vx,vy,vz,ax,ay,az,jx,jy,jz" : "x,y,z");
    if (commands)
        std::cout << ",roll,pitch,yaw,thrust,wx,wy,wz";
    std::cout << '\n'
              << std::setprecision(15);
    for (Eigen::Index i = 0; i < samples.cols(); ++i)
    {
        if (timed)
            std::cout << data(0, i) << ',';
        std::cout << samples(0, i) << ',' << samples(1, i) << ',' << samples(2, i);
        if (timed)
            for (int row = 1; row < data.rows(); ++row)
                std::cout << ',' << data(row, i);
        if (commands)
        {
            const auto &control = controls[i];
            std::cout << ',' << control.roll << ',' << control.pitch << ',' << yaws[i] << ',' << control.thrust
                      << ',' << control.body_rate.x() << ',' << control.body_rate.y()
                      << ',' << control.body_rate.z();
        }
        std::cout << '\n';
    }
}
