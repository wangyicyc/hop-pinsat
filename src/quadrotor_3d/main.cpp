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
#include <yaml-cpp/yaml.h>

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
                -sp, cp * sr, cp * cr;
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

        bool enabled = true;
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
                if (tz0 > tz1)
                    std::swap(tz0, tz1);
                t0 = std::max(t0, tz0);
                t1 = std::min(t1, tz1);
                if (t0 > t1)
                    return false;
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
        Point offset_; // 3D position step (m): next_pos = curr_pos + offset_.

        bool validPoint(const Point &p) const
        {
            return CustomScene::instance().inBounds(p);
        }

        bool validSegment(const Point &a, const Point &b) const
        {
            return CustomScene::instance().clearSegment(a, b);
        }

    public:
        explicit FlightAction(Point offset) : InsatAction("flight"), offset_(offset) {}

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
            return {true, {{coordinates(next), offset_.norm()}}};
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

        bool use_hop_time_ = false;
        double hop_gamma_ = 0.0;
        MotionLimits pinsat_limits_{};
        bool pinsat_configured_ = false;

        void configurePinsat(bool use_hop_time, double hop_gamma, const MotionLimits &limits)
        {
            use_hop_time_ = use_hop_time;
            hop_gamma_ = hop_gamma;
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
            auto feasible = [this](MatDf &pts)
            { return isFeasible(pts, 0); };
            MatDf full;
            Eigen::Index via = 0;
            FlightTiming timing;
            bool ok = false;
            MinSnapPath<3> path(knots, accels, knots.size() - 1, 0.5, false, yaws, false);
            path.setHopTimeAllocation(use_hop_time_, hop_gamma_);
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

    struct CliOptions
    {
        bool hop_time = false;
        bool use_pinsat = false;
        bool dump_csv = false;
        bool loaded_config = false;
        int num_threads = 4;
        double timeout_override = -1.0;
        double gamma = 0.0;
    };

    // Load planner flags and scene geometry from a YAML file via yaml-cpp.
    bool loadConfigFile(const char *path, CliOptions &opts, CustomScene &scene)
    {
        try
        {
            const YAML::Node cfg = YAML::LoadFile(path);
            if (cfg["planner"])
                opts.use_pinsat = (cfg["planner"].as<std::string>() == "pinsat");
            if (cfg["threads"])
                opts.num_threads = std::max(1, cfg["threads"].as<int>());
            if (cfg["hop_time"])
                opts.hop_time = cfg["hop_time"].as<bool>();
            if (cfg["gamma"])
                opts.gamma = cfg["gamma"].as<double>();
            if (cfg["step"])
                scene.step = std::max(0.5, cfg["step"].as<double>());
            if (const auto n = cfg["start"]; n && n.size() == 3)
                scene.start_pos = Point(n[0].as<double>(), n[1].as<double>(), n[2].as<double>());
            if (const auto n = cfg["goal"]; n && n.size() == 3)
                scene.goal_pos = Point(n[0].as<double>(), n[1].as<double>(), n[2].as<double>());
            if (const auto n = cfg["bounds"]; n && n.size() == 6)
            {
                scene.lo = Point(n[0].as<double>(), n[2].as<double>(), n[4].as<double>());
                scene.hi = Point(n[1].as<double>(), n[3].as<double>(), n[5].as<double>());
            }
            if (const auto boxes = cfg["boxes"])
            {
                for (const auto &b : boxes)
                {
                    const auto lo = b["lo"];
                    const auto hi = b["hi"];
                    CustomScene::OBB obb;
                    obb.local = {Point(lo[0].as<double>(), lo[1].as<double>(), lo[2].as<double>()),
                                 Point(hi[0].as<double>(), hi[1].as<double>(), hi[2].as<double>())};
                    obb.center = 0.5 * (obb.local.lo + obb.local.hi);
                    if (const auto rpy = b["rpy_deg"]; rpy && rpy.size() == 3)
                    {
                        const double r = rpy[0].as<double>(), p = rpy[1].as<double>(), y = rpy[2].as<double>();
                        obb.rotated = (std::abs(r) > 1e-9 || std::abs(p) > 1e-9 || std::abs(y) > 1e-9);
                        if (obb.rotated)
                            obb.R = CustomScene::rpyMatrix(r * radians, p * radians, y * radians);
                    }
                    scene.boxes.push_back(obb);
                }
            }
            if (const auto cyls = cfg["cylinders"])
            {
                for (const auto &c : cyls)
                    scene.cylinders.push_back({c["x"].as<double>(), c["y"].as<double>(),
                                               c["z0"].as<double>(), c["z1"].as<double>(),
                                               c["r"].as<double>()});
            }
            if (const auto wins = cfg["windows"])
            {
                for (const auto &w : wins)
                {
                    const auto c = w["center"];
                    const auto hs = w["half_size"];
                    const double hw = (hs && hs.size() == 2) ? hs[0].as<double>() : 0.6;
                    const double hh = (hs && hs.size() == 2) ? hs[1].as<double>() : 0.6;
                    double r = 0.0, p = 0.0, y = 0.0;
                    if (const auto rpy = w["rpy_deg"]; rpy && rpy.size() == 3)
                    {
                        r = rpy[0].as<double>();
                        p = rpy[1].as<double>();
                        y = rpy[2].as<double>();
                    }
                    scene.windows.push_back(
                        {Point(c[0].as<double>(), c[1].as<double>(), c[2].as<double>()),
                         hw, hh, y * radians, p * radians, r * radians});
                }
            }
            return true;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Failed to parse YAML config " << path << ": " << e.what() << "\n";
            return false;
        }
    }

    bool parseCliOptions(int argc, char **argv, CliOptions &opts)
    {
        for (int i = 1; i < argc; ++i)
        {
            const std::string arg = argv[i];
            if (arg == "--hop-time")
                opts.hop_time = true;
            else if (arg == "--pinsat")
                opts.use_pinsat = true;
            else if (arg == "--dump-csv")
                opts.dump_csv = true;
            else if (arg == "--insat")
                opts.use_pinsat = false;
            else if (arg == "--threads")
            {
                if (i + 1 >= argc)
                {
                    std::cerr << "Expected positive integer thread count.\n";
                    return false;
                }
                opts.num_threads = std::max(1, std::atoi(argv[++i]));
            }
            else if (arg == "--timeout")
            {
                if (i + 1 >= argc)
                {
                    std::cerr << "Expected positive timeout in seconds.\n";
                    return false;
                }
                opts.timeout_override = std::strtod(argv[++i], nullptr);
            }
            else if (arg == "--config")
            {
                if (i + 1 >= argc)
                {
                    std::cerr << "Expected a config file path after --config.\n";
                    return false;
                }
                if (!loadConfigFile(argv[++i], opts, CustomScene::instance()))
                    return false;
                opts.loaded_config = true;
            }
            else if (arg == "--gamma")
            {
                if (i + 1 >= argc)
                {
                    std::cerr << "Expected a finite positive time weight.\n";
                    return false;
                }
                char *end = nullptr;
                opts.gamma = std::strtod(argv[++i], &end);
                if (*end || !std::isfinite(opts.gamma) || opts.gamma <= 0)
                {
                    std::cerr << "Expected a finite positive time weight.\n";
                    return false;
                }
            }
            else
            {
                std::cerr << "Unknown argument: " << arg << "\n";
                return false;
            }
        }
        return true;
    }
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

    // Module 1: Parse CLI flags and load --config <scene.yaml> into CustomScene::instance().
    CliOptions opts;
    if (!parseCliOptions(argc, argv, opts))
        return 1;
    const bool hop_time = opts.hop_time;
    const bool use_pinsat = opts.use_pinsat;
    const bool dump_csv = opts.dump_csv;
    const bool loaded_config = opts.loaded_config;
    const int num_threads = opts.num_threads;
    const double timeout_override = opts.timeout_override;
    const double gamma = opts.gamma;

    // Module 2: Validate scene config and read planning parameters.
    if (!loaded_config)
    {
        std::cerr << "Usage: run_insat_nav_3d --config <scene.yaml> [--gamma positive_weight] [--hop-time] [--pinsat [--threads N]] [--timeout sec] [--dump-csv]\n";
        return 1;
    }
    // Read start, goal, and grid step from the global CustomScene singleton populated by loadConfigFile().
    const Point scenario_start = CustomScene::instance().start_pos;
    const Point goal = CustomScene::instance().goal_pos;
    const double step = CustomScene::instance().step;

    // Module 3: Define the vehicle and its motion limits (m/s, m/s^2, m/s^3).
    // Vehicle parameters: mass (kg), min/max thrust (N), max tilt (rad), max rate (rad/s).
    const Quadrotor vehicle{1.0, 2.0, 18.0, std::acos(-1.0) / 6, 2.0};
    const MotionLimits limits = vehicle.constrain({10, 6, 20});

    // Module 4: Planner parameters.
    // Sampling step (m) for collision/dynamics checks (min 32 samples/segment).
    const double spacing = 0.5;
    // Max search time (s); CLI --timeout overrides the 5.0 s default.
    const double timeout_sec = (timeout_override > 0.0) ? timeout_override : 5.0;

    // Module 5: Build the 26-connected 3D spatial action set.
    std::vector<ActionPtrType> actions;
    for (int x = -1; x <= 1; ++x)
        for (int y = -1; y <= 1; ++y)
            for (int z = -1; z <= 1; ++z)
                if (x || y || z)
                    // Register one discrete move from the 26-neighbor grid:
                    // displacement = step * (x, y, z) m (x, y, z in {-1, 0, +1}).
                    // Search calls GetSuccessor() to add this offset
                    // to the current position and check CustomScene bounds + obstacle collisions.
                    actions.push_back(std::make_shared<FlightAction>(step * Point(x, y, z)));

    // Module 6: Configure state/edge identity, heuristic, and search endpoints.
    auto stateKey = [](const StateVarsType &s)
    {
        // Collision-free 7-bit lattice coordinate packing across [-16, 111].
        return (size_t(std::lround(s[0]) + 16) << 14) |
               (size_t(std::lround(s[1]) + 16) << 7) |
               size_t(std::lround(s[2]));
    };
    auto edgeKey = [](const EdgePtrType &edge)
    { return edge->edge_id_; };
    // The time term alone is bounded below by gamma * distance / maximum speed.
    auto heuristic = [goal, gamma, limits](const StateVarsType &s)
    {
        const double distance = (goal - position(s)).norm();
        return gamma > 0 ? gamma * distance / limits.speed : distance;
    };
    const auto initial = coordinates(scenario_start);
    const auto target = coordinates(goal);

    if (use_pinsat)
    {
        for (auto &a : actions)
            if (auto *fa = dynamic_cast<FlightAction *>(a.get()))
                fa->configurePinsat(hop_time, gamma, limits);
        PinsatPlanner pinsat({{"heuristic_weight", 2.0},
                              {"timeout", timeout_sec},
                              {"num_threads", num_threads},
                              {"smart_opt", false},
                              {"adaptive_opt", false},
                              {"flight_mode", true},
                              {"min_snap", true},
                              {"hop_time", hop_time},
                              {"flight_spacing", spacing},
                              {"time_weight", gamma}});
        pinsat.SetFlightLimits(limits);
        pinsat.SetLookaheadGoal(target);
        pinsat.SetActions(actions);
        pinsat.SetStateMapKeyGenerator(stateKey);
        pinsat.SetEdgeKeyGenerator(edgeKey);
        pinsat.SetHeuristicGenerator(heuristic);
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
        const double p_obj = gamma > 0 ? p_timing.objective(gamma) : 0.0;
        std::cout << "PINSAT (" << num_threads << " threads, MinJerk"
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

    // Module 7: Configure and run single-threaded INSAT, then validate the trajectory.
    InsatPlanner planner({{"heuristic_weight", 2.0},
                          {"timeout", timeout_sec},
                          {"min_snap", true},
                          {"time_weight", gamma},
                          {"hop_time", hop_time},
                          {"flight_spacing", spacing}});
    planner.SetFlightLimits(limits);
    planner.SetActions(actions);
    planner.SetStateMapKeyGenerator(stateKey);
    planner.SetEdgeKeyGenerator(edgeKey);
    planner.SetHeuristicGenerator(heuristic);
    planner.SetStartState(initial);
    planner.SetLookaheadGoal(target);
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
    const double expected = gamma > 0 ? flight.objective(gamma) : length;
    if (plan.size() < 2 || !action->isFeasible(samples, 0) ||
        !samples.col(0).isApprox(scenario_start, 1e-12) ||
        !samples.rightCols(1).isApprox(goal, 1e-12) ||
        std::abs(expected - stats.path_cost_) > 1e-8)
        return 2;

    const auto &via = plan.back().incoming_action_ptr_ ? plan.back() : plan[plan.size() - 2];
    std::cerr << "C = " << position(via.state_).transpose()
              << " | expansions = " << stats.num_state_expansions_
              << " | length = " << length << '\n';
    if (gamma > 0)
        std::cerr << std::setprecision(12) << "gamma = " << gamma
                  << " | integrated squared jerk = " << flight.jerk_integral
                  << " | g(C) = " << flight.prefix_integral + gamma * flight.prefix_duration
                  << " | J = " << stats.path_cost_ << std::endl;
    if (flight.repaired)
        std::cerr << "Parent prefix seed: accepted" << std::endl;

    // Module 8: Check polynomial continuity and motion bounds.
    if (!flight.is_min_snap || flight.max_c3_gap > 1e-6)
        return 10;
    std::cerr << "Interleaved MinJerk (degree 7, C^3) | jerk = " << flight.jerk_integral
              << " | snap = " << flight.snap_integral
              << " | max C^3 gap = " << flight.max_c3_gap << '\n';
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

    // Module 9: Generate flight commands and check actuator limits.
    std::vector<FlightCommand> controls;
    controls.reserve(data.cols());
    double peak_rate = 0, peak_tilt = 0, min_thrust = DINF, max_thrust = 0;
    for (Eigen::Index i = 0; i < data.cols(); ++i)
    {
        const auto control = vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>());
        const double tilt = std::acos(std::cos(control.roll) * std::cos(control.pitch));
        peak_tilt = std::max(peak_tilt, tilt);
        peak_rate = std::max(peak_rate, control.body_rate.norm());
        min_thrust = std::min(min_thrust, control.thrust);
        max_thrust = std::max(max_thrust, control.thrust);
        controls.push_back(control);
    }
    if (peak_rate > vehicle.max_rate + 1e-9 || peak_tilt > vehicle.max_tilt + 1e-9 ||
        min_thrust < vehicle.min_thrust - 1e-9 || max_thrust > vehicle.max_thrust + 1e-9)
        return 4;
    std::cerr << "Thrust (N) = [" << min_thrust << ", " << max_thrust
              << "] | max tilt (deg) = " << peak_tilt * 180 / std::acos(-1.0)
              << " | max body rate (rad/s) = " << peak_rate << '\n';

    // Module 10: Emit the trajectory, derivatives, and control commands as CSV.
    std::cout << "t,x,y,z,vx,vy,vz,ax,ay,az,jx,jy,jz,roll,pitch,yaw,thrust,wx,wy,wz\n"
              << std::setprecision(15);
    for (Eigen::Index i = 0; i < samples.cols(); ++i)
    {
        const auto &control = controls[i];
        std::cout << data(0, i) << ',' << samples(0, i) << ',' << samples(1, i) << ',' << samples(2, i);
        for (int row = 1; row < data.rows(); ++row)
            std::cout << ',' << data(row, i);
        std::cout << ',' << control.roll << ',' << control.pitch << ",0," << control.thrust
                  << ',' << control.body_rate.x() << ',' << control.body_rate.y()
                  << ',' << control.body_rate.z() << '\n';
    }
}
