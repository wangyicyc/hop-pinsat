#include <planners/insat/opt/QuadrotorFlatness.hpp>
#include <planners/insat/opt/MinSnapPath.hpp>
#include <planners/insat/InsatPlanner.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>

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
        return std::sqrt(radius * radius - (radius * radius - thickness * thickness)
                         * component * component);
    }

    static bool clear(const MatDf& points, const FlightTiming& flight, double x,
                      double cy = 0, double cz = 2)
    {
        const auto& data = flight.samples;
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
            const auto projected = [&](int axis) {
                const double lower = std::max(0.0, std::abs(force[axis]) - change)
                                     / (force.norm() + change);
                return extent(lower) + deviation;
            };
            if (std::max(std::abs(a.y() - cy), std::abs(b.y() - cy)) + projected(1) >= half_width ||
                std::max(std::abs(a.z() - cz), std::abs(b.z() - cz)) + projected(2) >= half_height)
                return false;
        }
        return true;
    }

    // Continuous-time oblate-ellipsoid check for a window rotated by yaw_w about world z.
    static bool clearOblique(const MatDf& points, const FlightTiming& flight,
                             const Point& center, double yaw_w)
    {
        const auto& data = flight.samples;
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
            const auto projected = [&](const Point& axis) {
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

Point position(const StateVarsType& state)
{
    return Eigen::Map<const Point>(state.data());
}

StateVarsType coordinates(const Point& point)
{
    return {point.x(), point.y(), point.z()};
}

// The wall occupies x in [23, 27] across the entire flight corridor.
// Clip each sampled segment to the slab and check its lowest altitude.
bool clearSegment(const Point& a, const Point& b)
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

bool segmentHitsBox(const Point& a, const Point& b, const Box3D& box, double inflate = Window::radius)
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

    static const std::array<Box3D, 3>& obstacles()
    {
        static const std::array<Box3D, 3> boxes{{
            {Point(7.0, -6.0, 0.0), Point(12.5, 2.5, 15.0)},
            {Point(18.0, 4.8, 0.0), Point(23.0, 16.0, 9.5)},
            {Point(26.5, -6.0, 9.5), Point(29.5, 16.0, 20.0)},
        }};
        return boxes;
    }

    static bool inCorridor(const Point& p)
    {
        return p.x() >= 0.0 && p.x() <= 55.0 &&
               p.y() >= -5.0 && p.y() <= 15.0 &&
               p.z() >= 0.0 && p.z() <= 17.5;
    }

    static bool clearSegment3D(const Point& a, const Point& b)
    {
        for (const auto& box : obstacles())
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
                if (t0 > t1) std::swap(t0, t1);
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

// Rotated dividing wall through center with normal (cos yaw_w, sin yaw_w, 0);
// only trajectories passing near the rotated aperture may cross the wall plane.
bool clearObliqueWallSegment(const Point& a, const Point& b, const Point& center, double yaw_w)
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

bool inBounds(const Point& p)
{
    return p.x() >= -5 && p.x() <= 65 && p.y() >= -10 && p.y() <= 30 &&
           p.z() >= 0 && p.z() <= 25;
}

class FlightAction final : public InsatAction
{
    Point offset_;
    int roll_index_, pitch_index_, yaw_index_;
    bool window_;
    bool course_;
    bool oblique_;
    bool cluttered_;
    Point goal_;
    double angle_step_;
    double yaw_value_;
    Point oblique_center_{10.0, 0.0, 2.0};
    double oblique_yaw_ = 0.0;

    bool validPoint(const Point& p) const
    {
        return cluttered_ ? ClutteredCourse::inCorridor(p) : inBounds(p);
    }

    bool validSegment(const Point& a, const Point& b) const
    {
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

    bool CheckPreconditions(const StateVarsType& state) override
    {
        return validPoint(position(state) + offset_);
    }

    ActionSuccessor GetSuccessor(const StateVarsType& state, int) override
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

    bool isFeasible(MatDf& samples, int) const override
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
    TrajType optimize(const StateVarsType& from, const StateVarsType& to, int) const override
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

    double getCost(const TrajType& trajectory, int) const override
    {
        const auto& samples = trajectory.disc_traj_;
        double length = 0;
        for (Eigen::Index i = 1; i < samples.cols(); ++i)
            length += (samples.col(i) - samples.col(i - 1)).norm();
        return length;
    }

    // The example uses only the lookahead branch of InsatPlanner.
    TrajType warmOptimize(const TrajType&, int) const override { throw std::logic_error("Use lookahead"); }
    TrajType warmOptimize(const TrajType&, const TrajType&, int) const override { throw std::logic_error("Use lookahead"); }
    TrajType optimize(const TrajType&, const StateVarsType&, const StateVarsType&, int) override
    {
        throw std::logic_error("Use lookahead");
    }
    TrajType optimize(const TrajType&, const std::vector<StateVarsType>&, const StateVarsType&, int) override
    {
        throw std::logic_error("Use lookahead");
    }
};
}

int main(int argc, char** argv)
{
    bool use_min_snap = false;
    bool repair = false;
    bool optimize_times = false;
    double gamma = 0;
    std::string mode;

    for (int i = 1; i < argc; ++i)
    {
        const std::string arg = argv[i];
        if (arg == "--min-snap")
            use_min_snap = true;
        else if (arg == "--repair")
            repair = true;
        else if (arg == "--optimize-times")
            optimize_times = true;
        else if (arg == "--gamma")
        {
            if (i + 1 >= argc)
            {
                std::cerr << "Expected a finite positive time weight.\n";
                return 1;
            }
            char* end = nullptr;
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

    const bool cluttered = mode == "--cluttered";
    const bool oblique = mode == "--oblique";
    const bool yaw_mode = mode == "--yaw";
    const bool course = mode == "--course";
    const bool multiple = mode == "--windows";
    const bool single_window = mode == "--window";
    const bool window = cluttered || course || multiple || single_window;
    const double oblique_yaw = 30.0 * radians;
    const Point oblique_normal(std::cos(oblique_yaw), std::sin(oblique_yaw), 0.0);
    const Point oblique_center(10.0, 0.0, 2.0);
    const auto clearWindows = [multiple, course, cluttered](const MatDf& samples, const FlightTiming& flight) {
        if (cluttered)
            return Window::clear(samples, flight, ClutteredCourse::wall_x,
                                 ClutteredCourse::win_y, ClutteredCourse::win_z);
        if (course)
            return Window::clear(samples, flight, 20, 0, 2) &&
                   Window::clear(samples, flight, 40, 1, 4);
        return Window::clear(samples, flight, multiple ? Window::spacing : Window::x) &&
               (!multiple || Window::clear(samples, flight, 2 * Window::spacing));
    };
    const bool attitude = window || yaw_mode || mode == "--attitude";
    const Point goal = cluttered ? Point(50, 10, 7)
        : (course ? Point(60, 1, 4)
        : (window ? Point(multiple ? 3 * Window::spacing : 20, 0, 2) : Point(50, 20, 2)));
    const double step = course ? 2 : (multiple ? Window::spacing : (single_window ? 10 : 5));
    const double angle_step = (cluttered ? 18 : (window ? 12 : 5)) * radians;
    const bool commands = attitude || oblique || use_min_snap || mode == "--flatness";
    const bool timed = commands || mode == "--timed";
    const bool valid_mode = mode.empty() || timed;
    if (!valid_mode || (repair && !multiple && !course) ||
        (optimize_times && gamma <= 0) || (gamma > 0 && !attitude && !oblique))
    {
        std::cerr << "Usage: run_insat_nav_3d [--timed | --flatness | --attitude | --yaw | --oblique | --window | --windows | --course | --cluttered] [--min-snap] [--gamma positive_weight [--optimize-times]] [--repair]\n";
        return 1;
    }
    // Illustrative Euclidean norm limits in m/s, m/s^2 and m/s^3.
    // Example vehicle: kg, N, N, radians and rad/s.
    const Quadrotor vehicle{1.0, 2.0, 18.0, std::acos(-1.0) / 6, 2.0};
    const MotionLimits limits = vehicle.constrain({10, 6, 20});

    // 6D (x, y, z, roll, pitch, yaw) INSAT search through a narrow window rotated 30 deg about z,
    // with zero hardcoded angle pruning (filtered purely by continuous-time ellipsoid clearance).
    if (oblique)
    {
        const Point s = oblique_center - 10.0 * oblique_normal;
        const Point g = oblique_center + 10.0 * oblique_normal;
        MatDf straight(3, 2);
        straight << s, g;
        FlightTiming level;
        level.samples.setZero(10, 2);
        level.samples(0, 1) = 2;
        if (Window::clearOblique(straight, level, oblique_center, oblique_yaw))
            return 6;
        std::cerr << "Oblique level traversal blocked: body width " << 2 * Window::radius
                  << " m, opening " << 2 * Window::half_width << " m (yaw_w = 30 deg)\n";

        const double ob_gamma = gamma > 0 ? gamma : 10.0;
        InsatPlanner planner({{"heuristic_weight", 2}, {"timeout", 5},
                              {"quintic", !use_min_snap}, {"min_snap", use_min_snap},
                              {"time_weight", ob_gamma}, {"optimize_times", optimize_times},
                              {"flight_spacing", 0.02}});
        planner.SetFlightLimits(limits);
        planner.SetFlightChecker([&](const MatDf& samples, const FlightTiming& flight) {
            return Window::clearOblique(samples, flight, oblique_center, oblique_yaw);
        });
        std::vector<ActionPtrType> actions;
        const double ob_angle = 12.0 * radians;
        for (int roll = -1; roll <= 1; ++roll)
            for (int pitch = -1; pitch <= 1; ++pitch)
                for (int yi = -1; yi <= 1; ++yi)
                    actions.push_back(std::make_shared<FlightAction>(
                        10.0 * oblique_normal, roll, pitch, true, g, ob_angle,
                        false, true, yi, yi * oblique_yaw, false, oblique_yaw));
        planner.SetActions(actions);
        planner.SetStateMapKeyGenerator([&](const StateVarsType& st) {
            const size_t xi = size_t(std::lround((position(st) - s).dot(oblique_normal) / 10.0) + 2);
            const size_t ri = size_t(1 + std::lround(st[3] / ob_angle));
            const size_t pi = size_t(1 + std::lround(st[4] / ob_angle));
            const size_t yi = size_t(1 + std::lround(st[5] / oblique_yaw));
            return ((xi * 3 + ri) * 3 + pi) * 3 + yi;
        });
        planner.SetEdgeKeyGenerator([](const EdgePtrType& edge) { return edge->edge_id_; });
        planner.SetHeuristicGenerator([g, ob_gamma, limits](const StateVarsType& st) {
            return ob_gamma * (g - position(st)).norm() / limits.speed;
        });
        planner.SetStartState({s.x(), s.y(), s.z(), 0.0, 0.0, 0.0});
        planner.SetLookaheadGoal({g.x(), g.y(), g.z(), 0.0, 0.0, 0.0});
        if (!planner.Plan())
        {
            std::cerr << "No feasible 6D oblique trajectory found\n";
            return 7;
        }
        auto trajectory = planner.getSolutionTraj();
        const auto& samples = trajectory.disc_traj_;
        const auto plan = planner.GetPlan();
        const auto stats = planner.GetStats();
        const auto& flight = planner.GetFlightTiming();
        if (!Window::clearOblique(samples, flight, oblique_center, oblique_yaw))
            return 7;
        if (use_min_snap && (!flight.is_min_snap || flight.max_c3_gap > 1e-6))
            return 10;
        const auto& via = plan.back().incoming_action_ptr_ ? plan.back() : plan[plan.size() - 2];
        const auto& data = flight.samples;
        double peak_rate = 0, peak_tilt = 0, min_thrust = DINF, max_thrust = 0;
        for (Eigen::Index i = 0; i < data.cols(); ++i)
        {
            const auto cmd = vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>(),
                                             via.state_[5], 0.0);
            const double tilt = std::acos(std::cos(cmd.roll) * std::cos(cmd.pitch));
            peak_tilt = std::max(peak_tilt, tilt);
            peak_rate = std::max(peak_rate, cmd.body_rate.norm());
            min_thrust = std::min(min_thrust, cmd.thrust);
            max_thrust = std::max(max_thrust, cmd.thrust);
        }
        Eigen::Index index = 0;
        (samples.colwise() - position(via.state_)).colwise().squaredNorm().minCoeff(&index);
        const auto mid_cmd = vehicle.command(data.col(index).segment<3>(4), data.col(index).tail<3>(),
                                             via.state_[5], 0.0);
        if (std::abs(mid_cmd.roll - via.state_[3]) > 1e-8 ||
            std::abs(mid_cmd.pitch - via.state_[4]) > 1e-8 ||
            std::abs(via.state_[5] - oblique_yaw) > 1e-8)
            return 5;
        if (peak_rate > vehicle.max_rate + 1e-9 || peak_tilt > vehicle.max_tilt + 1e-9 ||
            min_thrust < vehicle.min_thrust - 1e-9 || max_thrust > vehicle.max_thrust + 1e-9)
            return 4;
        std::cerr << "6D INSAT oblique window (" << (use_min_snap ? "MinSnap C^3" : "Quintic")
                  << ") | expansions = " << stats.num_state_expansions_
                  << " | C roll/pitch/yaw (deg) = " << mid_cmd.roll / radians << ", "
                  << mid_cmd.pitch / radians << ", " << via.state_[5] / radians
                  << " | Duration (s) = " << data(0, data.cols() - 1);
        if (use_min_snap)
            std::cerr << " | snap = " << flight.snap_integral << " | max C^3 gap = " << flight.max_c3_gap;
        std::cerr << " | Thrust (N) = [" << min_thrust << ", " << max_thrust
                  << "] | max tilt (deg) = " << peak_tilt / radians
                  << " | max body rate (rad/s) = " << peak_rate << '\n';
        std::cout << "t,x,y,z,vx,vy,vz,ax,ay,az,jx,jy,jz,roll,pitch,yaw,thrust,wx,wy,wz\n"
                  << std::setprecision(15);
        for (Eigen::Index i = 0; i < samples.cols(); ++i)
        {
            const auto cmd = vehicle.command(data.col(i).segment<3>(4), data.col(i).tail<3>(),
                                             via.state_[5], 0.0);
            std::cout << data(0, i) << ',' << samples(0, i) << ',' << samples(1, i) << ',' << samples(2, i);
            for (int row = 1; row < data.rows(); ++row)
                std::cout << ',' << data(row, i);
            std::cout << ',' << cmd.roll << ',' << cmd.pitch << ',' << via.state_[5]
                      << ',' << cmd.thrust << ',' << cmd.body_rate.x() << ',' << cmd.body_rate.y()
                      << ',' << cmd.body_rate.z() << '\n';
        }
        return 0;
    }

    const double spacing = cluttered ? 0.02 : (window ? 0.01 : 0.5);
    const double timeout_sec = optimize_times ? (cluttered ? 30.0 : 15.0) : (cluttered ? 15.0 : 5.0);
    InsatPlanner planner({{"heuristic_weight", cluttered ? 3.0 : 2.0}, {"timeout", timeout_sec},
                          {"quintic", !use_min_snap}, {"min_snap", use_min_snap},
                          {"repair_prefix", repair}, {"time_weight", gamma},
                          {"optimize_times", optimize_times}, {"parallel_windows", multiple},
                          {"multi_attitude", course || cluttered},
                          {"shortcut_ancestors", cluttered},
                          {"flight_spacing", spacing}});
    if (window)
    {
        // Compare a level traversal against the narrow opening.
        MatDf straight(3, 2);
        if (cluttered)
            straight << Point(25, 10, 7), goal;
        else
            straight << start, goal;
        FlightTiming level;
        level.samples.setZero(10, 2);
        level.samples(0, 1) = 2;
        if (clearWindows(straight, level))
            return 6;
        std::cerr << "Level traversal blocked: body width " << 2 * Window::radius
                  << " m, opening " << 2 * Window::half_width << " m" << std::endl;
        planner.SetFlightChecker(clearWindows);
    }
    std::vector<ActionPtrType> actions;
    const int range = attitude ? 1 : 0;
    if (course)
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

    planner.SetFlightLimits(limits);
    planner.SetActions(actions);
    planner.SetStateMapKeyGenerator([angle_step](const StateVarsType& s) {
        // Collision-free 7-bit lattice coordinate packing across [-16, 111].
        size_t key = (size_t(std::lround(s[0]) + 16) << 14) |
                     (size_t(std::lround(s[1]) + 16) << 7) |
                     size_t(std::lround(s[2]));
        for (size_t i = 3; i < s.size(); ++i)
            key = 3 * key + size_t(1 + std::lround(s[i] / angle_step));
        return key;
    });
    planner.SetEdgeKeyGenerator([](const EdgePtrType& edge) { return edge->edge_id_; });
    // The time term alone is bounded below by gamma * distance / maximum speed.
    planner.SetHeuristicGenerator([goal, gamma, limits](const StateVarsType& s) {
        const double distance = (goal - position(s)).norm();
        return gamma > 0 ? gamma * distance / limits.speed : distance;
    });
    auto initial = coordinates(start);
    auto target = coordinates(goal);
    if (attitude && !yaw_mode)
    {
        initial.resize(5, 0);
        target.resize(5, 0);
    }
    planner.SetStartState(initial);
    planner.SetLookaheadGoal(target);
    if (!planner.Plan())
    {
        std::cerr << "No feasible trajectory found\n";
        return 1;
    }

    auto trajectory = planner.getSolutionTraj();
    auto& samples = trajectory.disc_traj_;
    const auto plan = planner.GetPlan();
    const auto stats = planner.GetStats();
    const auto action = std::static_pointer_cast<FlightAction>(actions.front());
    const auto& flight = planner.GetFlightTiming();
    const double length = action->getCost(trajectory, 0);
    if (flight.samples.cols() == 0)
        return 2;
    const double expected = gamma > 0 ? flight.objective(gamma) : length;
    if (plan.size() < 2 || !action->isFeasible(samples, 0) ||
        samples.col(0) != start || samples.rightCols(1) != goal ||
        std::abs(expected - stats.path_cost_) > 1e-8)
        return 2;

    const auto& via = plan.back().incoming_action_ptr_ ? plan.back() : plan[plan.size() - 2];
    std::cerr << "C = " << position(via.state_).transpose()
              << " | expansions = " << stats.num_state_expansions_
              << " | length = " << length << '\n';
    if (gamma > 0)
        std::cerr << std::setprecision(12) << "gamma = " << gamma
                  << " | integrated squared jerk = " << flight.jerk_integral
                  << " | g(C) = " << flight.prefix_integral + gamma * flight.prefix_duration
                  << " | J = " << stats.path_cost_ << std::endl;
    if (optimize_times)
    {
        std::cerr << "Seed J = " << flight.seed_objective << " | segment durations (s) =";
        for (double duration : flight.segment_times)
            std::cerr << ' ' << duration;
        std::cerr << std::endl;
    }
    if (repair)
        std::cerr << "Parent prefix seed: " << (flight.repaired ? "accepted" : "cold fallback") << std::endl;
    if (window && !clearWindows(samples, flight))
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
    const auto& data = flight.samples;
    if (data.cols() != samples.cols() || !data.allFinite() ||
        flight.bounds.speed > limits.speed + 1e-9 ||
        flight.bounds.acceleration > limits.acceleration + 1e-9 ||
        flight.bounds.jerk > limits.jerk + 1e-9)
        return 3;
    std::cerr << "Duration (s) = " << data(0, data.cols() - 1)
              << " | initial time scale = " << flight.stretch
              << " | speed, acceleration, jerk bounds = " << flight.bounds.speed << ", "
              << flight.bounds.acceleration << ", " << flight.bounds.jerk << '\n';
    std::vector<FlightCommand> controls;
    std::vector<double> yaws(data.cols(), 0.0);
    controls.reserve(data.cols());
    double peak_rate = 0, peak_tilt = 0, min_thrust = DINF, max_thrust = 0;
    const double total_T = data(0, data.cols() - 1);
    const double target_yaw = 45.0 * radians;
    for (Eigen::Index i = 0; i < data.cols(); ++i)
    {
        double yaw = 0.0, yaw_rate = 0.0;
        if (yaw_mode && total_T > 0.0)
        {
            const double u = data(0, i) / total_T;
            const double u2 = u * u, u3 = u2 * u;
            yaw = target_yaw * (10.0 * u3 - 15.0 * u3 * u + 6.0 * u3 * u2);
            yaw_rate = target_yaw * (30.0 * u2 - 60.0 * u3 + 30.0 * u3 * u) / total_T;
        }
        yaws[i] = yaw;
        const auto control = yaw_mode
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
            std::abs(controls[index].pitch - via.state_[4]) > 1e-8)
            return 5;
        std::cerr << "Verified C roll/pitch (deg) = " << via.state_[3] / radians
                  << ", " << via.state_[4] / radians << std::endl;
    }
    if (multiple)
    {
        for (double x : {Window::spacing, 2 * Window::spacing})
        {
            Eigen::Index index;
            if ((samples.row(0).array() - x).abs().minCoeff(&index) > 1e-8)
                return 8;
            const auto crossing = std::find_if(plan.begin(), plan.end(),
                [x](const auto& entry) { return entry.state_[0] == x; });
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
    std::cout << (timed ? "t,x,y,z,vx,vy,vz,ax,ay,az,jx,jy,jz" : "x,y,z");
    if (commands)
        std::cout << ",roll,pitch,yaw,thrust,wx,wy,wz";
    std::cout << '\n' << std::setprecision(15);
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
            const auto& control = controls[i];
            std::cout << ',' << control.roll << ',' << control.pitch << ',' << yaws[i] << ',' << control.thrust
                      << ',' << control.body_rate.x() << ',' << control.body_rate.y()
                      << ',' << control.body_rate.z();
        }
        std::cout << '\n';
    }
}
