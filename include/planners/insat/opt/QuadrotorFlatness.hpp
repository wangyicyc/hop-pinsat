#pragma once

#include <planners/insat/opt/MinSnapPath.hpp>

namespace ps
{
    // World z points up. Body z is the thrust direction, with fixed ZYX yaw = 0.
    struct FlightCommand
    {
        double roll;
        double pitch;
        double thrust;
        Eigen::Vector3d body_rate;
    };

    struct Quadrotor
    {
        static constexpr double gravity = 9.81;
        double mass;
        double min_thrust;
        double max_thrust;
        double max_tilt;
        double max_rate;

        // Conservative continuous-time bounds for the polynomial time scaler.
        MotionLimits constrain(MotionLimits limits) const
        {
            if (!(mass > 0 && min_thrust >= 0 && min_thrust < mass * gravity &&
                  max_thrust > mass * gravity && max_tilt > 0 &&
                  max_tilt < std::acos(0.0) && max_rate > 0))
                throw std::invalid_argument("Expected upright flight limits permitting hover");

            // a + g e_z lies in a ball of radius A about g e_z. Its maximum
            // angle to vertical is asin(A/g), and its norm lies in [g-A,g+A].
            limits.acceleration = std::min({limits.acceleration, gravity - min_thrust / mass,
                max_thrust / mass - gravity, gravity * std::sin(max_tilt)});
            // For zero yaw, |omega| <= |jerk| / hypot(ax, az + g).
            limits.jerk = std::min(limits.jerk, max_rate * (gravity - limits.acceleration));
            return limits;
        }

        // Choose the minimum-norm acceleration among thrusts along the requested body z.
        static Eigen::Vector3d waypointAcceleration(double roll, double pitch, double yaw = 0.0)
        {
            const Eigen::Vector3d axis_local(std::sin(pitch) * std::cos(roll), -std::sin(roll),
                                             std::cos(pitch) * std::cos(roll));
            const double cy = std::cos(yaw), sy = std::sin(yaw);
            const Eigen::Vector3d axis(cy * axis_local.x() - sy * axis_local.y(),
                                       sy * axis_local.x() + cy * axis_local.y(),
                                       axis_local.z());
            return gravity * (axis.z() * axis - Eigen::Vector3d::UnitZ());
        }

        // General ZYX flatness mapping for arbitrary yaw and yaw_rate.
        FlightCommand command(const Eigen::Vector3d& acceleration, const Eigen::Vector3d& jerk,
                              double yaw, double yaw_rate) const
        {
            const Eigen::Vector3d force = acceleration + gravity * Eigen::Vector3d::UnitZ();
            if (!force.allFinite() || !jerk.allFinite() || !std::isfinite(yaw) ||
                !std::isfinite(yaw_rate) || force.z() <= 0)
                throw std::domain_error("Flatness mapping requires finite upright thrust");

            const double force_norm = force.norm();
            const Eigen::Vector3d z_b = force / force_norm;
            const double cy = std::cos(yaw), sy = std::sin(yaw);
            const Eigen::Vector3d x_c(cy, sy, 0.0);
            const Eigen::Vector3d x_c_dot(-sy * yaw_rate, cy * yaw_rate, 0.0);

            const Eigen::Vector3d cross_zx = z_b.cross(x_c);
            const double cross_norm = cross_zx.norm();
            if (cross_norm <= 1e-9)
                throw std::domain_error("Flatness mapping singular for vertical yaw reference");
            const Eigen::Vector3d y_b = cross_zx / cross_norm;
            const Eigen::Vector3d x_b = y_b.cross(z_b);

            // ZYX Euler angles matching R = [x_b, y_b, z_b].
            const double roll = std::asin(std::clamp(-z_b.dot(Eigen::Vector3d(-sy, cy, 0.0)), -1.0, 1.0));
            const double pitch = std::atan2(z_b.dot(x_c), z_b.z());

            const Eigen::Vector3d z_b_dot = (jerk - z_b.dot(jerk) * z_b) / force_norm;
            const double wx = -z_b_dot.dot(y_b);
            const double wy = z_b_dot.dot(x_b);
            // From d/dt (y_b . x_c) = 0 with y_b_dot = omega x y_b = wz x_b - wx z_b.
            const double wz = (wx * z_b.dot(x_c) - y_b.dot(x_c_dot)) / x_b.dot(x_c);

            return {roll, pitch, mass * force_norm, {wx, wy, wz}};
        }

        FlightCommand command(const Eigen::Vector3d& acceleration, const Eigen::Vector3d& jerk) const
        {
            const Eigen::Vector3d force = acceleration + gravity * Eigen::Vector3d::UnitZ();
            if (!force.allFinite() || !jerk.allFinite() || force.z() <= 0)
                throw std::domain_error("Flatness mapping requires finite upright thrust");

            const double horizontal_axis = std::hypot(force.x(), force.z());
            const double roll = std::atan2(-force.y(), horizontal_axis);
            const double pitch = std::atan2(force.x(), force.z());
            const double axis_rate = (force.x() * jerk.x() + force.z() * jerk.z()) / horizontal_axis;
            const double roll_rate = (force.y() * axis_rate - horizontal_axis * jerk.y()) / force.squaredNorm();
            const double pitch_rate = (force.z() * jerk.x() - force.x() * jerk.z()) /
                                      (horizontal_axis * horizontal_axis);
            // ZYX Euler rates to body rates. Constant yaw still permits a body-z component.
            return {roll, pitch, mass * force.norm(),
                    {roll_rate, pitch_rate * std::cos(roll), -pitch_rate * std::sin(roll)}};
        }
    };
}
