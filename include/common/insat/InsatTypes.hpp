//
// Created by gaussian on 2/17/23.
//

#ifndef INSATTYPES_HPP
#define INSATTYPES_HPP

#ifndef INSAT_2D_ONLY
#include <drake/planning/trajectory_optimization/kinematic_trajectory_optimization.h>
#include <drake/solvers/solve.h>
#endif

#include <common/EigenTypes.h>
#include <vector>

namespace ps
{

    struct InsatParams
    {
        InsatParams(int lowD_dims, int fullD_dims_, int aux_dims) : lowD_dims_(lowD_dims),
                                                                    fullD_dims_(fullD_dims_),
                                                                    aux_dims_(aux_dims) {}

        int lowD_dims_ = 6;
        int fullD_dims_ = 12;
        int aux_dims_ = 6;
    };

    struct DummyTraj
    {
        MatDf disc_traj_;
        std::vector<double> prefix_times;
        std::vector<Eigen::Vector3d> prefix_velocities;

        long size() const { return disc_traj_.size(); }
        bool isValid() const { return disc_traj_.cols() >= 2; }
    };

#ifndef INSAT_2D_ONLY
    struct BSplineTraj
    {
        typedef drake::solvers::MathematicalProgramResult OptResultType;
        typedef drake::trajectories::BsplineTrajectory<double> TrajInstanceType;

        inline long size() const {return disc_traj_.size();}
        inline bool isValid() const {return result_.is_success();}

        OptResultType result_;
        TrajInstanceType traj_;
        MatDf disc_traj_;
        std::vector<double> prefix_times;
        std::vector<Eigen::Vector3d> prefix_velocities;

        std::string story_;
    };
#endif

}


#endif //INSATTYPES_HPP
