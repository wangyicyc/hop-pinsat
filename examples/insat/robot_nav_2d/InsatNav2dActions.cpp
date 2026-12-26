#include <iostream>
#include <cmath>
#ifndef INSAT_2D_ONLY
#include <sbpl/utils/utils.h>
#endif
#include "InsatNav2dActions.hpp"

namespace ps
{
    InsatNav2dAction::InsatNav2dAction(const std::string &type,
                                       ParamsType params,
                                       std::vector<std::vector<int>> &map,
                                       OptVecPtrType &opt,
                                       bool is_expensive) : InsatAction(type, params, is_expensive),
                                                            map_(map),
                                                            opt_(opt)
    {
    }

    bool InsatNav2dAction::CheckPreconditions(const StateVarsType &state)
    {
        return true;
    }

    ActionSuccessor InsatNav2dAction::GetSuccessor(const StateVarsType &state_vars, int thread_id)
    {
        // Store the candidate successor position while sampling this directional move.
        std::vector<double> next_state_vars(2, 0);
        // Check every sampled position along the configured action length.
        for (int i = 0; i < Action::params_["length"]; ++i)
        {
            // Apply this action's direction to the current state's x and y coordinates.
            next_state_vars[0] = state_vars[0] + i * move_dir_[0];
            next_state_vars[1] = state_vars[1] + i * move_dir_[1];

            int x_limit = map_.size();
            int y_limit = map_[0].size();
            bool in_range = inRange(next_state_vars[0], next_state_vars[1]);

            // Reject the action if any sampled position leaves the map.
            if (!in_range)
                return ActionSuccessor(false, {make_pair(StateVarsType(), -DINF)});

            bool is_collision = false;

            // Check the robot's footprint at this position against map boundaries and obstacles.
            auto footprint = getFootPrintRectangular(next_state_vars[0], next_state_vars[1], params_["footprint_size"]);

            for (auto &cell : footprint)
            {
                if (!isValidCell(cell.first, cell.second))
                    return ActionSuccessor(false, {make_pair(StateVarsType(), -DINF)});
            }
        }

        // Use the Euclidean distance from the current state to the final sampled position as the action cost.
        double cost = pow(pow((next_state_vars[0] - state_vars[0]), 2) + pow((next_state_vars[1] - state_vars[1]), 2), 0.5);
        ;
        // Return the valid successor state and its transition cost.
        return ActionSuccessor(true, {make_pair(next_state_vars, cost)});
    }

    ActionSuccessor InsatNav2dAction::GetSuccessorLazy(const StateVarsType &state_vars, int thread_id)
    {
        std::vector<double> final_state_vars(3, 0);
        final_state_vars[0] = state_vars[0] + (params_["length"] - 1) * move_dir_[0];
        final_state_vars[1] = state_vars[1] + (params_["length"] - 1) * move_dir_[1];
        final_state_vars[2] = state_vars[2];

        int x_limit = map_.size();
        int y_limit = map_[0].size();
        bool in_range = inRange(final_state_vars[0], final_state_vars[1]);

        if (!in_range)
            return ActionSuccessor(false, {make_pair(StateVarsType(), -DINF)});

        bool is_collision = false;

        auto footprint = getFootPrintRectangular(final_state_vars[0], final_state_vars[1], params_["footprint_size"]);

        for (auto &cell : footprint)
        {
            if (!isValidCell(cell.first, cell.second))
                return ActionSuccessor(false, {make_pair(StateVarsType(), -DINF)});
        }

        double cost = pow(pow((final_state_vars[0] - state_vars[0]), 2) + pow((final_state_vars[1] - state_vars[1]), 2), 0.5);
        ;
        return ActionSuccessor(true, {make_pair(final_state_vars, cost)});
    }

    ActionSuccessor InsatNav2dAction::Evaluate(const StateVarsType &parent_state_vars, const StateVarsType &child_state_vars, int thread_id)
    {
        return GetSuccessor(parent_state_vars, thread_id);
    }

    bool InsatNav2dAction::isValidCell(int x, int y) const
    {
        int x_limit = map_.size();
        int y_limit = map_[0].size();

        return ((x >= 0) && (x < x_limit) &&
                (y >= 0) && (y < y_limit) &&
                (map_[round(x)][round(y)] == 0));
    }

    bool InsatNav2dAction::inRange(int x, int y)
    {
        int x_limit = map_.size();
        int y_limit = map_[0].size();

        return ((x >= 0) && (x < x_limit) &&
                (y >= 0) && (y < y_limit));
    }

    std::vector<std::pair<int, int>> InsatNav2dAction::getFootPrintRectangular(int x, int y, int footprint_size)
    {
        if (footprint_size == 0)
            return {{x, y}};
        std::vector<std::pair<int, int>> footprint;

#ifdef INSAT_2D_ONLY
        // The navigation example uses an axis-aligned square on a unit grid.
        for (int dx = -footprint_size; dx <= footprint_size; ++dx)
            for (int dy = -footprint_size; dy <= footprint_size; ++dy)
                footprint.emplace_back(x + dx, y + dy);
#else
        if (params_["cache_footprint"])
        {

            lock_.lock();
            footprint = footprint_;
            lock_.unlock();

            if (footprint.size() == 0)
            {
                // sbpl's footprint calculation method
                std::vector<sbpl_2Dpt_t> polygon;
                std::set<sbpl_2Dcell_t> cells;

                // sbpl's footprint function takes in (x,y) world coordinates not cells
                polygon.push_back(sbpl_2Dpt_t(footprint_size, footprint_size));
                polygon.push_back(sbpl_2Dpt_t(footprint_size, -footprint_size));
                polygon.push_back(sbpl_2Dpt_t(-footprint_size, -footprint_size));
                polygon.push_back(sbpl_2Dpt_t(-footprint_size, footprint_size));

                sbpl_xy_theta_pt_t pose(0, 0, 0);
                get_2d_footprint_cells(polygon, &cells, pose, 1);

                for (auto cell : cells)
                {
                    footprint.push_back(std::pair<int, int>(cell.x, cell.y));
                }

                lock_.lock();
                footprint_ = footprint;
                lock_.unlock();
            }

            for (auto &coord : footprint)
            {
                coord.first += x;
                coord.second += y;
            }
        }
        else
        {
            // sbpl's footprint calculation method
            std::vector<sbpl_2Dpt_t> polygon;
            std::set<sbpl_2Dcell_t> cells;

            // sbpl's footprint function takes in (x,y) world coordinates not cells
            polygon.push_back(sbpl_2Dpt_t(footprint_size, footprint_size));
            polygon.push_back(sbpl_2Dpt_t(footprint_size, -footprint_size));
            polygon.push_back(sbpl_2Dpt_t(-footprint_size, -footprint_size));
            polygon.push_back(sbpl_2Dpt_t(-footprint_size, footprint_size));

            sbpl_xy_theta_pt_t pose(x, y, 0);
            get_2d_footprint_cells(polygon, &cells, pose, 1);

            for (auto cell : cells)
            {
                footprint.push_back(std::pair<int, int>(cell.x, cell.y));
            }
        }

#endif
        return footprint;
    }

    // INSAT
    void InsatNav2dAction::setOpt(OptVecPtrType &opt)
    {
        opt_ = opt;
    }

    bool InsatNav2dAction::isFeasible(MatDf &traj, int thread_id) const
    {
        bool feas = true;
        for (int i = 0; i < traj.cols(); ++i)
        {
            double x = traj.col(i)(0);
            double y = traj.col(i)(1);

            if (!isValidCell(x, y))
            {
                feas = false;
                break;
            }
        }
        return feas;
    }

    TrajType InsatNav2dAction::optimize(const StateVarsType &s1,
                                        const StateVarsType &s2,
                                        int thread_id) const
    {
        // Map the start and goal state arrays to Eigen vectors without copying their data.
        Eigen::Map<const VecDf> p1(&s1[0], s1.size());
        Eigen::Map<const VecDf> p2(&s2[0], s2.size());

        // Reject blocked repair attempts before allocating a dense trajectory matrix.
        if (params_.at("footprint_size") == 0)
        {
            // Sample the straight segment densely enough to catch map obstacles between the endpoints.
            const auto delta = p2 - p1;
            const int steps = std::max(1, static_cast<int>(std::ceil(2 * delta.norm())));
            for (int i = 0; i <= steps; ++i)
            {
                const auto point = p1 + delta * (static_cast<double>(i) / steps);
                // Reject this segment if a sampled point is outside the map or lies in an obstacle.
                if (point[0] < 0 || point[1] < 0 || !isValidCell(point[0], point[1]))
                    return TrajType();
            }
        }
        // Generate and feasibility-check the straight trajectory using the configured optimizer.
        return (*opt_)[thread_id].optimize(this, p1, p2, thread_id);
    }

    TrajType InsatNav2dAction::warmOptimize(const TrajType &t1,
                                            const TrajType &t2,
                                            int thread_id) const
    {
        return (*opt_)[thread_id].warmOptimize(this, t1, t2, thread_id);
    }

    TrajType InsatNav2dAction::warmOptimize(const TrajType &t, int thread_id) const
    {
        return (*opt_)[thread_id].warmOptimize(this, t, thread_id);
    }

    double InsatNav2dAction::getCost(const TrajType &traj, int thread_id) const
    {
        return (*opt_)[thread_id].calculateCost(traj);
    }

}
