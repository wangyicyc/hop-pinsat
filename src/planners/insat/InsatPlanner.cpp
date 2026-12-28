/*
 * Copyright (c) 2023, Ramkumar Natarajan
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *     * Redistributions of source code must retain the above copyright
 *       notice, this list of conditions and the following disclaimer.
 *     * Redistributions in binary form must reproduce the above copyright
 *       notice, this list of conditions and the following disclaimer in the
 *       documentation and/or other materials provided with the distribution.
 *     * Neither the name of the Carnegie Mellon University nor the names of its
 *       contributors may be used to endorse or promote products derived from
 *       this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE
 * LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
 * POSSIBILITY OF SUCH DAMAGE.
 */
/*!
 * \file   InsatPlanner.cpp
 * \author Ramkumar Natarajan (rnataraj@cs.cmu.edu)
 * \date   2/26/23
 */

#include <planners/insat/InsatPlanner.hpp>
#include <planners/insat/opt/QuadrotorFlatness.hpp>
#include <planners/insat/opt/MinSnapPath.hpp>
#include <type_traits>

namespace ps
{

    InsatPlanner::InsatPlanner(ParamsType planner_params) : Planner(planner_params)
    {
        if (planner_params.find("adaptive_opt") == planner_params.end())
        {
            planner_params["adaptive_opt"] = false;
        }
    }

    void InsatPlanner::SetStartState(const StateVarsType &state_vars)
    {
        start_state_ptr_ = constructInsatState(state_vars);
    }

    bool InsatPlanner::Plan()
    {
        // Reset per-run data and add the start state to the open list.
        initialize();
        const bool lookahead = !lookahead_goal_.empty();
        if (planner_params_["time_weight"] > 0 && lookahead_goal_.size() < 5)
            throw std::invalid_argument("Smoothness-time scoring requires a 5D or 6D lookahead goal");
        if (lookahead_goal_.size() >= 5 &&
            (!flight_limits_ || (!planner_params_["quintic"] && !planner_params_["min_snap"])))
            throw std::invalid_argument("Attitude search requires quintic or min_snap trajectories and flight limits");
        if (lookahead)
        {
            soln_traj_ = TrajType();
            lookahead_cost_ = DINF;
            lookahead_parent_ = nullptr;
            flight_timing_ = {};
        }
        // Start measuring the search runtime.
        startTimer();
        // Search while there are candidate states and the timeout has not expired.
        while (!insat_state_open_list_.empty() && !checkTimeout())
        {
            // Select and remove the current minimum-priority state.
            auto state_ptr = insat_state_open_list_.min();
            insat_state_open_list_.pop();

            // Check the goal condition registered by the caller.
            // In robot_nav_2d, this is true when the state's distance to the goal is less than the configured action length.
            if (lookahead ? state_ptr->GetStateVars() == lookahead_goal_ : isGoalState(state_ptr))
            {
                // Measure elapsed search time in nanoseconds.
                auto t_end = std::chrono::steady_clock::now();
                double t_elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_end - t_start_).count();
                // Save the reached goal state for plan and statistics access.
                goal_state_ptr_ = state_ptr;

                if (lookahead && lookahead_parent_)
                {
                    StatePtrType parent = lookahead_parent_;
                    Planner::constructPlan(parent);
                    plan_.emplace_back(lookahead_waypoint_, lookahead_action_,
                                       lookahead_prefix_cost_ - lookahead_parent_->GetGValue());
                    if (lookahead_waypoint_ != lookahead_goal_)
                        plan_.emplace_back(lookahead_goal_, nullptr, lookahead_cost_ - lookahead_prefix_cost_);
                    planner_stats_.path_cost_ = lookahead_cost_;
                    planner_stats_.path_length_ = plan_.size();
                }
                else
                {
                    // Reconstruct the path from the goal state back to the start.
                    constructPlan(state_ptr);
                }
                // Store total runtime in seconds.
                planner_stats_.total_time_ = 1e-9 * t_elapsed;
                // Clear remaining search data before returning success.
                exit();
                return true;
            }

            // Expand this non-goal state and evaluate its available actions.
            expandState(state_ptr);
        }

        // The search ended because the open list was exhausted or the timeout was reached.
        // Record the elapsed runtime before returning without a solution.
        auto t_end = std::chrono::steady_clock::now();
        double t_elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(t_end - t_start_).count();
        planner_stats_.total_time_ = 1e-9 * t_elapsed;
        if (lookahead)
            exit();
        return false;
    }

    TrajType InsatPlanner::getSolutionTraj()
    {
        return soln_traj_;
    }

    void InsatPlanner::initialize()
    {

        plan_.clear();

        // Initialize planner stats
        planner_stats_ = PlannerStats();

        // Initialize start state
        start_state_ptr_->SetGValue(0);
        start_state_ptr_->SetHValue(computeHeuristic(start_state_ptr_));

        // Reset goal state
        goal_state_ptr_ = NULL;

        // Reset state
        planner_stats_ = PlannerStats();

        // Reset h_min
        h_val_min_ = DINF;

        planner_stats_.num_jobs_per_thread_.resize(1, 0);
        // Initialize open list
        start_state_ptr_->SetFValue(start_state_ptr_->GetGValue() + heuristic_w_ * start_state_ptr_->GetHValue());
        insat_state_open_list_.push(start_state_ptr_);

        constructInsatActions();
    }

    std::vector<InsatStatePtrType>
    InsatPlanner::getStateAncestors(const InsatStatePtrType state_ptr, bool reverse) const
    {
        // Start with the requested state; it is included in the returned ancestor chain.
        std::vector<InsatStatePtrType> ancestors;
        ancestors.push_back(state_ptr);

        // Follow incoming INSAT edges through their low-dimensional parents until reaching the start.
        auto bp = state_ptr->GetIncomingInsatEdgePtr();
        while (bp)
        {
            ancestors.push_back(bp->lowD_parent_state_ptr_);
            bp = bp->lowD_parent_state_ptr_->GetIncomingInsatEdgePtr();
        }

        // Reverse the chain when callers need start-to-current order instead of current-to-start.
        if (reverse)
        {
            std::reverse(ancestors.begin(), ancestors.end());
        }
        return ancestors;
    }

    void InsatPlanner::expandState(InsatStatePtrType state_ptr)
    {
        /*
         * Expand a state selected from the open list. Evaluate its applicable actions
         * and pass their successor results to updateState for trajectory-based updates.
         */

        if (VERBOSE)
            state_ptr->Print("Expanding");
        planner_stats_.num_state_expansions_++;

        // Mark this state as visited so later successor updates skip it.
        state_ptr->SetVisited();

        // Follow the discrete parent links from this state back to the start.
        auto ancestors = getStateAncestors(state_ptr);

        for (auto &action_ptr : insat_actions_ptrs_) // Try each available INSAT action from the current state.
        {
            // Evaluate actions whose preconditions hold at the current state.
            if (action_ptr->CheckPreconditions(state_ptr->GetStateVars()))
            {
                // Try the discrete action and obtain its successor result.
                // GetStateVars() supplies the current state;
                // GetSuccessor() applies this action and returns its successor result.
                auto action_successor = action_ptr->GetSuccessor(state_ptr->GetStateVars());
                // For a successful action, try a trajectory update using the ancestor chain.
                updateState(state_ptr, ancestors, action_ptr, action_successor);
            }
        }
    }

    InsatPlanner::PinsatBranchResult InsatPlanner::evaluatePinsatBranch(
    const std::vector<StateVarsType>& chain,
    const InsatActionPtrType& action,
    int thread_id,
    const std::vector<double>& parent_prefix_times,
    const std::vector<Eigen::Vector3d>& parent_prefix_velocities) const
{
    PinsatBranchResult out;
    if (chain.size() < 2 || lookahead_goal_.empty() || !flight_limits_.has_value())
        return out;

    const auto it_gamma = planner_params_.find("time_weight");
    const double gamma = it_gamma != planner_params_.end() ? it_gamma->second : 0.0;
    const auto it_snap = planner_params_.find("min_snap");
    const bool use_min_snap = it_snap != planner_params_.end() && it_snap->second > 0.0;
    const auto it_hop = planner_params_.find("hop_time");
    const bool use_hop = it_hop != planner_params_.end() && it_hop->second > 0.0;
    const auto it_spacing = planner_params_.find("flight_spacing");
    const double resolution = it_spacing != planner_params_.end() && it_spacing->second > 0.0
                                  ? it_spacing->second
                                  : 0.5;
    const auto it_short = planner_params_.find("shortcut_ancestors");
    const bool do_shortcut = it_short != planner_params_.end() && it_short->second > 0.0;

    // Optional greedy shortcutting over zero-attitude intermediate 3D waypoints.
    std::vector<StateVarsType> selected;
    if (do_shortcut && chain.size() > 2)
    {
        size_t cur = 0;
        selected.push_back(chain.front());
        while (cur + 1 < chain.size())
        {
            size_t best_next = cur + 1;
            for (size_t probe = cur + 1; probe < chain.size(); ++probe)
            {
                if (probe > cur + 1)
                {
                    const auto& prev = chain[probe - 1];
                    if (prev.size() >= 5 && (std::abs(prev[3]) > 1e-9 || std::abs(prev[4]) > 1e-9))
                        break;
                }
                if (action->optimize(chain[cur], chain[probe], thread_id).disc_traj_.cols() > 0)
                    best_next = probe;
            }
            selected.push_back(chain[best_next]);
            cur = best_next;
        }
    }
    else
    {
        selected = chain;
    }

    const StateVarsType& next = selected.back();
    const Eigen::Vector3d waypoint(next[0], next[1], next[2]);
    const Eigen::Vector3d goal(lookahead_goal_[0], lookahead_goal_[1], lookahead_goal_[2]);
    const double next_roll = next.size() >= 5 ? next[3] : 0.0;
    const double next_pitch = next.size() >= 5 ? next[4] : 0.0;
    const double next_yaw = next.size() >= 6 ? next[5] : 0.0;
    const Eigen::Vector3d acceleration = Quadrotor::waypointAcceleration(next_roll, next_pitch, next_yaw);

    std::vector<Eigen::Vector3d> positions, accelerations;
    std::vector<double> yaws;
    positions.reserve(selected.size() + 1);
    accelerations.reserve(selected.size() + 1);
    yaws.reserve(selected.size() + 1);
    for (const auto& pose : selected)
    {
        positions.emplace_back(pose[0], pose[1], pose[2]);
        const double pr = pose.size() >= 5 ? pose[3] : 0.0;
        const double pp = pose.size() >= 5 ? pose[4] : 0.0;
        const double py = pose.size() >= 6 ? pose[5] : 0.0;
        accelerations.push_back(Quadrotor::waypointAcceleration(pr, pp, py));
        yaws.push_back(py);
    }
    const size_t candidate = positions.size() - 1;
    if ((goal - waypoint).norm() > 1e-9)
    {
        positions.emplace_back(goal[0], goal[1], goal[2]);
        accelerations.push_back(Eigen::Vector3d::Zero());
        yaws.push_back(lookahead_goal_.size() >= 6 ? lookahead_goal_[5] : 0.0);
    }

    const auto feasible = [&](MatDf& points) { return action->isFeasible(points, thread_id); };

    auto solveWith = [&](auto path_tag) {
        using Path3 = typename decltype(path_tag)::type;
        Path3 joint(positions, accelerations, candidate, resolution, true, yaws, true);
        joint.setHopTimeAllocation(use_hop, gamma);

        Eigen::Index via = 0;
        FlightTiming timing;
        MatDf full_pts;
        bool sampled_full = false;
        bool complete = false;
        // Paper-style prefix reuse: try warm-starting from the parent's cached prefix
        // (prefix_times, prefix_velocities), only allocating new tail durations via HOP.
        if (!do_shortcut && !parent_prefix_times.empty() && parent_prefix_times.size() < positions.size())
        {
            sampled_full = joint.sampleWithPrefixWarmStart(
                parent_prefix_times, parent_prefix_velocities, acceleration, feasible,
                full_pts, via, flight_limits_.value(), timing, next_yaw);
            complete = sampled_full && (!flight_checker_ || flight_checker_(full_pts, timing));
        }
        // Fallback to cold full-chain solve if warm-start failed or was unavailable.
        if (!complete)
        {
            timing.repaired = false;
            sampled_full = joint.sampleConstrained(acceleration, feasible, full_pts, via,
                                                   flight_limits_.value(), timing, next_yaw);
            complete = sampled_full && (!flight_checker_ || flight_checker_(full_pts, timing));
        }
        if (complete)
        {
            out.complete = true;
            out.prefix_valid = true;
            out.full_traj.disc_traj_ = full_pts;
            out.prefix_traj.disc_traj_ = full_pts.leftCols(via + 1);
            if (timing.segment_times.size() >= candidate)
                out.prefix_traj.prefix_times.assign(timing.segment_times.begin(),
                                                    timing.segment_times.begin() + candidate);
            if (timing.knot_velocities.size() >= candidate + 1)
                out.prefix_traj.prefix_velocities.assign(timing.knot_velocities.begin(),
                                                         timing.knot_velocities.begin() + candidate + 1);
            out.full_timing = std::move(timing);
            out.full_cost = gamma > 0.0 ? out.full_timing.objective(gamma) : action->getCost(out.full_traj, thread_id);
            out.prefix_cost = gamma > 0.0
                                  ? out.full_timing.prefix_integral + gamma * out.full_timing.prefix_duration
                                  : action->getCost(out.prefix_traj, thread_id);
            return;
        }
        if ((goal - waypoint).norm() <= 1e-9)
            return;

        if (sampled_full)
        {
            MatDf pre_pts = full_pts.leftCols(via + 1);
            FlightTiming pre_timing = timing;
            pre_timing.samples.conservativeResize(Eigen::NoChange, via + 1);
            if (!flight_checker_ || flight_checker_(pre_pts, pre_timing))
            {
                out.prefix_valid = true;
                out.prefix_traj.disc_traj_ = std::move(pre_pts);
                if (pre_timing.segment_times.size() >= candidate)
                    out.prefix_traj.prefix_times.assign(pre_timing.segment_times.begin(),
                                                        pre_timing.segment_times.begin() + candidate);
                if (pre_timing.knot_velocities.size() >= candidate + 1)
                    out.prefix_traj.prefix_velocities.assign(pre_timing.knot_velocities.begin(),
                                                             pre_timing.knot_velocities.begin() + candidate + 1);
                out.prefix_cost = gamma > 0.0
                                      ? pre_timing.prefix_integral + gamma * pre_timing.prefix_duration
                                      : action->getCost(out.prefix_traj, thread_id);
                return;
            }
        }

        // Solve prefix S -> ... -> C alone as fallback so search can expand through C.
        positions.resize(candidate + 1);
        accelerations.resize(candidate + 1);
        yaws.resize(candidate + 1);
        Path3 partial(positions, accelerations, candidate, resolution, true, yaws, true);
        partial.setHopTimeAllocation(use_hop, gamma);
        MatDf pre_pts;
        FlightTiming pre_timing;
        if (partial.sampleConstrained(acceleration, feasible, pre_pts, via,
                                      flight_limits_.value(), pre_timing, next_yaw) &&
            (!flight_checker_ || flight_checker_(pre_pts, pre_timing)))
        {
            out.prefix_valid = true;
            out.prefix_traj.disc_traj_ = std::move(pre_pts);
            if (pre_timing.segment_times.size() >= candidate)
                out.prefix_traj.prefix_times.assign(pre_timing.segment_times.begin(),
                                                    pre_timing.segment_times.begin() + candidate);
            if (pre_timing.knot_velocities.size() >= candidate + 1)
                out.prefix_traj.prefix_velocities.assign(pre_timing.knot_velocities.begin(),
                                                         pre_timing.knot_velocities.begin() + candidate + 1);
            out.prefix_cost = gamma > 0.0
                                  ? pre_timing.prefix_integral + gamma * pre_timing.prefix_duration
                                  : action->getCost(out.prefix_traj, thread_id);
        }
    };

    struct MTag { using type = MinSnapPath<3>; };
    solveWith(MTag{});
    return out;
}

TrajType InsatPlanner::generateLookaheadPrefix(InsatStatePtrType state, InsatStatePtrType successor,
                                                   const InsatActionPtrType &action, double &prefix_cost)
    {
        /*
         * Core INSAT lookahead step: given a candidate successor C proposed from `state`,
         * jointly optimize a trajectory S -> ... -> C -> G (using Quintic or MinSnap C^3).
         *
         * Flow (division of responsibilities):
         *   - Step 1 (geometry only) : Build a collision-free seed prefix S -> C
         *                              (direct line, or splice from parent trajectory + relax toward chord).
         *   - Step 2 (core traj gen) : Two core calls inside Branch 2A (5D/6D quadrotor):
         *       (1) sampleConstrained() -- generate collision-free Quintic/MinSnap trajectory
         *                                  with locked waypoint attitudes & dynamic bounds.
         *       (2) refine()            -- optimize segment durations T_k to minimize J
         *                                  (currently log-duration search; natural hook for HOP).
         *       If the tail C -> G fails, fall back to a feasible prefix S -> ... -> C without updating G.
         *   - Step 3 (scoring & OPEN): Compute full_cost (J when gamma > 0, else path length). If it
         *                              beats lookahead_cost_, save it and push/decrease the goal in OPEN
         *                              with f = g = full_cost.
         *
         * Output:
         *   - prefix_cost (out-param): cost of the S -> C prefix, used by updateState() as g(C).
         *   - return value           : sampled S -> C prefix trajectory (empty if infeasible).
         */
        // =========================================================================
        // Step 1: Build a collision-free geometric seed prefix S -> C.
        // =========================================================================
        // First try the direct straight segment from global start S to candidate C.
        const auto &next = successor->GetStateVars();
        TrajType prefix = action->optimize(start_state_ptr_->GetStateVars(), next);
        auto *parent_edge = state->GetIncomingInsatEdgePtr();

        // If the direct line S -> C hits an obstacle,
        // repair it by splicing from a sampled waypoint along the parent's already-feasible trajectory
        // (S -> ... -> B -> C).
        // cols() is the number of discrete trajectory samples (columns).
        // zero means the direct S -> C path is infeasible.
        if (prefix.disc_traj_.cols() == 0 && parent_edge)
        {
            const auto parent = parent_edge->GetTraj();
            const Eigen::Index cols = parent.disc_traj_.cols();
            // Subsample long 3D trajectories so repair stays fast (at most ~32 probes).
            const Eigen::Index stride = (next.size() >= 3 && cols > 64) ? std::max<Eigen::Index>(1, cols / 32) : 1;
            for (Eigen::Index i = 1; i < cols; i = (i + stride >= cols && i + 1 < cols) ? (cols - 1) : (i + stride))
            {
                const auto point = parent.disc_traj_.col(i);
                const StateVarsType waypoint(point.data(), point.data() + point.size());
                // If C already lies on the parent trajectory, just truncate the prefix there.
                if (waypoint == next)
                {
                    prefix.disc_traj_ = parent.disc_traj_.leftCols(i + 1);
                    break;
                }

                auto repair = action->optimize(waypoint, next);
                const auto points = repair.disc_traj_.cols();
                if (points > 0)
                {
                    // Concatenate the feasible parent prefix with the repair.
                    // For example, parent=[S,p1,B,p3,p4] and repair=[B,r1,r2,C]
                    // produce prefix=[S,p1,B,r1,r2,C], excluding duplicate waypoint=B.

                    // Allocate i+1 parent columns through waypoint B plus points-1 repair columns after B.
                    prefix.disc_traj_.resize(parent.disc_traj_.rows(), i + points);
                    // Put parent columns [0..i] first, then repair columns [1..end] to avoid copying B twice.
                    prefix.disc_traj_ << parent.disc_traj_.leftCols(i + 1),
                        repair.disc_traj_.rightCols(points - 1);
                    // Relax the spliced prefix toward the straight chord S -> C (keeping S and C fixed).
                    // Stop at the last feasible alpha before hitting an obstacle.
                    // Keep an immutable copy of the spliced path as the seed for relaxation.
                    const MatDf seed = prefix.disc_traj_;
                    // Allocate a matrix representing the straight chord sampled over the same number of columns.
                    MatDf chord(seed.rows(), seed.cols());
                    // At column j, t=0 is S and t=1 is C; interpolate linearly between these two endpoints.
                    for (Eigen::Index j = 0; j < seed.cols(); ++j)
                    {
                        const double t = static_cast<double>(j) / (seed.cols() - 1);
                        chord.col(j) = (1 - t) * seed.col(0) + t * seed.col(seed.cols() - 1);
                    }
                    // Try progressively larger relaxation amounts: 10%, 20%, ..., 100%.
                    for (int step = 1; step <= 10; ++step)
                    {
                        const double alpha = step / 10.0;
                        // Candidate(j)=(1-alpha)*seed(j)+alpha*chord(j) moves each waypoint toward the chord.
                        MatDf candidate = (1 - alpha) * seed + alpha * chord;
                        // Restore the exact S and C endpoints because linear relaxation would otherwise slightly perturb them.
                        candidate.col(0) = seed.col(0);
                        candidate.rightCols(1) = seed.rightCols(1);
                        // Keep moving toward the chord only while the whole candidate trajectory remains collision-free.
                        if (!action->isFeasible(candidate, 0))
                            break;
                        prefix.disc_traj_ = std::move(candidate);
                    }
                    // Stop searching parent waypoints once one successful repair and relaxation has been built.
                    break;
                }
            }
        }

        // Neither direct S -> C nor parent repair succeeded; reject this successor.
        if (prefix.disc_traj_.cols() == 0)
            return prefix;

        // =========================================================================
        // Step 2: Optimize S -> ... -> C -> G (polynomial or piecewise-linear).
        // =========================================================================
        // Branch map (only 3 clean paths after unifying single- & multi-waypoint attitude search):
        //   - Branch 2A (next.size() >= 5): 5D/6D quadrotor attitude search (roll, pitch[, yaw])
        //       Single-window, multi-window, oblique, course, attitude, and cluttered all share
        //       ONE unified flow: 2A-i ancestors -> 2A-ii optional shortcut -> 2A-iii knots/accels ->
        //       2A-iv construct solver -> 2A-v warm repair / cold solve -> 2A-vi prefix fallback.
        //   - Branch 2B (next.size() < 5) : 2D/3D position-only polynomial search
        //   - Branch 2C (!use_poly)       : piecewise-linear fallback C -> G (used by 2D nav)
        //
        // `gamma` > 0 switches cost from geometric path length to J = smoothness + gamma * T.
        // `via` marks the column index of C inside the full sampled trajectory.
        const double gamma = planner_params_["time_weight"];
        const bool use_min_snap = planner_params_["min_snap"] != 0;
        const bool use_poly = use_min_snap || planner_params_["quintic"] != 0;
        prefix_cost = action->getCost(prefix);
        TrajType full = prefix;
        FlightTiming timing;
        if (use_poly)
        {
            // Optimize S -> C -> G jointly. Keep the feasible prefix if the tail fails.
            Eigen::Index via = 0;
            const auto feasible = [&](MatDf &samples)
            { return action->isFeasible(samples, 0); };
            // In 2D, quickly bail out if the straight tail C -> G is blocked.
            // (In 3D, a curved spline tail may still clear a wall even when its chord cannot.)
            if (next.size() == 2 && next != lookahead_goal_ &&
                action->optimize(next, lookahead_goal_).size() == 0)
                return prefix;

            // --- Branch 2A: 5D/6D quadrotor attitude search (x, y, z, roll, pitch[, yaw]) ---
            if (next.size() >= 5)
            {
                // Extract 3D positions for trajectory samples and convert C's attitude into a
                // fixed physical acceleration vector via differential flatness.
                const StateVarsType goal(lookahead_goal_.begin(), lookahead_goal_.begin() + 3);
                const StateVarsType waypoint(next.begin(), next.begin() + 3);
                const double next_yaw = next.size() >= 6 ? next[5] : 0.0;
                const auto acceleration = Quadrotor::waypointAcceleration(next[3], next[4], next_yaw);
                const auto spacing = planner_params_.find("flight_spacing");
                const double resolution = spacing == planner_params_.end() ? 0.5 : spacing->second;

                // Templated helper shared by both QuinticPath<3> and MinSnapPath<3>.
                // Returns true only when the COMPLETE S -> ... -> C -> G trajectory is feasible.
                auto solveAttitude = [&](auto path_tag) -> bool
                {
                    using Path3 = typename decltype(path_tag)::type;
                    // Optional log-duration optimization on complete feasible trajectories (when gamma > 0).
                    auto refine = [&](Path3 &path, MatDf &points)
                    {
                        if (gamma <= 0 || !planner_params_["optimize_times"])
                            return;
                        const auto check = [&](const MatDf &trial, const FlightTiming &flight)
                        {
                            return !flight_checker_ || flight_checker_(trial, flight);
                        };
                        path.refineTimes(gamma, *flight_limits_, feasible, check, points, via, timing);
                    };

                    // Unified 5D/6D flow (single window is simply a 1-waypoint case of multi-window):
                    // preserve every ancestor window's prescribed acceleration and yaw.
                    // 2A-i: Collect discrete ancestor poses in start -> ... -> state -> C order.
                    std::vector<StateVarsType> chain;
                    for (auto *node : getStateAncestors(state, true))
                        chain.push_back(node->GetStateVars());
                    chain.push_back(next);

                    // 2A-ii: Optional greedy shortcutting over zero-attitude 3D waypoints.
                    // Always preserves start, C, and any intermediate waypoint with nonzero roll/pitch.
                    std::vector<StateVarsType> selected;
                    if (planner_params_["shortcut_ancestors"] && chain.size() > 2)
                    {
                        size_t cur = 0;
                        selected.push_back(chain.front());
                        while (cur + 1 < chain.size())
                        {
                            size_t best_next = cur + 1;
                            for (size_t probe = cur + 1; probe < chain.size(); ++probe)
                            {
                                // Do not jump past an intermediate waypoint with prescribed attitude.
                                if (probe > cur + 1)
                                {
                                    const auto &prev = chain[probe - 1];
                                    if (std::abs(prev[3]) > 1e-9 || std::abs(prev[4]) > 1e-9)
                                        break;
                                }
                                if (action->optimize(chain[cur], chain[probe]).disc_traj_.cols() > 0)
                                    best_next = probe;
                            }
                            selected.push_back(chain[best_next]);
                            cur = best_next;
                        }
                    }
                    else
                    {
                        selected = std::move(chain);
                    }

                    // 2A-iii: Convert selected poses into knot positions, accelerations, and yaws,
                    // then append goal G if C != G.
                    const bool constrain_normal = true;
                    std::vector<Eigen::Vector3d> positions, accelerations;
                    std::vector<double> yaws;
                    positions.reserve(selected.size() + 1);
                    accelerations.reserve(selected.size() + 1);
                    yaws.reserve(selected.size() + 1);
                    for (const auto &pose : selected)
                    {
                        positions.emplace_back(pose[0], pose[1], pose[2]);
                        const double pyaw = pose.size() >= 6 ? pose[5] : 0.0;
                        accelerations.push_back(Quadrotor::waypointAcceleration(pose[3], pose[4], pyaw));
                        yaws.push_back(pyaw);
                    }
                    const size_t candidate = positions.size() - 1;
                    if (goal != waypoint)
                    {
                        positions.emplace_back(goal[0], goal[1], goal[2]);
                        accelerations.push_back(Eigen::Vector3d::Zero());
                        yaws.push_back(lookahead_goal_.size() >= 6 ? lookahead_goal_[5] : 0.0);
                    }

                    // 2A-iv: Construct the joint solver; savePrefix() caches S -> C timing/velocities
                    // so child nodes can reuse them when --repair is enabled.
                    const bool parallel_cruise = true;
                    Path3 joint(positions, accelerations, candidate, resolution,
                                constrain_normal, yaws, parallel_cruise);
                    joint.setHopTimeAllocation(planner_params_["hop_time"] > 0.0, gamma);
                    const auto savePrefix = [&]()
                    {
                        if (timing.segment_times.size() >= candidate)
                            prefix.prefix_times.assign(timing.segment_times.begin(),
                                                       timing.segment_times.begin() + candidate);
                        if (timing.knot_velocities.size() >= candidate + 1)
                            prefix.prefix_velocities.assign(timing.knot_velocities.begin(),
                                                            timing.knot_velocities.begin() + candidate + 1);
                    };

                    // 2A-v: Try solving the full trajectory S -> ... -> C -> G.
                    // (`sampled_full`: obstacle-free & dynamically valid; `complete`: also passes flight_checker_.)
                    bool sampled_full = false;
                    bool complete = false;
                    const bool skip_blocked_tail = planner_params_["shortcut_ancestors"] &&
                                                   goal != waypoint &&
                                                   action->optimize(next, lookahead_goal_).disc_traj_.cols() == 0;
                    if (!skip_blocked_tail)
                    {
                        // Cold solve: lock C's acceleration and scale durations (or use HOP).
                        timing.repaired = false;
                        sampled_full = joint.sampleConstrained(acceleration, feasible, full.disc_traj_, via,
                                                               flight_limits_.value(), timing, next_yaw);
                        complete = sampled_full && (!flight_checker_ || flight_checker_(full.disc_traj_, timing));
                    }

                    // 2A-vi: If the full trajectory failed, still try to salvage a valid prefix S -> ... -> C
                    // so search can keep expanding forward from C (without updating global goal G).
                    if (!complete)
                    {
                        if (goal == waypoint)
                            return false;
                        // Stage 1 fallback: if full trajectory was obstacle-free and only a later window
                        // rejected the tail, retain the moving prefix up to C.
                        if (sampled_full)
                        {
                            prefix.disc_traj_ = full.disc_traj_.leftCols(via + 1);
                            savePrefix();
                            FlightTiming prefix_timing = timing;
                            prefix_timing.samples.conservativeResize(Eigen::NoChange, via + 1);
                            if (!flight_checker_ || flight_checker_(prefix.disc_traj_, prefix_timing))
                            {
                                prefix_cost = gamma > 0
                                                  ? prefix_timing.prefix_integral + gamma * prefix_timing.prefix_duration
                                                  : action->getCost(prefix);
                                return false; // Prefix valid, tail incomplete (do not update global goal).
                            }
                            prefix = {};
                            return false;
                        }
                        // Stage 2 fallback: tail hit a downstream 3D obstacle; solve S -> ... -> C alone.
                        positions.resize(candidate + 1);
                        accelerations.resize(candidate + 1);
                        yaws.resize(candidate + 1);
                        Path3 partial(positions, accelerations, candidate, resolution,
                                      constrain_normal, yaws, parallel_cruise);
                        partial.setHopTimeAllocation(planner_params_["hop_time"] > 0.0, gamma);
                        FlightTiming partial_timing;
                        if (!partial.sampleConstrained(acceleration, feasible, prefix.disc_traj_, via,
                                                       flight_limits_.value(), partial_timing, next_yaw) ||
                            (flight_checker_ && !flight_checker_(prefix.disc_traj_, partial_timing)))
                        {
                            prefix = {};
                            return false;
                        }
                        timing = std::move(partial_timing);
                        savePrefix();
                        prefix_cost = gamma > 0
                                          ? timing.objective(gamma)
                                          : action->getCost(prefix);
                        return false; // Prefix valid, tail incomplete.
                    }
                    refine(joint, full.disc_traj_);
                    savePrefix();
                    return true;
                };

                // Dispatch to the Minimum-Snap (degree-7, C^3 continuous) backend.
                struct MinSnapTag
                {
                    using type = MinSnapPath<3>;
                };
                const bool full_ready = solveAttitude(MinSnapTag{});
                if (!full_ready)
                    return prefix;
            }
            // --- Branch 2B: Position-only 2D/3D search (no roll/pitch/yaw in state) ---
            else
            {
                const bool valid = next.size() == 3
                                       ? MinSnapPath<3>(prefix.disc_traj_, lookahead_goal_).sample(feasible, full.disc_traj_, via, flight_limits_ ? &*flight_limits_ : nullptr, &timing)
                                       : MinSnapPath<2>(prefix.disc_traj_, lookahead_goal_).sample(feasible, full.disc_traj_, via);
                if (!valid)
                    return prefix;
            }
            // Split the solved full trajectory at C (`via`) to get the S -> C prefix and its cost.
            prefix.disc_traj_ = full.disc_traj_.leftCols(via + 1);
            prefix_cost = gamma > 0 ? timing.prefix_integral + gamma * timing.prefix_duration
                                    : action->getCost(prefix);
        }
        // --- Branch 2C: Non-polynomial fallback (piecewise-linear tail C -> G) ---
        else if (next != lookahead_goal_)
        {
            auto tail = action->optimize(next, lookahead_goal_);
            const auto points = tail.disc_traj_.cols();
            if (points == 0)
                return prefix;
            full.disc_traj_.resize(prefix.disc_traj_.rows(), prefix.disc_traj_.cols() + points - 1);
            full.disc_traj_ << prefix.disc_traj_, tail.disc_traj_.rightCols(points - 1);
        }

        // =========================================================================
        // Step 3: Score full S -> C -> G trajectory and update the goal in OPEN.
        // =========================================================================
        // Score the complete S -> C -> G trajectory: J (when gamma > 0) or geometric path length.
        const double full_cost = gamma > 0 ? timing.objective(gamma) : action->getCost(full);
        if (full_cost < lookahead_cost_)
        {
            // Record the new best incumbent solution and its generating prefix/action metadata.
            lookahead_cost_ = full_cost;
            lookahead_prefix_cost_ = prefix_cost;
            lookahead_waypoint_ = next;
            lookahead_parent_ = state;
            lookahead_action_ = action;
            flight_timing_ = std::move(timing);
            soln_traj_ = std::move(full);

            // Push/update the exact goal in OPEN with f = g = full_cost (h = 0) so it competes
            // fairly with remaining non-goal expansions before Plan() terminates.
            auto goal_candidate = constructInsatState(lookahead_goal_);
            if (!goal_candidate->IsVisited() && goal_candidate->GetGValue() > full_cost)
            {
                goal_candidate->SetGValue(full_cost);
                goal_candidate->SetHValue(0.0);
                goal_candidate->SetFValue(full_cost);
                if (insat_state_open_list_.contains(goal_candidate))
                    insat_state_open_list_.decrease(goal_candidate);
                else
                    insat_state_open_list_.push(goal_candidate);
            }
        }
        // Return the S -> C prefix; caller updateState() uses prefix_cost to update g(C).
        return prefix;
    }

    void InsatPlanner::updateState(InsatStatePtrType &state_ptr, std::vector<InsatStatePtrType> &ancestors,
                                   InsatActionPtrType &action_ptr, ActionSuccessor &action_successor)
    {
        // Module 1: Validate the action result and prepare an unvisited successor state.
        planner_stats_.num_evaluated_edges_++;

        if (action_successor.success_)
        {
            // Extract the last candidate's state variables;
            // its paired transition cost is recomputed from the optimized trajectory below.
            // Reuse the matching state from the search map or create it if it does not exist yet.
            auto successor_state_ptr =
                constructInsatState(action_successor.successor_state_vars_costs_.back().first);

            if (!successor_state_ptr->IsVisited())
            {
                InsatStatePtrType best_anc;
                TrajType traj;
                double cost = 0;
                double inc_cost = 0;

                // Module 2: Use the ancestor chain to build a trajectory from the search start to the successor.
                if (!lookahead_goal_.empty())
                {
                    traj = generateLookaheadPrefix(state_ptr, successor_state_ptr, action_ptr, cost);
                    best_anc = start_state_ptr_;
                    inc_cost = cost - state_ptr->GetGValue();
                }
                else if (planner_params_["smart_opt"] == true)
                {
                    // Module 2.1: Pass the whole ancestor chain to a single optimizer call.
                    std::vector<StateVarsType> anc_states;
                    for (auto &anc : ancestors)
                    {
                        anc_states.emplace_back(anc->GetStateVars());
                    }

                    if (state_ptr->GetIncomingInsatEdgePtr())
                    {
                        // Pass the trajectory that reaches the current state and measure the change in cost.
                        traj = action_ptr->optimize(state_ptr->GetIncomingInsatEdgePtr()->GetTraj(),
                                                    anc_states,
                                                    successor_state_ptr->GetStateVars());
                        inc_cost = action_ptr->getCost(traj) - action_ptr->getCost(state_ptr->GetIncomingInsatEdgePtr()->GetTraj());
                    }
                    else
                    {
                        // The current state is the start, so optimize without an existing trajectory.
                        traj = action_ptr->optimize(TrajType(),
                                                    anc_states,
                                                    successor_state_ptr->GetStateVars());
                        inc_cost = action_ptr->getCost(traj);
                    }
                    if (traj.isValid())
                    {
                        best_anc = start_state_ptr_;
                    }
                }
                else
                {
                    /*
                     * Module 2.2: Try connecting the same successor from the current state
                     * and then from its ancestors.
                     *
                     * Suppose the search path is S -> A -> B and an action at B proposes C.
                     * The loop first tries B -> C using the existing S -> B trajectory.
                     * It then tries A -> C using S -> A, which can bypass B if feasible.
                     * Finally it tries S -> C directly, with no existing prefix.
                     *
                     * In the quadrotor paper (Algorithm 1, lines 31-37), the optimizer
                     * generates S -> C -> G, where G is the global goal. The prefix cost
                     * through C is used to update g(C). The full cost can update the goal
                     * candidate if the entire trajectory is feasible.
                     * The 2D navigation example here optimizes a trajectory ending at C.
                     * getCost(traj) after the loop therefore gives the candidate g(C).
                     */
                    for (auto &anc : ancestors)
                    {
                        if (planner_params_["adaptive_opt"] == true)
                        {
                            // The ancestor's incoming edge stores the existing S -> anc trajectory.
                            if (anc->GetIncomingInsatEdgePtr())
                            {
                                // Use the prefix and connection point to generate a full S -> C candidate.
                                traj = action_ptr->optimize(
                                    anc->GetIncomingInsatEdgePtr()->GetTraj(), // Existing prefix S -> anc
                                    anc->GetStateVars(),                       // Connection point, e.g. A
                                    successor_state_ptr->GetStateVars());      // Same successor C for every attempt

                                // The incremental cost is the full candidate cost minus the prefix cost.
                                inc_cost = action_ptr->getCost(traj) - action_ptr->getCost(
                                                                           anc->GetIncomingInsatEdgePtr()->GetTraj());
                            }
                            else
                            {
                                // At the start, generate the S -> C candidate with an empty prefix.
                                traj = action_ptr->optimize(
                                    TrajType(),                           // Empty prefix
                                    anc->GetStateVars(),                  // Start state S
                                    successor_state_ptr->GetStateVars()); // Same successor C

                                // With an empty prefix, the incremental cost is the full trajectory cost.
                                inc_cost = action_ptr->getCost(traj);
                            }
                        }
                        else
                        {
                            // First optimize the local ancestor-to-successor segment.
                            TrajType inc_traj = action_ptr->optimize(anc->GetStateVars(), successor_state_ptr->GetStateVars());
                            if (inc_traj.size() > 0)
                            {
                                inc_cost = action_ptr->getCost(inc_traj);
                                if (anc->GetIncomingInsatEdgePtr()) /// When anc is not start
                                {
                                    // Join the new segment with the trajectory already reaching this ancestor.
                                    traj = action_ptr->warmOptimize(anc->GetIncomingInsatEdgePtr()->GetTraj(), inc_traj);
                                }
                                else
                                {
                                    // For the start state, warm-optimize using only the new segment.
                                    traj = action_ptr->warmOptimize(inc_traj);
                                }
                            }
                            else
                            {
                                // This ancestor produced no feasible local segment; try the next one.
                                continue;
                            }
                        }
                        // Record the latest ancestor that produced a valid trajectory.
                        // The full trajectory cost is evaluated after the loop.
                        if (traj.isValid())
                        {
                            best_anc = anc;
                        }
                    }
                }

                // Module 3: Reject trajectories that do not contain enough points to form a path.
                if (traj.disc_traj_.cols() < (lookahead_goal_.empty() ? 3 : 2))
                {
                    return;
                }

                // Lookahead already computed the cost only through the candidate waypoint.
                if (lookahead_goal_.empty())
                    cost = action_ptr->getCost(traj);
                double new_g_val = cost;

                /*
                 * Module 4: Apply a Weighted A* update using the optimized trajectory cost.
                 * For a successor C proposed by an action at B, new_g_val is the cost of
                 * the full trajectory from the start to C. The optimized trajectory may
                 * bypass B even though B remains the discrete search parent.
                 */
                // Replace C's current record only when the new g-value is strictly lower.
                if (successor_state_ptr->GetGValue() > new_g_val)
                {

                    // A cached h-value of -1 means the goal-distance estimate has yet to be computed.
                    double h_val = successor_state_ptr->GetHValue();
                    if (h_val == -1)
                    {
                        h_val = computeHeuristic(successor_state_ptr);
                        successor_state_ptr->SetHValue(h_val);
                    }

                    // Accept the update only if the heuristic is finite.
                    if (h_val != DINF)
                    {
                        // Track the smallest heuristic value seen so far.
                        h_val_min_ = h_val < h_val_min_ ? h_val : h_val_min_;
                        // Store the cost of the full optimized trajectory as g(C).
                        successor_state_ptr->SetGValue(new_g_val);
                        // Set the Weighted A* queue key f(C) = g(C) + w * h(C).
                        successor_state_ptr->SetFValue(new_g_val + heuristic_w_ * h_val);

                        // Record B -> C and its generating action for discrete plan reconstruction.
                        // This edge stores inc_cost from Module 2.
                        auto edge_ptr = new Edge(state_ptr, action_ptr, successor_state_ptr);
                        edge_ptr->SetCost(inc_cost);
                        successor_state_ptr->SetIncomingEdgePtr(edge_ptr);

                        // Store the selected connection ancestor and the full trajectory for reuse or output.
                        auto insat_edge_ptr = new InsatEdge(state_ptr, action_ptr, best_anc, successor_state_ptr);
                        insat_edge_ptr->SetTraj(traj);
                        insat_edge_ptr->SetTrajCost(cost);
                        insat_edge_ptr->SetCost(cost);
                        // For a goal, clear the stored edge costs and give the state an f-value of zero.
                        // The g-value and trajectory still carry the solution cost and path.
                        if (lookahead_goal_.empty() && isGoalState(successor_state_ptr))
                        {
                            insat_edge_ptr->SetTrajCost(0);
                            insat_edge_ptr->SetCost(0);
                            successor_state_ptr->SetFValue(0.0);
                        }
                        // Register the edge and make it C's current INSAT incoming edge.
                        edge_map_.insert(std::make_pair(getEdgeKey(insat_edge_ptr), insat_edge_ptr));
                        successor_state_ptr->SetIncomingInsatEdgePtr(insat_edge_ptr);

                        // Module 5: Insert the successor into the open list or decrease its existing priority.
                        if (insat_state_open_list_.contains(successor_state_ptr))
                        {
                            insat_state_open_list_.decrease(successor_state_ptr);
                        }
                        else
                        {
                            insat_state_open_list_.push(successor_state_ptr);
                        }
                    }
                }
            }
        }
    }

    void InsatPlanner::constructInsatActions()
    {
        insat_actions_ptrs_.clear();
        for (auto &action_ptr : actions_ptrs_)
        {
            insat_actions_ptrs_.emplace_back(std::dynamic_pointer_cast<InsatAction>(action_ptr));
        }
    }

    InsatStatePtrType InsatPlanner::constructInsatState(const StateVarsType &state)
    {
        size_t key = state_key_generator_(state);
        auto it = insat_state_map_.find(key);
        InsatStatePtrType insat_state_ptr;

        // Check if state exists in the search state map
        if (it == insat_state_map_.end())
        {
            insat_state_ptr = new InsatState(state);
            insat_state_map_.insert(std::pair<size_t, InsatStatePtrType>(key, insat_state_ptr));
        }
        else
        {
            insat_state_ptr = it->second;
        }

        return insat_state_ptr;
    }

    void InsatPlanner::cleanUp()
    {
        for (auto &state_it : insat_state_map_)
        {
            if (state_it.second)
            {
                delete state_it.second;
                state_it.second = NULL;
            }
        }
        insat_state_map_.clear();

        for (auto &edge_it : edge_map_)
        {
            if (edge_it.second)
            {
                delete edge_it.second;
                edge_it.second = NULL;
            }
        }
        edge_map_.clear();

        State::ResetStateIDCounter();
        Edge::ResetStateIDCounter();
    }

    void InsatPlanner::resetStates()
    {
        for (auto it = insat_state_map_.begin(); it != insat_state_map_.end(); ++it)
        {
            it->second->ResetGValue();
            it->second->ResetFValue();
            // it->second->ResetVValue();
            it->second->ResetIncomingInsatEdgePtr();
            it->second->UnsetVisited();
            it->second->UnsetBeingExpanded();
            it->second->num_successors_ = 0;
            it->second->num_expanded_successors_ = 0;
        }
    }

    void InsatPlanner::constructPlan(InsatStatePtrType &insat_state_ptr)
    {
        /*
         * Finalize the plan after search reaches a goal.
         * Follow the ordinary incoming edges to reconstruct the discrete state/action sequence.
         * If the goal has an INSAT incoming edge, extract its complete optimized
         * trajectory from start to goal and compute the reported path cost.
         */

        // Reconstruct the discrete state/action plan by following the generic incoming edges.
        // Use a local base-state pointer because the base method advances it while tracing back to the start.
        StatePtrType state_ptr = insat_state_ptr;
        Planner::constructPlan(state_ptr);

        // The incoming edge is null when the start already satisfies the goal test.
        if (auto *goal_edge = insat_state_ptr->GetIncomingInsatEdgePtr())
        {
            // Retrieve the complete optimized trajectory from start to goal.
            auto trajectory = goal_edge->GetTraj();

            // Compute the reported cost because the goal edge's stored cost was set to zero.
            planner_stats_.path_cost_ = insat_actions_ptrs_[0]->getCost(trajectory);

            // Save the trajectory for callers of getSolutionTraj().
            soln_traj_ = std::move(trajectory);
        }
    }

    void InsatPlanner::exit()
    {
        // Clear open list
        while (!insat_state_open_list_.empty())
        {
            insat_state_open_list_.pop();
        }

        cleanUp();
    }
}
