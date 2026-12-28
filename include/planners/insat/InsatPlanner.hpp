#ifndef INSAT_PLANNER_HPP
#define INSAT_PLANNER_HPP

#include <future>
#include <optional>
#include <planners/insat/opt/MinSnapPath.hpp>
#include <utility>
#include "planners/Planner.hpp"
#include <common/insat/InsatState.hpp>
#include <common/insat/InsatEdge.hpp>

namespace ps
{

    class InsatPlanner : virtual public Planner
    {
    public:

        // Typedefs
        typedef std::unordered_map<size_t, InsatStatePtrType> InsatStatePtrMapType;
        typedef smpl::intrusive_heap<InsatState, IsLesserState> InsatStateQueueMinType;

        InsatPlanner(ParamsType planner_params);;

        ~InsatPlanner() {};

        void SetStartState(const StateVarsType& state_vars);

        bool Plan();

        // Enable exact-goal lookahead for the sampled navigation examples.
        void SetLookaheadGoal(const StateVarsType& goal) { lookahead_goal_ = goal; }

        TrajType getSolutionTraj();
        void SetFlightLimits(MotionLimits limits) { flight_limits_ = limits; }
        using FlightChecker = std::function<bool(const MatDf&, const FlightTiming&)>;
        void SetFlightChecker(FlightChecker checker) { flight_checker_ = std::move(checker); }
        const FlightTiming& GetFlightTiming() const { return flight_timing_; }

    protected:
        void initialize();

        std::vector<InsatStatePtrType> getStateAncestors(const InsatStatePtrType state_ptr, bool reverse=false) const;

        void expandState(InsatStatePtrType state_ptr);

        void updateState(InsatStatePtrType& state_ptr,
                         std::vector<InsatStatePtrType>& ancestors,
                         InsatActionPtrType& action_ptr,
                         ActionSuccessor& action_successor);

        struct PinsatBranchResult
        {
            bool prefix_valid = false;
            bool complete = false;
            TrajType prefix_traj;
            TrajType full_traj;
            FlightTiming full_timing;
            double prefix_cost = 0.0;
            double full_cost = DINF;
        };

        // Thread-safe evaluation of a discrete ancestor pose chain (S -> ... -> C -> G)
        // using MinSnap + optional HOP + flight_checker_, warm-starting from the parent's
        // cached (prefix_times, prefix_velocities) when available (paper-style prefix reuse).
        PinsatBranchResult evaluatePinsatBranch(
            const std::vector<StateVarsType>& chain,
            const InsatActionPtrType& action,
            int thread_id,
            const std::vector<double>& parent_prefix_times = {},
            const std::vector<Eigen::Vector3d>& parent_prefix_velocities = {}) const;

        TrajType generateLookaheadPrefix(InsatStatePtrType state, InsatStatePtrType successor,
                                         const InsatActionPtrType& action, double& prefix_cost);

        void constructInsatActions();

        InsatStatePtrType constructInsatState(const StateVarsType& state);

        void cleanUp();

        void resetStates();

        void constructPlan(InsatStatePtrType& insat_state_ptr);

        void exit();


        std::vector<std::shared_ptr<InsatAction>> insat_actions_ptrs_;
        InsatStatePtrType start_state_ptr_;
        InsatStatePtrType goal_state_ptr_;
        InsatStateQueueMinType insat_state_open_list_;
        InsatStatePtrMapType insat_state_map_;
        TrajType soln_traj_;
        std::optional<MotionLimits> flight_limits_;
        FlightTiming flight_timing_;
        FlightChecker flight_checker_;
        StateVarsType lookahead_goal_;
        StateVarsType lookahead_waypoint_;
        InsatStatePtrType lookahead_parent_;
        InsatActionPtrType lookahead_action_;
        double lookahead_cost_;
        double lookahead_prefix_cost_;

    };

}

#endif
