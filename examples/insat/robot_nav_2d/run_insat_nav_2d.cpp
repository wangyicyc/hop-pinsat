#include <cmath>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <numeric>
#include <opencv2/core/core.hpp>
#include <opencv2/highgui/highgui.hpp>
#include <opencv2/imgproc/imgproc.hpp>
#include <boost/functional/hash.hpp>
#include "InsatNav2dActions.hpp"
#include <planners/insat/opt/DummyOpt.hpp>
#include <planners/insat/InsatPlanner.hpp>
#include <planners/insat/PinsatPlanner.hpp>

using namespace std;
using namespace ps;

vector<double> goal;

double to_degrees(double rads)
{
    return rads * 180.0 / M_PI;
}

double roundOff(double value, unsigned char prec)
{
    double pow_10 = pow(10.0, (double)prec);
    return round(value * pow_10) / pow_10;
}

vector<vector<int>> loadMap(const char *fname, cv::Mat &img, int &width, int &height, int scale = 1)
{
    vector<vector<int>> map;
    FILE *f;
    f = fopen(fname, "r");

    if (f)
    {
        if (fscanf(f, "type octile\nheight %d\nwidth %d\nmap\n", &height, &width))
        {
            map.resize(width, vector<int>(height));

            for (int y = 0; y < height; y++)
            {
                for (int x = 0; x < width; x++)
                {
                    char c;
                    do
                    {
                        fscanf(f, "%c", &c);
                    } while (isspace(c));

                    map[x][y] = (c == '.' || c == 'G' || c == 'S' || c == 'T') ? 0 : 100;
                }
            }
        }

        fclose(f);
    }

    vector<vector<int>> scaled_map;
    int scaled_height = scale * height;
    int scaled_width = scale * width;
    scaled_map.resize(scaled_width, vector<int>(scaled_height));

    for (int y = 0; y < scaled_height; y++)
    {
        for (int x = 0; x < scaled_width; x++)
        {
            scaled_map[x][y] = map[x / scale][y / scale];
        }
    }

    img = cv::Mat(scaled_height, scaled_width, CV_8UC3);

    for (int y = 0; y < scaled_height; y++)
    {
        for (int x = 0; x < scaled_width; x++)
        {
            img.at<cv::Vec3b>(y, x) = (scaled_map[x][y] > 0) ? cv::Vec3b(0, 0, 0) : cv::Vec3b(255, 255, 255);
        }
    }

    return scaled_map;
}
double computeHeuristic(const StateVarsType &state_vars)
{
    double dist_to_goal_region = pow(pow((state_vars[0] - goal[0]), 2) + pow((state_vars[1] - goal[1]), 2), 0.5);

    if (dist_to_goal_region < 0)
        dist_to_goal_region = 0;
    return dist_to_goal_region;
}

double computeHeuristicStateToState(const StateVarsType &state_vars_1, const StateVarsType &state_vars_2)
{
    double dist = pow(pow((state_vars_1[0] - state_vars_2[0]), 2) + pow((state_vars_1[1] - state_vars_2[1]), 2), 0.5);
    if (dist < 0)
        dist = 0;
    return dist;
}

bool isGoalState(const StateVarsType &state_vars, double dist_thresh)
{
    return (computeHeuristic(state_vars) < dist_thresh);
}

size_t StateKeyGenerator(const StateVarsType &state_vars)
{
    int x = round(state_vars[0]);
    int y = round(state_vars[1]);
    size_t seed = 0;
    boost::hash_combine(seed, x);
    boost::hash_combine(seed, y);
    return seed;
}

size_t EdgeKeyGenerator(const EdgePtrType &edge_ptr)
{
    int controller_id;
    auto action_ptr = edge_ptr->action_ptr_;

    if (action_ptr->GetType() == "MoveUp")
        controller_id = 0;
    else if (action_ptr->GetType() == "MoveUpLong")
        controller_id = 1;
    else if (action_ptr->GetType() == "MoveUpRight")
        controller_id = 2;
    else if (action_ptr->GetType() == "MoveUpRightLong")
        controller_id = 3;
    else if (action_ptr->GetType() == "MoveRight")
        controller_id = 4;
    else if (action_ptr->GetType() == "MoveRightLong")
        controller_id = 5;
    else if (action_ptr->GetType() == "MoveRightDown")
        controller_id = 6;
    else if (action_ptr->GetType() == "MoveRightDownLong")
        controller_id = 7;
    else if (action_ptr->GetType() == "MoveDown")
        controller_id = 8;
    else if (action_ptr->GetType() == "MoveDownLong")
        controller_id = 9;
    else if (action_ptr->GetType() == "MoveDownLeft")
        controller_id = 10;
    else if (action_ptr->GetType() == "MoveDownLeftLong")
        controller_id = 11;
    else if (action_ptr->GetType() == "MoveLeft")
        controller_id = 12;
    else if (action_ptr->GetType() == "MoveLeftLong")
        controller_id = 13;
    else if (action_ptr->GetType() == "MoveLeftUp")
        controller_id = 14;
    else if (action_ptr->GetType() == "MoveLeftUpLong")
        controller_id = 15;
    else
        throw runtime_error("Controller type not recognized in getEdgeKey!");

    size_t seed = 0;
    boost::hash_combine(seed, edge_ptr->parent_state_ptr_->GetStateID());
    boost::hash_combine(seed, controller_id);

    return seed;
}

void constructActions(vector<shared_ptr<Action>> &action_ptrs,
                      ParamsType &action_params,
                      InsatNav2dAction::OptVecPtrType &opt,
                      vector<vector<int>> &map)
{
    // Define action parameters
    action_params["length"] = 25;
    // Lookahead uses a map already expanded by the robot's square footprint.
    action_params["footprint_size"] = action_params["inflated_map"] ? 0 : 16;
    action_params["cache_footprint"] = 1;

    ParamsType expensive_action_params = action_params;
    expensive_action_params["cache_footprint"] = 1;

    auto move_up_controller_ptr = make_shared<IMoveUpAction>("MoveUp", action_params, map, opt, 1);
    action_ptrs.emplace_back(move_up_controller_ptr);

    auto move_up_right_controller_ptr = make_shared<IMoveUpRightAction>("MoveUpRight", expensive_action_params, map, opt, 1);
    action_ptrs.emplace_back(move_up_right_controller_ptr);

    auto move_right_controller_ptr = make_shared<IMoveRightAction>("MoveRight", action_params, map, opt, 1);
    action_ptrs.emplace_back(move_right_controller_ptr);

    auto move_right_down_controller_ptr = make_shared<IMoveRightDownAction>("MoveRightDown", expensive_action_params, map, opt, 1);
    action_ptrs.emplace_back(move_right_down_controller_ptr);

    auto move_down_controller_ptr = make_shared<IMoveDownAction>("MoveDown", action_params, map, opt, 1);
    action_ptrs.emplace_back(move_down_controller_ptr);

    auto move_down_left_controller_ptr = make_shared<IMoveDownLeftAction>("MoveDownLeft", expensive_action_params, map, opt, 1);
    action_ptrs.emplace_back(move_down_left_controller_ptr);

    auto move_left_controller_ptr = make_shared<IMoveLeftAction>("MoveLeft", action_params, map, opt, 1);
    action_ptrs.emplace_back(move_left_controller_ptr);

    auto move_left_up_controller_ptr = make_shared<IMoveLeftUpAction>("MoveLeftUp", expensive_action_params, map, opt, 1);
    action_ptrs.emplace_back(move_left_up_controller_ptr);
}

void constructPlanner(string planner_name, shared_ptr<Planner> &planner_ptr, vector<shared_ptr<Action>> &action_ptrs, ParamsType &planner_params, ParamsType &action_params)
{
    // Module 1: Instantiate the requested planner.
    if (planner_name == "insat" || planner_name == "insat-lookahead" || planner_name == "insat-quintic")
        planner_ptr = std::make_shared<InsatPlanner>(planner_params);
    else if (planner_name == "pinsat")
        planner_ptr = std::make_shared<PinsatPlanner>(planner_params);
    else
        throw runtime_error("Planner type not identified!");

    // Module 2: Register the available actions and state/edge key generators.
    // Register the movement actions the planner can apply.
    planner_ptr->SetActions(action_ptrs);
    // Identify states by their rounded x/y coordinates.
    planner_ptr->SetStateMapKeyGenerator(bind(StateKeyGenerator, placeholders::_1));
    // Identify edges by their parent state and action type.
    planner_ptr->SetEdgeKeyGenerator(bind(EdgeKeyGenerator, placeholders::_1));

    // Module 3: Configure distance heuristics and the goal test.
    // Estimate the distance from a state to the current goal.
    planner_ptr->SetHeuristicGenerator(bind(computeHeuristic, placeholders::_1));
    // Estimate the distance between two states.
    planner_ptr->SetStateToStateHeuristicGenerator(bind(computeHeuristicStateToState, placeholders::_1, placeholders::_2));
    // A state is a goal when it is within one action length of the target.
    planner_ptr->SetGoalChecker(bind(isGoalState, placeholders::_1, action_params["length"]));
}

void loadStartsGoalsFromFile(vector<vector<double>> &starts, vector<vector<double>> &goals, int scale, int num_runs, const string &path)
{
    ifstream starts_fin(path + "nav2d_starts.txt");
    ifstream goals_fin(path + "nav2d_goals.txt");

    for (int j = 0; j < num_runs; ++j)
    {
        vector<double> start, goal;
        double val_start, val_goal;
        for (int i = 0; i < 2; ++i)
        {
            starts_fin >> val_start;
            goals_fin >> val_goal;
            start.push_back(scale * val_start);
            goal.push_back(scale * val_goal);
        }
        starts.emplace_back(start);
        goals.emplace_back(goal);

        double cost, length;
        starts_fin >> cost;
        starts_fin >> length;
    }
}

int main(int argc, char *argv[])
{
    // Module 1: Parse planner selection and configure the thread count.
    int num_threads;

    if (argc < 2)
        throw runtime_error("Format: run_insat_nav_2d insat | insat-lookahead [num_runs] | insat-quintic [num_runs] | pinsat num_threads");

    const bool quintic = !strcmp(argv[1], "insat-quintic");
    const bool lookahead = quintic || !strcmp(argv[1], "insat-lookahead");
    if (!strcmp(argv[1], "insat") || lookahead)
    {
        if (argc != 2 && !(lookahead && argc == 3))
            throw runtime_error("Format: run_insat_nav_2d insat | insat-lookahead [num_runs] | insat-quintic [num_runs]");
        num_threads = 1;
    }
    else if (!strcmp(argv[1], "pinsat"))
    {
        if (argc != 3)
            throw runtime_error("Format: run_robot_nav_2d pinsat [num_threads]");
        num_threads = atoi(argv[2]);
    }
    else
    {
        throw runtime_error("Planner " + string(argv[1]) + " not identified");
    }

    string planner_name = argv[1];

    // Module 2: Configure experiment parameters.
    // Number of start-to-goal planning runs performed for each map.
    int num_runs = lookahead && argc == 3 ? std::stoi(argv[2]) : 50;
    if (num_runs < 1 || num_runs > 50)
        throw runtime_error("num_runs must be between 1 and 50");
    // Map scaling factors, ordered like map_vec: hrt201n, den501d, den520d, ht_chantry, brc203d.
    // Each factor multiplies the map's width and height; for example, 5 creates a 5x larger grid.
    vector<int> scale_vec = {5, 5, 5, 10, 5};
    bool visualize_plan = !lookahead;
    bool load_starts_goals_from_file = true;

    // Module 3: Define planner parameters.
    ParamsType planner_params;
    planner_params["quintic"] = quintic;
    planner_params["num_threads"] = num_threads;
    // Weighted A* epsilon parameter: f(n) = g(n) + epsilon * h(n).
    planner_params["heuristic_weight"] = 50;
    planner_params["timeout"] = 5;

    // Module 4: Load and scale maps, and prepare their visualization images.
    int width, height;
    cv::Mat img;

    vector<vector<vector<int>>> map_vec;
    vector<cv::Mat> img_vec;

    map_vec.emplace_back(loadMap("../examples/robot_nav_2d/resources/hrt201n/hrt201n.map", img, width, height, scale_vec[0]));
    img_vec.emplace_back(img.clone());
    map_vec.emplace_back(loadMap("../examples/robot_nav_2d/resources/den501d/den501d.map", img, width, height, scale_vec[1]));
    img_vec.emplace_back(img.clone());
    map_vec.emplace_back(loadMap("../examples/robot_nav_2d/resources/den520d/den520d.map", img, width, height, scale_vec[2]));
    img_vec.emplace_back(img.clone());
    map_vec.emplace_back(loadMap("../examples/robot_nav_2d/resources/ht_chantry/ht_chantry.map", img, width, height, scale_vec[3]));
    img_vec.emplace_back(img.clone());
    map_vec.emplace_back(loadMap("../examples/robot_nav_2d/resources/brc203d/brc203d.map", img, width, height, scale_vec[4]));
    img_vec.emplace_back(img.clone());

    vector<string> starts_goals_path = {
        "../examples/robot_nav_2d/resources/hrt201n/",
        "../examples/robot_nav_2d/resources/den501d/",
        "../examples/robot_nav_2d/resources/den520d/",
        "../examples/robot_nav_2d/resources/ht_chantry/",
        "../examples/robot_nav_2d/resources/brc203d/",
    };

    // Module 5: Initialize containers for statistics across all maps.
    vector<double> all_maps_time_vec, all_maps_cost_vec;
    vector<int> all_maps_num_edges_vec;
    unordered_map<string, vector<double>> all_action_eval_times;

    // Module 6: Run the experiment separately for each map.
    for (int m_idx = 0; m_idx < map_vec.size(); ++m_idx)
    {
        auto map = map_vec[m_idx];
        auto img = img_vec[m_idx];
        auto scale = scale_vec[m_idx];

        // Module 6.1: Create the optimizer and the map-specific actions.
        // Create a linear trajectory interpolator;
        // wp_delta sets waypoint spacing and conv_delta is used by warm optimization.
        auto opt = DummyOpt(DummyOpt::InterpMode::LINEAR, 5e-1, 1e-1);
        // Create one optimizer copy per worker thread; each action selects one using its thread ID.
        std::vector<DummyOpt> opt_vec(num_threads, opt);
        // Share the optimizer vector with all actions.
        auto opt_vec_ptr = std::make_shared<InsatNav2dAction::OptVecType>(opt_vec);

        // Hold the action settings and collect the actions created for this map.
        ParamsType action_params;
        vector<shared_ptr<Action>> action_ptrs;
        // Create the eight directional movement actions using this map and the per-thread optimizers.
        if (lookahead)
        {
            // Use the same clearance for discrete actions, repaired prefixes and goal tails.
            constexpr int radius = 16;
            cv::Mat occupancy;
            cv::extractChannel(img, occupancy, 0);
            cv::erode(occupancy, occupancy, cv::getStructuringElement(
                cv::MORPH_RECT, cv::Size(2 * radius + 1, 2 * radius + 1)),
                cv::Point(-1, -1), 1, cv::BORDER_CONSTANT, cv::Scalar(0));
            for (int x = 0; x < occupancy.cols; ++x)
                for (int y = 0; y < occupancy.rows; ++y)
                    map[x][y] = occupancy.at<unsigned char>(y, x) == 0;
            action_params["inflated_map"] = 1;
        }
        constructActions(action_ptrs, action_params, opt_vec_ptr, map);

        // Module 6.2: Construct the planner with the selected actions and parameters.
        shared_ptr<Planner> planner_ptr;
        constructPlanner(planner_name, planner_ptr, action_ptrs, planner_params, action_params);

        // Module 6.3: Load or generate the start and goal states for this map.
        vector<vector<double>> starts, goals;

        if (load_starts_goals_from_file)
            loadStartsGoalsFromFile(starts, goals, scale, num_runs, starts_goals_path[m_idx]);
        else
        {
            starts = vector<vector<double>>(num_runs, {scale * 10.0, scale * 61.0});
            goals = vector<vector<double>>(num_runs, {scale * 200.0, scale * 170.0});
        }

        // Module 6.4: Initialize per-map experiment data and report its configuration.
        int start_goal_idx = 0;
        vector<double> time_vec, cost_vec;
        vector<int> num_edges_vec, threads_used_vec;
        vector<int> jobs_per_thread(planner_params["num_threads"], 0);
        unordered_map<string, vector<double>> action_eval_times;

        cout << "Map size: (" << map.size() << ", " << map[0].size() << ") | "
             << " | Planner: " << planner_name
             << " | Heuristic weight: " << planner_params["heuristic_weight"]
             << " | Number of threads: " << planner_params["num_threads"]
             << " | Number of runs: " << num_runs
             << endl;
        cout << "---------------------------------------------------" << endl;

        if (visualize_plan)
            cv::namedWindow("Plan", cv::WINDOW_AUTOSIZE); // Create a window for display.

        int num_success = 0;

        // Module 7: Plan each start-to-goal query, collect results, and optionally visualize the plan.
        for (int exp_idx = 0; exp_idx < num_runs; ++exp_idx)
        {
            // Report which start-to-goal query is being processed.
            cout << "Experiment: " << exp_idx << endl;

            // Reuse start/goal pairs from the beginning if there are fewer pairs than requested runs.
            if (start_goal_idx >= starts.size())
                start_goal_idx = 0;

            if (lookahead)
            {
                const auto isFree = [&map](const StateVarsType& point) {
                    return point[0] >= 0 && point[0] < map.size() &&
                           point[1] >= 0 && point[1] < map.front().size() &&
                           map[static_cast<int>(point[0])][static_cast<int>(point[1])] == 0;
                };
                const bool start_free = isFree(starts[start_goal_idx]);
                if (!start_free || !isFree(goals[start_goal_idx]))
                {
                    cout << (start_free ? "Goal" : "Start")
                         << " footprint intersects an obstacle or the map boundary" << endl;
                    ++start_goal_idx;
                    continue;
                }
            }

            // Set the planner's initial state for this query.
            planner_ptr->SetStartState(starts[start_goal_idx]);

            // Replace the global goal coordinates used by the heuristic and goal checker.
            goal.clear();
            // Store the goal's x coordinate.
            goal.emplace_back(goals[start_goal_idx][0]);
            // Store the goal's y coordinate.
            goal.emplace_back(goals[start_goal_idx][1]);

            double t = 0, cost = 0;
            int num_edges = 0;

            // Run the search; Plan() returns true when a plan is found.
            if (lookahead)
                std::dynamic_pointer_cast<InsatPlanner>(planner_ptr)->SetLookaheadGoal(goal);
            bool plan_found = planner_ptr->Plan();

            // Module 7.1: Handle the planning result and collect statistics when a plan is found.
            if (plan_found)
            {
                // Retrieve timing, path, expansion, and thread statistics for this successful run.
                auto planner_stats = planner_ptr->GetStats();

                if (lookahead)
                {
                    const auto solution = dynamic_pointer_cast<InsatPlanner>(planner_ptr)->getSolutionTraj();
                    const auto& samples = solution.disc_traj_;
                    const auto plan = planner_ptr->GetPlan();
                    if (plan.size() > 1)
                    {
                        if (samples.cols() == 0 || samples(0, samples.cols() - 1) != goal[0] ||
                            samples(1, samples.cols() - 1) != goal[1])
                            throw runtime_error("Lookahead trajectory missed the exact goal");
                        const double total = opt.calculateCost(solution);
                        if (std::abs(total - planner_stats.path_cost_) > 1e-6)
                            throw runtime_error("Reported cost differs from the sampled path length");
                        const double tail = plan.back().incoming_action_ptr_ ? 0.0 : plan.back().cost_;
                        cout << "Prefix cost: " << total - tail << " | Tail cost: " << tail
                             << " | Verified total: " << total << endl;
                    }
                }

                // Record runtime for both the current map and the overall experiment.
                time_vec.emplace_back(planner_stats.total_time_);
                all_maps_time_vec.emplace_back(planner_stats.total_time_);
                // Record path cost at both aggregation levels.
                cost_vec.emplace_back(planner_stats.path_cost_);
                all_maps_cost_vec.emplace_back(planner_stats.path_cost_);
                // Record the number of evaluated edges at both aggregation levels.
                num_edges_vec.emplace_back(planner_stats.num_evaluated_edges_);
                all_maps_num_edges_vec.emplace_back(planner_stats.num_evaluated_edges_);

                // Accumulate each action's evaluation times for this map and across all maps.
                for (auto &[action, times] : planner_stats.action_eval_times_)
                {
                    action_eval_times[action].insert(action_eval_times[action].end(), times.begin(), times.end());
                    all_action_eval_times[action].insert(all_action_eval_times[action].end(), times.begin(), times.end());
                }

                // Record how many worker threads were spawned for this run.
                threads_used_vec.emplace_back(planner_stats.num_threads_spawned_);
                // Print detailed performance and path statistics for this run.
                cout << " | Time (s): " << planner_stats.total_time_
                     << " | Cost: " << planner_stats.path_cost_
                     << " | Length: " << planner_stats.path_length_
                     << " | State expansions: " << planner_stats.num_state_expansions_
                     << " | Threads used: " << planner_stats.num_threads_spawned_ << "/" << planner_params["num_threads"]
                     << " | Lock time: " << planner_stats.lock_time_
                     << " | Expand time: " << planner_stats.cumulative_expansions_time_
                     << " | Threads: " << planner_stats.num_threads_spawned_ << "/" << planner_params["num_threads"] << endl;

                // cout << endl << "------------- Jobs per thread -------------" << endl;
                // for (int tidx = 0; tidx < planner_params["num_threads"]; ++tidx)
                // cout << "thread: " << tidx << " jobs: " << planner_stats.num_jobs_per_thread_[tidx] << endl;
                // Accumulate each thread's job count for the per-map average.
                for (int tidx = 0; tidx < planner_params["num_threads"]; ++tidx)
                    jobs_per_thread[tidx] += planner_stats.num_jobs_per_thread_[tidx];

                // Count this run as a successful plan.
                num_success++;
            }
            else
                // Report that the planner did not find a path for this query.
                cout << " | Plan not found!" << endl;

            // Advance to the next start/goal pair; the next iteration wraps around if needed.
            ++start_goal_idx;

            // Module 7.2: Draw and display the plan, start, and goal on the map.
            if (visualize_plan)
            {
                cv::Mat img2 = img.clone();

                // Display map with start and goal
                for (auto &plan_element : planner_ptr->GetPlan())
                {
                    auto c1 = cv::Point(plan_element.state_[0] - action_params["footprint_size"], plan_element.state_[1] + action_params["footprint_size"]);
                    auto c2 = cv::Point(plan_element.state_[0] + action_params["footprint_size"], plan_element.state_[1] - action_params["footprint_size"]);

                    cv::rectangle(img2, c1, c2, cv::Scalar(255, 0, 0), -1, 8);
                }

                auto c1 = cv::Point(starts[exp_idx][0] - action_params["footprint_size"], starts[exp_idx][1] + action_params["footprint_size"]);
                auto c2 = cv::Point(starts[exp_idx][0] + action_params["footprint_size"], starts[exp_idx][1] - action_params["footprint_size"]);
                cv::rectangle(img2, c1, c2, cv::Scalar(0, 255, 0), -1, 8);

                c1 = cv::Point(goals[exp_idx][0] - action_params["footprint_size"], goals[exp_idx][1] + action_params["footprint_size"]);
                c2 = cv::Point(goals[exp_idx][0] + action_params["footprint_size"], goals[exp_idx][1] - action_params["footprint_size"]);
                cv::rectangle(img2, c1, c2, cv::Scalar(0, 0, 255), -1, 8);

                for (int i = 0; i < planner_ptr->GetPlan().size() - 1; ++i)
                {
                    auto pe1 = planner_ptr->GetPlan()[i];
                    auto pe2 = planner_ptr->GetPlan()[i + 1];
                    cv::line(img2, cv::Point(pe1.state_[0], pe1.state_[1]), cv::Point(pe2.state_[0], pe2.state_[1]), cv::Scalar(255, 0, 0), 2, cv::LINE_AA);
                }
                auto pe1 = planner_ptr->GetPlan().front();
                auto pe2 = planner_ptr->GetPlan().back();
                cv::line(img2, cv::Point(starts[exp_idx][0], starts[exp_idx][1]), cv::Point(pe1.state_[0], pe1.state_[1]), cv::Scalar(255, 0, 0), 2, cv::LINE_AA);
                cv::line(img2, cv::Point(pe2.state_[0], pe2.state_[1]), cv::Point(goals[exp_idx][0], goals[exp_idx][1]), cv::Scalar(255, 0, 0), 2, cv::LINE_AA);

                cv::resize(img2, img2, cv::Size(4 * img.cols / scale, 4 * img.rows / scale));
                cv::imshow("Plan", img2);
                cv::waitKey(500);

                img2.setTo(cv::Scalar(0, 0, 0));
                cv::imshow("Plan", img2);
            }
        }

        if (num_success == 0)
        {
            cout << "No successful queries on this map" << endl;
            continue;
        }

        // Module 8: Print summary statistics for the current map.
        cout << endl
             << "************************" << endl;
        cout << "Number of runs: " << num_runs << endl;
        cout << "Mean time: " << accumulate(time_vec.begin(), time_vec.end(), 0.0) / time_vec.size() << endl;
        cout << "Mean cost: " << accumulate(cost_vec.begin(), cost_vec.end(), 0.0) / cost_vec.size() << endl;
        cout << "Mean threads used: " << accumulate(threads_used_vec.begin(), threads_used_vec.end(), 0.0) / threads_used_vec.size() << "/" << planner_params["num_threads"] << endl;
        cout << "Mean evaluated edges: " << roundOff(accumulate(num_edges_vec.begin(), num_edges_vec.end(), 0.0) / double(num_edges_vec.size()), 2) << endl;
        cout << endl
             << "------------- Mean jobs per thread -------------" << endl;
        for (int tidx = 0; tidx < planner_params["num_threads"]; ++tidx)
        {
            cout << "thread: " << tidx << " jobs: " << jobs_per_thread[tidx] / num_success << endl;
        }
        cout << "************************" << endl;

        cout << endl
             << "------------- Mean action eval times -------------" << endl;
        for (auto [action, times] : action_eval_times)
        {
            cout << action << ": " << accumulate(times.begin(), times.end(), 0.0) / times.size() << endl;
        }
        cout << "************************" << endl;
    }

    if (all_maps_time_vec.empty())
        return 1;

    // Module 9: Print aggregate statistics across all maps.
    cout << endl
         << "************ Global Stats ************" << endl;
    cout << "Mean time: " << accumulate(all_maps_time_vec.begin(), all_maps_time_vec.end(), 0.0) / all_maps_time_vec.size() << endl;
    cout << "Mean cost: " << accumulate(all_maps_cost_vec.begin(), all_maps_cost_vec.end(), 0.0) / all_maps_cost_vec.size() << endl;
    cout << "Mean evaluated edges: " << roundOff(accumulate(all_maps_num_edges_vec.begin(), all_maps_num_edges_vec.end(), 0.0) / double(all_maps_num_edges_vec.size()), 2) << endl;
    cout << endl
         << "************************" << endl;

    cout << endl
         << "------------- Mean action eval times -------------" << endl;
    for (auto [action, times] : all_action_eval_times)
    {
        cout << action << ": " << accumulate(times.begin(), times.end(), 0.0) / times.size() << endl;
    }
    cout << "************************" << endl;
}
