/*
   *Copyright:  

   AMTraC-19 (2026), The University of Sydney.
   Copyright ©  Junxiang Huang, Mikhail Prokopenko

   *EndCopyright:
*/

#ifndef CONTAGION_MODULE_H
#define CONTAGION_MODULE_H

#include <iostream>
#include <fstream>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <random>
#include <string>
#include <algorithm>
#include <cmath>
#include <omp.h>

// Modular version for integration into larger projects
// Can be executed step-by-step with external programs

class OpinionDynamicsModule {
private:
    std::unordered_map<int, int> degree;
    std::unordered_map<int, std::unordered_set<int>> adjacency;
    std::unordered_map<int, int> node_to_index;
    
    std::vector<int> all_nodes;
    std::vector<int> all_node_degrees;
    std::vector<char> opinions;
    std::vector<bool> is_fixed_opinion;
    // std::vector<bool> is_info_spreader;
    std::vector<std::vector<int>> neighbor_indices;
    
    // NEW: Consecutive opinion holding counters
    std::vector<int> consecutive_opinion_count;
    
    // int degree_threshold;
    // double influence_threshold;
    double fixed_opinion_proportion;
    double fixed_opinion_A_ratio;
    
    // Separate adoption complexities for each direction
    double base_alpha_AB;
    double base_alpha_BA;
    double current_alpha_AB;
    double current_alpha_BA;
    double alpha_adjustment_rate;
    double cumulative_alpha_adjustment;

    bool start_reacting = false;
    
    std::mt19937 rng;
    int current_timestep;

public:
    // Constructor - initializes the network but doesn't run simulation
    OpinionDynamicsModule(const std::string& network_file,
                         double fixed_opinion_proportion_ = 0.0,
                         double fixed_opinion_A_ratio_ = 0.5,
                         double base_alpha_AB_ = 1.0,
                         double base_alpha_BA_ = 1.0,
                         double alpha_adjustment_rate_ = 0.0001)
        : fixed_opinion_proportion(fixed_opinion_proportion_),
          fixed_opinion_A_ratio(fixed_opinion_A_ratio_),
          base_alpha_AB(base_alpha_AB_),
          base_alpha_BA(base_alpha_BA_),
          current_alpha_AB(base_alpha_AB_),
          current_alpha_BA(base_alpha_BA_),
          alpha_adjustment_rate(alpha_adjustment_rate_),
          cumulative_alpha_adjustment(0.0),
          current_timestep(0) {
        
        std::random_device rd;
        rng.seed(rd());
        std::cout << "Loading network from file: " << network_file << std::endl;
        load_network(network_file);
        std::cout << "Preparing parallel structure" << std::endl;
        prepare_parallel_structures();
        initialize_opinions();
        assign_fixed_opinions();
        
        std::cout << "Opinion Dynamics Module initialized with " 
                  << all_nodes.size() << " nodes" << std::endl;
        std::cout << "OpenMP threads available: " << omp_get_max_threads() << std::endl;
    }
    
    // Initialize with custom initial opinions
    void set_initial_opinions(const std::unordered_map<int, char>& initial_opinions) {
        for (const auto& [node_id, opinion] : initial_opinions) {
            if (node_to_index.count(node_id)) {
                int idx = node_to_index[node_id];
                if (!is_fixed_opinion[idx]) {
                    opinions[idx] = opinion;
                }
            }
        }
        std::cout << "Custom initial opinions set for " 
                  << initial_opinions.size() << " nodes" << std::endl;
    }
    
    // Get current state
    std::unordered_map<int, char> get_all_opinions() const {
        std::unordered_map<int, char> result;
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            result[all_nodes[i]] = opinions[i];
        }
        return result;
    }
    
    // NEW: Get consecutive opinion counts for all agents
    std::unordered_map<int, int> get_consecutive_counts() const {
        std::unordered_map<int, int> result;
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            result[all_nodes[i]] = consecutive_opinion_count[i];
        }
        return result;
    }
    
    // NEW: Get consecutive count for a specific agent
    int get_consecutive_count(int agent_id) const {
        if (node_to_index.count(agent_id)) {
            return consecutive_opinion_count[node_to_index.at(agent_id)];
        }
        return -1; // Agent not found
    }
    
    // NEW: Get statistics about consecutive opinion holding
    struct ConsecutiveStats {
        int max_consecutive;
        double avg_consecutive;
        int agents_above_threshold;
        std::vector<std::pair<int, int>> top_agents; // (agent_id, count) pairs
    };
    
    ConsecutiveStats get_consecutive_stats(int threshold = 10, int top_n = 10) const {
        ConsecutiveStats stats;
        stats.max_consecutive = 0;
        long long sum = 0;
        stats.agents_above_threshold = 0;
        
        std::vector<std::pair<int, int>> agent_counts;
        
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            int count = consecutive_opinion_count[i];
            sum += count;
            stats.max_consecutive = std::max(stats.max_consecutive, count);
            
            if (count >= threshold) {
                stats.agents_above_threshold++;
            }
            
            agent_counts.push_back({all_nodes[i], count});
        }
        
        stats.avg_consecutive = static_cast<double>(sum) / all_nodes.size();
        
        // Get top N agents by consecutive count
        std::partial_sort(agent_counts.begin(), 
                         agent_counts.begin() + std::min(top_n, (int)agent_counts.size()),
                         agent_counts.end(),
                         [](const auto& a, const auto& b) { return a.second > b.second; });
        
        for (int i = 0; i < std::min(top_n, (int)agent_counts.size()); ++i) {
            stats.top_agents.push_back(agent_counts[i]);
        }
        
        return stats;
    }
    
    // Returns a boolean map where index == Agent ID
    const std::vector<bool> get_agents_with_opinion_B() const {
        if (all_nodes.empty()) return {};

        // 1. Find the maximum Agent ID to size the vector correctly
        unsigned long max_id = all_nodes.size() - 1;
        
        // 2. Create a map of False, sized to fit the largest ID
        std::vector<bool> agent_map(max_id + 1, false);
        
        // 3. Flip bits to True for agents with opinion B
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            if (opinions[i] == 'B') {
                unsigned long agent_id = all_nodes[i];
                agent_map[agent_id] = true;
            }
        }
        return agent_map;
    }
    
    // Get agents with opinion A
    std::vector<int> get_agents_with_opinion_A() const {
        std::vector<int> agents_A;
        agents_A.reserve(all_nodes.size() / 2);
        
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            if (opinions[i] == 'A') {
                agents_A.push_back(all_nodes[i]);
            }
        }
        return agents_A;
    }
    
    // Get opinion counts
    std::pair<int, int> get_opinion_counts() const {
        int countA = 0;
        for (size_t i = 0; i < opinions.size(); ++i) {
            if (opinions[i] == 'A') countA++;
        }
        return {countA, static_cast<int>(opinions.size()) - countA};
    }
    
    // Get current alpha values
    std::pair<double, double> get_current_alphas() const {
        return {current_alpha_AB, current_alpha_BA};
    }
    
    // Reset alphas to base values
    // void reset_alphas() {
    //     cumulative_alpha_adjustment = 0.0;
    //     current_alpha_AB = std::max(0.1, base_alpha_AB - cumulative_alpha_adjustment);
    //     current_alpha_BA = std::max(0.1, base_alpha_BA + cumulative_alpha_adjustment);
    // }
    
    // Manually set alpha values
    // void set_alphas(double alpha_AB, double alpha_BA) {
    //     // Derive the cumulative adjustment these values imply (averaging the two
    //     // sides in case they aren't perfectly symmetric around base), so a later
    //     // adjust_adoption_complexity() call continues from here instead of
    //     // silently overwriting this manual override.
    //     cumulative_alpha_adjustment = ((base_alpha_AB - alpha_AB) + (alpha_BA - base_alpha_BA)) / 2.0;
    //     current_alpha_AB = std::max(0.1, base_alpha_AB - cumulative_alpha_adjustment);
    //     current_alpha_BA = std::max(0.1, base_alpha_BA + cumulative_alpha_adjustment);
    // }
    
    // Adjust adoption complexity based on external trend
    // This is called by the external program
    void adjust_adoption_complexity(double trend, unsigned day = 0) {
      
        double adjustment = trend * alpha_adjustment_rate;
        
        if (trend > 0) {
            // Trend UP -> favor B (easier A->B, harder B->A)
            cumulative_alpha_adjustment += std::abs(adjustment);
        } 
        else if (trend < 0) {
            // Trend DOWN -> favor A (harder A->B, easier B->A)
            cumulative_alpha_adjustment -= std::abs(adjustment);
        }
        current_alpha_AB = std::max(0.1, base_alpha_AB - cumulative_alpha_adjustment);
        current_alpha_BA = std::max(0.1, base_alpha_BA + cumulative_alpha_adjustment);
        std::cout << "Adjusted adoption complexities to alpha_AB: " 
                  << current_alpha_AB << ", alpha_BA: " << current_alpha_BA << std::endl;
    }
    
    // Main step function - executes one timestep
    // Takes trend as input, returns agents with opinion B
    std::vector<bool> step(double trend, bool adjust_complexity = false, int incidence_latest = 0, unsigned day = 0, unsigned start_threshold = 40000) {
        // Adjust complexity based on trend
        if (incidence_latest < start_threshold && !start_reacting) {
            std::cout << "Opinion dynamics module only start when the latest incidence reaches " 
                      << start_threshold << std::endl;
            return get_agents_with_opinion_B();  
        }
        else {
            start_reacting = true;
        }
        
        if (adjust_complexity){
            adjust_adoption_complexity(trend, day);
        }
        
        // Execute social influence (now updates consecutive counts)
        social_influence();
        
        // Increment timestep
        current_timestep++;
        
        // Return agents with opinion B
        return get_agents_with_opinion_B();
    }
    
    // Overloaded step function that also returns statistics
    struct StepResult {
        std::vector<bool> agents_B;
        int switches_to_A;
        int switches_to_B;
        int count_A;
        int count_B;
        double alpha_AB;
        double alpha_BA;
    };
    
    StepResult step_with_stats(double trend) {
        adjust_adoption_complexity(trend);
        
        auto [switches_A, switches_B] = social_influence_with_stats();
        auto [count_A, count_B] = get_opinion_counts();
        
        current_timestep++;
        
        StepResult result;
        result.agents_B = get_agents_with_opinion_B();
        result.switches_to_A = switches_A;
        result.switches_to_B = switches_B;
        result.count_A = count_A;
        result.count_B = count_B;
        result.alpha_AB = current_alpha_AB;
        result.alpha_BA = current_alpha_BA;
        
        return result;
    }
    
    // Get current timestep
    int get_timestep() const {
        return current_timestep;
    }
    
    // Reset to initial state (re-randomize opinions)
    // void reset() {
    //     initialize_opinions();
    //     assign_fixed_opinions();
    //     cumulative_alpha_adjustment = 0.0;
    //     current_alpha_AB = std::max(0.1, base_alpha_AB - cumulative_alpha_adjustment);
    //     current_alpha_BA = std::max(0.1, base_alpha_BA + cumulative_alpha_adjustment);
    //     current_timestep = 0;
        
    //     // Reset consecutive counts
    //     std::fill(consecutive_opinion_count.begin(), consecutive_opinion_count.end(), 14);
    // }
    
    // Get network statistics
    struct NetworkStats {
        int num_nodes;
        int num_spreaders;
        int num_fixed_A;
        int num_fixed_B;
        double avg_degree;
        int max_degree;
        int min_degree;
    };
    
    NetworkStats get_network_stats() const {
        NetworkStats stats;
        stats.num_nodes = all_nodes.size();
        
        int spreader_count = 0;
        int fixed_A_count = 0;
        int fixed_B_count = 0;
        int total_degree = 0;
        int max_deg = 0;
        int min_deg = INT_MAX;
        
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            if (is_fixed_opinion[i]) {
                if (opinions[i] == 'A') fixed_A_count++;
                else fixed_B_count++;
            }
            
            int deg = all_node_degrees[i];
            total_degree += deg;
            max_deg = std::max(max_deg, deg);
            min_deg = std::min(min_deg, deg);
        }
        
        stats.num_spreaders = spreader_count;
        stats.num_fixed_A = fixed_A_count;
        stats.num_fixed_B = fixed_B_count;
        stats.avg_degree = static_cast<double>(total_degree) / all_nodes.size();
        stats.max_degree = max_deg;
        stats.min_degree = min_deg;
        
        return stats;
    }

private:
    void load_network(const std::string& filename) {
        std::ifstream fin(filename);
        if (!fin) {
            std::cerr << "Cannot open network file: " << filename << std::endl;
            exit(1);
        }
        std::string line;
        while (getline(fin, line)) {
            std::istringstream iss(line);
            int node, deg;
            if (!(iss >> node >> deg)) continue;
            degree[node] = deg;
            int neighbor;
            while (iss >> neighbor)
                adjacency[node].insert(neighbor);
        }
    }

    void prepare_parallel_structures() {
        size_t n = degree.size();
        all_nodes.reserve(n);
        all_node_degrees.reserve(n);
        opinions.resize(n);
        is_fixed_opinion.resize(n, false);
        neighbor_indices.resize(n);
        
        // NEW: Initialize consecutive opinion count vector
        consecutive_opinion_count.resize(n, 0);
        
        int idx = 0;
        for (auto& [node, deg] : degree) {
            all_nodes.push_back(node);
            all_node_degrees.push_back(deg);
            node_to_index[node] = idx;
            idx++;
        }
        
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            int node = all_nodes[i];
            neighbor_indices[i].reserve(adjacency[node].size());
            for (int neighbor : adjacency[node]) {
                if (node_to_index.count(neighbor)) {
                    neighbor_indices[i].push_back(node_to_index[neighbor]);
                }
            }
        }
    }

    void initialize_opinions() {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_int_distribution<int> dist(0, 3);
        for (size_t i = 0; i < opinions.size(); ++i) {
            opinions[i] = 'A'; // Start all as A
        }
    }

    void assign_fixed_opinions() {
        if (fixed_opinion_proportion <= 0.0) return;

        std::vector<int> high_degree_indices;
        for (size_t i = 0; i < all_nodes.size(); ++i) {
            if (all_node_degrees[i] >= 0) {
                high_degree_indices.push_back(i);
            }
        }

        int num_to_fix = static_cast<int>(high_degree_indices.size() * fixed_opinion_proportion);
        if (num_to_fix == 0) return;

        std::random_device rd;
        std::mt19937 gen(rd());
        std::shuffle(high_degree_indices.begin(), high_degree_indices.end(), gen);

        int num_A = static_cast<int>(num_to_fix * fixed_opinion_A_ratio);

        for (int j = 0; j < num_to_fix; ++j) {
            int idx = high_degree_indices[j];
            is_fixed_opinion[idx] = true;
            opinions[idx] = (j < num_A) ? 'A' : 'B';
        }
    }

    void social_influence() {
        std::vector<char> past_opinions = opinions;
        
        #pragma omp parallel
        {
            std::random_device rd;
            std::mt19937 local_rng(rd() + omp_get_thread_num());
            std::uniform_real_distribution<double> uniform_dist(0.0, 1.0);
            
            #pragma omp for schedule(dynamic, 64)
            for (size_t i = 0; i < all_nodes.size(); ++i) {
                if (is_fixed_opinion[i]) {
                    // Fixed opinions always increment their counter
                    consecutive_opinion_count[i]++;
                    continue;
                }
                
                char current = past_opinions[i];
                char opposite = (current == 'A') ? 'B' : 'A';

                int neighbors_opposite = 0;
                int total_neighbors = 0;
                
                for (int neighbor_idx : neighbor_indices[i]) {
                    if (past_opinions[neighbor_idx] == opposite) {
                        neighbors_opposite++;
                    }
                    total_neighbors++;
                }
                
                if (total_neighbors == 0) {
                    // No neighbors, keep opinion and increment counter
                    consecutive_opinion_count[i]++;
                    continue;
                }
                
                double proportion_opposite = static_cast<double>(neighbors_opposite) / total_neighbors;
                double alpha_to_use = (current == 'A') ? current_alpha_AB : current_alpha_BA;
                double adoption_probability = std::pow(proportion_opposite, alpha_to_use);
                
                


                if (uniform_dist(local_rng) < adoption_probability) {
                    // Opinion changed, reset counter
                    opinions[i] = opposite;
                    consecutive_opinion_count[i] = 0;
                } else {
                    // Opinion stayed the same, increment counter
                    consecutive_opinion_count[i]++;
                }
            }
        }
    }
    
    std::pair<int, int> social_influence_with_stats() {
        std::vector<char> past_opinions = opinions;
        int switches_to_A = 0, switches_to_B = 0;
        
        #pragma omp parallel reduction(+:switches_to_A, switches_to_B)
        {
            std::random_device rd;
            std::mt19937 local_rng(rd() + omp_get_thread_num());
            std::uniform_real_distribution<double> uniform_dist(0.0, 1.0);
            
            #pragma omp for schedule(dynamic, 64)
            for (size_t i = 0; i < all_nodes.size(); ++i) {
                if (is_fixed_opinion[i]) {
                    // Fixed opinions always increment their counter
                    consecutive_opinion_count[i]++;
                    continue;
                }
                
                char current = past_opinions[i];
                char opposite = (current == 'A') ? 'B' : 'A';

                int neighbors_opposite = 0;
                int total_neighbors = 0;
                
                for (int neighbor_idx : neighbor_indices[i]) {
                    if (past_opinions[neighbor_idx] == opposite) {
                        neighbors_opposite++;
                    }
                    total_neighbors++;
                }
                
                if (total_neighbors == 0) {
                    // No neighbors, keep opinion and increment counter
                    consecutive_opinion_count[i]++;
                    continue;
                }
                
                double proportion_opposite = static_cast<double>(neighbors_opposite) / total_neighbors;
                double alpha_to_use = (current == 'A') ? current_alpha_AB : current_alpha_BA;
                double adoption_probability = std::pow(proportion_opposite, alpha_to_use);
                
                if (uniform_dist(local_rng) < adoption_probability) {
                    // Opinion changed
                    opinions[i] = opposite;
                    consecutive_opinion_count[i] = 0;
                    if (opposite == 'A') switches_to_A++;
                    else switches_to_B++;
                } else {
                    // Opinion stayed the same, increment counter
                    consecutive_opinion_count[i]++;
                }
            }
        }
        
        return {switches_to_A, switches_to_B};
    }
};

#endif // CONTAGION_MODULE_H