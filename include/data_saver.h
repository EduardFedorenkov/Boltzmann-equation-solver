#pragma once

#include "velocity_grid.h"

#include <armadillo>

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <optional>
#include <string_view>

using std::size_t;

struct SimulationMetadata {
    std::string_view simulation_name;
    std::string_view particle_name;
    std::string_view numerical_backend;
    double initial_temperature_ev;
    double initial_density_cm3;
    double velocity_max_cm_s;
    double initial_distribution_max;
    double collision_time_s;
    double time_step_s;
    size_t time_steps;
    size_t snapshot_interval;
};

struct StepDiagnostics {
    size_t step;
    double time_s;
    double temperature_ev;
    double temperature_relative_error;
    double density_cm3;
    double density_relative_error;
    arma::vec3 mean_velocity_cm_s;
    std::optional<double> distribution_mean_relative_error;
};

class ResultsWriter {
public:
    ResultsWriter(
        const std::filesystem::path& output_root,
        const SimulationMetadata& metadata,
        const VelocityGrid& velocity_grid
    );

    const std::filesystem::path& GetRunDirectory() const noexcept;

    void WriteDiagnostics(const StepDiagnostics& diagnostics);

    void WriteDistributionSnapshot(
        size_t step,
        double time_s,
        const arma::cube& distribution
    );

    void WriteRelativeErrorSnapshot(
        size_t step,
        double time_s,
        const arma::cube& relative_error
    );

private:
    void WriteMetadata(const SimulationMetadata& metadata) const;
    void WriteVelocityGrid() const;
    void WriteCubeSnapshot(
        std::string_view quantity,
        size_t step,
        double time_s,
        const arma::cube& values
    );

    std::filesystem::path run_directory_;
    VelocityGrid velocity_grid_;
    std::ofstream diagnostics_stream_;
    std::ofstream snapshots_stream_;
};
