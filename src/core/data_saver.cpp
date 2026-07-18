#include "data_saver.h"
#include "profile.h"

#include <chrono>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

std::string MakeRunId() {
    const auto now = std::chrono::system_clock::now();
    const std::time_t now_time = std::chrono::system_clock::to_time_t(now);
    std::tm local_time{};
#if defined(_WIN32)
    localtime_s(&local_time, &now_time);
#else
    localtime_r(&now_time, &local_time);
#endif

    std::ostringstream result;
    result << "run_" << std::put_time(&local_time, "%Y-%m-%d_%H%M%S");
    return result.str();
}

std::filesystem::path CreateRunDirectory(const std::filesystem::path& output_root) {
    std::filesystem::create_directories(output_root);
    const std::string run_id = MakeRunId();

    for (size_t attempt = 0; ; ++attempt) {
        std::ostringstream name;
        name << run_id;
        if (attempt != 0) {
            name << '_' << std::setfill('0') << std::setw(2) << attempt;
        }

        const auto candidate = output_root / name.str();
        if (std::filesystem::create_directory(candidate)) {
            return candidate;
        }
    }
}

std::string StepId(const size_t step) {
    std::ostringstream result;
    result << std::setfill('0') << std::setw(6) << step;
    return result.str();
}

void RequireOpen(const std::ofstream& stream, const std::filesystem::path& path) {
    if (!stream.is_open()) {
        throw std::runtime_error("Cannot open results file: " + path.string());
    }
}

} // namespace

ResultsWriter::ResultsWriter(
    const std::filesystem::path& output_root,
    const SimulationMetadata& metadata,
    const VelocityGrid& velocity_grid
)
    : run_directory_(CreateRunDirectory(output_root)), velocity_grid_(velocity_grid) {
    std::filesystem::create_directories(run_directory_ / "distributions");

    WriteMetadata(metadata);
    WriteVelocityGrid();

    const auto diagnostics_path = run_directory_ / "diagnostics.csv";
    diagnostics_stream_.open(diagnostics_path);
    RequireOpen(diagnostics_stream_, diagnostics_path);
    diagnostics_stream_
        << "step,time_s,temperature_eV,temperature_relative_error,"
           "density_cm-3,density_relative_error,mean_velocity_x_cm_s,"
           "mean_velocity_y_cm_s,mean_velocity_z_cm_s,"
           "distribution_mean_relative_error\n";
    diagnostics_stream_ << std::setprecision(17);

    const auto snapshots_path = run_directory_ / "snapshots.csv";
    snapshots_stream_.open(snapshots_path);
    RequireOpen(snapshots_stream_, snapshots_path);
    snapshots_stream_ << "step,time_s,quantity,file,axes\n";
    snapshots_stream_ << std::setprecision(17);
}

const std::filesystem::path& ResultsWriter::GetRunDirectory() const noexcept {
    return run_directory_;
}

void ResultsWriter::WriteDiagnostics(const StepDiagnostics& diagnostics) {
    diagnostics_stream_
        << diagnostics.step << ','
        << diagnostics.time_s << ','
        << diagnostics.temperature_ev << ','
        << diagnostics.temperature_relative_error << ','
        << diagnostics.density_cm3 << ','
        << diagnostics.density_relative_error << ','
        << diagnostics.mean_velocity_cm_s(0) << ','
        << diagnostics.mean_velocity_cm_s(1) << ','
        << diagnostics.mean_velocity_cm_s(2) << ',';

    if (diagnostics.distribution_mean_relative_error.has_value()) {
        diagnostics_stream_ << *diagnostics.distribution_mean_relative_error;
    }
    diagnostics_stream_ << '\n';
}

void ResultsWriter::WriteDistributionSnapshot(
    const size_t step,
    const double time_s,
    const arma::cube& distribution
) {
    WriteCubeSnapshot("distribution", step, time_s, distribution);
}

void ResultsWriter::WriteRelativeErrorSnapshot(
    const size_t step,
    const double time_s,
    const arma::cube& relative_error
) {
    WriteCubeSnapshot("relative_error", step, time_s, relative_error);
}

void ResultsWriter::WriteMetadata(const SimulationMetadata& metadata) const {
    const auto path = run_directory_ / "metadata.json";
    std::ofstream stream(path);
    RequireOpen(stream, path);
    stream << std::setprecision(17)
           << "{\n"
           << "  \"format_version\": 1,\n"
           << "  \"simulation\": \"" << metadata.simulation_name << "\",\n"
           << "  \"particle\": \"" << metadata.particle_name << "\",\n"
           << "  \"numerical_backend\": \"" << metadata.numerical_backend << "\",\n"
           << "  \"initial_temperature_eV\": " << metadata.initial_temperature_ev << ",\n"
           << "  \"initial_density_cm-3\": " << metadata.initial_density_cm3 << ",\n"
           << "  \"velocity_max_cm_s\": " << metadata.velocity_max_cm_s << ",\n"
           << "  \"initial_distribution_max\": " << metadata.initial_distribution_max << ",\n"
           << "  \"collision_time_s\": " << metadata.collision_time_s << ",\n"
           << "  \"time_step_s\": " << metadata.time_step_s << ",\n"
           << "  \"time_steps\": " << metadata.time_steps << ",\n"
           << "  \"snapshot_interval\": " << metadata.snapshot_interval << ",\n"
           << "  \"distribution_axes\": [\"vx\", \"vy\", \"vz\"]\n"
           << "}\n";
}

void ResultsWriter::WriteVelocityGrid() const {
    const auto path = run_directory_ / "velocity_grid.csv";
    std::ofstream stream(path);
    RequireOpen(stream, path);
    stream << "index,velocity_cm_s\n" << std::setprecision(17);

    const auto grid = velocity_grid_.Get1DGrid();
    for (size_t index = 0; index < grid.size(); ++index) {
        stream << index << ',' << grid[index] << '\n';
    }
}

void ResultsWriter::WriteCubeSnapshot(
    const std::string_view quantity,
    const size_t step,
    const double time_s,
    const arma::cube& values
) {
	LOG_DURATION("ResultsWriter::WriteCubeSnapshot")
	const size_t grid_size = velocity_grid_.GetSize();
    if (values.n_rows != grid_size || values.n_cols != grid_size ||
        values.n_slices != grid_size) {
        throw std::invalid_argument("Snapshot dimensions do not match velocity grid");
    }

    const std::string file_name = std::string(quantity) +
        "_vx_vy_vz_step_" + StepId(step) + ".csv";
    const auto relative_path = std::filesystem::path("distributions") / file_name;
    const auto path = run_directory_ / relative_path;
    std::ofstream stream(path);
    RequireOpen(stream, path);
    stream << "ix,iy,iz,vx_cm_s,vy_cm_s,vz_cm_s,value\n"
           << std::setprecision(17);

    const auto grid = velocity_grid_.Get1DGrid();
    for (size_t iz = 0; iz < grid_size; ++iz) {
        for (size_t iy = 0; iy < grid_size; ++iy) {
            for (size_t ix = 0; ix < grid_size; ++ix) {
                stream << ix << ',' << iy << ',' << iz << ','
                       << grid[ix] << ',' << grid[iy] << ',' << grid[iz] << ','
                       << values(ix, iy, iz) << '\n';
            }
        }
    }

    snapshots_stream_ << step << ',' << time_s << ',' << quantity << ','
                      << relative_path.generic_string() << ",vx|vy|vz\n";
}
