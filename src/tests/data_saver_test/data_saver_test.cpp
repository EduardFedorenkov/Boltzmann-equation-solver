#include "data_saver.h"

#include <armadillo>

#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>

namespace {

void Require(const bool condition, const std::string& message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

size_t CountLines(const std::filesystem::path& path) {
    std::ifstream stream(path);
    Require(stream.is_open(), "Cannot read " + path.string());

    size_t lines = 0;
    std::string line;
    while (std::getline(stream, line)) {
        ++lines;
    }
    return lines;
}

} // namespace

int main() {
    const std::filesystem::path output_root = "data_saver_test_output";
    std::filesystem::remove_all(output_root);

    std::filesystem::path run_directory;
    {
        const VelocityGrid velocity_grid(3, 1.0);
        ResultsWriter writer(
            output_root,
            SimulationMetadata{
                "data_saver_test", "test_particle", "test_backend",
                1.0, 2.0, 1.0, 3.0, 4.0, 0.1, 1, 1
            },
            velocity_grid
        );
        run_directory = writer.GetRunDirectory();

        writer.WriteDiagnostics(StepDiagnostics{
            0, 0.0, 1.0, 0.0, 2.0, 0.0, arma::vec3{0.0, 0.0, 0.0},
            std::nullopt
        });

        arma::cube distribution(3, 3, 3);
        for (arma::uword index = 0; index < distribution.n_elem; ++index) {
            distribution(index) = static_cast<double>(index);
        }
        writer.WriteDistributionSnapshot(0, 0.0, distribution);
    }

    Require(std::filesystem::exists(run_directory / "metadata.json"),
            "metadata.json was not created");
    Require(std::filesystem::exists(run_directory / "velocity_grid.csv"),
            "velocity_grid.csv was not created");
    Require(CountLines(run_directory / "diagnostics.csv") == 2,
            "diagnostics.csv has an unexpected row count");
    Require(CountLines(run_directory / "snapshots.csv") == 2,
            "snapshots.csv has an unexpected row count");
    Require(CountLines(run_directory / "distributions" /
                       "distribution_vx_vy_vz_step_000000.csv") == 28,
            "3D distribution CSV must contain a header and 27 values");

    std::filesystem::remove_all(output_root);
    return 0;
}
