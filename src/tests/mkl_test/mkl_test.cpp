#include <armadillo>

#include <chrono>
#include <cstdlib>
#include <iostream>

#if defined(ARMA_USE_MKL)
#include <mkl_service.h>
#endif

namespace {

void print_environment_variable(const char* name) {
    const char* value = std::getenv(name);
    std::cout << name << '=' << (value != nullptr ? value : "<not set>") << '\n';
}

} // namespace

int main() {
    std::cout << "Armadillo version: " << arma::arma_version::as_string() << '\n';

#if defined(ARMA_USE_MKL)
    std::cout << "Numerical backend: Intel oneMKL\n"
              << "MKL maximum threads: " << mkl_get_max_threads() << '\n'
              << "MKL dynamic threading: "
              << (mkl_get_dynamic() != 0 ? "enabled" : "disabled") << '\n';
    print_environment_variable("MKL_NUM_THREADS");
    print_environment_variable("OMP_NUM_THREADS");

    // The NThr field in the verbose GEMM line is the number of threads selected
    // for this call, rather than merely the configured maximum.
    mkl_verbose(1);
#else
    std::cout << "Numerical backend: Armadillo internal fallback\n"
              << "External BLAS/LAPACK: disabled\n";
#endif

    arma::mat A = arma::randu<arma::mat>(1000, 1000);
    arma::mat B = arma::randu<arma::mat>(1000, 1000);

    std::cout << "Running GEMM...\n" << std::flush;
    const auto start = std::chrono::steady_clock::now();
    arma::mat C = A * B;
    const auto end = std::chrono::steady_clock::now();

    const auto duration =
        std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    std::cout << "Matrix multiplication time: " << duration.count() << " ms\n"
              << "Success! C(0,0) = " << C(0, 0) << '\n';
    return 0;
}
