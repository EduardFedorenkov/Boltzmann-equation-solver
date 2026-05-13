#include <armadillo>
#include <iostream>
#include <chrono>

int main() {
    std::cout << "Armadillo version: " << arma::arma_version::as_string() << "\n";

    arma::mat A = arma::randu<arma::mat>(1000, 1000);
    arma::mat B = arma::randu<arma::mat>(1000, 1000);
    
    // Time the matrix multiplication
    auto start = std::chrono::high_resolution_clock::now();
    arma::mat C = A * B;  // ← Использует MKL или встроенные реализации
    auto end = std::chrono::high_resolution_clock::now();
    
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end - start);
    std::cout << "Matrix multiplication time: " << duration.count() << " ms\n";
    std::cout << "Success! C(0,0) = " << C(0,0) << "\n";
    return 0;
}
