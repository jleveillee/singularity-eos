
// AI assistance disclaimer:
// OpenAI ChatGPT assisted in generating this test.

#include <iostream>
#include <iomanip>
#include <cmath>
#include <exception>

#include <singularity-eos/eos/eos_aa_zbar.hpp>

int main(int argc, char *argv[]) {

  // Obtain HDF5 filename from command line.
  if (argc != 2) {
    std::cerr << "Usage: ./test_aa_zbar <HDF5 file>\n";
    return 1;
  }

  try {

    // ============================================
    // 1. Initialize the AAZbar model
    // ============================================

    singularity::AAZbar eos(argv[1]);

    eos.PrintParams();

    int status = 0;

    try {

      // ============================================
      // 2. Define the physical state
      // ============================================

      const Real rho = 19.25;    // g/cc
      const Real T   = 10000.0;  // Kelvin

      const Real expected = 6.044026861946593;

      // ============================================
      // 3. Compute Zbar
      // ============================================

      const Real zbar =
          eos.ZbarFromDensityTemperature(rho, T);

      const Real error = std::abs(zbar - expected);

      std::cout << std::setprecision(12);

      std::cout << "\nInterpolation test\n";
      std::cout << "------------------\n";
      std::cout << "Density:       " << rho << " g/cc\n";
      std::cout << "Temperature:   " << T << " K\n";
      std::cout << "Computed Zbar: " << zbar << "\n";
      std::cout << "Expected Zbar: " << expected << "\n";
      std::cout << "Absolute error: " << error << "\n";

      if (error < 1.0e-6) {
        std::cout << "PASS: Interpolation\n";
      } else {
        std::cout << "FAIL: Interpolation\n";
        status = 1;
      }

      // ============================================
      // 4. Test interpolation bounds
      // ============================================

      const bool valid = eos.IsInBounds(rho, T);

      const bool invalid_rho =
          eos.IsInBounds(1.0e10, T);

      const bool invalid_T =
          eos.IsInBounds(rho, 0.0);

      std::cout << "\nBounds test\n";
      std::cout << "-----------\n";

      if (valid && !invalid_rho && !invalid_T) {
        std::cout << "PASS: Bounds checking\n";
      } else {
        std::cout << "FAIL: Bounds checking\n";
        status = 1;
      }

      // ============================================
      // 5. Test exact table boundaries
      // ============================================

      const Real zbar_min =
          eos.ZbarFromDensityTemperature(
              eos.MinimumDensity(),
              eos.MinimumTemperature());

      const Real zbar_max =
          eos.ZbarFromDensityTemperature(
              eos.MaximumDensity(),
              eos.MaximumTemperature());

      std::cout << "\nTable corner test\n";
      std::cout << "-----------------\n";

      std::cout << "Zbar(rho_min, T_min): "
                << zbar_min << "\n";

      std::cout << "Zbar(rho_max, T_max): "
                << zbar_max << "\n";

      if (std::abs(zbar_min - 2.97219062588283e-5)
              < 1.0e-9 &&
          std::abs(zbar_max - 73.0541397862533)
              < 1.0e-5) {

        std::cout << "PASS: Table boundaries\n";

      } else {

        std::cout << "FAIL: Table boundaries\n";
        status = 1;
      }

    } catch (...) {

      eos.Finalize();
      throw;
    }

    // ============================================
    // 6. Release allocated memory
    // ============================================

    eos.Finalize();

    if (!eos.IsInBounds(19.25, 10000.0)) {
      std::cout << "\nPASS: Finalized state\n";
    } else {
      std::cout << "\nFAIL: Finalized state\n";
      status = 1;
    }

    return status;

  } catch (const std::exception &e) {

    std::cerr << "ERROR: " << e.what() << "\n";
    return 1;
  }
}

