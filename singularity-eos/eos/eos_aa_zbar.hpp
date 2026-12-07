#ifndef SINGULARITY_EOS_EOS_EOS_AA_ZBAR_HPP_
#define SINGULARITY_EOS_EOS_EOS_AA_ZBAR_HPP_

#ifdef SINGULARITY_USE_SPINER_WITH_HDF5

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <hdf5.h>
#include <ports-of-call/portability.hpp>
#include <ports-of-call/portable_errors.hpp>
#include <spiner/databox.hpp>
#include <spiner/interpolation.hpp>

namespace singularity {

// Tabulated average-atom mean ionization, independent of the thermodynamic EOS.
// SP5 data shape: (nrho, nT); axes: log10(rho [g/cc]), log10(T [eV]).
// Public temperature arguments and limits are in Kelvin.
// Copies are shallow handles. Finalize exactly once per allocation, after
// all users and kernels have finished. GetOnDevice creates independent storage.
class AAZbar {
 public:
  using UniformGrid = Spiner::RegularGrid1D<Real>;
  using NonUniformGrid = Spiner::NonUniformGrid1D<Real>;
  using UniformTable = Spiner::DataBox<Real, UniformGrid>;
  using NonUniformTable = Spiner::DataBox<Real, NonUniformGrid>;

  // Constructors (host only).
  AAZbar() = default;

  explicit AAZbar(const std::string &filename) {
    const hid_t file = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) {
      throw std::runtime_error("AAZbar: Unable to open file: " + filename);
    }
    try {
      const GridType detected = DetectGridType(file);
      if (detected == GridType::Uniform) {
        if (zbar_uniform_.loadHDF(file, "databox") < 0) {
          throw std::runtime_error("AAZbar: Unable to load uniform table.");
        }
        ExtractTableBounds(zbar_uniform_);
      } else {
        if (zbar_nonuniform_.loadHDF(file, "databox") < 0) {
          throw std::runtime_error("AAZbar: Unable to load non-uniform table.");
        }
        ExtractTableBounds(zbar_nonuniform_);
      }
      grid_type_ = detected;
    } catch (...) {
      ReleaseTable(zbar_uniform_);
      ReleaseTable(zbar_nonuniform_);
      H5Fclose(file);
      throw;
    }
    if (H5Fclose(file) < 0) {
      Finalize();
      throw std::runtime_error("AAZbar: Unable to close HDF5 file.");
    }
  }

  // Public table limits, expressed in physical units.
  PORTABLE_INLINE_FUNCTION Real MinimumDensity() const {
    CheckInitialized();
    return rhoMin_;
  }
  PORTABLE_INLINE_FUNCTION Real MaximumDensity() const {
    CheckInitialized();
    return rhoMax_;
  }
  PORTABLE_INLINE_FUNCTION Real MinimumTemperature() const {
    CheckInitialized();
    return TMin_;
  }
  PORTABLE_INLINE_FUNCTION Real MaximumTemperature() const {
    CheckInitialized();
    return TMax_;
  }

  // Non-throwing domain query. NaN and infinity fail the comparisons.
  PORTABLE_INLINE_FUNCTION bool IsInBounds(const Real rho, const Real T) const {
    return grid_type_ != GridType::Uninitialized &&
           rho >= rhoMin_ && rho <= rhoMax_ && T >= TMin_ && T <= TMax_;
  }

  // Native Spiner bilinear interpolation; no physical extrapolation.
  PORTABLE_INLINE_FUNCTION Real ZbarFromDensityTemperature(
      const Real rho, const Real T) const {
    CheckInitialized();
    CheckPhysicalInputs(rho, T);
    CheckBounds(rho, T);

    // Physical bounds were checked first. Snap only conversion round-off
    // back to the grid endpoints, never an out-of-domain physical input.
    const Real logRho = BoundCoordinate(std::log10(rho), logRhoMin_, logRhoMax_);
    const Real logT = BoundCoordinate(std::log10(T) + std::log10(kBoltzmann_eV_K_),
                                      logTMin_, logTMax_);
    if (grid_type_ == GridType::Uniform) {
      return zbar_uniform_.interpToReal(logRho, logT);
    }
    return zbar_nonuniform_.interpToReal(logRho, logT);
  }

  // Host-side creation of an independently owned device-accessible copy.
  // In a CPU-only build, explicitly deep-copy if Spiner returns an alias.
  AAZbar GetOnDevice() const {
    CheckInitialized();
    AAZbar result = *this;
    if (grid_type_ == GridType::Uniform) {
      result.zbar_uniform_ = CopyTableToDevice(zbar_uniform_);
    } else {
      result.zbar_nonuniform_ = CopyTableToDevice(zbar_nonuniform_);
    }
    return result;
  }

  // Host-side explicit cleanup. Do not finalize another shallow alias.
  void Finalize() {
    if (grid_type_ == GridType::Uniform) {
      ReleaseTable(zbar_uniform_);
    } else if (grid_type_ == GridType::NonUniform) {
      ReleaseTable(zbar_nonuniform_);
    }
    grid_type_ = GridType::Uninitialized;
    logRhoMin_ = logRhoMax_ = logTMin_ = logTMax_ = 0;
    rhoMin_ = rhoMax_ = TMin_ = TMax_ = 0;
  }

  static std::string EosType() { return "AAZbar"; }

  void PrintParams() const {
    CheckInitialized();
    const bool uniform = grid_type_ == GridType::Uniform;
    std::printf("AAZbar ionization model\nGrid type: %s\n",
                uniform ? "Uniform" : "Non-uniform");
    std::printf("Density points: %d\nTemperature points: %d\n",
                uniform ? zbar_uniform_.dim(2) : zbar_nonuniform_.dim(2),
                uniform ? zbar_uniform_.dim(1) : zbar_nonuniform_.dim(1));
    std::printf("Density range: [%e, %e] g/cc\n", rhoMin_, rhoMax_);
    std::printf("Temperature range: [%e, %e] K\n", TMin_, TMax_);
  }

 private:
  enum class GridType { Uninitialized, Uniform, NonUniform };
  GridType grid_type_ = GridType::Uninitialized;
  UniformTable zbar_uniform_;
  NonUniformTable zbar_nonuniform_;

  Real logRhoMin_ = 0, logRhoMax_ = 0;
  Real logTMin_ = 0, logTMax_ = 0;
  Real rhoMin_ = 0, rhoMax_ = 0;
  Real TMin_ = 0, TMax_ = 0;
  static constexpr Real kBoltzmann_eV_K_ = 8.617333262145e-5;

  // Host-only HDF5 grid representation detection.
  static bool IsUniformGrid(const hid_t file, const std::string &path) {
    if (H5Lexists(file, path.c_str(), H5P_DEFAULT) <= 0) {
      throw std::runtime_error("AAZbar: Missing grid: " + path);
    }
    const htri_t status = H5Aexists_by_name(file, path.c_str(), "npoints", H5P_DEFAULT);
    if (status < 0) {
      throw std::runtime_error("AAZbar: Unable to inspect grid: " + path);
    }
    return status > 0;
  }

  static GridType DetectGridType(const hid_t file) {
    const bool uniformT = IsUniformGrid(file, "/databox/grids/grid_[1]");
    const bool uniformRho = IsUniformGrid(file, "/databox/grids/grid_[2]");
    if (uniformT != uniformRho) {
      throw std::runtime_error("AAZbar: Mixed grid representations are unsupported.");
    }
    return uniformRho ? GridType::Uniform : GridType::NonUniform;
  }

  template <typename Grid>
  static void ValidateGrid(const Grid &grid) {
    for (int i = 0; i < grid.nPoints(); ++i) {
      const Real x = grid.x(i);
      if (!std::isfinite(x) || (i > 0 && x <= grid.x(i - 1))) {
        throw std::runtime_error("AAZbar: Grid must be finite and strictly increasing.");
      }
    }
  }

  template <typename TableType>
  void ExtractTableBounds(const TableType &table) {
    // Spiner dim() is ONE-based; range() and indexType() are ZERO-based.
    if (table.rank() != 2 || table.dim(1) < 2 || table.dim(2) < 2) {
      throw std::runtime_error("AAZbar: Expected two axes with at least two points each.");
    }
    if (table.indexType(0) != Spiner::IndexType::Interpolated ||
        table.indexType(1) != Spiner::IndexType::Interpolated) {
      throw std::runtime_error("AAZbar: Both axes must be interpolated.");
    }
    if (table.range(0).nPoints() != table.dim(1) ||
        table.range(1).nPoints() != table.dim(2)) {
      throw std::runtime_error("AAZbar: Grid sizes do not match table dimensions.");
    }
    ValidateGrid(table.range(0));
    ValidateGrid(table.range(1));
    logTMin_ = table.range(0).min();
    logTMax_ = table.range(0).max();
    logRhoMin_ = table.range(1).min();
    logRhoMax_ = table.range(1).max();
    rhoMin_ = std::pow(Real(10), logRhoMin_);
    rhoMax_ = std::pow(Real(10), logRhoMax_);
    TMin_ = std::pow(Real(10), logTMin_) / kBoltzmann_eV_K_;
    TMax_ = std::pow(Real(10), logTMax_) / kBoltzmann_eV_K_;
    if (!(rhoMin_ > 0 && rhoMax_ > rhoMin_ && std::isfinite(rhoMax_) &&
          TMin_ > 0 && TMax_ > TMin_ && std::isfinite(TMax_))) {
      throw std::runtime_error("AAZbar: Invalid physical table limits.");
    }
    for (int irho = 0; irho < table.dim(2); ++irho) {
      for (int iT = 0; iT < table.dim(1); ++iT) {
        if (!std::isfinite(table(irho, iT))) {
          throw std::runtime_error("AAZbar: Non-finite Zbar value.");
        }
      }
    }
  }

  template <typename TableType>
  static void ReleaseTable(TableType &table) {
    table.finalizeGrids();
    table.finalize();
    table.reset();
  }

  template <typename TableType>
  static TableType CopyTableToDevice(const TableType &source) {
    if (source.dataStatus() == Spiner::DataStatus::AllocatedDevice) {
      throw std::logic_error("AAZbar: GetOnDevice requires a host model.");
    }
    TableType target = source.getOnDevice(true);
    // Detect actual aliasing rather than infer it from the memory-space tag.
    if (target.data() == source.data()) {
      TableType independent;
      independent.deepCopy(source);
      return independent;
    }
    return target;
  }

  PORTABLE_INLINE_FUNCTION void CheckInitialized() const {
    PORTABLE_ALWAYS_REQUIRE(grid_type_ != GridType::Uninitialized,
                            "AAZbar: Model has not been initialized.");
  }
  PORTABLE_INLINE_FUNCTION static void CheckPhysicalInputs(const Real rho, const Real T) {
    PORTABLE_ALWAYS_REQUIRE(std::isfinite(rho) && rho > 0,
                            "AAZbar: Density must be positive and finite.");
    PORTABLE_ALWAYS_REQUIRE(std::isfinite(T) && T > 0,
                            "AAZbar: Temperature must be positive and finite.");
  }
  PORTABLE_INLINE_FUNCTION void CheckBounds(const Real rho, const Real T) const {
    PORTABLE_ALWAYS_REQUIRE(rho >= rhoMin_ && rho <= rhoMax_,
                            "AAZbar: Density outside table bounds.");
    PORTABLE_ALWAYS_REQUIRE(T >= TMin_ && T <= TMax_,
                            "AAZbar: Temperature outside table bounds.");
  }
  PORTABLE_INLINE_FUNCTION static Real BoundCoordinate(const Real x,
                                                        const Real lo,
                                                        const Real hi) {
    return x < lo ? lo : (x > hi ? hi : x);
  }
};

} // namespace singularity

#endif // SINGULARITY_USE_SPINER_WITH_HDF5
#endif // SINGULARITY_EOS_EOS_EOS_AA_ZBAR_HPP_
