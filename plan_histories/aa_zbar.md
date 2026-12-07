# Proposed plan and development history: aa-zbar

## Provenance

- AI assistant: OpenAI ChatGPT.
- Workflow: interactive, human-directed development in eleven steps, followed by consolidation into a single C++ header.
- This file reconstructs the proposed plan and its evolution from the development conversation. It was written after the header was generated; it is not a contemporaneously saved pre-implementation plan or a record of private model reasoning.
- Target: `singularity-eos/eos/eos_aa_zbar.hpp`.
- MR number: not yet assigned. After MR submission, rename this file with the MR number as a prefix and commit it. Update the header's history reference if needed.

## Problem and human-provided requirements

Add an average-atom mean ionization model, called `aa-zbar`, which evaluates dimensionless mean ionization Zbar as a function of density and temperature from a Spiner-formatted HDF5 table.

The human explicitly requested or clarified:

- Support uniform and non-uniform density and temperature grids.
- Use linear interpolation only; for two dimensions this is bilinear interpolation.
- Reject queries outside the loaded table bounds; do not physically extrapolate or clamp out-of-domain requests.
- Density is in g/cc. The table temperature coordinates are in eV; the public interface must accept Kelvin.
- The supplied tungsten table has 110 density points and 77 temperature points, not the reverse. The human corrected the assistant's initial axis interpretation.
- Develop the header incrementally with explanations of C++ concepts, rather than delivering an unexplained changeset.

The assistant proposed base-10 logarithmic interpolation coordinates, consistent with the table-writing workflow discussed, and the human continued development on that basis. The HDF5 file does not itself encode physical axis names or units; the writer convention and human clarification establish their interpretation.

## Proposed implementation plan and execution history

The following eleven steps were developed sequentially in the conversation. The status describes code drafted in chat and consolidated into the header, not compilation or test success.

| Step | Plan | Draft implementation / decision |
| --- | --- | --- |
| 1 | Establish header guards and dependencies. | Include C++ standard headers, HDF5, Spiner and Ports-of-Call; protect implementation with the Spiner/HDF5 build macro. |
| 2 | Define namespace and class. | Introduce `singularity::AAZbar` with public evaluation and private storage/helpers. Defer EOS inheritance. |
| 3 | Define Spiner types. | Alias regular and non-uniform grid types and their respective DataBox types. |
| 4 | Define member variables. | Store two DataBox handles, an enum identifying the active grid and initialization state, table boundaries, and the Boltzmann conversion constant. Allocate only the active table. |
| 5 | Load HDF5 and detect grid type. | Open read-only, detect the `npoints` attribute on each grid, select the DataBox loader, and close the file. Reject mixed grid representations. Add constructor failure cleanup. |
| 6 | Validate dimensions and extract boundaries. | Check rank, interpolated index types, grid lengths, finite strictly increasing coordinates, and finite Zbar values. Expose physical boundary getters. |
| 7 | Enforce input and domain validity. | Check initialized state and positive finite inputs; provide `IsInBounds()` and strict rejection of out-of-domain queries. |
| 8 | Implement interpolation. | Transform density and Kelvin temperature to log10 coordinates in the table's units; call Spiner `interpToReal(logRho, logT)`. Draft a standalone CPU test. |
| 9 | Implement memory cleanup. | Use explicit `Finalize()` and a shared helper for `finalizeGrids()`, `finalize()`, and `reset()`. Document shallow-copy ownership and avoid an automatic freeing destructor. |
| 10 | Support portable execution. | Add `GetOnDevice()`, portable evaluation and checks, and a plan for CPU/GPU comparison. Include grid allocations in device transfer. |
| 11 | Integrate with Singularity-EOS. | Add model identification and parameter printing. Propose header registration, conditional build support, and Catch2 tests. Keep AAZbar separate from the thermodynamic EOS variant because it does not supply pressure or energy. |

## AI-proposed implementation choices and revisions

These are assistant recommendations rather than independently established human design decisions. The human directed progression through the steps, but that does not imply independent verification or approval of every implementation detail.

- Maintain two concrete DataBox types selected at runtime using an enum, rather than regrid all inputs or template the public model on grid type.
- Detect the serialized grid representation via the `npoints` attribute rather than by numerical spacing; currently reject mixed regular/non-uniform axes.
- Treat the model as a standalone ionization lookup, not a registered thermodynamic EOS variant. Do not invent pressure, energy or heat capacity methods.
- Use Spiner's native bilinear interpolation and explicit allocation lifetimes, following its shallow handle semantics.
- Use always-enabled portable requirements on the evaluation path. Depending on the backend, invalid input may abort rather than throw a recoverable exception. Host initialization retains standard C++ exceptions. This is a portability-driven change from the earlier CPU-only exception design and requires human review.
- During final consolidation, correct Spiner indexing: `dim(1)` is temperature and `dim(2)` is density, whereas `range(0)` and `range(1)` correspond to temperature and density. `indexType()` likewise uses zero-based indexing in the drafted header. Verify these conventions against the pinned dependency.
- Check physical bounds first, then bound the transformed logarithmic coordinates to the grid endpoints to handle conversion round-off. This is not intended to allow out-of-domain physical inputs. Use `log10(T) + log10(kB)` instead of multiplying before taking the logarithm.
- In `GetOnDevice()`, compare the returned data pointer to the source pointer and attempt an independent deep copy if they alias. Independent grid ownership in this fallback remains to be verified.
- Use `SINGULARITY_USE_SPINER_WITH_HDF5` to guard the header. The exact build integration must be checked against the target branch.

## Input format and public contract

The supplied example `Zbar_W.hdf5` was inspected during preparation of this history. Its HDF5 structure is:

```text
/databox                       rank=2, dims=[77,110], index_types=[0,0]
/databox/data                  shape=(110,77)
/databox/grids/grid_[1]        shape=(77,)   temperature
/databox/grids/grid_[2]        shape=(110,)  density
```

Neither grid has attributes in this example. Axis interpretation is based on the human's clarification. The implementation assumes both axes are base-10 logarithmic, temperature in eV and density in g/cc, and that Zbar is stored linearly. Public temperature bounds and arguments are in Kelvin, with `kB = 8.617333262145e-5 eV/K`.

## Proposed review and testing plan

No successful compilation, numerical comparison, sanitizer run, GPU test, or local repository integration is claimed by this history.

1. Review the entire header against the pinned Spiner and Ports-of-Call versions, including header paths, exact API signatures, error macros, grid indexing and build flags.
2. Build a CPU-only debug configuration. Verify the supplied tungsten file loads, reports 110 density and 77 temperature points, and returns consistent physical limits.
3. Generate regular and non-uniform test tables from the analytical surface `Zbar(x,y) = 5 + 0.5*x + 0.2*y + 0.1*x*y`, where `x=log10(rho)` and `y=log10(T_eV)`. Check multiple asymmetric interior states and exact tabulated points; compare with the analytic function and SciPy `RegularGridInterpolator` for the tungsten file.
4. Test all four exact physical endpoints and corners, just-inside and just-outside queries, NaN, infinity, zero, negative inputs and uninitialized/finalized models. Check the actual portable error path using backend-appropriate tests, not merely `IsInBounds()`.
5. Test missing files, malformed metadata, mixed grids, invalid dimensions and non-finite data. Post-load validation may not prevent errors inside Spiner's loader; verify constructor cleanup, including partially initialized grid allocations.
6. Run repeated construction/finalization under AddressSanitizer or an equivalent tool. Verify repeated `Finalize()` on one handle and the documented prohibition on finalizing shared shallow aliases independently.
7. Verify `GetOnDevice()` ownership for both regular and non-uniform grids in CPU-only and accelerator builds. In particular, ensure `deepCopy()` does not leave grid aliases in the CPU fallback. Compare CPU/GPU results, synchronize before cleanup and verify independent finalization.
8. Register the header for installation and add Catch2 tests and fixtures to the appropriate CMake targets. Verify both HDF5-enabled and disabled builds. Prefer self-generated test fixtures if feasible.
9. Review the API and failure behavior with maintainers before integrating with downstream hydrocodes or adding EOS variant support.

## Proposed reviewer-friendly changeset organization

- First reviewable chunk: standalone host-side loader, metadata validation, interpolation, bounds handling, and CPU tests.
- Second chunk: explicit lifetime management and tests for failed loads and memory ownership (include essential cleanup in the first chunk if needed for correctness).
- Third chunk: device transfer, portable error behavior, and accelerator tests.
- Final chunk: build/install registration, documentation, and any downstream integration agreed with maintainers.

Avoid unrelated refactors. Do not include the supplied tungsten table in an MR without confirming that it is appropriate to distribute; synthetic fixtures are sufficient for basic interpolation tests.

## Submission and accountability

The AI-generated header is a draft, not a verified production implementation. The submitting human author owns the submitted code and is responsible for understanding, reviewing, testing, and correcting it. The AI assistance disclaimer is recorded in the header. The MR number and final test results should be added by the author when available.
