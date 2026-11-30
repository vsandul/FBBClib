# FBBClib

FBBClib is a C++ library for simulating the Fast Beam-Beam Collisions (FBBC)
detector proposed for NICA. The detector uses annular microchannel plates (MCPs)
on either side of the interaction point to measure when charged particles arrive.
Each plate is divided into radial and azimuthal readout sectors.

<table>
  <tr>
    <td><img src="pictures/fbbc.png" width="360" alt="MCP plate layout around the interaction point"></td>
    <td><img src="pictures/mcp_plate.png" width="280" alt="Radial and azimuthal sectors of an MCP"></td>
  </tr>
</table>

## Build and run the ROOT example

The library needs CMake 3.16 or later and a C++17 compiler. The example uses
the ROOT 6 interpreter. [ROOT installation guide](https://root.cern/install/)

Run these commands from the repository root on macOS or Linux.

```sh
cmake -S . -B build
cmake --build build

export ROOT_INCLUDE_PATH="$PWD/include${ROOT_INCLUDE_PATH:+:$ROOT_INCLUDE_PATH}"
case "$(uname -s)" in
  Darwin) export DYLD_LIBRARY_PATH="$PWD/build${DYLD_LIBRARY_PATH:+:$DYLD_LIBRARY_PATH}" ;;
  Linux)  export LD_LIBRARY_PATH="$PWD/build${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
esac
root -l -b -q example_script/example.cxx
```

The example uses `#include <fbbc-lib.h>`. Cling loads the compiled `libfbbc`
when it reads that header. `ROOT_INCLUDE_PATH` points to the header, and the
platform's library search path points to `libfbbc`. To run interactively,
start `root -l` from the same directory after exporting the paths.

```cpp
.x example_script/example.cxx
```

The example reads the 101 entries in the bundled SMASH Au+Au sample at
√s = 11 GeV, selects charged tracks and samples a Gaussian vertex position
with σ = 250 mm. It writes six MCP time-of-flight histograms and one vertex-z histogram to
`fbbc_example_output.root`. In an interactive session it also draws the first
plate's time histogram and the vertex histogram. Both vertex sampling and MCP
efficiency are stochastic.

To use another input or output file, pass their paths to the macro.

```sh
root -l -b -q 'example_script/example.cxx("example_script/Particles.root", "build/my_output.root")'
```

Input files use a `TTree` named `particles` with integer `npart` and per-track
arrays `p0`, `px`, `py`, `pz` (double) and `charge` (integer). The arrays
contain `npart` elements per event.

If Apple Clang cannot find `<cstddef>`, build with the libc++ headers from
the selected macOS SDK.

```sh
CPLUS_INCLUDE_PATH="$(xcrun --show-sdk-path)/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}" \
  cmake --build build
```

## Use from C++

```cpp
#include <fbbc-lib.h>

void simulateEvent()
{
    // Plate z coordinates, inner and outer radii, radial and angular sector
    // counts, detection efficiency, and minimum resolvable time separation.
    FBBCDetector detector({-500.0, 500.0}, 15.0, 25.0, 8, 8, 1.0, 50.0);

    // Track ID, energy, px, py, pz, vertex z.
    detector.SetParticlesFBBC({
        ParticleFBBC::FromCartesian(0, 1.01, 0.04, 0.0, 1.0, 0.0)
    });

    const auto hits = detector.GetOutputVector();
    // hits[1][0] is the hit on the plate at +500 mm.
}
```

In a standalone CMake project, link against the installed target.

```cmake
find_package(FBBClib CONFIG REQUIRED)
target_link_libraries(my_analysis PRIVATE FBBClib::fbbc)
```

Install to a local prefix with `cmake --install build --prefix "$PWD/build/install"`
and pass that prefix to the consuming project's `CMAKE_PREFIX_PATH`.
If FBBClib is already part of your build via `add_subdirectory`, link the same
target directly. The compiled library has no ROOT dependency.

## Detector model and API

- `ParticleFBBC::FromCartesian(id, energy, px, py, pz, vertexZ)` takes energy in
  GeV, numerical momentum components in GeV/c and vertex z in mm. It converts
  momentum to the historical storage convention for `ParticleFBBC::P` and
  `Pz`, which is GeV·ps/mm. Existing aggregate initializers can keep passing
  their historically scaled values. `Phi` is the azimuth in radians.
- The model projects each track from its vertex along a straight line. The MCP
  radius is `abs(plateZ - vertexZ) * pT / abs(pz)`, and time of flight is
  `abs(plateZ - vertexZ) * energy / (abs(pz) * c)` when the numerical momentum
  is in GeV/c and `c = 0.299792458 mm/ps`. A candidate must travel toward the
  plate, reach its annulus and pass the efficiency draw. The caller selects
  which tracks to simulate.
- Radial sectors run from the inner to the outer radius. Angular sectors run
  from −π to +π. Each sector includes its lower edge, and the final sector also
  includes the upper edge. Each crossing maps to a single channel. In a
  channel, a hit is recorded if it arrives more than `timePrecision` ps after
  the last registered hit.
- `GetOutputVector()` returns a `std::vector<std::vector<PartTime>>` in
  ascending plate-z order. Each plate has an entry, including plates with no
  hits. Its hits are ordered by radial sector, angular sector and then time.
  Each hit carries `Time` in ps, the input track `Id` and zero-based
  `Rad_sec` and `Ang_sec`. Each call runs the simulation for the current event.
- `GetPlatesPseudorapidity()` returns one `{etaMin, etaMax}` interval per plate
  for a vertex at z = 0. `RZtoEta(r, z)` computes pseudorapidity from cylindrical
  radius and signed z displacement. `GetRandomNumber()` samples uniformly from
  `[0, 1)` by default.
- Detector geometry uses signed plate coordinates and radii in mm. The
  constructor requires finite geometry, `0 <= innerRadius < outerRadius`,
  positive sector counts, efficiency in `[0, 1]` and finite nonnegative time
  precision. Invalid values raise `std::invalid_argument`.

Run the detector checks with `(cd build && ctest --output-on-failure)`.

The detector design is described by A. A. Baldin, G. A. Feofilov, P. Har'yuzov
and F. F. Valiev in *Nuclear Instruments and Methods in Physics Research A*,
vol. 958 (2020), article 162154. [Detector paper](https://doi.org/10.1016/j.nima.2019.04.108)

The bundled event sample comes from [SMASH](https://smash-transport.github.io/).
The library is distributed under the [GNU GPL](LICENSE).
