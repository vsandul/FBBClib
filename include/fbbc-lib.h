#pragma once

#include <cstddef>
#include <vector>

#ifdef __CLING__
#include <Rtypes.h>
R__LOAD_LIBRARY(libfbbc)
#endif

inline constexpr double PI = 3.14159265358979323846;
inline constexpr double SPEED_OF_LIGHT = 0.299792458; // mm/ps

/// Pseudorapidity at cylindrical radius r >= 0 and signed displacement z.
double RZtoEta(double r, double z);

/// Uniform draw from [first, last). Equal endpoints return that endpoint.
double GetRandomNumber(double first = 0.0, double last = 1.0);

struct ParticleFBBC {
    int Id;      ///< Index of the track in the source event.
    double E;    ///< Energy in GeV.
    double P;    ///< Momentum magnitude in GeV·ps/mm (legacy storage).
    double Pz;   ///< Signed longitudinal momentum in GeV·ps/mm (legacy storage).
    double Phi;  ///< Azimuth in radians in [-pi, pi].
    double Z;    ///< Longitudinal vertex coordinate in mm.

    /// Convert Cartesian momentum components given as numerical values in GeV/c.
    static ParticleFBBC FromCartesian(int id, double energy, double px, double py,
                                     double pz, double vertexZ);
};

struct PartTime {
    double Time;          ///< Time of flight from the vertex to the MCP, in ps.
    int Id;               ///< Track index from ParticleFBBC.
    std::size_t Rad_sec;  ///< Zero-based radial sector, counted from the inner edge.
    std::size_t Ang_sec;  ///< Zero-based azimuth sector, counted from -pi.
};

bool operator==(const PartTime& lhs, const PartTime& rhs);
bool operator<(const PartTime& lhs, const PartTime& rhs);
bool operator>(const PartTime& lhs, const PartTime& rhs);

class FBBCDetector {
public:
    /// Plate z coordinates and radii are in mm. Time precision is in ps.
    /// Throws std::invalid_argument for invalid geometry or response parameters.
    FBBCDetector(std::vector<double> plateDistances, double innerRadius, double outerRadius,
                 std::size_t radialSectors, std::size_t angularSectors, double efficiency,
                 double timePrecision);

    std::size_t GetPlatesNumber() const;
    double GetEfficiency() const;
    double GetTimePrecision() const;
    double GetRInner() const;
    double GetROuter() const;
    std::size_t GetRadialSecNumber() const;
    std::size_t GetAngularSecNumber() const;

    /// Signed plate z coordinates in ascending order.
    std::vector<double> GetPlatesDistances() const;

    /// One {etaMin, etaMax} interval per plate for a vertex at z = 0.
    std::vector<std::vector<double>> GetPlatesPseudorapidity() const;

    /// Replace the current event with the supplied tracks.
    void SetParticlesFBBC(std::vector<ParticleFBBC> particles);

    /// Simulate the current event. Includes one vector per plate, even when empty.
    /// Hits are ordered by radial sector, angular sector and then arrival time.
    std::vector<std::vector<PartTime>> GetOutputVector();

private:
    std::vector<PartTime> SimulatePlate(double plateZ) const;

    std::vector<double> plateDistances_;
    double innerRadius_;
    double outerRadius_;
    std::size_t radialSectors_;
    std::size_t angularSectors_;
    double efficiency_;
    double timePrecision_;
    std::vector<ParticleFBBC> particles_;
};
