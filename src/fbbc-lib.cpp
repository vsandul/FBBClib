#include "fbbc-lib.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <tuple>
#include <utility>

namespace {

std::size_t SectorIndex(double position, double lower, double upper, std::size_t count)
{
    const double index = (position - lower) / (upper - lower) * static_cast<double>(count);
    return index >= static_cast<double>(count) ? count - 1 : static_cast<std::size_t>(index);
}

} // namespace

bool operator==(const PartTime& lhs, const PartTime& rhs)
{
    return std::tie(lhs.Time, lhs.Id, lhs.Rad_sec, lhs.Ang_sec) ==
           std::tie(rhs.Time, rhs.Id, rhs.Rad_sec, rhs.Ang_sec);
}

bool operator<(const PartTime& lhs, const PartTime& rhs)
{
    return lhs.Time < rhs.Time;
}

bool operator>(const PartTime& lhs, const PartTime& rhs)
{
    return rhs < lhs;
}

double RZtoEta(double r, double z)
{
    if (r < 0.0 || (r == 0.0 && z == 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::asinh(z / std::abs(r));
}

double GetRandomNumber(double first, double last)
{
    if (!(first <= last) || !std::isfinite(last - first)) {
        throw std::invalid_argument("Invalid uniform sampling interval");
    }
    if (first == last) {
        return first;
    }

    thread_local std::mt19937_64 generator{std::random_device{}()};
    return std::uniform_real_distribution<double>{first, last}(generator);
}

ParticleFBBC ParticleFBBC::FromCartesian(int id, double energy, double px, double py,
                                        double pz, double vertexZ)
{
    return {id, energy, std::hypot(px, py, pz) / SPEED_OF_LIGHT,
            pz / SPEED_OF_LIGHT, std::atan2(py, px), vertexZ};
}

FBBCDetector::FBBCDetector(std::vector<double> plateDistances, double innerRadius,
                           double outerRadius, std::size_t radialSectors,
                           std::size_t angularSectors, double efficiency, double timePrecision)
    : plateDistances_(std::move(plateDistances)),
      innerRadius_(innerRadius),
      outerRadius_(outerRadius),
      radialSectors_(radialSectors),
      angularSectors_(angularSectors),
      efficiency_(efficiency),
      timePrecision_(timePrecision)
{
    if (!(innerRadius_ >= 0.0 && outerRadius_ > innerRadius_) || !std::isfinite(outerRadius_)) {
        throw std::invalid_argument("MCP radii must be finite and satisfy 0 <= inner < outer");
    }
    if (radialSectors_ == 0 || angularSectors_ == 0) {
        throw std::invalid_argument("MCP sector counts must be positive");
    }
    if (!(efficiency_ >= 0.0 && efficiency_ <= 1.0)) {
        throw std::invalid_argument("MCP efficiency must be in [0, 1]");
    }
    if (!(timePrecision_ >= 0.0) || !std::isfinite(timePrecision_)) {
        throw std::invalid_argument("MCP time precision must be finite and nonnegative");
    }
    if (!std::all_of(plateDistances_.begin(), plateDistances_.end(),
                     [](double z) { return std::isfinite(z); })) {
        throw std::invalid_argument("MCP z coordinates must be finite");
    }
    std::sort(plateDistances_.begin(), plateDistances_.end());
}

std::size_t FBBCDetector::GetPlatesNumber() const { return plateDistances_.size(); }
double FBBCDetector::GetEfficiency() const { return efficiency_; }
double FBBCDetector::GetTimePrecision() const { return timePrecision_; }
double FBBCDetector::GetRInner() const { return innerRadius_; }
double FBBCDetector::GetROuter() const { return outerRadius_; }
std::size_t FBBCDetector::GetRadialSecNumber() const { return radialSectors_; }
std::size_t FBBCDetector::GetAngularSecNumber() const { return angularSectors_; }

std::vector<double> FBBCDetector::GetPlatesDistances() const
{
    return plateDistances_;
}

std::vector<std::vector<double>> FBBCDetector::GetPlatesPseudorapidity() const
{
    std::vector<std::vector<double>> intervals;
    intervals.reserve(plateDistances_.size());

    for (double plateZ : plateDistances_) {
        const double innerEta = plateZ == 0.0 ? 0.0 : RZtoEta(innerRadius_, plateZ);
        const double outerEta = RZtoEta(outerRadius_, plateZ);
        intervals.push_back({std::min(innerEta, outerEta), std::max(innerEta, outerEta)});
    }
    return intervals;
}

void FBBCDetector::SetParticlesFBBC(std::vector<ParticleFBBC> particles)
{
    particles_ = std::move(particles);
}

std::vector<PartTime> FBBCDetector::SimulatePlate(double plateZ) const
{
    if (efficiency_ == 0.0) {
        return {};
    }

    std::vector<PartTime> hits;
    for (const ParticleFBBC& particle : particles_) {
        const double displacement = plateZ - particle.Z;
        const double longitudinalMomentum = std::abs(particle.Pz);
        if (!(particle.E > 0.0 && longitudinalMomentum > 0.0 &&
              particle.P >= longitudinalMomentum && particle.Phi >= -PI && particle.Phi <= PI) ||
            !std::isfinite(particle.P) || !std::isfinite(displacement) ||
            displacement == 0.0 || std::signbit(displacement) != std::signbit(particle.Pz)) {
            continue;
        }

        // A straight track reaches the plate at r = |dz| * pT / |pz|.
        const double relativeDifference = (particle.P - longitudinalMomentum) / longitudinalMomentum;
        const double radius = std::abs(displacement) *
                              std::sqrt(relativeDifference * (relativeDifference + 2.0));
        if (!(radius >= innerRadius_ && radius <= outerRadius_)) {
            continue;
        }

        const double time = (displacement / particle.Pz) * particle.E /
                            (SPEED_OF_LIGHT * SPEED_OF_LIGHT);
        if (!std::isfinite(time) || (efficiency_ < 1.0 && GetRandomNumber() >= efficiency_)) {
            continue;
        }

        hits.push_back({time, particle.Id,
                        SectorIndex(radius, innerRadius_, outerRadius_, radialSectors_),
                        SectorIndex(particle.Phi, -PI, PI, angularSectors_)});
    }

    std::stable_sort(hits.begin(), hits.end(), [](const PartTime& lhs, const PartTime& rhs) {
        return std::tie(lhs.Rad_sec, lhs.Ang_sec, lhs.Time) <
               std::tie(rhs.Rad_sec, rhs.Ang_sec, rhs.Time);
    });

    // Compare each hit with the last registered hit in its readout channel.
    std::vector<PartTime> registeredHits;
    registeredHits.reserve(hits.size());
    for (const PartTime& hit : hits) {
        if (!registeredHits.empty()) {
            const PartTime& previous = registeredHits.back();
            if (hit.Rad_sec == previous.Rad_sec && hit.Ang_sec == previous.Ang_sec &&
                hit.Time - previous.Time <= timePrecision_) {
                continue;
            }
        }
        registeredHits.push_back(hit);
    }
    return registeredHits;
}

std::vector<std::vector<PartTime>> FBBCDetector::GetOutputVector()
{
    std::vector<std::vector<PartTime>> results;
    results.reserve(plateDistances_.size());
    for (double plateZ : plateDistances_) {
        results.push_back(SimulatePlate(plateZ));
    }
    return results;
}
