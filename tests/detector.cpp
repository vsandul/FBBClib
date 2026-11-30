#include <fbbc-lib.h>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {

void Require(bool condition, const char* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void CheckGeometry()
{
    FBBCDetector detector({100, -100, 1000}, 10, 30, 2, 4, 1, 0);
    detector.SetParticlesFBBC({
        ParticleFBBC::FromCartesian(0, 2.0, 0.15, 0.0, 1.0, 0.0),
        ParticleFBBC::FromCartesian(1, 2.0, 0.25, 0.0, -1.0, 0.0),
        ParticleFBBC::FromCartesian(2, 2.0, 0.0, 0.0, 1.0, 0.0),
        ParticleFBBC::FromCartesian(3, 2.0, 1.0, 0.0, 0.0, 100.0)
    });

    Require(detector.GetPlatesDistances() == std::vector<double>{-100, 100, 1000},
            "Plate z coordinates must be sorted");
    const auto coverage = detector.GetPlatesPseudorapidity();
    Require(coverage[0][0] < coverage[0][1] && coverage[0][1] < 0 &&
            coverage[1][0] > 0 && coverage[1][0] < coverage[1][1],
            "Eta ranges must be ordered on both sides");

    const auto hits = detector.GetOutputVector();
    const double expectedTime = 200.0 / SPEED_OF_LIGHT;
    Require(hits.size() == 3 && hits[0].size() == 1 && hits[1].size() == 1 && hits[2].empty(),
            "Each track must hit only the plate in its path, with empty plates retained");
    Require(hits[0][0].Id == 1 && hits[0][0].Rad_sec == 1 && hits[0][0].Ang_sec == 2 &&
            std::abs(hits[0][0].Time - expectedTime) < 1e-10,
            "Backward hit must report its sectors and time of flight");
    Require(hits[1][0].Id == 0 && hits[1][0].Rad_sec == 0 && hits[1][0].Ang_sec == 2 &&
            std::abs(hits[1][0].Time - expectedTime) < 1e-10,
            "Forward hit on an azimuth boundary must register once");
}

void CheckRadialBoundaries()
{
    const std::vector<ParticleFBBC> particles{{0, 2.0, 5.0, 4.0, PI, 0.0}};
    FBBCDetector internal({4}, 1, 5, 2, 4, 1, 0);
    internal.SetParticlesFBBC(particles);
    const auto internalHits = internal.GetOutputVector();
    Require(internalHits[0].size() == 1 && internalHits[0][0].Rad_sec == 1 &&
            internalHits[0][0].Ang_sec == 3, "Interior radial boundary belongs to one channel");

    FBBCDetector outerEdge({4}, 1, 3, 2, 4, 1, 0);
    outerEdge.SetParticlesFBBC(particles);
    const auto outerHits = outerEdge.GetOutputVector();
    Require(outerHits[0].size() == 1 && outerHits[0][0].Rad_sec == 1,
            "Outermost edge belongs to the last radial sector");
}

void CheckResponse()
{
    const std::vector<ParticleFBBC> particles{
        ParticleFBBC::FromCartesian(0, 1.14, 0.2, 0.1, 1.0, 0.0),
        ParticleFBBC::FromCartesian(1, 1.03, 0.2, 0.1, 1.0, 0.0),
        ParticleFBBC::FromCartesian(2, 1.10, 0.2, 0.1, 1.0, 0.0),
        ParticleFBBC::FromCartesian(3, 1.03, 0.2, -0.1, 1.0, 0.0)
    };
    FBBCDetector detector({100}, 10, 30, 2, 4, 1, 30);
    detector.SetParticlesFBBC(particles);
    const auto hits = detector.GetOutputVector();
    Require(hits[0].size() == 3 && hits[0][0].Id == 3 &&
            hits[0][1].Id == 1 && hits[0][2].Id == 0,
            "Dead time applies per sector from the last registered hit");

    FBBCDetector disabled({100}, 10, 30, 2, 4, 0, 0);
    disabled.SetParticlesFBBC(particles);
    Require(disabled.GetOutputVector()[0].empty(), "Zero efficiency must discard every hit");
    detector.SetParticlesFBBC({});
    Require(detector.GetOutputVector()[0].empty(), "An empty event must replace the last event");
}

} // namespace

int main()
{
    try {
        CheckGeometry();
        CheckRadialBoundaries();
        CheckResponse();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
