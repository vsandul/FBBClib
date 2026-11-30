#include <fbbc-lib.h>

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TROOT.h>
#include <TString.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <cstddef>
#include <filesystem>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

void example(const char* inputPath = "example_script/Particles.root",
             const char* outputPath = "fbbc_example_output.root")
{
    std::error_code fileError;
    if (std::filesystem::equivalent(inputPath, outputPath, fileError)) {
        throw std::invalid_argument("The input and output ROOT files must be different");
    }

    std::unique_ptr<TFile> input(TFile::Open(inputPath, "READ"));
    if (!input || input->IsZombie()) {
        throw std::runtime_error(std::string("Cannot open input ROOT file: ") + inputPath);
    }

    TTree* tree = input->Get<TTree>("particles");
    if (!tree) {
        throw std::runtime_error("Input ROOT file has no TTree named particles");
    }
    const char* requiredBranches[] = {"npart", "p0", "px", "py", "pz", "charge"};
    for (const char* branch : requiredBranches) {
        if (!tree->GetBranch(branch)) {
            throw std::runtime_error(std::string("Missing particles branch: ") + branch);
        }
    }

    TTreeReader reader(tree);
    TTreeReaderValue<Int_t> trackCount(reader, "npart");
    TTreeReaderArray<Double_t> energy(reader, "p0");
    TTreeReaderArray<Double_t> px(reader, "px");
    TTreeReaderArray<Double_t> py(reader, "py");
    TTreeReaderArray<Double_t> pz(reader, "pz");
    TTreeReaderArray<Int_t> charge(reader, "charge");

    // Plate positions and radii are in mm. Readout time precision is in ps.
    FBBCDetector detector({-850, -630, -500, 500, 630, 850}, 15, 25, 8, 8, 0.9, 50);
    const auto platePositions = detector.GetPlatesDistances();
    const auto etaCoverage = detector.GetPlatesPseudorapidity();
    std::vector<std::unique_ptr<TH1D>> timeHistograms;
    for (std::size_t plate = 0; plate < platePositions.size(); ++plate) {
        std::cout << "MCP at z = " << platePositions[plate] << " mm covers eta ["
                  << etaCoverage[plate][0] << ", " << etaCoverage[plate][1] << "]\n";

        const auto name = TString::Format("Time distr. %zu, %3.1f mm", plate, platePositions[plate]);
        auto histogram = std::make_unique<TH1D>(name.Data(), name.Data(), 2000, 0, 40000);
        histogram->GetXaxis()->SetTitle("Time of flight (ps)");
        histogram->GetYaxis()->SetTitle("Hits");
        histogram->SetDirectory(nullptr);
        timeHistograms.push_back(std::move(histogram));
    }

    TH1D vertexHistogram("Z dist.", "Vertex z;z (mm);Events", 100, -1250, 1250);
    vertexHistogram.SetDirectory(nullptr);
    std::mt19937 generator{std::random_device{}()};
    std::normal_distribution<double> sampleVertexZ{0.0, 250.0};

    const auto eventCount = tree->GetEntries();
    for (Long64_t event = 0; event < eventCount; ++event) {
        if (!reader.Next()) {
            throw std::runtime_error("Cannot read particles entry " + std::to_string(event));
        }

        const int tracks = *trackCount;
        const auto size = static_cast<std::size_t>(tracks);
        if (tracks < 0 || energy.GetSize() != size || px.GetSize() != size ||
            py.GetSize() != size || pz.GetSize() != size || charge.GetSize() != size) {
            throw std::runtime_error("Mismatched track counts in particles entry " +
                                     std::to_string(event));
        }

        const double vertexZ = sampleVertexZ(generator);
        vertexHistogram.Fill(vertexZ);

        std::vector<ParticleFBBC> particles;
        particles.reserve(size);
        for (std::size_t track = 0; track < size; ++track) {
            if (charge[track] != 0) {
                particles.push_back(ParticleFBBC::FromCartesian(
                    static_cast<int>(track), energy[track], px[track], py[track], pz[track], vertexZ));
            }
        }

        detector.SetParticlesFBBC(std::move(particles));
        const auto hits = detector.GetOutputVector();
        for (std::size_t plate = 0; plate < hits.size(); ++plate) {
            for (const PartTime& hit : hits[plate]) {
                timeHistograms[plate]->Fill(hit.Time);
            }
        }
    }

    std::unique_ptr<TFile> output(TFile::Open(outputPath, "RECREATE"));
    if (!output || output->IsZombie()) {
        throw std::runtime_error(std::string("Cannot create output ROOT file: ") + outputPath);
    }
    for (const auto& histogram : timeHistograms) {
        if (output->WriteObject(histogram.get(), histogram->GetName()) <= 0) {
            throw std::runtime_error(std::string("Cannot write histogram: ") + histogram->GetName());
        }
    }
    if (output->WriteObject(&vertexHistogram, vertexHistogram.GetName()) <= 0) {
        throw std::runtime_error("Cannot write the vertex histogram");
    }
    output->Close();
    if (output->TestBit(TFile::kWriteError)) {
        throw std::runtime_error(std::string("Error writing output ROOT file: ") + outputPath);
    }
    std::cout << "Processed " << eventCount << " events. Wrote " << outputPath << '\n';

    if (!gROOT->IsBatch()) {
        // ROOT manages the canvas and the copies drawn on it.
        auto* canvas = new TCanvas("fbbcExample", "FBBC detector", 1000, 600);
        canvas->Divide(2, 1);
        canvas->cd(1);
        timeHistograms.front()->DrawCopy();
        canvas->cd(2);
        vertexHistogram.DrawCopy();
    }
}
