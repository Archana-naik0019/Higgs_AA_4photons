#include <ROOT/RDataFrame.hxx>
#include <TFile.h>
#include <ROOT/RVec.hxx>

#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>

using namespace std;
using namespace ROOT::VecOps;

// =====================================================
// Helper function: check isLastCopy flag
// imp number: 8192
// =====================================================
bool isLastCopy(unsigned short statusFlags) {
    const unsigned short lastCopyBit = 1 << 13;
    return (statusFlags & lastCopyBit) != 0;
}

int main(int argc, char** argv) {

    // =====================================================
    // Check arguments
    // =====================================================
    if (argc != 3) {
        cout << "Usage: ./eventlisting <input_root_file> <output_txt_file>" << endl;
        return 1;
    }

    string input_file  = argv[1];
    string output_file = argv[2];

    // =====================================================
    // Create RDataFrame
    // =====================================================
    ROOT::RDataFrame df("Events", input_file);

    // =====================================================
    // Open output text file
    // =====================================================
    ofstream fout(output_file);

    if (!fout.is_open()) {
        cerr << "Error opening output file!" << endl;
        return 1;
    }

    fout << "# File used : " << input_file << "\n";

    // =====================================================
    // Event counter
    // =====================================================
    int evt = 0;
    int eventsWithMoreThan4Photons = 0;

    // =====================================================
    // Loop over events safely using Foreach
    // =====================================================
    df.Foreach(

        [&](const RVec<int>& pdgId,
            const RVec<int>& status,
            const RVec<unsigned short>& statusF,
            const RVec<short>& mother,
            const RVec<float>& eta,
            const RVec<float>& mass,
            const RVec<float>& phi,
            const RVec<float>& pt)
        {

            // =====================================================
            // Count photons
            // =====================================================
            int nPhotons = 0;

            for (size_t i = 0; i < pdgId.size(); ++i) {
                if (pdgId[i] == 22)
                    nPhotons++;
            }
            if (nPhotons > 4)
                eventsWithMoreThan4Photons++;

            // =====================================================
            // Event header
            // =====================================================
            fout << "\n============================================================\n";
            fout << "Event Number : " << evt
                 << "   (Photons: " << nPhotons << ")\n";
            fout << "============================================================\n";

            fout << left
                 << setw(6)  << "Idx"
                 << setw(8)  << "PdgId"
                 << setw(8)  << "Status"
                 << setw(12) << "StatFlag"
                 << setw(12) << "isLastCopy"
                 << setw(18) << "MotherIdx"
                 << setw(12) << "eta"
                 << setw(12) << "mass"
                 << setw(12) << "phi"
                 << setw(12) << "pt"
                 << "\n";

            fout << "-----------------------------------------------------------------------------------------------\n";

            // =====================================================
            // Particle loop
            // =====================================================
            for (size_t j = 0; j < pdgId.size(); ++j) {

                bool lastCopy = isLastCopy(statusF[j]);

                fout << left
                     << setw(6)  << j
                     << setw(8)  << pdgId[j]
                     << setw(8)  << status[j]
                     << setw(12) << statusF[j]
                     << setw(12) << (lastCopy ? "YES" : "NO")
                     << setw(18) << mother[j]
                     << setw(12) << fixed << setprecision(4) << eta[j]
                     << setw(12) << fixed << setprecision(4) << mass[j]
                     << setw(12) << fixed << setprecision(4) << phi[j]
                     << setw(12) << fixed << setprecision(4) << pt[j]
                     << "\n";
            }

            evt++;

        },

        {
            "GenPart_pdgId",
            "GenPart_status",
            "GenPart_statusFlags",
            "GenPart_genPartIdxMother",
            "GenPart_eta",
            "GenPart_mass",
            "GenPart_phi",
            "GenPart_pt"
        }
    );

    // =====================================================
    // Close output file
    // =====================================================
    fout.close();
    
    cout << "Number of events with > 4 photons : "
            << eventsWithMoreThan4Photons << endl;

    cout << "Event listing saved to: " << output_file << endl;

    return 0;
}
