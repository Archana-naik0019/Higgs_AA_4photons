#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <iostream>
#include <fstream>
#include <unordered_map>
#include <vector>
#include <string>

using namespace std;
using namespace ROOT::VecOps;

// --------------------------------------------------
// Build children map
unordered_map<int, vector<int>> build_children_map(const RVec<int>& mothers) {
    unordered_map<int, vector<int>> children;
    for (size_t i = 0; i < mothers.size(); i++) {
        children[i] = {};
    }
    for (size_t i = 0; i < mothers.size(); i++) {
        int mom = mothers[i];
        if (mom >= 0) {
            children[mom].push_back(i);
        }
    }
    return children;
}

// --------------------------------------------------
// Recursive decay tree printer
string get_decay_tree(const RVec<int>& pdgId,
                      const RVec<int>& status,
                      const RVec<float>& pt,
                      const RVec<float>& eta,
                      const RVec<float>& phi,
                      const RVec<float>& mass,
                      unordered_map<int, vector<int>>& children_map,
                      int idx, int level = 0)
{
    string indent(level * 2, ' ');

    string line = indent +
        to_string(pdgId[idx]) +
        " (status=" + to_string(status[idx]) + ") "
        + "pt=" + to_string(pt[idx])
        + " eta=" + to_string(eta[idx])
        + " phi=" + to_string(phi[idx])
        + " mass=" + to_string(mass[idx]) + "\n";

    for (auto child : children_map[idx]) {
        line += get_decay_tree(pdgId, status, pt, eta, phi, mass,
                               children_map, child, level + 1);
    }

    return line;
}

// --------------------------------------------------
int main(int argc, char** argv) {

    if (argc < 3) {
        cout << "Usage: ./decayTree input.root output.txt" << endl;
        return 1;
    }

    string input_file = argv[1];
    string output_file = argv[2];

    bool require_status23 = false; // toggle manually if needed

    ROOT::RDataFrame df("Events", input_file);

    ofstream fout(output_file);

    int evt_counter = 0;

    df.Foreach(
        [&](const RVec<int>& pdgId,
            const RVec<unsigned short>& status,
            const RVec<short>& mothers,
            const RVec<float>& pt,
            const RVec<float>& eta,
            const RVec<float>& phi,
            const RVec<float>& mass)
        {
            auto children_map = build_children_map(mothers);

            for (size_t i = 0; i < pdgId.size(); i++) {

                // select photons
                if (pdgId[i] != 22) continue;

                if (require_status23 && status[i] != 23) continue;

                int mom_idx = mothers[i];
                if (mom_idx < 0) continue;

                // climb to root ancestor
                int root = mom_idx;
                while (root >= 0 && mothers[root] >= 0) {
                    root = mothers[root];
                }

                fout << "\nEvent " << evt_counter << "\n";
                fout << get_decay_tree(pdgId, status, pt, eta, phi, mass,
                                       children_map, root);
            }

            evt_counter++;

        },
        {
            "GenPart_pdgId",
            "GenPart_status",
            "GenPart_genPartIdxMother",
            "GenPart_pt",
            "GenPart_eta",
            "GenPart_phi",
            "GenPart_mass"
        }
    );

    fout.close();

    cout << "Decay chains saved to: " << output_file << endl;
    return 0;
}
