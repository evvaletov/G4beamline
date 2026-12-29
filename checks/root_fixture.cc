// SPDX-License-Identifier: GPL-2.0-or-later
#include "TFile.h"
#include "TNtuple.h"
#include "TLeaf.h"
#include <string>
#include <limits>
int main(int argc, char **argv) {
    if (argc == 2) {
        TFile traces(argv[1], "READ");
        if (traces.IsZombie()) return 3;
        for (int i=1; i<=4; ++i) {
            auto name="Trace/Ev"+std::to_string(i)+"Trk1";
            TNtuple *tree=nullptr;
            traces.GetObject(name.c_str(), tree);
            if (!tree || tree->GetEntries()<2 || tree->GetEntry(0)<=0) return 4;
            auto *event=tree->GetLeaf("EventID");
            if (!event || event->GetValue()!=i) return 5;
        }
        return 0;
    }
    TFile output("inputs.root", "NEW");
    if (output.IsZombie() || !output.mkdir("VirtualDetector")) return 1;
    output.cd("VirtualDetector");
    for (int mask=0; mask<8; ++mask) {
        std::string name="D"+std::to_string(mask);
        std::string columns="x:y:z:Px:Py:Pz:t:PDGid:EventID:TrackID:ParentID:Weight";
        const char *pol[] = {":PolX", ":PolY", ":PolZ"};
        float values[15] = {0,0,0,0,0,200,0,2212,1,1,0,1};
        int n=12;
        for (int j=0; j<3; ++j) {
            if (mask & (1<<j)) {
                columns += pol[j];
                values[n++] = .1f*(j+1);
            }
        }
        TNtuple nt(name.c_str(),"",columns.c_str());
        if (nt.Fill(values)<0 || nt.Write()<=0) return 2;
    }
    struct Invalid {
        const char *name;
        int field;
        float value;
    };
    const Invalid cases[] = {{"Fraction", 7, 13.5f}, {"Range", 8, 2147483648.f},
                             {"Negative", 9, -1}, {"Nonfinite", 4, std::numeric_limits<float>::quiet_NaN()}};
    for (const auto &item : cases) {
        float values[12] = {0,0,0,0,0,200,0,2212,1,1,0,1};
        values[item.field] = item.value;
        TNtuple nt(item.name,"","x:y:z:Px:Py:Pz:t:PDGid:EventID:TrackID:ParentID:Weight");
        if (nt.Fill(values)<0 || nt.Write()<=0) return 6;
    }
    return 0;
}
