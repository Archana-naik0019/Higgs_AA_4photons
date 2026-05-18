void overlayNPhotons(int step = 1)
{

    //const int nMass = 10;
    //int masses[nMass] = {15,20,25,30,35,40,45,50,55,60};
    
    const int nMass = 4;
    int masses[nMass] = {15,30,45,60};

    int colors[] = {
        kBlack, kRed, kBlue, kGreen+2,
        kMagenta, kOrange+7, kCyan+2,
        kViolet, kPink+7, kAzure+2
    };

    gStyle->SetOptStat(0);

    TCanvas *c1 =
        new TCanvas("c_gen",
                    "Gen Photon Multiplicity",
                    900,700);

    gPad->SetGrid();
    gPad->SetLogy();

    TLegend *leg1 =
        new TLegend(0.65,0.65,0.88,0.88);

    bool firstGen = true;
    
    

    TCanvas *c2 =
        new TCanvas("c_reco",
                    "Reco Photon Multiplicity",
                    900,700);

    gPad->SetGrid();
    gPad->SetLogy();

    TLegend *leg2 =
        new TLegend(0.65,0.65,0.88,0.88);

    bool firstReco = true;

    for (int m = 0; m < nMass; m += step)
    {
        int mass = masses[m];

        TString filename =
            Form("A%d_merged_out.root", mass);

        TFile *f = TFile::Open(filename);

        if (!f || f->IsZombie()) {
            cout << "Cannot open "
                 << filename << endl;
            continue;
        }

        //for gen
        TH1F *hGen =
            (TH1F*)f->Get("gen_nphotons_after");
        

        if (hGen)
        {
            hGen = (TH1F*)hGen->Clone();
            hGen->GetXaxis()->SetLimits(-0.5, 9.5);

            hGen->SetDirectory(0);

            hGen->SetLineColor(colors[m]);
            hGen->SetLineWidth(2);

            hGen->SetTitle(
                "Gen Photon Multiplicity;N_{#gamma};Entries"
            );

            c1->cd();

            if (firstGen) {
                hGen->Draw("HIST");
                firstGen = false;
            }
            else {
                hGen->Draw("HIST SAME");
            }

            leg1->AddEntry(
                hGen,
                Form("m_{A} = %d GeV", mass),
                "l"
            );
        }

        // for reco
        TH1F *hReco =
            (TH1F*)f->Get("reco_nphotons_after");

        if (hReco)
        {
            hReco = (TH1F*)hReco->Clone();
            hGen->GetXaxis()->SetLimits(-0.5, 9.5);

            hReco->SetDirectory(0);

            hReco->SetLineColor(colors[m]);
            hReco->SetLineWidth(2);

            hReco->SetTitle(
                "Reco Photon Multiplicity;N_{#gamma};Entries"
            );

            c2->cd();

            if (firstReco) {
                hReco->Draw("HIST");
                firstReco = false;
            }
            else {
                hReco->Draw("HIST SAME");
            }

            leg2->AddEntry(
                hReco,
                Form("m_{A} = %d GeV", mass),
                "l"
            );
        }

        f->Close();
    }

    c1->cd();
    leg1->Draw();

    c2->cd();
    leg2->Draw();

    c1->SaveAs("overlay_gen_nphotons_after.png");
    c2->SaveAs("overlay_reco_nphotons_after.png");
}
