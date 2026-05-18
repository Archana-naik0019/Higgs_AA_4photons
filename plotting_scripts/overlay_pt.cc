void overlayPhotonPt() {

    // -----------------------------
    // Mass points
    // -----------------------------
    const int nMass = 10;
    int masses[nMass] = {15,20,25,30,35,40,45,50,55,60};

    // Colors for photon1..4
    int colors[4]  = {kBlack, kRed, kBlue, kGreen+2};
    int markers[4] = {20, 21, 22, 23};
    
    gStyle->SetOptStat(0);

    // -----------------------------
    // Loop over files
    // -----------------------------
    for (int m = 0; m < nMass; m++) {

        int mass = masses[m];

        TString filename =
            Form("A%d_merged_out.root", mass);

        TFile *f = TFile::Open(filename);

        if (!f || f->IsZombie()) {
            cout << "Cannot open " << filename << endl;
            continue;
        }

        // -----------------------------
        // Canvas
        // -----------------------------
        TCanvas *c =
            new TCanvas(Form("c_%d",mass),
                        Form("Photon pT A=%d",mass),
                        900,700);

        gPad->SetGrid();
        gPad->SetLogy();

        TLegend *leg =
            new TLegend(0.62,0.78,0.88,0.90);

        leg->SetBorderSize(1);
        leg->SetLineColor(kBlack);
        leg->SetLineWidth(1);
        leg->SetTextSize(0.02);

        bool first = true;

        // -----------------------------
        // Loop over photon histograms
        // -----------------------------
        for (int i = 1; i <= 4; i++) {

            TString histname =
                Form("reco_pt%d", i);

            TH1F *h =
                (TH1F*)f->Get(histname);

            if (!h) {
                cout << "Missing histogram "
                     << histname
                     << " in "
                     << filename << endl;
                continue;
            }
        
        //%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%            
        // =====================================================
        // Vertical cut lines
        // =====================================================

        double ymin = 1;      // for log scale
        double ymax = 1e6;

        TLine *line30 = new TLine(30, ymin, 30, ymax);
        line30->SetLineColor(kRed+1);
        line30->SetLineStyle(2);
        line30->SetLineWidth(2);
        line30->Draw();

        TLine *line18 = new TLine(18, ymin, 18, ymax);
        line18->SetLineColor(kBlue+1);
        line18->SetLineStyle(2);
        line18->SetLineWidth(2);
        line18->Draw();

        TLine *line15 = new TLine(15, ymin, 15, ymax);
        line15->SetLineColor(kGreen+2);
        line15->SetLineStyle(2);
        line15->SetLineWidth(2);
        line15->Draw();


        // =====================================================
        // Custom statistics box
        // =====================================================

        // Retrieve histograms again for counting
        TH1F *h1 = (TH1F*)f->Get("reco_pt1");
        TH1F *h2 = (TH1F*)f->Get("reco_pt2");
        TH1F *h3 = (TH1F*)f->Get("reco_pt3");
        TH1F *h4 = (TH1F*)f->Get("reco_pt4");
        
        
        int totalEntries = h1->GetEntries();

        // Photon 1 : entries below 30
        int bin30 = h1->FindBin(30.0);
        double nBelow30 =
            h1->Integral(1, bin30-1);

        // Photon 2 : entries below 18
        int bin18 = h2->FindBin(18.0);
        double nBelow18 =
            h2->Integral(1, bin18-1);

        // Photon 3 : entries below 15
        int bin15_h3 = h3->FindBin(15.0);
        double nBelow15_h3 =
            h3->Integral(1, bin15_h3-1);

        // Photon 4 : entries below 15
        int bin15_h4 = h4->FindBin(15.0);
        double nBelow15_h4 =
            h4->Integral(1, bin15_h4-1);

        // Create TPaveText stat box
        TPaveText *stats =
            new TPaveText(0.62,0.58,0.88,0.76,"NDC");

        stats->SetFillColor(0);
        stats->SetBorderSize(1);
        stats->SetTextAlign(12);
        stats->SetTextSize(0.02);

        stats->AddText(Form("Total Entries = %d", totalEntries));

        stats->AddText(Form("Photon1 : p_{T} < 30 GeV = %.0f",
                            nBelow30));

        stats->AddText(Form("Photon2 : p_{T} < 18 GeV = %.0f",
                            nBelow18));

        stats->AddText(Form("Photon3 : p_{T} < 15 GeV = %.0f",
                            nBelow15_h3));

        stats->AddText(Form("Photon4 : p_{T} < 15 GeV = %.0f",
                            nBelow15_h4));

        stats->Draw();
        //%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

            // Styling
            h->SetLineColor(colors[i-1]);
            h->SetMarkerColor(colors[i-1]);
            h->SetMarkerStyle(markers[i-1]);
            h->SetMarkerSize(1.1);
            h->SetLineWidth(2);

            h->SetTitle(
                Form("Reco Photon p_{T} Distributions (A=%d GeV);p_{T} (GeV);Entries",
                     mass)
            );
            
            h->SetMinimum(1);
            h->SetMaximum(1e6);
            h->GetXaxis()->SetRangeUser(0, 100);

            // Draw
            if (first) {
                h->Draw("HIST");
                first = false;
            }
            else {
                h->Draw("HIST SAME");
            }

            // Legend
            leg->AddEntry(h,
                          Form("Photon %d",i),
                          "l");
        }

        leg->Draw();

        // -----------------------------
        // Save
        // -----------------------------
        c->SaveAs(
            Form("RecoPtOverlay_zoomed_A%d.png",
                 mass)
        );

        f->Close();
    }
}
