void overlayFractions() {

    // -----------------------------
    // Data
    // -----------------------------
    const int n = 10;

    double mass[n]  = {15,20,25,30,35,40,45,50,55,60};
    
    //gen-levl
    double Nevents[n] = {447921,446178,436246,443741,437923,439976,448502,437851,434755,455101};
    //for error bars estimation (binomial errors calculated)
    
    
    
    
    //gen-level
    
 /*   double frac2[n] = {0.2630955012,0.2666872862,0.2717984807,0.2736506205,0.2725844498,0.2610642399,0.238172851,0.1967039016,0.1451714184,0.121122564};
    double frac3[n] = {0.3224206947,0.3243772665,0.3285806632,0.3314433419,0.3351137072,0.3417050021,0.3484666735,0.3517634995,0.3383376844,0.2882964441};    double frac4[n] = {0.1067621299,0.1054399814,0.1043493809,0.1065193435,0.1139561064,0.1264228049,0.1508755814,0.1985424265,0.2721992847,0.3477535756};
  */
  
  //reco-level
    double frac2[n] = {0.2739032106,0.2858500419,0.2930181595,0.2951541552,0.2949650966,0.2877793334,0.2719185199,0.2444256151,0.2104633644,0.1863212781};
    double frac3[n] = {0.2167681355,0.2335211508,0.2410383132,0.242812812,0.2465593266,0.2527024201,0.2606498968,0.2719943542,0.279969178,0.2690040233};
    double frac4[n] = {0.04950426526,0.05341814254,0.0541025018,0.05640452426,0.05964062175,0.0652717421,0.07551805789,0.09722485503,0.1311911306,0.166600381};
    
    
    
    //error calculation //nominal
    double err2[n], err3[n], err4[n];

for (int i = 0; i < n; i++) {
    //err0[i] = sqrt(frac0[i]*(1-frac0[i])/Nevents[i]);
    //err1[i] = sqrt(frac1[i]*(1-frac1[i])/Nevents[i]);
    err2[i] = sqrt(frac2[i]*(1-frac2[i])/Nevents[i]);
    err3[i] = sqrt(frac3[i]*(1-frac3[i])/Nevents[i]);
    err4[i] = sqrt(frac4[i]*(1-frac4[i])/Nevents[i]);
}


//TGraphErrors *g0 = new TGraphErrors(n, mass, frac0, 0, err0);
//TGraphErrors *g1 = new TGraphErrors(n, mass, frac1, 0, err1);
TGraphErrors *g2 = new TGraphErrors(n, mass, frac2, 0, err2);
TGraphErrors *g3 = new TGraphErrors(n, mass, frac3, 0, err3);
TGraphErrors *g4 = new TGraphErrors(n, mass, frac4, 0, err4);

    // -----------------------------
    // Style settings
    // -----------------------------
/*    g0->SetLineColor(kBlack);
    g0->SetMarkerColor(kBlack);
    g0->SetMarkerStyle(20);
    g0->SetLineWidth(2);

    g1->SetLineColor(kRed);
    g1->SetMarkerColor(kRed);
    g1->SetMarkerStyle(21);
    g1->SetLineWidth(2);*/

    g2->SetLineColor(kBlue);
    g2->SetMarkerColor(kBlue);
    g2->SetMarkerStyle(22);
    g2->SetLineWidth(2);

    g3->SetLineColor(kGreen+2);
    g3->SetMarkerColor(kGreen+2);
    g3->SetMarkerStyle(23);
    g3->SetLineWidth(2);

    g4->SetLineColor(kMagenta);
    g4->SetMarkerColor(kMagenta);
    g4->SetMarkerStyle(33);
    g4->SetLineWidth(2);
    
    //g0->SetMarkerSize(1.2);
    //g1->SetMarkerSize(1.2);
    g2->SetMarkerSize(1.2);
    g3->SetMarkerSize(1.2);
    g4->SetMarkerSize(1.2);

    // -----------------------------
    // Canvas
    // -----------------------------
    TCanvas *c1 = new TCanvas("c1", "Overlay Fractions", 900, 700);

    g2->SetTitle("Signal efficiency vs A Mass (For Reco level photons);A mass (GeV);Signal efficiency");

    g2->GetXaxis()->SetLimits(15, 65);
    g2->GetYaxis()->SetRangeUser(0.0, 0.7);

    // Draw first graph
    g2->Draw("ALP");

    // Overlay remaining graphs
    //g1->Draw("LP SAME");
    //g2->Draw("LP SAME");
    g3->Draw("LP SAME");
    g4->Draw("LP SAME");

    // -----------------------------
    // Legend
    // -----------------------------
    TLegend *leg = new TLegend(0.13, 0.72, 0.28, 0.87);
    
    leg->SetTextSize(0.02);
    
    leg->SetBorderSize(1);
    leg->SetLineColor(kBlack);
    leg->SetLineWidth(1);

    //leg->AddEntry(g0, "0 photons", "lp");
    //leg->AddEntry(g1, "1 photon",  "lp");
    leg->AddEntry(g2, "2 photons", "lp");
    leg->AddEntry(g3, "3 photons", "lp");
    leg->AddEntry(g4, "4 photons", "lp");

    //leg->SetBorderSize(0);
    leg->Draw();

    // Grid
    gPad->SetGrid();

    // Save
    c1->SaveAs("signalEfficiency_reco_corrected.png");
}
